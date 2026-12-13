#pragma once
// Included in molecular_pcg, after the block solve. Build the preconditioner
// once per configuration from the same ordered, damped real-space tensors.
// This radius changes only the preconditioner. All PME matvecs keep the
// original cutoff, all sites and the full periodic interaction.
constexpr double nearRadius=4.5; // Angstrom

template<class Pair>
__global__ void compactShell(int n,const Pair* pairs,const int* counts,const double* pol,
                             int* indices,int* sizes) {
    const int i=blockIdx.x, lane=threadIdx.x;
    const auto start=size_t(i)*n;
    int used=0;
    for(int tile=0;tile<counts[i];tile+=32) {
        const int k=tile+lane;
        bool keep=false;
        if(k<counts[i]) {
            const Pair a=pairs[start+k];
            const double d2=a.r.x*a.r.x+a.r.y*a.r.y+a.r.z*a.r.z;
            keep=(a.source/4!=i/4 && pol[i]>0 && pol[a.source]>0 && d2<nearRadius*nearRadius);
        }
        const unsigned bits=__ballot_sync(0xffffffffu,keep);
        if(keep) indices[start+used+__popc(bits&((1u<<lane)-1u))]=k;
        used+=__popc(bits);
    }
    if(!lane) sizes[i]=used;
}

// B is the molecular block inverse. C is the symmetric intermolecular
// coupling in sqrt(alpha) coordinates, restricted to the short-range shell.
// Two sweeps z <- Br + BCz from z=Br implement B + BCB + BCBCB. This is
// SPD since 1+t+t^2 >= 3/4 for every eigenvalue t of sqrt(B) C sqrt(B).
// A and the true residual check are unchanged. No truncation of target U.
template<class Pair>
__global__ void shellCorrection(int n,const Pair* pairs,const int* indices,const int* sizes,
                               const double* pol,const double* inverse,const double* base,
                               const double3* in,double* out,const int* stopped) {
    if(stopped && *stopped) return;
    // One block per water, one warp per site. No output aliases in.
    const int tid=threadIdx.x, lane=tid%32, i=blockIdx.x*4+tid/32;
    const size_t start=size_t(i)*n;
    const double si=sqrt(pol[i]);
    double x=0., y=0., z=0.;
    for (int slot=lane;slot<sizes[i];slot+=32) {
        const Pair p=pairs[start+indices[start+slot]];
        const double3 m=in[p.source];
        const double a=si*sqrt(pol[p.source]);
        const double b=p.radial*(p.r.x*m.x+p.r.y*m.y+p.r.z*m.z);
        x+=a*(b*p.r.x-p.iso*m.x);
        y+=a*(b*p.r.y-p.iso*m.y);
        z+=a*(b*p.r.z-p.iso*m.z);
    }
    for(int delta=16;delta;delta/=2) {
        x+=__shfl_down_sync(0xffffffffu,x,delta);
        y+=__shfl_down_sync(0xffffffffu,y,delta);
        z+=__shfl_down_sync(0xffffffffu,z,delta);
    }
    __shared__ double f[12], v[12];
    if(!lane) {
        const int k=3*(tid/32);
        f[k]=x; f[k+1]=y; f[k+2]=z;
    }
    __syncthreads();
    if(tid<32) {
        const double* l=inverse+size_t(blockIdx.x)*144;
        if(tid<12) {
            double sum=0;
            for(int j=0;j<=tid;++j) sum+=l[tid*12+j]*f[j];
            v[tid]=sum;
        }
        __syncwarp();
        if(tid<12) {
            double sum=0;
            for(int j=tid;j<12;++j) sum+=l[j*12+tid]*v[j];
            const int k=blockIdx.x*12+tid;
            out[k]=base[k]+sum;
        }
    }
}

struct NeighborPCG {
    Buffer<int> indices, sizes;
    Buffer<double> intermediate;
    template<class Pair>
    void build(int n,const Pair* pairs,const int* counts,const double* pol) {
        indices.reserve(size_t(n)*n);
        sizes.reserve(n);
        intermediate.reserve(3*n);
        compactShell<<<n,32>>>(n,pairs,counts,pol,indices.p,sizes.p);
        full_electrostatics::checkCuda(cudaPeekAtLastError(),"compact intermolecular PCG rows");
    }
    template<class Pair>
    void correct(int n,const Pair* pairs,const double* pol,const double* inverse,
                 double* z,cudaStream_t stream,const int* stopped) {
        shellCorrection<<<n/4,128,0,stream>>>(n,pairs,indices.p,sizes.p,pol,inverse,z,
                                            reinterpret_cast<const double3*>(z),intermediate.p,stopped);
        shellCorrection<<<n/4,128,0,stream>>>(n,pairs,indices.p,sizes.p,pol,inverse,z,
                                            reinterpret_cast<const double3*>(intermediate.p),z,stopped);
    }
};
