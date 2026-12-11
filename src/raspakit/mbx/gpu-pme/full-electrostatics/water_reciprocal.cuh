#pragma once
#include "influence_layout.cuh"
#include <cuda_runtime.h>
#include <cufft.h>
#include <cmath>
#include <cstddef>
#include <climits>
#include <stdexcept>
#include <string>

// Order-six Coulomb mesh of an orthorhombic bulk box.
// MBX supplies its own reciprocal influence factors for this cell and FFT grid.
namespace water_reciprocal {
constexpr int Order = 6;
constexpr int Threads = 64;
struct Axis {
    int indices[Order];
    double value[Order], gradient[Order];
};
struct Grid {
    int n[3];
    double length[3];
};
inline void cuda_ok(cudaError_t error, const char* site) {
    if (error == cudaSuccess) return;
    cudaGetLastError();  // (read, so that it is not found by the next call: see checkCuda)
    throw std::runtime_error(std::string(site) + ": " + cudaGetErrorString(error));
}
inline void fft_ok(cufftResult error, const char* site) {
    if (error == CUFFT_SUCCESS) return;
    cudaGetLastError();  // (cuFFT can leave an error of the runtime too: read, as in cuda_ok)
    throw std::runtime_error(std::string(site) + ": cuFFT code " + std::to_string(int(error)));
}

__global__ void make_axes(int sites, Grid g, const double* xyz, Axis* axes) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= sites*3) return;
    int d = k%3, dim = g.n[d];
    double s = xyz[k] / g.length[d] - static_cast<double>(1.e-6f);
    s = (s - floor(s))*dim;
    int start = int(s);
    double f = s - start;
    double b[Order] = {1-f,f,0.0,0.0,0.0,0.0};
    Axis row;
    // Recurrence and fractional origin from helPME::BSpline and makeBSplines.
    for (int n=3; n<=Order; ++n) {
        if (n==Order) {
            row.gradient[0] = -b[0];
            for (int j=1; j<Order-1; ++j) row.gradient[j] = b[j-1] - b[j];
            row.gradient[Order-1] = b[Order-2];
        }
        const double den = 1.0 / (n-1);
        b[n-1] = den*f*b[n-2];
        for (int j=1; j<n-1; ++j)
            b[n-j-1] = den*((f+j)*b[n-j-2]+(n-j-f)*b[n-j-1]);
        b[0] *= den*(1-f);
    }
    for (int t=0;t<Order;++t) {
        row.indices[t] = (start+t)%dim;
        row.value[t] = b[t];
        row.gradient[t] *= dim/g.length[d];
    }
    axes[k] = row;
}
__global__ void assign(Grid g, const Axis* axes, const double* charge, const double* mu, double* grid) {
    int site = blockIdx.x;
    const Axis* ax = axes+3*site;
    const double q = charge ? charge[site] : 0.0;
    const double mx = mu ? mu[site*3] : 0.0, my = mu ? mu[site*3+1] : 0.0, mz = mu ? mu[site*3+2] : 0.0;
    if (!(q || mx || my || mz)) return;
    for (int t=threadIdx.x;t<Order*Order*Order;t+=blockDim.x) {
        int x=t%Order, y=(t/Order)%Order, z=t/(Order*Order);
        double a=ax[0].value[x], b=ax[1].value[y], c=ax[2].value[z];
        double v=q*a*b*c;
        if (mu) v += mx*ax[0].gradient[x]*b*c + my*a*ax[1].gradient[y]*c + mz*a*b*ax[2].gradient[z];
        int index=(ax[2].indices[z]*g.n[1]+ax[1].indices[y])*g.n[0]+ax[0].indices[x];
        atomicAdd(grid+index, v);
    }
}
__global__ void multiply(Grid g, const double* influence, cufftDoubleComplex* data, int count) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=count) return;
    if (!k) { data[0]=make_cuDoubleComplex(0,0); return; }
    int half=g.n[0]/2+1, x=k%half, y=(k/half)%g.n[1], z=k/(half*g.n[1]);
    double v=influence[(y*half+x)*g.n[2]+z];
    if (x==0 || 2*x==g.n[0]) {
        int yy=(g.n[1]-y)%g.n[1], zz=(g.n[2]-z)%g.n[2];
        v=0.5*v+0.5*influence[(yy*half+x)*g.n[2]+zz];
    }
    data[k].x*=v; data[k].y*=v;
}
__global__ void interpolate(Grid g,const Axis* axes,const double* grid,double* phi,double* field) {
    int site=blockIdx.x, lane=threadIdx.x;
    const Axis* ax=axes+3*site;
    double v=0, ex=0, ey=0, ez=0;
    for (int t=lane;t<Order*Order*Order;t+=Threads) {
        int x=t%Order, y=(t/Order)%Order, z=t/(Order*Order);
        int index=(ax[2].indices[z]*g.n[1]+ax[1].indices[y])*g.n[0]+ax[0].indices[x];
        double u=grid[index], a=ax[0].value[x], b=ax[1].value[y], c=ax[2].value[z];
        if (phi) v+=u*a*b*c;
        if (field) {
            ex-=u*ax[0].gradient[x]*b*c;
            ey-=u*a*ax[1].gradient[y]*c;
            ez-=u*a*b*ax[2].gradient[z];
        }
    }
    __shared__ double sums[4][Threads];
    sums[0][lane]=v; sums[1][lane]=ex; sums[2][lane]=ey; sums[3][lane]=ez;
    __syncthreads();
    for (int stride=Threads/2;stride;stride/=2) {
        if (lane<stride) for(int j=0;j<4;++j) sums[j][lane]+=sums[j][lane+stride];
        __syncthreads();
    }
    if (!lane) {
        if (phi) phi[site]=sums[0][0];
        if (field) for(int d=0;d<3;++d) field[3*site+d]=sums[1+d][0];
    }
}
class Operator {
public:
    Operator()=default;
    Operator(const Operator&)=delete;
    Operator& operator=(const Operator&)=delete;
    ~Operator(){ release(); }
    void prepare(int nsites,const double* d_xyz_aos,const double cell[3],const int mesh[3],
                 int order,double alpha,const double* host_influence_yxz) {
        if (order!=Order || !nsites || !host_influence_yxz)
            throw std::invalid_argument("Full GPU electrostatics requires a six-point PME spline and native influence");
        const bool requestedLayout = mbx_gpu_get_influence_layout();
        bool changed = requestedLayout != layoutEnabled || !influenceReady || alpha!=kappa;
        for (int d=0;d<3;++d) {
            if (mesh[d]<order || cell[d]<=0) throw std::invalid_argument("Invalid water PME grid");
            changed |= g.n[d]!=mesh[d] || g.length[d]!=cell[d];
        }
        // The CUDA kernels index the mesh using int, including rounded block counts.
        if (mesh[0] > (INT_MAX - 127) / mesh[1] / mesh[2])
            throw std::overflow_error("GPU electrostatics mesh exceeds 32-bit kernel indexing");
        if (changed) {
            ++graphGeneration;
            // The plans and the grids follow from the mesh dimensions alone: a new cell on the same mesh (a volume
            // move) only needs its influence function. (They were all made again. 'influence' is the last
            // allocation: without it an earlier attempt failed part way.)
            const bool resize = !influence || g.n[0]!=mesh[0] || g.n[1]!=mesh[1] || g.n[2]!=mesh[2];
            if (resize) releaseGrid();
            influenceReady = false;
            for(int d=0;d<3;++d) {g.n[d]=mesh[d]; g.length[d]=cell[d];}
            kappa=alpha;
            if (resize) {
                real_count=g.n[0]*g.n[1]*g.n[2];
                freq_count=(g.n[0]/2+1)*g.n[1]*g.n[2];
                fft_ok(cufftPlan3d(&forward,g.n[2],g.n[1],g.n[0],CUFFT_D2Z),"water PME forward plan");
                hasForward=true;
                fft_ok(cufftPlan3d(&backward,g.n[2],g.n[1],g.n[0],CUFFT_Z2D),"water PME inverse plan");
                hasBackward=true;
                cuda_ok(cudaMalloc(&real,real_count*sizeof(double)),"water PME grid");
                cuda_ok(cudaMalloc(&freq,freq_count*sizeof(cufftDoubleComplex)),"water PME complex grid");
                cuda_ok(cudaMalloc(&influence,freq_count*sizeof(double)),"water PME influence");
            }
            if (requestedLayout) {
                // The reciprocal work array has no live FFT values during setup.
                double* raw = reinterpret_cast<double*>(freq);
                cuda_ok(cudaMemcpy(raw, host_influence_yxz, freq_count*sizeof(double), cudaMemcpyHostToDevice),
                        "upload native reciprocal influence for layout");
                mbx_influence_layout::reorder<<<(freq_count+127)/128,128>>>(
                    g.n[0],g.n[1],g.n[2],raw,influence,freq_count);
                cuda_ok(cudaGetLastError(),"launch reciprocal influence layout");
                // A captured solver can consume this table on a nonblocking stream.
                cuda_ok(cudaStreamSynchronize(nullptr),"prepare reciprocal influence layout");
            } else {
            cuda_ok(cudaMemcpy(influence,host_influence_yxz,freq_count*sizeof(double),cudaMemcpyHostToDevice),"water PME native influence upload");
            }
            layoutEnabled = requestedLayout;
            if (std::getenv("RASPA_INFLUENCE_LAYOUT_REPORT"))
                std::fprintf(stderr, "MBX_INFLUENCE_LAYOUT %s enabled=%d mesh=%dx%dx%d\n",
                             "water", int(layoutEnabled), g.n[0], g.n[1], g.n[2]);
            influenceReady = true;
        }
        if (nsites!=sites) {
            ++graphGeneration;
            if (axes) cuda_ok(cudaFree(axes),"release water splines");
            // (no sites until the allocation holds: a failed one left the old count with no splines, and the next
            // evaluation of that count ran the kernels on a null pointer)
            axes=nullptr; sites=0;
            cuda_ok(cudaMalloc(&axes,nsites*3*sizeof(Axis)),"water PME spline allocation");
            sites=nsites;
        }
        make_axes<<<(3*sites+127)/128,128>>>(sites,g,d_xyz_aos,axes);
        cuda_ok(cudaGetLastError(),"water PME site geometry");
    }
    unsigned long long graphGeneration{};
    void setPlanStream(cudaStream_t stream) {
        fft_ok(cufftSetStream(forward,stream),"set PCG forward plan stream");
        fft_ok(cufftSetStream(backward,stream),"set PCG inverse plan stream");
    }
    void apply(const double* d_charge,const double* d_mu,double* d_phi,double* d_field,cudaStream_t stream=nullptr) {
        cuda_ok(cudaMemsetAsync(real,0,real_count*sizeof(double),stream),"water PME zero");
        assign<<<sites,Threads,0,stream>>>(g,axes,d_charge,d_mu,real);
        cuda_ok(cudaGetLastError(),"water PME spread");
        fft_ok(cufftExecD2Z(forward,real,freq),"water PME forward FFT");
        if (layoutEnabled)
            mbx_influence_layout::multiply<<<(freq_count+127)/128,128,0,stream>>>(influence,freq,freq_count);
        else
        multiply<<<(freq_count+127)/128,128,0,stream>>>(g,influence,freq,freq_count);
        cuda_ok(cudaGetLastError(),"water PME influence");
        fft_ok(cufftExecZ2D(backward,freq,real),"water PME inverse FFT");
        interpolate<<<sites,Threads,0,stream>>>(g,axes,real,d_phi,d_field);
        cuda_ok(cudaGetLastError(),"water PME interpolate");
    }
private:
    void releaseGrid() {
        // (0 is a handle of cuFFT like any other, the first of a process: whether a plan was made is kept apart)
        if(hasForward) cufftDestroy(forward);
        if(hasBackward) cufftDestroy(backward);
        forward=backward=0;
        hasForward=hasBackward=false;
        if(real) cudaFree(real);
        if(freq) cudaFree(freq);
        if(influence) cudaFree(influence);
        real=nullptr; freq=nullptr; influence=nullptr;
    }
    void release() {
        releaseGrid();
        if(axes) cudaFree(axes);
        axes=nullptr; sites=0;
    }
    bool layoutEnabled = false;
    bool influenceReady = false;
    Grid g{};
    int sites=0,real_count=0,freq_count=0;
    double kappa=0;
    cufftHandle forward=0,backward=0;
    bool hasForward=false,hasBackward=false;
    Axis* axes=nullptr;
    double* real=nullptr; double* influence=nullptr;
    cufftDoubleComplex* freq=nullptr;
};
}  // namespace water_reciprocal
