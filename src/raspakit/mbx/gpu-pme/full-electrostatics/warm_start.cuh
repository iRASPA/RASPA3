#pragma once
// Accepted-state warm start of the exact molecular-PCG solve, shared by the water (4 sites) and CO2 (3 sites)
// solvers. All vectors are in the symmetric variables x = mu/sqrt(alpha) and in MBX site order, which keeps the
// molecules of one component contiguous and in RASPA order.
//
// A saved entry holds u* - u_geometry of one solved configuration and the content key ('token') the caller gave
// that configuration. A later solve whose accepted parent has that key adds the correction to its own geometry
// guess. A Stage-2 rejection leaves the parent key unchanged, so a rejected proposal is never promoted. Survivors
// are remapped by molecule index under an insertion, deletion or in-place replacement; the new or moved molecule
// takes one block Gauss-Seidel step against its real-space neighbors instead of its stale correction.
#include "../guest_pme_cuda.h"
#include "device_workspace.cuh"
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace warm_start {
using full_electrostatics::Buffer;
using full_electrostatics::checkCuda;

struct Statistics {
    unsigned long long warm{}, cold{}, predicted{};
    ~Statistics() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if(flag && !std::strcmp(flag,"1") && (warm || cold))
            std::fprintf(stderr,"MBX_GPU_WARM_START warm=%llu cold=%llu predicted=%llu\n",warm,cold,predicted);
    }
};
inline thread_local Statistics statistics;
// Borrowed for one synchronous scalar call (mbx_gpu_exchange_warm_start, defined in full_water.cu).
inline thread_local const MBXWarmStartKey* active=nullptr;

constexpr int threads=128;

// Index in the parent of molecule i of this solve, or -1 for the added molecule.
__device__ inline int parentIndex(int i,int removed,int added) {
    if(i==added) return -1;
    const int k=i-(added>=0 && i>added);
    return k+(removed>=0 && k>=removed);
}

// guess <- u (the geometry guess of this solve). Survivors add their remapped saved correction.
template<int Sites>
__global__ void predict(int molecules,int parentMolecules,int removed,int added,double* u,
                        const double* correction,double* guess) {
    constexpr int dim=3*Sites;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=molecules*dim) return;
    guess[i]=u[i];
    if(!correction) return;
    const int old=parentIndex(i/dim,removed,added);
    if(old>=0 && old<parentMolecules) u[i]+=correction[size_t(old)*dim+i%dim];
}

template<int Sites>
__global__ void saveCorrection(int dims,const double* u,const double* guess,double* correction) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) correction[i]=u[i]-guess[i];
}

// One block Gauss-Seidel step for one molecule m, with the real-space rows of the current exact solve:
//   x_m = M_m^-1 (b_m + sqrt(alpha_m) sum_{j not in m} T_mj sqrt(alpha_j) x_j),  b = sqrt(alpha) E_perm.
// M_m is the intramolecular block of the molecular preconditioner (stored as L^-1, applied as L^-T L^-1 in the
// order of molecular_pcg::apply). Reciprocal and self terms are left to the PCG iterations. A site without
// polarizability contributes nothing and receives x = 0 (no 0*NaN from unused entries). Launch <<<1,threads>>>.
template<int Sites,class Pair>
__global__ void blockGaussSeidel(int n,int molecule,const Pair* pairs,const int* counts,const double* pol,
                                 const double* field,const double* inverse,double* x) {
    constexpr int dim=3*Sites;
    __shared__ double partial[dim][threads];
    __shared__ double rhs[dim], transformed[dim];
    const int t=threadIdx.x, first=Sites*molecule;
    double sum[dim];
    for(int d=0;d<dim;++d) sum[d]=0.0;
    for(int s=0;s<Sites;++s) {
        const int i=first+s;
        if(pol[i]==0.0) continue;
        const Pair* row=pairs+size_t(i)*n;
        for(int k=t;k<counts[i];k+=threads) {
            const Pair cp=row[k];
            const int j=cp.source;
            if(j/Sites==molecule) continue;
            const double pj=pol[j];
            if(pj==0.0) continue;
            const double sj=sqrt(pj);
            const double ux=sj*x[3*j], uy=sj*x[3*j+1], uz=sj*x[3*j+2];
            const double rd=cp.radial*(cp.r.x*ux+cp.r.y*uy+cp.r.z*uz);
            sum[3*s]+=rd*cp.r.x-cp.iso*ux;
            sum[3*s+1]+=rd*cp.r.y-cp.iso*uy;
            sum[3*s+2]+=rd*cp.r.z-cp.iso*uz;
        }
    }
    for(int d=0;d<dim;++d) partial[d][t]=sum[d];
    __syncthreads();
    for(int stride=threads/2;stride>0;stride/=2) {
        if(t<stride) for(int d=0;d<dim;++d) partial[d][t]+=partial[d][t+stride];
        __syncthreads();
    }
    if(t<dim) {
        const double p=pol[first+t/3];
        rhs[t]=p==0.0 ? 0.0 : sqrt(p)*(field[3*first+t]+partial[t][0]);
    }
    __syncthreads();
    const double* factor=inverse+size_t(molecule)*dim*dim;
    if(t<dim) {
        double v=0.0;
        for(int j=0;j<=t;++j) v+=factor[t*dim+j]*rhs[j];
        transformed[t]=v;
    }
    __syncthreads();
    if(t<dim) {
        double v=0.0;
        for(int j=t;j<dim;++j) v+=factor[j*dim+t]*transformed[j];
        x[3*first+t]=v;
    }
}

struct Entry {
    Buffer<double> correction;
    unsigned long long token{};
    const void* owner{};
    std::array<double,13> cell{};
    std::array<int,3> grid{};
    int molecules{};
    bool valid{};
};

// Box (9), real-space cutoff, splitting key (alpha, or -1/cutoff for ESP), damping and gamma(3/4).
using CellKey=std::array<double,13>;
inline CellKey cellKey(const double* box,double cutoff,double split,double acc,double gamma) {
    return {box[0],box[1],box[2],box[3],box[4],box[5],box[6],box[7],box[8],cutoff,split,acc,gamma};
}

template<int Sites>
struct Cache {
    Entry entries[2];
    Buffer<double> guess;
    int pending=0;
    bool hit=false, started=false;

    // At entry u holds the geometry guess of this solve. Afterwards u holds the warm-started guess.
    void begin(const MBXWarmStartKey& key,int molecules,const CellKey& cell,const int* mesh,double* u) {
        constexpr int dim=3*Sites;
        const int dims=molecules*dim;
        const std::array<int,3> grid{mesh[0],mesh[1],mesh[2]};
        int found=-1;
        for(int k=0;k<2 && key.parent;++k) {
            const Entry& e=entries[k];
            if(e.valid && e.token==key.parent && e.owner==key.owner && e.cell==cell && e.grid==grid &&
               e.molecules==key.parentMolecules) { found=k; break; }
        }
        pending=found>=0 ? 1-found : 1-pending;
        Entry& target=entries[pending];
        target.valid=false;
        target.correction.reserve(dims);
        guess.reserve(dims);
        target.token=key.token;
        target.owner=key.owner;
        target.cell=cell;
        target.grid=grid;
        target.molecules=molecules;
        hit=found>=0;
        if(hit) ++statistics.warm; else ++statistics.cold;
        predict<Sites><<<(dims+threads-1)/threads,threads>>>(molecules,key.parentMolecules,key.removed,key.added,u,
                                                            hit ? entries[found].correction.p : nullptr,guess.p);
        checkCuda(cudaGetLastError(),"warm-start prediction");
        started=true;
    }
    // Requires the molecular factor of this solve in 'inverse' and the permanent field in 'field'.
    template<class Pair>
    void predictMolecule(int added,int molecules,const Pair* pairs,const int* counts,const double* pol,
                         const double* field,const double* inverse,double* u) {
        if(!started || !hit || added<0 || added>=molecules) return;
        blockGaussSeidel<Sites><<<1,threads>>>(Sites*molecules,added,pairs,counts,pol,field,inverse,u);
        checkCuda(cudaGetLastError(),"warm-start block Gauss-Seidel");
        ++statistics.predicted;
    }
    void save(int dims,const double* u) {
        if(!started) return;
        saveCorrection<Sites><<<(dims+threads-1)/threads,threads>>>(dims,u,guess.p,entries[pending].correction.p);
        checkCuda(cudaGetLastError(),"warm-start correction");
    }
    // Only a completed, finite solve becomes reusable. A token of zero is never saved.
    void commit() {
        if(started && entries[pending].token) entries[pending].valid=true;
        started=false;
    }
};
}  // namespace warm_start
