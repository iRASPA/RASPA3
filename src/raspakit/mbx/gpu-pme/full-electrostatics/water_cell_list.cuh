#pragma once

#include "device_workspace.cuh"
#include <algorithm>
#include <cmath>

namespace water_cells {

// Intersect three ordered sets of source sites. Thin slabs allow pruning even
// when the liquid box has only two cutoff-width cells along each dimension.
struct Grid {
    int dims[3], reach[3], offset[3], slabs, words;
    double inv[3];
};

inline Grid gridFor(int n, const double* lengths, double cutoff, double maxCoordinate) {
    Grid g{};
    g.words = (n+31)/32;
    for (int k=0;k<3;++k) {
        g.inv[k]=1.0/lengths[k];
        if (!(maxCoordinate*g.inv[k]<=1e4)) return {};
        // Near half a box length coarse slabs cover every source site.
        const double slices=cutoff>0.42*lengths[k] ? 48.0 : 8.0;
        g.dims[k]=std::max(1, static_cast<int>(std::min(128.0, slices*lengths[k]/cutoff)));
        g.offset[k]=g.slabs;
        g.slabs+=g.dims[k];
        // Covers the rounding of separately wrapped coordinates versus the
        // dense kernel's minimum-image difference at the limits above.
        g.reach[k]=static_cast<int>(std::ceil((cutoff*g.inv[k]+1e-8)*g.dims[k]));
    }
    return g;
}

__device__ inline int bin(double x, int count) {
    const int idx=static_cast<int>((x-floor(x))*count);
    return idx<count ? idx : count-1;
}

__global__ void assign(int n,const double3* xyz,Grid g,int3* sites,unsigned* masks) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    const auto r=xyz[i];
    const int3 b=make_int3(bin(r.x*g.inv[0],g.dims[0])+g.offset[0],
                           bin(r.y*g.inv[1],g.dims[1])+g.offset[1],
                           bin(r.z*g.inv[2],g.dims[2])+g.offset[2]);
    sites[i]=b;
    const int word=i>>5;
    const unsigned bit=1u<<(i&31);
    atomicOr(masks+b.x*g.words+word,bit);
    atomicOr(masks+b.y*g.words+word,bit);
    atomicOr(masks+b.z*g.words+word,bit);
}

__global__ void combine(Grid g,const unsigned* members,unsigned* neighbors) {
    int item=blockIdx.x*blockDim.x+threadIdx.x;
    if(item>=g.slabs*g.words) return;
    int s=item/g.words,w=item%g.words;
    int k=s<g.offset[1] ? 0 : s<g.offset[2] ? 1 : 2;
    const int n=g.dims[k],origin=g.offset[k],reach=g.reach[k];
    // For a short axis the stencil includes all slabs.
    if(2*reach+1>=n) {
        neighbors[item]=~0u;
        return;
    }
    int start=s-origin-reach;
    if(start<0) start+=n;
    unsigned bits=0;
    for(int j=0;j<=2*reach;++j) {
        bits|=members[(origin+start)*g.words+w];
        if(++start==n) start=0;
    }
    neighbors[item]=bits;
}

struct View {
    const int3* bins{};
    const unsigned* neighbors{};
    int words{};
    __device__ bool includes(int i, int j) const {
        const int3 b=bins[i];
        const int word=j/32;
        return neighbors[b.x*words+word] & neighbors[b.y*words+word] &
               neighbors[b.z*words+word] & (1u << (j%32));
    }
};

struct List {
    full_electrostatics::Buffer<int3> bins;
    full_electrostatics::Buffer<unsigned> masks;
    unsigned long long builds{},fallbacks{};

    View prepare(int n,const double3* xyz,const double* lengths,double cutoff,double maxCoordinate) {
        const auto g=gridFor(n,lengths,cutoff,maxCoordinate);
        if(!g.slabs || (2*g.reach[0]+1>=g.dims[0] && 2*g.reach[1]+1>=g.dims[1] &&
                        2*g.reach[2]+1>=g.dims[2])) {
            ++fallbacks;
            return {};
        }
        if (static_cast<size_t>(g.words)*g.slabs > 1024*1024) {
            ++fallbacks;
            return {};
        }
        const int words=g.words*g.slabs;
        bins.reserve(n);
        masks.reserve(2*words);
        full_electrostatics::checkCuda(cudaMemset(masks.p,0,words*sizeof(unsigned)),"clear water site masks");
        assign<<<(n+127)/128,128>>>(n,xyz,g,bins.p,masks.p);
        combine<<<(words+127)/128,128>>>(g,masks.p,masks.p+words);
        full_electrostatics::checkCuda(cudaGetLastError(),"build water real-space cell list");
        ++builds;
        return {bins.p,masks.p+words,g.words};
    }

    ~List() {
        const char* flag=std::getenv("MBX_GPU_PME_REUSE_STATS");
        if((builds || fallbacks) && flag && std::strcmp(flag,"1")==0)
            std::fprintf(stderr,"MBX_GPU_WATER_CELL_STATS builds=%llu fallbacks=%llu\n",builds,fallbacks);
    }
};
} // namespace water_cells
