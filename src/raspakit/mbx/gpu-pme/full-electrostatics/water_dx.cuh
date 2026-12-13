#pragma once
// Optional FP64 PME convolution on the native W512 63^3 mesh. The only
// approximation remains the original charge assignment and influence table.
#define CUFFTDX_DISABLE_CUTLASS_DEPENDENCY
#include <cufftdx.hpp>
#include <cufft.h>
namespace water_dx {
template<int N,bool Backward>
using FFT = decltype(cufftdx::Size<N>() + cufftdx::Type<cufftdx::fft_type::c2c>() +
                     cufftdx::Precision<double>() +
                     cufftdx::Direction<Backward ? cufftdx::fft_direction::inverse : cufftdx::fft_direction::forward>() +
                     cufftdx::Thread());
using C = typename FFT<7,false>::value_type;
constexpr int groups=8;
// Good-Thomas transform. n=9a+7b, k=36u+28v (mod 63), hence
// n*k/63 = a*u/7 + b*v/9 (mod 1). No cross-radix twiddles.
template<bool Backward>
__device__ void radix(C* row,int lane) {
    __syncwarp();
    C first[9];
    if(lane<7) {
        #pragma unroll
        for(int b=0;b<9;++b) first[b]=row[(9*lane+7*b)%63];
        FFT<9,Backward>().execute(first);
    }
    __syncwarp();
    if(lane<7) {
        #pragma unroll
        for(int v=0;v<9;++v) row[7*v+lane]=first[v];
    }
    __syncwarp();
    C second[7];
    if(lane<9) {
        #pragma unroll
        for(int a=0;a<7;++a) second[a]=row[7*lane+a];
        FFT<7,Backward>().execute(second);
    }
    __syncwarp();
    if(lane<9) {
        #pragma unroll
        for(int u=0;u<7;++u) row[(36*u+28*lane)%63]=second[u];
    }
    __syncwarp();
}
template<int axis>
__device__ int index(int line,int i) {
    if constexpr(axis==0) return line*32+i;
    if constexpr(axis==1) return (line/32*63+i)*32+line%32;
    return i*63*32+line;
}
template<int axis,bool inverse>
__global__ void pass(double* real,cufftDoubleComplex* freq,const double* influence,bool reordered) {
    __shared__ double2 scratch[groups][64];
    const int lane=threadIdx.x%16;
    const int line=blockIdx.x*groups+threadIdx.x/16;
    const bool live=line<(axis==0 ? 63*63 : 63*32);
    C* row=reinterpret_cast<C*>(scratch[threadIdx.x/16]);
    for(int i=lane;i<63;i+=16) {
        C v{0.,0.};
        if(live) {
            if constexpr(axis==0 && !inverse) v.x=real[line*63+i];
            else {
                const bool mirror=axis==0 && i>31;
                const auto f=freq[index<axis>(line,mirror ? 63-i : i)];
                v.x=f.x; v.y=mirror ? -f.y : f.y;
            }
        }
        row[i]=v;
    }
    radix<inverse>(row,lane);
    if constexpr(axis==2) {
        if(live) {
            const int x=line%32, y=line/32;
            for(int z=lane;z<63;z+=16) {
                const int k=index<2>(line,z);
                double factor=reordered ? influence[k] : influence[line*63+z];
                if(!reordered && !x) factor=.5*factor+.5*influence[((63-y)%63)*32*63+(63-z)%63];
                if(!k) factor=0.;
                row[z].x*=factor; row[z].y*=factor;
            }
        }
        radix<true>(row,lane);
    }
    if(live) {
        for(int i=lane;i<(axis==0 && !inverse ? 32 : 63);i+=16) {
            if constexpr(axis==0 && inverse) real[line*63+i]=row[i].x;
            else freq[index<axis>(line,i)]=make_cuDoubleComplex(row[i].x,row[i].y);
        }
    }
}
inline void convolve(double* real,cufftDoubleComplex* freq,const double* weights,bool reordered,cudaStream_t stream) {
    static_assert(sizeof(C)==sizeof(double2));
    constexpr int x=(63*63+groups-1)/groups, yz=(32*63+groups-1)/groups;
    pass<0,false><<<x,groups*16,0,stream>>>(real,freq,weights,reordered);
    pass<1,false><<<yz,groups*16,0,stream>>>(real,freq,weights,reordered);
    pass<2,false><<<yz,groups*16,0,stream>>>(real,freq,weights,reordered);
    pass<1,true><<<yz,groups*16,0,stream>>>(real,freq,weights,reordered);
    pass<0,true><<<x,groups*16,0,stream>>>(real,freq,weights,reordered);
}
} // namespace water_dx
