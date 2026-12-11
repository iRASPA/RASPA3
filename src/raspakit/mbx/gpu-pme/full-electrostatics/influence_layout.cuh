#pragma once
#include <cuda_runtime.h>
#include <cufft.h>
#include <cstdlib>
#include <cstdio>

extern "C" int mbx_gpu_get_influence_layout() noexcept;
namespace mbx_influence_layout {
// The source uses helPME y,x,z storage. cuFFT stores z,y,x with x Hermitian-compressed.
static __global__ void reorder(int nx,int ny,int nz,const double* native,double* weights,int count) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count) return;
    if(!k){ weights[0]=0.0; return; }
    const int half=nx/2+1, x=k%half, y=(k/half)%ny, z=k/(half*ny);
    double value=native[(y*half+x)*nz+z];
    if(x==0 || 2*x==nx){
        const int yy=(ny-y)%ny, zz=(nz-z)%nz;
        value=0.5*value+0.5*native[(yy*half+x)*nz+zz];
    }
    weights[k]=value;
}
static __global__ void multiply(const double* weights,cufftDoubleComplex* data,int count) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count) return;
    if(!k){ data[0]=make_cuDoubleComplex(0,0); return; }
    const double weight=weights[k];
    data[k].x*=weight;
    data[k].y*=weight;
}
}
