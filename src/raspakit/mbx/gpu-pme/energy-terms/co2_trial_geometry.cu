// Transform the two rigid CO2 body sites with CPU-generated rotations. Each trial
// remains owned by RASPA; the old retrace configuration is excluded from this call.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <limits>

namespace {
struct Shape { double anchor[3], offset[6]; };
struct Storage {
  int device=-1;
  std::size_t capacity=0;
  double *rotations=nullptr,*sites=nullptr;
  unsigned long long calls=0, rotationsUsed=0;
  bool reserve(std::size_t count){
    int now=-1;
    if(cudaGetDevice(&now)!=cudaSuccess || (device>=0&&now!=device))return false;
    device=now;
    if(count<=capacity)return true;
    const auto n=std::max(count,capacity+capacity/2);
    double *r=nullptr,*p=nullptr;
    if(cudaMalloc(&r,9*n*sizeof(double))!=cudaSuccess)return false;
    if(cudaMalloc(&p,6*n*sizeof(double))!=cudaSuccess){cudaFree(r);return false;}
    if(rotations)cudaFree(rotations);
    if(sites)cudaFree(sites);
    rotations=r;sites=p;capacity=n;
    return true;
  }
  ~Storage(){
    if(calls)std::fprintf(stderr,"MBX_GPU_CBMC_GEOMETRY calls=%llu rotations=%llu\n",calls,rotationsUsed);
    if(rotations)cudaFree(rotations);
    if(sites)cudaFree(sites);
  }
};
thread_local Storage storage;
__global__ void transform(std::size_t count,const double* rotations,Shape body,double* sites){
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i>=count*6)return;
  const int axis=static_cast<int>(i%3);
  const double* offset=body.offset+3*((i%6)/3);
  const double* row=rotations+9*(i/6)+3*axis;
  // Match the two rounded multiplications and additions contracted by the host FP64 matrix-vector kernel.
  const double xy=__fma_rn(row[0],offset[0],__dmul_rn(row[1],offset[1]));
  const double rotated=__fma_rn(row[2],offset[2],xy);
  sites[i]=body.anchor[axis]+rotated;
}
}
extern "C" int raspa_gpu_co2_trial_geometry(int count,const double* rotations,const double* anchor,
                                            const double* offsets,double* sites){
  if(count==0)return 0;
  if(count<0||!rotations||!anchor||!offsets||!sites)return 1;
  const auto n=static_cast<std::size_t>(count);
  if(!storage.reserve(n))return 2;
  Shape body;std::memcpy(body.anchor,anchor,sizeof(body.anchor));std::memcpy(body.offset,offsets,sizeof(body.offset));
  if(cudaMemcpy(storage.rotations,rotations,9*n*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess)return 2;
  transform<<<(6*n+63)/64,64>>>(n,storage.rotations,body,storage.sites);
  if(cudaGetLastError()!=cudaSuccess||cudaMemcpy(sites,storage.sites,6*n*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)return 2;
  ++storage.calls;storage.rotationsUsed+=n;
  return 0;
}
