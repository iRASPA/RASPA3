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
  unsigned long long calls=0, rotationsUsed=0, inlined=0, oversized=0, explicitBytesAvoided=0;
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
    if(inlined || oversized)std::fprintf(stderr,"MBX_GPU_CBMC_INLINE_ROTATIONS batches=%llu oversized=%llu explicit_h2d_bytes_avoided=%llu\n",inlined,oversized,explicitBytesAvoided);
    // The memory is that of the device it was allocated on, which need not be the current one when the thread ends:
    // freed on another device the call fails and the memory stays. The owning device is made current for it.
    int now=-1;
    const bool switched=device>=0 && cudaGetDevice(&now)==cudaSuccess && now!=device && cudaSetDevice(device)==cudaSuccess;
    if(rotations)cudaFree(rotations);
    if(sites)cudaFree(sites);
    if(switched)cudaSetDevice(now);
    cudaGetLastError();
  }
};
thread_local Storage storage;
// A failed runtime call stays the last error of the thread until it is read. The caller goes on without the device
// after a failure here: left unread, the error was reported by the next launch of another unit, which checks
// cudaGetLastError(), as its own.
inline int unusable(){
  cudaGetLastError();
  return 2;
}
__device__ __forceinline__ void transformElement(std::size_t i,const double* rotations,const Shape& body,double* sites){
  const int axis=static_cast<int>(i%3);
  const double* offset=body.offset+3*((i%6)/3);
  const double* row=rotations+9*(i/6)+3*axis;
  // Match the two rounded multiplications and additions contracted by the host FP64 matrix-vector kernel.
  const double xy=__fma_rn(row[0],offset[0],__dmul_rn(row[1],offset[1]));
  const double rotated=__fma_rn(row[2],offset[2],xy);
  sites[i]=body.anchor[axis]+rotated;
}
__global__ void transform(std::size_t count,const double* rotations,Shape body,double* sites) {
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i<count*6)transformElement(i,rotations,body,sites);
}

// inline batches stay comfortably below the portable 4-KiB kernel parameter limit.
template<int Capacity> struct RotationBatch { double values[9*Capacity]; };
#if defined(__CUDACC_VER_MAJOR__) && (__CUDACC_VER_MAJOR__ >= 12) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
#define RASPA_ROTATION_PARAMETER __grid_constant__
#else
#define RASPA_ROTATION_PARAMETER
#endif
template<int Capacity>
__global__ void transformInline(std::size_t count, const RASPA_ROTATION_PARAMETER RotationBatch<Capacity> rotations,
                                Shape body, double* sites) {
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i<count*6)transformElement(i,rotations.values,body,sites);
}
#undef RASPA_ROTATION_PARAMETER
template<int Capacity>
void launchInline(std::size_t n,const double* src,Shape body,double* sites) {
  RotationBatch<Capacity> batch{};
  std::memcpy(batch.values,src,9*n*sizeof(double));
  transformInline<Capacity><<<(6*n+63)/64,64>>>(n,batch,body,sites);
}
}
extern "C" int raspa_gpu_co2_trial_geometry(int count,const double* rotations,const double* anchor,
                                            const double* offsets,double* sites){
  if(count==0)return 0;
  if(count<0||!rotations||!anchor||!offsets||!sites)return 1;
  const auto n=static_cast<std::size_t>(count);
  if(!storage.reserve(n))return unusable();
  Shape body;std::memcpy(body.anchor,anchor,sizeof(body.anchor));std::memcpy(body.offset,offsets,sizeof(body.offset));
  if(cudaMemcpy(storage.rotations,rotations,9*n*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess)return unusable();
  transform<<<(6*n+63)/64,64>>>(n,storage.rotations,body,storage.sites);
  if(cudaGetLastError()!=cudaSuccess||cudaMemcpy(sites,storage.sites,6*n*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)return unusable();
  ++storage.calls;storage.rotationsUsed+=n;
  return 0;
}

extern "C" int raspa_gpu_co2_trial_geometry_inline(int count,const double* rotations,
                          const double* anchor,const double* offsets,double* sites) {
  if (count==0) return 0;
  if (count<0 || !rotations || !anchor || !offsets || !sites) return 1;
  if (count>32) {
    ++storage.oversized;
    return raspa_gpu_co2_trial_geometry(count,rotations,anchor,offsets,sites);
  }
  const auto n=static_cast<std::size_t>(count);
  if(!storage.reserve(n)) return unusable();
  Shape body;
  std::memcpy(body.anchor,anchor,sizeof(body.anchor));
  std::memcpy(body.offset,offsets,sizeof(body.offset));
  if(n<=4) launchInline<4>(n,rotations,body,storage.sites);
  else if(n<=8) launchInline<8>(n,rotations,body,storage.sites);
  else if(n<=16) launchInline<16>(n,rotations,body,storage.sites);
  else launchInline<32>(n,rotations,body,storage.sites);
  if(cudaGetLastError()!=cudaSuccess ||
     cudaMemcpy(sites,storage.sites,6*n*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess) return unusable();
  ++storage.calls;
  ++storage.inlined;
  storage.rotationsUsed+=n;
  storage.explicitBytesAvoided+=9*n*sizeof(double);
  return 0;
}
