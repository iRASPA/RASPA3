// Energy-only GPU evaluation on native MBX-imaged CO2 trimers.
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstring>
#include <vector>
#include <cmath>
#include <cstddef>
#include <cstdio>

#include "co2_trimer_model.cuh"

namespace
{
struct Buffers
{
  int device = -1;
  std::size_t capacity = 0;
  double *xyz = nullptr, *energies = nullptr;
  unsigned long long calls = 0, trimers = 0;
  ~Buffers()
  {
    if (calls) std::fprintf(stderr, "MBX_GPU_CO2_TRIMERS calls=%llu trimers=%llu\n", calls, trimers);
    if (xyz) cudaFree(xyz);
    if (energies) cudaFree(energies);
  }
  cudaError_t reserve(std::size_t n)
  {
    int current = -1;
    cudaError_t e = cudaGetDevice(&current);
    if (e != cudaSuccess) return e;
    if (device != -1 && current != device) return cudaErrorInvalidDevice;
    if (n <= capacity) return cudaSuccess;
    double *x = nullptr, *v = nullptr;
    e = cudaMalloc(&x, 27 * n * sizeof(double));
    if (e != cudaSuccess) return e;
    e = cudaMalloc(&v, n * sizeof(double));
    if (e != cudaSuccess)
    {
      cudaFree(x);
      return e;
    }
    if (xyz) cudaFree(xyz);
    if (energies) cudaFree(energies);
    xyz = x;
    energies = v;
    capacity = n;
    device = current;
    return cudaSuccess;
  }
};
thread_local Buffers buffers;
__global__ void evaluate(std::size_t n, const double* xyz, double* energies)
{
  const std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n) energies[i] = co2_trimer_poly::energy(xyz + 27 * i);
}
}  // namespace

extern "C" int raspa_gpu_co2_trimer_batch(int count, const double* xyz, double* energies)
{
  if (!count) return 0;
  if (count < 0 || !xyz || !energies) return static_cast<int>(cudaErrorInvalidValue);
  const std::size_t n = static_cast<std::size_t>(count);
  auto& b = buffers;
  cudaError_t e = b.reserve(n);
  if (e != cudaSuccess) return static_cast<int>(e);
  e = cudaMemcpy(b.xyz, xyz, n * 27 * sizeof(double), cudaMemcpyHostToDevice);
  if (e != cudaSuccess) return static_cast<int>(e);
  evaluate<<<(n + 63) / 64, 64>>>(n, b.xyz, b.energies);
  e = cudaGetLastError();
  if (e != cudaSuccess) return static_cast<int>(e);
  e = cudaMemcpy(energies, b.energies, n * sizeof(double), cudaMemcpyDeviceToHost);
  if (e != cudaSuccess) return static_cast<int>(e);
  ++b.calls;
  b.trimers += n;
  return 0;
}

namespace {
struct SiteBuffers {
  int device=-1;std::size_t molecules=0, rowCapacity=0;
  double* xyz=nullptr;int* ids=nullptr;double* energy=nullptr;
  std::vector<double> mirror;
  unsigned long long calls=0,terms=0,bytes=0;
  ~SiteBuffers(){
    if(calls)std::fprintf(stderr,"MBX_GPU_CO2_TRIMER_SITES calls=%llu trimers=%llu coordinate_h2d_bytes=%llu\n",calls,terms,bytes);
    if(xyz)cudaFree(xyz);if(ids)cudaFree(ids);if(energy)cudaFree(energy);
  }
  bool prepare(int n,const double* coords,int count){
    int current;
    if(cudaGetDevice(&current)!=cudaSuccess || (device>=0&&device!=current))return false;
    device=current;
    if(std::size_t(n)>molecules){
      double* fresh=nullptr;
      const std::size_t cap=std::max(std::size_t(n),molecules+molecules/2);
      if(cudaMalloc(&fresh,9*cap*sizeof(double))!=cudaSuccess)return false;
      if(xyz)cudaFree(xyz);xyz=fresh;molecules=cap;mirror.clear();
    }
    if(std::size_t(count)>rowCapacity){
      int* keys=nullptr;double* values=nullptr;
      const std::size_t cap=std::max(std::size_t(count),rowCapacity+rowCapacity/2);
      if(cudaMalloc(&keys,3*cap*sizeof(int))!=cudaSuccess)return false;
      if(cudaMalloc(&values,cap*sizeof(double))!=cudaSuccess){cudaFree(keys);return false;}
      if(ids)cudaFree(ids);if(energy)cudaFree(energy);ids=keys;energy=values;rowCapacity=cap;
    }
    // Compare directly to the device geometry, including GCMC shifts and rejected trials.
    const auto old=mirror.size()/9;mirror.resize(9*std::size_t(n));
    for(std::size_t i=0;i<std::size_t(n);){
      if(i<old&&!std::memcmp(mirror.data()+9*i,coords+9*i,9*sizeof(double))){++i;continue;}
      const auto first=i++;
      while(i<std::size_t(n)&&(i>=old||std::memcmp(mirror.data()+9*i,coords+9*i,9*sizeof(double))))++i;
      const auto len=(i-first)*9*sizeof(double);
      if(cudaMemcpy(xyz+9*first,coords+9*first,len,cudaMemcpyHostToDevice)!=cudaSuccess){mirror.clear();return false;}
      std::memcpy(mirror.data()+9*first,coords+9*first,len);bytes+=len;
    }
    return true;
  }
};
thread_local SiteBuffers siteBuffers;
struct Triclinic {double box[9],inv[9];};
__device__ inline double component(const double* A,const double* v,int i){
  return A[i]*v[0]+A[3+i]*v[1]+A[6+i]*v[2];
}
__device__ void trimerCoordinates(int row,const double* xyz,const int* ids,const Triclinic& cell,double* trimer){
  const int* members=ids+3*static_cast<std::size_t>(row);
  const double* first=xyz+9*static_cast<std::size_t>(members[0]);
  for(int a=0;a<9;++a)trimer[a]=first[a];
  for(int m=1;m<3;++m){
    const double* x=xyz+9*static_cast<std::size_t>(members[m]);
    double shifts[3];
    for(int k=0;k<3;++k)shifts[k]=floor(component(cell.inv,x,k)-component(cell.inv,first,k)+.5);
    for(int a=0;a<3;++a){
      double f[3];for(int k=0;k<3;++k)f[k]=component(cell.inv,x+3*a,k)-shifts[k];
      for(int k=0;k<3;++k)trimer[9*m+3*a+k]=component(cell.box,f,k);
    }
  }
}
__global__ void evaluateSites(int count,const double* xyz,const int* ids,Triclinic cell,double* E){
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i<static_cast<std::size_t>(count)){double tri[27];trimerCoordinates(static_cast<int>(i),xyz,ids,cell,tri);E[i]=co2_trimer_poly::energy(tri);}
}
__global__ void evaluateCooperative(const double* xyz,const int* ids,Triclinic cell,double* E){
  namespace program=co2_trimer_program;
  extern __shared__ double v[];__shared__ double sw;
  if(threadIdx.x==0){double tri[27];trimerCoordinates(blockIdx.x,xyz,ids,cell,tri);sw=co2_trimer_poly::variables(tri,v);}
  for(int i=threadIdx.x;i<1067;i+=blockDim.x)v[27+i]=co2_trimer_poly::coeffs[i];
  __syncthreads();
  if(sw==0.){if(threadIdx.x==0)E[blockIdx.x]=0.;return;}
  for(int level=0;level<program::levels;++level){
    for(int i=program::offsets[level]+threadIdx.x;i<program::offsets[level+1];i+=blockDim.x){
      const ushort4 op=program::ops[i];const double a=v[op.x],b=v[op.y];v[op.z]=op.w?a*b:a+b;
    }
    __syncthreads();
  }
  if(threadIdx.x==0)E[blockIdx.x]=v[program::output]*sw;
}
}
extern "C" int raspa_gpu_co2_trimer_sites(int n,const double* coords,int count,const int* keys,
                                          const double* box,const double* inv,double* out){
  if(n<1||count<1||!coords||!keys||!box||!inv||!out)return 1;
  auto& w=siteBuffers;
  if(!w.prepare(n,coords,count)||cudaMemcpy(w.ids,keys,3*std::size_t(count)*sizeof(int),cudaMemcpyHostToDevice)!=cudaSuccess)return 2;
  Triclinic cell;std::copy_n(box,9,cell.box);std::copy_n(inv,9,cell.inv);
  static thread_local int configured=-1;
  if(configured<0){
    int maximum=0;if(cudaDeviceGetAttribute(&maximum,cudaDevAttrMaxSharedMemoryPerBlockOptin,w.device)!=cudaSuccess)return 2;
    const auto bytes=co2_trimer_program::slots*sizeof(double);
    const bool fits=maximum>=int(bytes+16);
    if(fits&&cudaFuncSetAttribute(evaluateCooperative,cudaFuncAttributeMaxDynamicSharedMemorySize,bytes)!=cudaSuccess)return 2;
    configured=fits;
  }
  if(configured)evaluateCooperative<<<count,128,co2_trimer_program::slots*sizeof(double)>>>(w.xyz,w.ids,cell,w.energy);
  else evaluateSites<<<(std::size_t(count)+31)/32,32>>>(count,w.xyz,w.ids,cell,w.energy);
  if(cudaGetLastError()!=cudaSuccess||cudaMemcpy(out,w.energy,count*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)return 2;
  ++w.calls;w.terms+=count;return 0;
}
