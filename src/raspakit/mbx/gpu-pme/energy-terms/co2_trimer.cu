// Energy-only GPU evaluation on native MBX-imaged CO2 trimers.
#include "term_result_batch.cuh"
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <new>
#include <vector>

#include "co2_trimer_model.cuh"

namespace raspa_term_returns { cudaStream_t shortRangeStream() noexcept; }

namespace
{
// Device memory, streams and events belong to the device they were made on, which need not be the current one when a
// workspace goes: makes that device current for as long as this lives.
struct DeviceScope
{
  int previous = -1;
  bool changed = false;
  explicit DeviceScope(int device)
  {
    changed = device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != device;
    if (changed) cudaSetDevice(device);
  }
  ~DeviceScope()
  {
    if (changed) cudaSetDevice(previous);
  }
  DeviceScope(const DeviceScope&) = delete;
  DeviceScope& operator=(const DeviceScope&) = delete;
};

struct Buffers
{
  int device = -1;
  std::size_t capacity = 0;
  double *xyz = nullptr, *energies = nullptr;
  unsigned long long calls = 0, trimers = 0;
  ~Buffers()
  {
    if (calls) std::fprintf(stderr, "MBX_GPU_CO2_TRIMERS calls=%llu trimers=%llu\n", calls, trimers);
    const DeviceScope scope(device);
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
  // An error of an allocation or of a copy stays with the runtime until it is asked for: it is taken off here, so
  // that the next launch of another unit, which checks cudaGetLastError(), does not report it as its own (as the
  // other entries of this unit do; this one returned with the error left behind).
  const auto failed = [](cudaError_t error)
  {
    cudaGetLastError();
    return static_cast<int>(error);
  };
  cudaError_t e = b.reserve(n);
  if (e != cudaSuccess) return failed(e);
  e = cudaMemcpy(b.xyz, xyz, n * 27 * sizeof(double), cudaMemcpyHostToDevice);
  if (e != cudaSuccess) return failed(e);
  evaluate<<<(n + 63) / 64, 64>>>(n, b.xyz, b.energies);
  e = cudaGetLastError();
  if (e != cudaSuccess) return static_cast<int>(e);
  e = cudaMemcpy(energies, b.energies, n * sizeof(double), cudaMemcpyDeviceToHost);
  if (e != cudaSuccess) return failed(e);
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
    const DeviceScope scope(device);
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
// Whether the cooperative kernel can be launched on the current device. Where the device does not have the shared
// memory for it, or will not set it aside, every trimer is evaluated by a thread of its own instead ('evaluateSites').
// The failure is that of this question alone: its error is cleared, for the next launch not to report it as its own.
bool allowCooperative(int device){
  const auto bytes=co2_trimer_program::slots*sizeof(double);
  int maximum=0;
  const bool allowed=cudaDeviceGetAttribute(&maximum,cudaDevAttrMaxSharedMemoryPerBlockOptin,device)==cudaSuccess &&
      maximum>=static_cast<int>(bytes+16) &&
      cudaFuncSetAttribute(evaluateCooperative,cudaFuncAttributeMaxDynamicSharedMemorySize,bytes)==cudaSuccess;
  if(!allowed)cudaGetLastError();
  return allowed;
}
}
extern "C" int raspa_gpu_co2_trimer_sites(int n,const double* coords,int count,const int* keys,
                                          const double* box,const double* inv,double* out){
  if(n<1||count<1||!coords||!keys||!box||!inv||!out)return 1;
  auto& w=siteBuffers;
  // A failed runtime call stays the last error of the thread until it is read: every failure below reads it, so
  // that the next launch of another unit, which checks cudaGetLastError(), does not report it as its own.
  const auto unusable=[](){cudaGetLastError();return 2;};
  if(!w.prepare(n,coords,count)||cudaMemcpy(w.ids,keys,3*std::size_t(count)*sizeof(int),cudaMemcpyHostToDevice)!=cudaSuccess)return unusable();
  Triclinic cell;std::copy_n(box,9,cell.box);std::copy_n(inv,9,cell.inv);
  static thread_local int configured=-1;
  if(configured<0)configured=allowCooperative(w.device);
  if(configured)evaluateCooperative<<<count,128,co2_trimer_program::slots*sizeof(double)>>>(w.xyz,w.ids,cell,w.energy);
  else evaluateSites<<<(std::size_t(count)+31)/32,32>>>(count,w.xyz,w.ids,cell,w.energy);
  if(cudaGetLastError()!=cudaSuccess||cudaMemcpy(out,w.energy,count*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)return unusable();
  ++w.calls;w.terms+=count;return 0;
}

namespace co2_trimer_state {
template<class T> struct Buffer {
  T* p = nullptr;
  std::size_t capacity = 0;
  bool reserve(std::size_t n, bool preserve = false, cudaStream_t stream = nullptr) {
    if (n <= capacity) return true;
    if (stream && p && cudaStreamSynchronize(stream) != cudaSuccess) return false;
    const std::size_t size = std::max(n, capacity + capacity / 2);
    T* fresh = nullptr;
    if (cudaMalloc(reinterpret_cast<void**>(&fresh), sizeof(T) * size) != cudaSuccess) return false;
    if (preserve && capacity) {
      const cudaError_t rc = stream
          ? cudaMemcpyAsync(fresh, p, sizeof(T) * capacity, cudaMemcpyDeviceToDevice, stream)
          : cudaMemcpy(fresh, p, sizeof(T) * capacity, cudaMemcpyDeviceToDevice);
      if (rc != cudaSuccess || (stream && cudaStreamSynchronize(stream) != cudaSuccess)) {
        cudaFree(fresh);
        return false;
      }
    }
    if (p) cudaFree(p);
    p = fresh;
    capacity = size;
    return true;
  }
  ~Buffer() { if (p) cudaFree(p); }
};

struct Workspace {
  int device = -1;
  int cooperative = -1;
  int centerCount[4]{};
  Buffer<double> coords, ledger, centers[4], absCenters[4], scalar;
  Buffer<int> topology;
  double* hostCoords = nullptr;
  std::size_t hostCoordsCap = 0;
  int* hostTopology = nullptr;
  std::size_t hostTopologyCap = 0;
  cudaEvent_t h2dDone = nullptr;
  bool h2dPending = false;
  cudaStream_t lastStream = nullptr;
  std::vector<double> mirror;
  unsigned long long calls = 0, terms = 0, coordBytes = 0, indexBytes = 0, scalarBytes = 0;
  ~Workspace() {
    if (calls) {
      std::fprintf(stderr,
                   "MBX_GPU_CO2_TRIMER_STATE calls=%llu new_terms=%llu coordinate_h2d_bytes=%llu "
                   "index_h2d_bytes=%llu energy_d2h_bytes=%llu\n",
                   calls, terms, coordBytes, indexBytes, scalarBytes);
    }
    if (lastStream && cudaStreamSynchronize(lastStream) != cudaSuccess) cudaGetLastError();
    if (h2dDone) cudaEventDestroy(h2dDone);
    if (hostCoords) cudaFreeHost(hostCoords);
    if (hostTopology) cudaFreeHost(hostTopology);
  }
  bool waitH2D() {
    if (!h2dPending) return true;
    if (cudaEventSynchronize(h2dDone) != cudaSuccess) return false;
    h2dPending = false;
    return true;
  }
  bool ensurePinnedCoords(std::size_t count) {
    if (count <= hostCoordsCap) return true;
    if (!waitH2D()) return false;
    const std::size_t cap = std::max(count, hostCoordsCap + hostCoordsCap / 2);
    if (hostCoords) { cudaFreeHost(hostCoords); hostCoords = nullptr; hostCoordsCap = 0; }
    if (cudaMallocHost(reinterpret_cast<void**>(&hostCoords), cap * sizeof(double)) != cudaSuccess) return false;
    hostCoordsCap = cap;
    return true;
  }
  bool ensurePinnedTopology(std::size_t count) {
    if (count <= hostTopologyCap) return true;
    if (!waitH2D()) return false;
    const std::size_t cap = std::max(count, hostTopologyCap + hostTopologyCap / 2);
    if (hostTopology) { cudaFreeHost(hostTopology); hostTopology = nullptr; hostTopologyCap = 0; }
    if (cudaMallocHost(reinterpret_cast<void**>(&hostTopology), cap * sizeof(int)) != cudaSuccess) return false;
    hostTopologyCap = cap;
    return true;
  }
  void configureCooperative() {
    if (cooperative < 0) cooperative = allowCooperative(device) ? 1 : 0;
  }
  bool uploadCoordinates(int n, const double* xyz, cudaStream_t stream) {
    const std::size_t count = 9 * std::size_t(n);
    if (mirror.size() != count) {
      if (stream) {
        std::memcpy(hostCoords, xyz, count * sizeof(double));
        if (cudaMemcpyAsync(coords.p, hostCoords, count * sizeof(double), cudaMemcpyHostToDevice, stream) !=
            cudaSuccess) {
          mirror.clear();
          return false;
        }
      } else {
        if (cudaMemcpy(coords.p, xyz, count * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) {
          mirror.clear();
          return false;
        }
      }
      mirror.assign(xyz, xyz + count);
      coordBytes += count * sizeof(double);
      return true;
    }
    for (int i = 0; i < n;) {
      if (!std::memcmp(mirror.data() + 9 * i, xyz + 9 * i, 9 * sizeof(double))) {
        ++i;
        continue;
      }
      const int first = i++;
      while (i < n && std::memcmp(mirror.data() + 9 * i, xyz + 9 * i, 9 * sizeof(double))) ++i;
      const std::size_t bytes = std::size_t(i - first) * 9 * sizeof(double);
      if (stream) {
        std::memcpy(hostCoords + 9 * first, xyz + 9 * first, bytes);
        if (cudaMemcpyAsync(coords.p + 9 * first, hostCoords + 9 * first, bytes, cudaMemcpyHostToDevice, stream) !=
            cudaSuccess) {
          mirror.clear();
          return false;
        }
      } else {
        if (cudaMemcpy(coords.p + 9 * first, xyz + 9 * first, bytes, cudaMemcpyHostToDevice) != cudaSuccess) {
          mirror.clear();
          return false;
        }
      }
      std::memcpy(mirror.data() + 9 * first, xyz + 9 * first, bytes);
      coordBytes += bytes;
    }
    return true;
  }
};

__global__ void sumRows(int nrows, const int* centers, const int* offsets, const int* ids,
                        const double* ledger, double* sums, double* absSums) {
  const int row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= nrows) return;
  double energy = 0.0, mag = 0.0;
  for (int j = offsets[row]; j < offsets[row + 1]; ++j) {
    const double e = ledger[ids[j]];
    energy += e;
    mag += fabs(e);
  }
  const int c = centers[row];
  sums[c] = energy;
  absSums[c] = mag;
}

__global__ void total(int n, const double* centers, const double* absCenters, double* out) {
  double sum = 0.0, mag = 0.0;
  for (int i = 0; i < n; ++i) {
    sum += centers[i];
    mag += absCenters[i];
  }
  out[0] = sum;
  out[1] = mag;
}
}  // namespace co2_trimer_state

extern "C" void* raspa_co2_trimer_create() { return new (std::nothrow) co2_trimer_state::Workspace; }
extern "C" void raspa_co2_trimer_destroy(void* p) {
  auto* w = static_cast<co2_trimer_state::Workspace*>(p);
  if (!w) return;
  const DeviceScope scope(w->device);
  delete w;
}

// Packed topology: [3*nnew ordered molecule IDs, nrows centers, nrows+1 row offsets, nrefs term IDs].
// Writes out[0] = total 3B energy and out[1] = sum of absolute 3B term energies.
extern "C" int raspa_gpu_co2_trimer_state(void* context, int n, const double* xyz, const double* box,
                                          const double* inverse, int target, int parent, int first, int nnew,
                                          int nrows, int nrefs, const int* packed, double* out) {
  using namespace co2_trimer_state;
  if (!context || !out || n <= 0 || n > std::numeric_limits<int>::max() / 9 || !xyz || !box || !inverse || !packed ||
      target < 0 || target > 3 || parent >= 4 || parent < -1 || target == parent || nnew < 0 || nrows < 0 ||
      nrows > n || first < 0 || first > std::numeric_limits<int>::max() - nnew || nrefs < 0 ||
      (parent < 0 && nrows != n))
    return 1;
  auto& w = *static_cast<Workspace*>(context);
  // (every failure below reads the error it leaves: see raspa_gpu_co2_trimer_sites)
  const auto unusable = []() {
    cudaGetLastError();
    return 2;
  };
  int now = -1;
  if (cudaGetDevice(&now) != cudaSuccess || (w.device >= 0 && w.device != now)) return unusable();
  w.device = now;
  if (parent >= 0 &&
      (w.centerCount[parent] != n || w.centers[parent].capacity < std::size_t(n) ||
       w.absCenters[parent].capacity < std::size_t(n)))
    return 1;
  w.configureCooperative();
  const cudaStream_t stream = raspa_term_returns::shortRangeStream();
  if (w.lastStream != stream) {
    if (cudaStreamSynchronize(w.lastStream) != cudaSuccess) return unusable();
    w.h2dPending = false;
    w.lastStream = stream;
  }
  if (!w.waitH2D()) return unusable();
  const std::size_t coordCount = 9 * std::size_t(n);
  const std::size_t count = 3 * std::size_t(nnew) + 2 * std::size_t(nrows) + 1 + std::size_t(nrefs);
  // A larger coordinate buffer does not keep its contents. Forget the host mirror first: if a later
  // allocation fails, the next call at the old population must not skip the upload into that buffer.
  if (w.coords.capacity < coordCount) w.mirror.clear();
  // The sums of the target slot are written over below: they are those of a state again once all of it has run.
  w.centerCount[target] = 0;
  if (!w.coords.reserve(coordCount, false, stream) || !w.topology.reserve(count, false, stream) ||
      !w.ledger.reserve(std::size_t(first) + std::size_t(nnew), first != 0, stream) ||
      !w.centers[target].reserve(std::size_t(n), false, stream) ||
      !w.absCenters[target].reserve(std::size_t(n), false, stream) || !w.scalar.reserve(2, false, stream))
    return unusable();
  if (stream) {
    if (!w.ensurePinnedCoords(coordCount) || !w.ensurePinnedTopology(count)) return unusable();
    if (!w.h2dDone && cudaEventCreateWithFlags(&w.h2dDone, cudaEventDisableTiming) != cudaSuccess) return unusable();
  }
  const auto failAsync = [&]() {
    if (stream && cudaStreamSynchronize(stream) != cudaSuccess) cudaGetLastError();
    // (also where the synchronization succeeds: the call that failed left its error)
    cudaGetLastError();
    w.h2dPending = false;
    return 2;
  };
  if (!w.uploadCoordinates(n, xyz, stream)) return failAsync();
  if (stream) {
    std::memcpy(w.hostTopology, packed, count * sizeof(int));
    if (cudaMemcpyAsync(w.topology.p, w.hostTopology, count * sizeof(int), cudaMemcpyHostToDevice, stream) !=
        cudaSuccess)
      return failAsync();
    if (cudaEventRecord(w.h2dDone, stream) != cudaSuccess) return failAsync();
    w.h2dPending = true;
  } else {
    if (cudaMemcpy(w.topology.p, packed, count * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess) return unusable();
  }
  if (parent >= 0) {
    const std::size_t bytes = std::size_t(n) * sizeof(double);
    const cudaError_t copySums = stream
        ? cudaMemcpyAsync(w.centers[target].p, w.centers[parent].p, bytes, cudaMemcpyDeviceToDevice, stream)
        : cudaMemcpy(w.centers[target].p, w.centers[parent].p, bytes, cudaMemcpyDeviceToDevice);
    const cudaError_t copyAbs = copySums == cudaSuccess
        ? (stream
               ? cudaMemcpyAsync(w.absCenters[target].p, w.absCenters[parent].p, bytes, cudaMemcpyDeviceToDevice,
                                 stream)
               : cudaMemcpy(w.absCenters[target].p, w.absCenters[parent].p, bytes, cudaMemcpyDeviceToDevice))
        : copySums;
    if (copyAbs != cudaSuccess) return failAsync();
  }
  const int* keys = w.topology.p;
  Triclinic cell{};
  std::copy_n(box, 9, cell.box);
  std::copy_n(inverse, 9, cell.inv);
  if (nnew) {
    if (w.cooperative)
      evaluateCooperative<<<nnew, 128, co2_trimer_program::slots * sizeof(double), stream>>>(
          w.coords.p, keys, cell, w.ledger.p + first);
    else
      evaluateSites<<<(std::size_t(nnew) + 31) / 32, 32, 0, stream>>>(
          nnew, w.coords.p, keys, cell, w.ledger.p + first);
  }
  const int* centers = keys + 3 * std::size_t(nnew);
  const int* offsets = centers + nrows;
  if (nrows)
    sumRows<<<(nrows + 63) / 64, 64, 0, stream>>>(
        nrows, centers, offsets, offsets + nrows + 1, w.ledger.p, w.centers[target].p, w.absCenters[target].p);
  total<<<1, 1, 0, stream>>>(n, w.centers[target].p, w.absCenters[target].p, w.scalar.p);
  if (cudaGetLastError() != cudaSuccess ||
      raspa_term_returns::read(raspa_term_returns::Trimer, out, w.scalar.p, 2) != cudaSuccess)
    return failAsync();
  w.centerCount[target] = n;
  ++w.calls;
  w.terms += std::size_t(nnew);
  w.scalarBytes += 2 * sizeof(double);
  w.indexBytes += count * sizeof(int);
  return 0;
}
