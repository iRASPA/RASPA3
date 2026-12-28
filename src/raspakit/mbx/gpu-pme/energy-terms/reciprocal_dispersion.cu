#include "term_result_batch.cuh"
#define RASPA_RECIPROCAL_CUDA_IMPLEMENTATION
#include <cuda_runtime.h>
#include <cufft.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cub/device/device_radix_sort.cuh>
#include <limits>
#include <map>
#include <memory>
#include <vector>
#include <new>

#include "reciprocal_dispersion_api.hpp"

extern "C" bool raspa_packed_terms_active();

namespace
{
thread_local cudaStream_t current_stream = nullptr;
constexpr int threads = 128, partials = 128, memoN = 1024;
// The kernels index the mesh and the expanded charges with an int, and step past the last element before they test
// for it: by a block of threads (the index of a thread of the last block, and the block count (m + threads - 1) /
// threads on the host) or by the whole grid of the reduction ('dotGrid'). A count within that stride of the largest
// int overflowed there, and the wrapped index, negative, passed the test against the count. The counts are held
// that stride below the largest int.
constexpr long long largestCount = static_cast<long long>(std::numeric_limits<int>::max()) - threads * partials;
constexpr int memoCount = memoN * (memoN + 1) / 2;
template <class T>
struct Buffer
{
  T* p = nullptr;
  size_t n = 0;
  ~Buffer()
  {
    if (p) cudaFree(p);
  }
  bool need(size_t cap, cudaStream_t stream = nullptr)
  {
    if (n >= cap) return true;
    if (p)
    {
      if (stream && cudaStreamSynchronize(stream) != cudaSuccess) return false;
      cudaFree(p);
      p = nullptr;
      n = 0;
    }
    if (cudaMalloc(reinterpret_cast<void**>(&p), cap * sizeof(T)) != cudaSuccess) return false;
    n = cap;
    return true;
  }
};
template <class T>
struct PinnedBuffer
{
  T* p = nullptr;
  size_t n = 0;
  ~PinnedBuffer()
  {
    if (p) cudaFreeHost(p);
  }
  bool need(size_t cap, cudaStream_t stream = nullptr)
  {
    if (n >= cap) return true;
    if (p)
    {
      if (stream && cudaStreamSynchronize(stream) != cudaSuccess) return false;
      cudaFreeHost(p);
      p = nullptr;
      n = 0;
    }
    if (cudaMallocHost(reinterpret_cast<void**>(&p), cap * sizeof(T)) != cudaSuccess) return false;
    n = cap;
    return true;
  }
};
struct Shape
{
  int a, b, c, o;
};
struct Ctx
{
  Shape d{};
  size_t mesh = 0, freq = 0;
  int device = -1;
  Buffer<double> grid, phi, kernel, partials_buf, values[2], pairMemo, quad, tot, base_tot;
  Buffer<cufftDoubleComplex> spectrum, influence;
  Buffer<int> keys[2];
  Buffer<unsigned char> radix;
  Buffer<RaspaReciprocalSite> sites;
  Buffer<unsigned> seen;
  PinnedBuffer<RaspaReciprocalSite> hostSites;
  cudaEvent_t h2dDone = nullptr;
  bool h2dPending = false;
  cudaStream_t lastStream = nullptr;
  cudaStream_t planStream = nullptr;
  cufftHandle forward = 0, inverse = 0;
  bool hasForward = false, hasInverse = false;
  unsigned generation = 0;
  ~Ctx()
  {
    if (lastStream && lastStream == current_stream)
    {
      if (cudaStreamSynchronize(lastStream) != cudaSuccess) cudaGetLastError();
    }
    if (h2dDone) cudaEventDestroy(h2dDone);
    if (hasForward) cufftDestroy(forward);
    if (hasInverse) cufftDestroy(inverse);
  }
  bool bindStream(cudaStream_t stream)
  {
    // A context owns memory and cuFFT plans on the device that created it. Refuse a call from
    // another current device; the caller then uses the native mesh.
    int now = -1;
    if (device >= 0 && (cudaGetDevice(&now) != cudaSuccess || now != device)) return false;
    if (lastStream != stream)
    {
      if (cudaStreamSynchronize(lastStream) != cudaSuccess) return false;
      lastStream = stream;
    }
    if (planStream != stream)
    {
      if (hasForward && cufftSetStream(forward, stream) != CUFFT_SUCCESS) return false;
      if (hasInverse && cufftSetStream(inverse, stream) != CUFFT_SUCCESS) return false;
      planStream = stream;
    }
    return true;
  }
  bool copySites(const RaspaReciprocalSite* src, int n, cudaStream_t stream)
  {
    if (!stream)
      return cudaMemcpy(sites.p, src, size_t(n) * sizeof(*src), cudaMemcpyHostToDevice) == cudaSuccess;
    if (!h2dDone && cudaEventCreateWithFlags(&h2dDone, cudaEventDisableTiming) != cudaSuccess) return false;
    if (h2dPending)
    {
      if (cudaEventSynchronize(h2dDone) != cudaSuccess) return false;
      h2dPending = false;
    }
    if (!hostSites.need(size_t(n), stream)) return false;
    std::memcpy(hostSites.p, src, size_t(n) * sizeof(*src));
    if (cudaMemcpyAsync(sites.p, hostSites.p, size_t(n) * sizeof(*src), cudaMemcpyHostToDevice, stream) != cudaSuccess)
      return false;
    if (cudaEventRecord(h2dDone, stream) != cudaSuccess) return false;
    h2dPending = true;
    return true;
  }
  bool bump(cudaStream_t stream = nullptr)
  {
    // The new number counts only once the table is clear: after a first clear that failed the number was 1, the
    // next call passed over the clear, and what the allocation held was compared with the numbers that followed.
    unsigned next = generation + 1;
    if (next <= 1)
    {
      const cudaError_t rc = stream ? cudaMemsetAsync(seen.p, 0, sizeof(unsigned) * memoCount, stream)
                                    : cudaMemset(seen.p, 0, sizeof(unsigned) * memoCount);
      if (rc != cudaSuccess) return false;
      next = 1;
    }
    generation = next;
    return true;
  }
};
__device__ int wrap(int x, int n)
{
  int a = x % n;
  return a < 0 ? a + n : a;
}
__device__ double sumBlock(double x)
{
  __shared__ double vals[threads];
  const int k = threadIdx.x;
  vals[k] = x;
  __syncthreads();
  for (int n = threads / 2; n; n /= 2)
  {
    if (k < n) vals[k] += vals[k + n];
    __syncthreads();
  }
  const double answer = vals[0];
  __syncthreads();
  return answer;
}
__global__ void prepareCharges(const RaspaReciprocalSite* s, Shape d, int count, int* key, double* value)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  const int o = d.o, cube = o * o * o;
  if (i >= count * cube) return;
  const int site = i / cube, t = i % cube, x = t % o, y = (t / o) % o, z = t / (o * o);
  const auto& q = s[site];
  key[i] = (wrap(q.start[2] + z, d.c) * d.b + wrap(q.start[1] + y, d.b)) * d.a + wrap(q.start[0] + x, d.a);
  value[i] = q.charge * q.weight[2 * o + z] * q.weight[o + y] * q.weight[x];
}
__global__ void collectCharge(const int* keys, const double* vals, int n, double* grid)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n || (i && keys[i - 1] == keys[i])) return;
  int ix = keys[i];
  double sum = 0;
  do
  {
    sum += vals[i++];
  } while (i < n && keys[i] == ix);
  grid[ix] = sum;
}
__global__ void convolve(cufftDoubleComplex* q, const cufftDoubleComplex* k, size_t n, double s)
{
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n)
  {
    const auto a = q[i], b = k[i];
    q[i] = {s * (a.x * b.x - a.y * b.y), s * (a.x * b.y + a.y * b.x)};
  }
}
__global__ void dotGrid(const double* q, const double* p, int n, double* sums)
{
  double sum = 0;
  for (int i = blockDim.x * blockIdx.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) sum += q[i] * p[i];
  sum = sumBlock(sum);
  if (threadIdx.x == 0) sums[blockIdx.x] = sum;
}
__global__ void makeBase(const RaspaReciprocalSite* s, int n, const double* parts, double zero, double prefac,
                         double* out, double* base)
{
  double dot = threadIdx.x < partials ? parts[threadIdx.x] : 0;
  dot = sumBlock(dot);
  double q = 0, q2 = 0;
  for (int i = threadIdx.x; i < n; i += blockDim.x)
  {
    double v = s[i].charge;
    q += v;
    q2 += v * v;
  }
  q = sumBlock(q);
  q2 = sumBlock(q2);
  if (threadIdx.x == 0)
  {
    out[0] = base[0] = 0.5 * dot + zero * q * q;
    out[1] = base[1] = prefac * q2;
    base[2] = q;
  }
}
__global__ void deltaPairs(const RaspaReciprocalSite* s, int n, Shape d, const double* kernel, unsigned generation,
                           unsigned* seen, double* cached, double* contributions)
{
  const int k = threadIdx.x, item = blockIdx.x;
  int row = int((::sqrt(8. * item + 1.) - 1.) * .5);
  while ((row + 1LL) * (row + 2) / 2 <= item) ++row;
  while (row * (row + 1LL) / 2 > item) --row;
  const int col = item - row * (row + 1) / 2;
  if (row >= n) return;
  const auto &x = s[row], &y = s[col];
  const int high = max(x.identifier, y.identifier), low = min(x.identifier, y.identifier);
  const int slot = (high < memoN && low >= 0) ? high * (high + 1) / 2 + low : -1;
  if (slot >= 0 && seen[slot] == generation)
  {
    if (k == 0) contributions[item] = (row == col ? .5 : 1.) * x.charge * y.charge * cached[slot];
    return;
  }
  const int o = d.o, width = 2 * o - 1;
  __shared__ int ix[3][31];
  __shared__ double weights[3][31];
  for (int g = k; g < 3 * width; g += blockDim.x)
  {
    const int axis = g / width, b = g % width, shift = b - (o - 1), N = (axis == 0 ? d.a : (axis == 1 ? d.b : d.c));
    double cov = 0;
    for (int j = max(0, -shift); j < min(o, o - shift); ++j)
      cov += x.weight[axis * o + j + shift] * y.weight[axis * o + j];
    ix[axis][b] = wrap(x.start[axis] - y.start[axis] + shift, N);
    weights[axis][b] = cov;
  }
  __syncthreads();
  double v = 0;
  for (int g = k; g < width * width * width; g += blockDim.x)
  {
    int a = g % width, b = (g / width) % width, c = g / (width * width);
    int pos = (ix[2][c] * d.b + ix[1][b]) * d.a + ix[0][a];
    v += weights[2][c] * weights[1][b] * weights[0][a] * kernel[pos];
  }
  v = sumBlock(v);
  if (k == 0)
  {
    if (slot >= 0)
    {
      cached[slot] = v;
      seen[slot] = generation;
    }
    contributions[item] = (row == col ? .5 : 1.) * x.charge * y.charge * v;
  }
}
__global__ void deltaLinear(const RaspaReciprocalSite* s, int n, Shape d, const double* phi, double* linear)
{
  const int j = blockIdx.x, o = d.o;
  if (j >= n) return;
  const auto& a = s[j];
  double v = 0;
  for (int g = threadIdx.x; g < o * o * o; g += blockDim.x)
  {
    const int x = g % o, y = (g / o) % o, z = g / (o * o);
    int loc = (wrap(a.start[2] + z, d.c) * d.b + wrap(a.start[1] + y, d.b)) * d.a + wrap(a.start[0] + x, d.a);
    v += a.weight[x] * a.weight[o + y] * a.weight[2 * o + z] * phi[loc];
  }
  v = sumBlock(v);
  if (threadIdx.x == 0) linear[j] = a.charge * v;
}
__global__ void deltaResult(const RaspaReciprocalSite* s, int n, const double* contributions, const double* base,
                            double zero, double prefac, double* out)
{
  const int pairs = n * (n + 1) / 2;
  double d = 0, ds = 0, dx = 0;
  for (int j = threadIdx.x; j < pairs + n; j += blockDim.x) d += contributions[j];
  for (int j = threadIdx.x; j < n; j += blockDim.x)
  {
    ds += s[j].charge;
    dx += s[j].charge * s[j].original;
  }
  d = sumBlock(d);
  ds = sumBlock(ds);
  dx = sumBlock(dx);
  if (threadIdx.x == 0)
  {
    out[0] = base[0] + d + zero * ds * (2 * base[2] + ds);
    out[1] = base[1] + prefac * dx;
  }
}
}  // namespace
extern "C" cudaStream_t raspa_reciprocal_set_stream(cudaStream_t stream)
{
  const cudaStream_t previous = current_stream;
  current_stream = stream;
  return previous;
}
extern "C" void raspa_reciprocal_destroy(void* context)
{
  auto* c = static_cast<Ctx*>(context);
  if (!c) return;
  int previous = -1;
  const bool changed = c->device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != c->device;
  if (changed) cudaSetDevice(c->device);
  delete c;
  if (changed) cudaSetDevice(previous);
}
extern "C" int raspa_reciprocal_create_stream(void** result, const int* dims, int order, const double* kernel,
                                              cudaStream_t stream)
{
  *result = nullptr;
  if (order < 1 || order > 16 || std::min({dims[0], dims[1], dims[2]}) < order) return 1;
  const size_t n = size_t(dims[0]) * dims[1] * dims[2], f = size_t(dims[2]) * dims[1] * (dims[0] / 2 + 1);
  if (n > size_t(largestCount)) return 1;
  auto* c = new (std::nothrow) Ctx;
  if (!c) return 2;
  c->d = {dims[0], dims[1], dims[2], order};
  c->mesh = n;
  c->freq = f;
  auto fail = [&]()
  {
    cudaGetLastError();
    delete c;
    return 2;
  };
  if (cudaGetDevice(&c->device) != cudaSuccess || !c->grid.need(n, stream) || !c->phi.need(n, stream) ||
      !c->kernel.need(n, stream) || !c->spectrum.need(f, stream) || !c->influence.need(f, stream) ||
      !c->partials_buf.need(partials, stream) || !c->tot.need(2, stream) || !c->base_tot.need(3, stream) ||
      !c->seen.need(memoCount, stream) || !c->pairMemo.need(memoCount, stream))
    return fail();
  if (cufftPlan3d(&c->forward, dims[2], dims[1], dims[0], CUFFT_D2Z) != CUFFT_SUCCESS) return fail();
  c->hasForward = true;
  if (cufftPlan3d(&c->inverse, dims[2], dims[1], dims[0], CUFFT_Z2D) != CUFFT_SUCCESS) return fail();
  c->hasInverse = true;
  if (!c->bindStream(stream)) return fail();
  const cudaError_t copyStatus =
      stream ? cudaMemcpyAsync(c->kernel.p, kernel, n * sizeof(double), cudaMemcpyHostToDevice, stream)
             : cudaMemcpy(c->kernel.p, kernel, n * sizeof(double), cudaMemcpyHostToDevice);
  if (copyStatus != cudaSuccess || cufftExecD2Z(c->forward, c->kernel.p, c->influence.p) != CUFFT_SUCCESS)
    return fail();
  *result = c;
  return 0;
}
extern "C" int raspa_reciprocal_create(void** result, const int* dims, int order, const double* kernel)
{
  return raspa_reciprocal_create_stream(result, dims, order, kernel, current_stream);
}
extern "C" int raspa_reciprocal_update_kernel_stream(void* ctx, const double* kernel, cudaStream_t stream)
{
  auto* c = static_cast<Ctx*>(ctx);
  if (!c || !kernel) return 1;
  const auto fail = []()
  {
    cudaGetLastError();
    return 2;
  };
  if (!c->bindStream(stream)) return fail();
  const cudaError_t copyStatus =
      stream ? cudaMemcpyAsync(c->kernel.p, kernel, c->mesh * sizeof(double), cudaMemcpyHostToDevice, stream)
             : cudaMemcpy(c->kernel.p, kernel, c->mesh * sizeof(double), cudaMemcpyHostToDevice);
  if (copyStatus != cudaSuccess || cufftExecD2Z(c->forward, c->kernel.p, c->influence.p) != CUFFT_SUCCESS ||
      !c->bump(stream))
    return fail();
  return 0;
}
extern "C" int raspa_reciprocal_update_kernel(void* ctx, const double* kernel)
{
  return raspa_reciprocal_update_kernel_stream(ctx, kernel, current_stream);
}
extern "C" int raspa_reciprocal_invalidate_pairs_stream(void* ctx, cudaStream_t stream)
{
  auto* c = static_cast<Ctx*>(ctx);
  if (c->bindStream(stream) && c->bump(stream)) return 0;
  cudaGetLastError();
  return 2;
}
extern "C" int raspa_reciprocal_invalidate_pairs(void* ctx)
{
  return raspa_reciprocal_invalidate_pairs_stream(ctx, current_stream);
}
extern "C" int raspa_reciprocal_base_stream(void* ctx, int n, const RaspaReciprocalSite* sites, double zero,
                                            double prefac, double* out, cudaStream_t stream)
{
  auto& c = *static_cast<Ctx*>(ctx);
  const int o = c.d.o;
  const long long expanded = 1LL * n * o * o * o;
  if (n < 1 || expanded > largestCount) return 1;
  int m = int(expanded);
  const auto fail = []()
  {
    cudaGetLastError();
    return 2;
  };
  if (!c.bindStream(stream)) return fail();
  if (!c.sites.need(n, stream) || !c.keys[0].need(m, stream) || !c.keys[1].need(m, stream) ||
      !c.values[0].need(m, stream) || !c.values[1].need(m, stream) || !c.bump(stream))
    return fail();
  const cudaError_t clearStatus = stream ? cudaMemsetAsync(c.grid.p, 0, c.mesh * sizeof(double), stream)
                                         : cudaMemset(c.grid.p, 0, c.mesh * sizeof(double));
  if (!c.copySites(sites, n, stream) || clearStatus != cudaSuccess) return fail();
  prepareCharges<<<(m + threads - 1) / threads, threads, 0, stream>>>(c.sites.p, c.d, n, c.keys[0].p, c.values[0].p);
  size_t bytes = 0;
  if (cub::DeviceRadixSort::SortPairs(nullptr, bytes, c.keys[0].p, c.keys[1].p, c.values[0].p, c.values[1].p, m, 0,
                                      static_cast<int>(sizeof(int) * 8), stream) != cudaSuccess ||
      !c.radix.need(std::max(size_t(1), bytes), stream) ||
      cub::DeviceRadixSort::SortPairs(c.radix.p, bytes, c.keys[0].p, c.keys[1].p, c.values[0].p, c.values[1].p, m, 0,
                                      static_cast<int>(sizeof(int) * 8), stream) != cudaSuccess)
    return fail();
  collectCharge<<<(m + threads - 1) / threads, threads, 0, stream>>>(c.keys[1].p, c.values[1].p, m, c.grid.p);
  if (cufftExecD2Z(c.forward, c.grid.p, c.spectrum.p) != CUFFT_SUCCESS) return fail();
  convolve<<<(c.freq + threads - 1) / threads, threads, 0, stream>>>(c.spectrum.p, c.influence.p, c.freq,
                                                                     1. / double(c.mesh));
  if (cufftExecZ2D(c.inverse, c.spectrum.p, c.phi.p) != CUFFT_SUCCESS) return fail();
  dotGrid<<<partials, threads, 0, stream>>>(c.grid.p, c.phi.p, int(c.mesh), c.partials_buf.p);
  makeBase<<<1, threads, 0, stream>>>(c.sites.p, n, c.partials_buf.p, zero, prefac, c.tot.p, c.base_tot.p);
  if (cudaGetLastError() != cudaSuccess) return fail();
  if (stream && !raspa_packed_terms_active() && cudaStreamSynchronize(stream) != cudaSuccess) return fail();
  if (raspa_term_returns::read(raspa_term_returns::Reciprocal, out, c.tot.p, 2) != cudaSuccess) return fail();
  return 0;
}
extern "C" int raspa_reciprocal_base(void* ctx, int n, const RaspaReciprocalSite* sites, double zero, double prefac,
                                     double* out)
{
  return raspa_reciprocal_base_stream(ctx, n, sites, zero, prefac, out, current_stream);
}
extern "C" int raspa_reciprocal_delta_stream(void* ctx, int n, const RaspaReciprocalSite* sites, double zero,
                                             double prefac, double* out, cudaStream_t stream)
{
  auto& c = *static_cast<Ctx*>(ctx);
  if (n < 0 || n > 32767) return 1;
  const int pairs = n * (n + 1) / 2;
  const auto fail = []()
  {
    cudaGetLastError();
    return 2;
  };
  if (!c.bindStream(stream)) return fail();
  if (n == 0)
  {
    if (stream && !raspa_packed_terms_active() && cudaStreamSynchronize(stream) != cudaSuccess) return fail();
    return raspa_term_returns::read(raspa_term_returns::Reciprocal, out, c.base_tot.p, 2) == cudaSuccess ? 0 : fail();
  }
  if (!c.sites.need(n, stream) || !c.quad.need(size_t(pairs) + n, stream) || !c.copySites(sites, n, stream))
    return fail();
  // An error an earlier unit left unread is not one of the launches below: read here, for the check after them
  // not to take it for theirs.
  cudaGetLastError();
  auto* nodes=raspa_term_returns::reserveGraphNodes(raspa_term_returns::Reciprocal,stream);
  // A failure after the reservation takes the nodes back: the caller frees this context and goes on without the
  // device, and the nodes, still queued, were launched on the freed buffers when the frame was flushed.
  const auto failReserved = [&]()
  {
    if (nodes) raspa_term_returns::cancelGraphNodes(raspa_term_returns::Reciprocal);
    return fail();
  };
  if (nodes)
  {
    nodes[0].set(pairs,threads,0,deltaPairs,c.sites.p,n,c.d,c.kernel.p,c.generation,c.seen.p,c.pairMemo.p,c.quad.p);
    nodes[1].set(n,threads,0,deltaLinear,c.sites.p,n,c.d,c.phi.p,c.quad.p+pairs);
    nodes[2].set(1,threads,0,deltaResult,c.sites.p,n,c.quad.p,c.base_tot.p,zero,prefac,c.tot.p);
  }
  else
  {
    deltaPairs<<<pairs, threads, 0, stream>>>(c.sites.p, n, c.d, c.kernel.p, c.generation, c.seen.p, c.pairMemo.p,
                                              c.quad.p);
    deltaLinear<<<n, threads, 0, stream>>>(c.sites.p, n, c.d, c.phi.p, c.quad.p + pairs);
    deltaResult<<<1, threads, 0, stream>>>(c.sites.p, n, c.quad.p, c.base_tot.p, zero, prefac, c.tot.p);
  }
  if (cudaGetLastError() != cudaSuccess) return failReserved();
  if (stream && !raspa_packed_terms_active() && cudaStreamSynchronize(stream) != cudaSuccess) return failReserved();
  if (raspa_term_returns::read(raspa_term_returns::Reciprocal, out, c.tot.p, 2) != cudaSuccess)
    return failReserved();
  return 0;
}
extern "C" int raspa_reciprocal_delta(void* ctx, int n, const RaspaReciprocalSite* sites, double zero, double prefac,
                                      double* out)
{
  return raspa_reciprocal_delta_stream(ctx, n, sites, zero, prefac, out, current_stream);
}

#include "water_dispersion_gradient.cuh"
