#include "term_result_batch.cuh"
// Exact energy-only local real dispersion. CPU pins the model/cell epoch and supplies
// immutable coordinate IDs. Device entries are valid for that epoch and either trial outcome.
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "dispersion_koide.cuh"

extern "C" bool raspa_packed_terms_active();

namespace
{
thread_local cudaStream_t current_stream = nullptr;
constexpr unsigned geometryLimit = 16384;
constexpr unsigned pairSlots = 1u << 19;
constexpr int threads = 128;
struct Params
{
  double box[9], inverse[9], p[53];
};
// The key and the energy are written by one thread and read by another one that takes the lock after it: they
// are volatile, so that every read and write under the lock is one of the memory and not of a value kept before.
struct Entry
{
  volatile unsigned long long key;
  volatile double energy;
  int lock;
};
struct Buffers
{
  double* xyz = nullptr;
  unsigned* ids = nullptr;
  Entry* pairs = nullptr;
  double *partial = nullptr, *result = nullptr;
  double* hostXyz = nullptr;
  unsigned* hostIds = nullptr;
  cudaEvent_t h2dDone = nullptr;
  bool h2dPending = false;
  cudaStream_t lastStream = nullptr;
  std::vector<unsigned char> seen;
  unsigned long long epoch = 0;
  int device = -1;
  void release()
  {
    if (lastStream && lastStream == current_stream)
    {
      if (cudaStreamSynchronize(lastStream) != cudaSuccess) cudaGetLastError();
    }
    if (h2dDone) cudaEventDestroy(h2dDone);
    if (hostXyz) cudaFreeHost(hostXyz);
    if (hostIds) cudaFreeHost(hostIds);
    if (xyz) cudaFree(xyz);
    if (ids) cudaFree(ids);
    if (pairs) cudaFree(pairs);
    if (partial) cudaFree(partial);
    if (result) cudaFree(result);
    hostXyz = nullptr;
    hostIds = nullptr;
    h2dDone = nullptr;
    h2dPending = false;
    lastStream = nullptr;
    xyz = nullptr;
    ids = nullptr;
    pairs = nullptr;
    partial = nullptr;
    result = nullptr;
    epoch = 0;
    device = -1;
  }
  bool ensurePinned()
  {
    if (!hostXyz && cudaMallocHost(&hostXyz, geometryLimit * 9 * sizeof(double)) != cudaSuccess) return false;
    if (!hostIds && cudaMallocHost(&hostIds, 2 * geometryLimit * sizeof(unsigned)) != cudaSuccess) return false;
    if (!h2dDone && cudaEventCreateWithFlags(&h2dDone, cudaEventDisableTiming) != cudaSuccess) return false;
    return true;
  }
  bool waitH2D()
  {
    if (!h2dPending) return true;
    if (cudaEventSynchronize(h2dDone) != cudaSuccess) return false;
    h2dPending = false;
    return true;
  }
  bool init(int d)
  {
    if (device >= 0 && device != d)
    {
      // The buffers belong to the device they were made on. A thread that goes on on another device gets buffers
      // there (they were refused, and with them every evaluation of the thread from then on): those of the first
      // device are released on that device.
      if (cudaSetDevice(device) != cudaSuccess)
      {
        cudaGetLastError();
        return false;
      }
      release();
      if (cudaSetDevice(d) != cudaSuccess)
      {
        cudaGetLastError();
        return false;
      }
    }
    if (device >= 0) return xyz && ids && pairs && partial && result;
    seen.resize(geometryLimit);
    if (cudaMalloc(&xyz, geometryLimit * 9 * sizeof(double)) != cudaSuccess ||
        cudaMalloc(&ids, 2 * geometryLimit * sizeof(unsigned)) != cudaSuccess ||
        cudaMalloc(&pairs, pairSlots * sizeof(Entry)) != cudaSuccess ||
        cudaMalloc(&partial, 2 * (2 * geometryLimit / threads + 2) * sizeof(double)) != cudaSuccess ||
        cudaMalloc(&result, sizeof(double)) != cudaSuccess)
    {
      cudaGetLastError();
      release();
      return false;
    }
    device = d;
    return true;
  }
  ~Buffers()
  {
    if (device < 0) return;
    int previous = -1;
    const bool changed = cudaGetDevice(&previous) == cudaSuccess && previous != device;
    if (changed) cudaSetDevice(device);
    release();
    if (changed) cudaSetDevice(previous);
  }
};
thread_local Buffers buffers;

__device__ double tt6(double x)
{
  double p = 1.0 + x * (1.0 / 6.0);
  p = 1.0 + p * x * .2;
  p = 1.0 + p * x * .25;
  p = 1.0 + p * x * ((1.0 / 6.0) * 2.0);
  p = 1.0 + p * x * .5;
  return 1.0 - (1.0 + p * x) * exp(-x);
}
__device__ double moleculeEnergy(const double* a, const double* b, bool intra, const Params& m)
{
  double sum = 0.0;
  const double cutoff = m.p[49], alpha = m.p[50];
  for (int i = 0; i < 3; ++i)
  {
    for (int j = intra ? i + 1 : 0; j < 3; ++j)
    {
      const int ij = 3 * i + j;
      // The separation first, then its nearest image: the coordinates are not wrapped, and a molecule that has moved
      // through many cells lost the digits of a short distance in the difference of two long vectors.
      const double x = a[3 * i] - b[3 * j], y = a[3 * i + 1] - b[3 * j + 1], z = a[3 * i + 2] - b[3 * j + 2];
      double f[3], r2 = 0.0;
      for (int k = 0; k < 3; ++k)
      {
        f[k] = m.inverse[k] * x + m.inverse[k + 3] * y + m.inverse[k + 6] * z;
        f[k] -= round(f[k]);
      }
      for (int k = 0; k < 3; ++k)
      {
        const double dr = m.box[k] * f[0] + m.box[k + 3] * f[1] + m.box[k + 6] * f[2];
        r2 += dr * dr;
      }
      if (!isfinite(r2) || r2 < 1.e-20 || fabs(r2 - cutoff * cutoff) < 1.e-8) return nan("");
      if (r2 > cutoff * cutoff) continue;
      const double rr = sqrt(r2), inv2 = 1.0 / r2, inv6 = inv2 * inv2 * inv2;
      double sw = 1.0;
      if (alpha > 0 && rr > cutoff - 1.0) sw = (1.0 + cos((rr - (cutoff - 1.0)) * 3.14159265358979323846)) * .5;
      const double scale = intra ? m.p[39 + ij] : m.p[48];
      double shortEnergy;
      if (m.p[intra ? 51 : 52])
      {
        const double bohr = rr * (1.0 / 0.52917721067);
        shortEnergy = m.p[ij] * koideC6(bohr) * inv6 + m.p[18 + ij] * koideC8(bohr) * (inv6 * inv2);
      }
      else
        shortEnergy = m.p[ij] * tt6(m.p[9 + ij] * rr) * inv6;
      sum -= scale * sw * shortEnergy;
      if (alpha > 0.0)
      {
        const double ar2 = alpha * alpha * r2;
        const double c = m.p[36 + i] * m.p[36 + j];
        const double pme = c * (1.0 - (1.0 + ar2 + ar2 * ar2 * .5) * exp(-ar2)) * inv6;
        sum -= scale * (1.0 - sw) * (c * inv6) - pme;
      }
    }
  }
  return sum;
}

__device__ double pairEnergy(unsigned a, unsigned b, bool intra, const double* xyz, Entry* cache, const Params& m)
{
  // Low bit distinguishes a self term from two geometrically coincident molecules.
  const unsigned long long key = 1ull + ((static_cast<unsigned long long>(a) << 32 | b) << 1) + unsigned(intra);
  unsigned long long hash = key ^ (key >> 30);
  hash *= 0xbf58476d1ce4e5b9ull;
  hash ^= hash >> 27;
  hash *= 0x94d049bb133111ebull;
  hash ^= hash >> 31;
  Entry& slot = cache[hash & (pairSlots - 1)];
  // Never spin in a warp. Colliding threads can compute an uncached exact value.
  if (atomicCAS(&slot.lock, 0, 1) != 0) return moleculeEnergy(xyz + 9 * a, xyz + 9 * b, intra, m);
  __threadfence();  // Acquire the key and energy published before the previous unlock.
  double energy;
  if (slot.key == key)
    energy = slot.energy;
  else
  {
    energy = moleculeEnergy(xyz + 9 * a, xyz + 9 * b, intra, m);
    if (isfinite(energy))
    {
      slot.energy = energy;
      slot.key = key;
    }
  }
  __threadfence();
  atomicExch(&slot.lock, 0);
  return energy;
}

__device__ void reduceBlock(double e, double magnitude, double* partial)
{
  __shared__ double tmp[threads], absTerms[threads];
  tmp[threadIdx.x] = e;
  absTerms[threadIdx.x] = magnitude;
  __syncthreads();
  for (int stride = threads / 2; stride; stride /= 2)
  {
    if (threadIdx.x < stride)
    {
      tmp[threadIdx.x] += tmp[threadIdx.x + stride];
      absTerms[threadIdx.x] += absTerms[threadIdx.x + stride];
    }
    __syncthreads();
  }
  if (threadIdx.x == 0)
  {
    partial[blockIdx.x] = tmp[0];
    partial[gridDim.x + blockIdx.x] = absTerms[0];
  }
}
__global__ void incident(const unsigned* ids, const double* xyz, Entry* cache, Params params, int n0, int n1,
                         int removed, int added, double* partial)
{
  const int idx = blockIdx.x * threads + threadIdx.x;
  const bool old = idx < n0;
  const int i = old ? idx : idx - n0, count = old ? n0 : n1, moved = old ? removed : added;
  const unsigned* state = ids + (old ? 0 : n0);
  double e = 0.0;
  if (i < count && moved >= 0)
  {
    const int a = i < moved ? i : moved, b = i < moved ? moved : i;
    e = pairEnergy(state[a], state[b], i == moved, xyz, cache, params);
    if (old) e = -e;
  }
  reduceBlock(e, fabs(e), partial);
}

// Cold state or changed cell. Each ordered i <= j pair contributes exactly once,
// with the MBX intramolecular exclusion masks used for the diagonal.
__global__ void fullReal(const unsigned* ids, const double* xyz, Params params, int n, double* partial)
{
  double sum = 0.0, magnitude = 0.0;
  for (int index = blockIdx.x * threads + threadIdx.x; index < n * n; index += gridDim.x * threads)
  {
    const int i = index / n, j = index % n;
    if (j < i) continue;
    const double e = moleculeEnergy(xyz + 9 * ids[i], xyz + 9 * ids[j], i == j, params);
    sum += e;
    magnitude += fabs(e);
  }
  reduceBlock(sum, magnitude, partial);
}
__global__ void reduce(const double* p, int n, double* result)
{
  if (threadIdx.x == 0)
  {
    double sum = 0, magnitude = 0;
    for (int i = 0; i < n; ++i)
    {
      sum += p[i];
      magnitude += p[n + i];
    }
    *result = magnitude < 1.e6 ? sum : nan("");
  }
}
bool uploadCoordinates(Buffers& b, const unsigned* ids, const double* xyz, int count, cudaStream_t stream)
{
  for (int i = 0; i < count;)
  {
    if (b.seen[ids[i]])
    {
      ++i;
      continue;
    }
    int end = i + 1;
    while (end < count && ids[end] == ids[end - 1] + 1 && !b.seen[ids[end]]) ++end;
    const size_t bytes = size_t(end - i) * 9 * sizeof(double);
    if (stream)
    {
      double* staged = b.hostXyz + 9 * size_t(ids[i]);
      std::memcpy(staged, xyz + 9 * size_t(i), bytes);
      if (cudaMemcpyAsync(b.xyz + 9 * size_t(ids[i]), staged, bytes, cudaMemcpyHostToDevice, stream) != cudaSuccess)
        return false;
    }
    else if (cudaMemcpy(b.xyz + 9 * size_t(ids[i]), xyz + 9 * size_t(i), bytes, cudaMemcpyHostToDevice) != cudaSuccess)
      return false;
    for (int j = i; j < end; ++j) b.seen[ids[j]] = 1;
    i = end;
  }
  return true;
}
}  // namespace

static int evaluateReal(bool full, int n0, const unsigned* id0, const double* x0, int removed, int n1,
                        const unsigned* id1, const double* x1, int added, const double* box, const double* inverse,
                        const double* params, unsigned long long epoch, double* answer, cudaStream_t stream = nullptr)
{
  if (n0 < 0 || n1 < 0 || n0 >= int(geometryLimit) || n1 >= int(geometryLimit) || removed >= n0 || added >= n1 ||
      removed < -1 || added < -1 || epoch == 0)
    return 0;
  // The device Koide evaluator implements C6 and C8 only.
  if (params[51] || params[52])
    for (int i = 27; i < 36; ++i)
      if (params[i] != 0.0) return 0;
  for (int i = 0; i < n0; ++i)
    if (id0[i] >= geometryLimit) return 0;
  for (int i = 0; i < n1; ++i)
    if (id1[i] >= geometryLimit) return 0;
  const int n = n0 + n1;
  if (!n)
  {
    *answer = 0;
    return 1;
  }
  const auto fail = []()
  {
    cudaGetLastError();
    return -1;
  };
  int d = -1;
  if (cudaGetDevice(&d) != cudaSuccess || !buffers.init(d)) return fail();
  auto& b = buffers;
  if (b.lastStream != stream)
  {
    if (cudaStreamSynchronize(b.lastStream) != cudaSuccess) return fail();
    b.lastStream = stream;
  }
  // A failure once the uploads of this call have started leaves part of them on the stream and part of the
  // coordinates marked as present: the stream is waited for (the staged host memory is used again by the next
  // call), and the epoch forgotten, so that the next call starts from an empty table and uploads everything. The
  // epoch was kept, and the next call at that epoch read the coordinates that never arrived.
  const auto failStaged = [&]()
  {
    if (stream && cudaStreamSynchronize(stream) != cudaSuccess) cudaGetLastError();
    cudaGetLastError();
    b.h2dPending = false;
    b.epoch = 0;
    return -1;
  };
  if (b.epoch != epoch)
  {
    const cudaError_t clearStatus = stream ? cudaMemsetAsync(b.pairs, 0, pairSlots * sizeof(Entry), stream)
                                           : cudaMemset(b.pairs, 0, pairSlots * sizeof(Entry));
    if (clearStatus != cudaSuccess) return failStaged();
    std::fill(b.seen.begin(), b.seen.end(), 0);
    b.epoch = epoch;
  }
  if (stream && (!b.ensurePinned() || !b.waitH2D())) return failStaged();
  if (!uploadCoordinates(b, id0, x0, n0, stream) || !uploadCoordinates(b, id1, x1, n1, stream)) return failStaged();
  if (stream)
  {
    if (n0) std::memcpy(b.hostIds, id0, size_t(n0) * sizeof(unsigned));
    if (n1) std::memcpy(b.hostIds + n0, id1, size_t(n1) * sizeof(unsigned));
    if (cudaMemcpyAsync(b.ids, b.hostIds, size_t(n) * sizeof(unsigned), cudaMemcpyHostToDevice, stream) != cudaSuccess)
      return failStaged();
    if (cudaEventRecord(b.h2dDone, stream) != cudaSuccess) return failStaged();
    b.h2dPending = true;
  }
  else
  {
    if (n0 && cudaMemcpy(b.ids, id0, size_t(n0) * sizeof(unsigned), cudaMemcpyHostToDevice) != cudaSuccess)
      return failStaged();
    if (n1 && cudaMemcpy(b.ids + n0, id1, size_t(n1) * sizeof(unsigned), cudaMemcpyHostToDevice) != cudaSuccess)
      return failStaged();
  }
  Params m{};
  std::copy_n(box, 9, m.box);
  std::copy_n(inverse, 9, m.inverse);
  std::copy_n(params, 53, m.p);
  const int blocks = full ? std::min((n * n + threads - 1) / threads, 256) : (n + threads - 1) / threads;
  auto* nodes=full ? nullptr : raspa_term_returns::reserveGraphNodes(raspa_term_returns::Real,stream);
  if (nodes)
  {
    nodes[0].set(blocks,threads,0,incident,b.ids,b.xyz,b.pairs,m,n0,n1,removed,added,b.partial);
    nodes[1].set(1,1,0,reduce,b.partial,blocks,b.result);
  }
  else
  {
    if (full)
      fullReal<<<blocks, threads, 0, stream>>>(b.ids, b.xyz, m, n, b.partial);
    else
      incident<<<blocks, threads, 0, stream>>>(b.ids, b.xyz, b.pairs, m, n0, n1, removed, added, b.partial);
    if (cudaGetLastError() != cudaSuccess) return failStaged();
    reduce<<<1, 1, 0, stream>>>(b.partial, blocks, b.result);
  }
  // (a failure takes the reserved nodes back: see raspa_term_returns::cancelGraphNodes)
  const auto failReserved = [&]()
  {
    if (nodes) raspa_term_returns::cancelGraphNodes(raspa_term_returns::Real);
    return failStaged();
  };
  if (cudaGetLastError() != cudaSuccess) return failReserved();
  if (stream && !raspa_packed_terms_active() && cudaStreamSynchronize(stream) != cudaSuccess) return failReserved();
  if (raspa_term_returns::read(raspa_term_returns::Real, answer, b.result, 1) != cudaSuccess) return failReserved();
  if (!std::isfinite(*answer) || std::abs(*answer) > 1.e6)
  {
    b.epoch = 0;
    return -2;
  }
  return 1;
}

extern "C" cudaStream_t raspa_gpu_local_dispersion_set_stream(cudaStream_t stream)
{
  const cudaStream_t previous = current_stream;
  current_stream = stream;
  return previous;
}

extern "C" int raspa_gpu_local_dispersion_base_stream(int n, const unsigned* ids, const double* xyz, const double* box,
                                                      const double* inverse, const double* params,
                                                      unsigned long long epoch, double* answer, cudaStream_t stream)
{
  return evaluateReal(true, 0, nullptr, nullptr, -1, n, ids, xyz, -1, box, inverse, params, epoch, answer, stream);
}

extern "C" int raspa_gpu_local_dispersion_delta_stream(int n0, const unsigned* id0, const double* x0, int removed,
                                                       int n1, const unsigned* id1, const double* x1, int added,
                                                       const double* box, const double* inverse, const double* params,
                                                       unsigned long long epoch, double* answer, cudaStream_t stream)
{
  return evaluateReal(false, n0, id0, x0, removed, n1, id1, x1, added, box, inverse, params, epoch, answer, stream);
}

extern "C" int raspa_gpu_local_dispersion_base(int n, const unsigned* ids, const double* xyz, const double* box,
                                               const double* inverse, const double* params, unsigned long long epoch,
                                               double* answer)
{
  return raspa_gpu_local_dispersion_base_stream(n, ids, xyz, box, inverse, params, epoch, answer, current_stream);
}

extern "C" int raspa_gpu_local_dispersion_delta(int n0, const unsigned* id0, const double* x0, int removed,
                                                int n1, const unsigned* id1, const double* x1, int added,
                                                const double* box, const double* inverse, const double* params,
                                                unsigned long long epoch, double* answer)
{
  return raspa_gpu_local_dispersion_delta_stream(n0, id0, x0, removed, n1, id1, x1, added, box, inverse, params, epoch,
                                                 answer, current_stream);
}
