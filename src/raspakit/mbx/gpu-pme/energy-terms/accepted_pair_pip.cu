#include "term_result_batch.cuh"
#include <algorithm>
#include <array>
#include <climits>
// FP64 device-resident pair ledger. Input membership/image convention comes from native MBX.
#include <new>

#include "device_workspace.cuh"
namespace device_water
{
#include "mbpol_dimer_generated.cuh"
}
namespace device_co2
{
#include "co2_dimer_generated.cuh"
}
#include "../water_solve_request.h"
extern "C" unsigned mbx_water_current_modes() noexcept;
namespace raspa_term_returns { bool deferPair(cudaEvent_t); cudaStream_t shortRangeStream() noexcept; }
namespace pp
{
using full_electrostatics::Buffer;
using full_electrostatics::checkCuda;
struct Slot
{
  Buffer<double> xyz, energy;
};
struct Workspace
{
  int device = -1;
  Slot slot[4];
  cudaStream_t side{}, lastStream{};
  cudaEvent_t inputs{}, done{}, h2dDone{};
  double* hostDoubles{};
  size_t hostDoubleCap{};
  int* hostInts{};
  size_t hostIntCap{};
  bool h2dPending{};
  unsigned long long forks{}, spread{};
  // The buffers, the streams and the events belong to the device of the first evaluation, and are of no use on another.
  bool onOwnDevice() {
    int current = -1;
    if (cudaGetDevice(&current) != cudaSuccess) {
      cudaGetLastError();
      return false;
    }
    if (device < 0) device = current;
    return current == device;
  }
  void syncStreams() {
    if (lastStream) checkCuda(cudaStreamSynchronize(lastStream),"sync pair PIP stream");
    if (side) checkCuda(cudaStreamSynchronize(side),"sync water dimer side stream");
    h2dPending = false;
  }
  template <class T>
  void reserveOnStream(Buffer<T>& buf, size_t count, cudaStream_t stream) {
    if (count <= buf.capacity) return;
    if (buf.p && (stream || lastStream || side)) syncStreams();
    buf.reserve(count);
  }
  void waitH2D() {
    if (!h2dPending) return;
    checkCuda(cudaEventSynchronize(h2dDone),"wait pair PIP H2D stage");
    h2dPending = false;
  }
  double* ensureHostDoubles(size_t count) {
    if (count > hostDoubleCap) {
      waitH2D();
      const size_t cap = std::max<size_t>(count, std::max<size_t>(256, hostDoubleCap + hostDoubleCap / 2));
      if (hostDoubles) { cudaFreeHost(hostDoubles); hostDoubles = nullptr; hostDoubleCap = 0; }
      checkCuda(cudaMallocHost(&hostDoubles, cap * sizeof(double)),"allocate pinned pair PIP doubles");
      hostDoubleCap = cap;
    }
    return hostDoubles;
  }
  int* ensureHostInts(size_t count) {
    if (count > hostIntCap) {
      waitH2D();
      const size_t cap = std::max<size_t>(count, std::max<size_t>(256, hostIntCap + hostIntCap / 2));
      if (hostInts) { cudaFreeHost(hostInts); hostInts = nullptr; hostIntCap = 0; }
      checkCuda(cudaMallocHost(&hostInts, cap * sizeof(int)),"allocate pinned pair PIP ints");
      hostIntCap = cap;
    }
    return hostInts;
  }
  void ensureH2DEvent() {
    if (!h2dDone) checkCuda(cudaEventCreateWithFlags(&h2dDone,cudaEventDisableTiming),"create pair PIP H2D event");
  }
  void recordH2D(cudaStream_t stream) {
    ensureH2DEvent();
    checkCuda(cudaEventRecord(h2dDone,stream),"record pair PIP H2D event");
    h2dPending = true;
  }
  void bindStream(cudaStream_t stream) {
    if (lastStream != stream) {
      syncStreams();
      lastStream = stream;
    }
    waitH2D();
  }
  void prepareSide(cudaStream_t parentStream) {
    if (!side) checkCuda(cudaStreamCreateWithFlags(&side,cudaStreamNonBlocking),"water dimer stream");
    if (!inputs) checkCuda(cudaEventCreateWithFlags(&inputs,cudaEventDisableTiming),"water dimer inputs");
    if (!done) checkCuda(cudaEventCreateWithFlags(&done,cudaEventDisableTiming),"water dimer completion");
    checkCuda(cudaEventRecord(inputs,parentStream),"record water dimer inputs");
    checkCuda(cudaStreamWaitEvent(side,inputs,0),"wait on water dimer inputs");
  }
  ~Workspace() {
    if(lastStream && cudaStreamSynchronize(lastStream)!=cudaSuccess) cudaGetLastError();
    if(side) { cudaStreamSynchronize(side); cudaStreamDestroy(side); }
    if(inputs) cudaEventDestroy(inputs);
    if(done) cudaEventDestroy(done);
    if(h2dDone) cudaEventDestroy(h2dDone);
    if(hostDoubles) cudaFreeHost(hostDoubles);
    if(hostInts) cudaFreeHost(hostInts);
    if((spread || forks) && std::getenv("RASPA_MBX_CACHE_STATS"))
        std::fprintf(stderr,"MBX_WATER_DIMER_PATHS forks=%llu spread=%llu\n",forks,spread);
  }
  Buffer<double> moved, box, inv, result, row;
  Buffer<int> keys, members, count, geometryIds[4];
  Buffer<double> epoch;
  int stride{}, nextId{};
  std::array<double, 9> savedBox{};
  bool geometry{};
};
__device__ int oldId(int i, int removed, int added)
{
  if (i == added) return -1;
  const int k = i - (added >= 0 && i > added);
  return k + (removed >= 0 && k >= removed);
}
__global__ void coordinates(int n, const double* old, const double* moved, double* dest, int removed, int added)
{
  const int k = blockDim.x * blockIdx.x + threadIdx.x;
  if (k >= 9 * n) return;
  const int p = oldId(k / 9, removed, added);
  dest[k] = p < 0 ? moved[k % 9] : old[9 * p + k % 9];
}
__global__ void copySurvivors(int n, int prev, int removed, int added, const double* from, double* to)
{
  const size_t k = size_t(blockDim.x) * blockIdx.x + threadIdx.x;
  if (k >= size_t(n) * n) return;
  const int oldA = oldId(k / n, removed, added), oldB = oldId(k % n, removed, added);
  to[k] = (oldA < 0 || oldB < 0) ? 0.0 : from[size_t(oldA) * prev + oldB];
}
__device__ double dimerAt(const double* a, const double* b, int species, const double* cell, const double* inv)
{
  double second[9], shift[3], frac[3];
  for (int c = 0; c < 3; c++)
  {
    const double a0 = inv[c] * a[0] + inv[c + 3] * a[1] + inv[c + 6] * a[2];
    const double b0 = inv[c] * b[0] + inv[c + 3] * b[1] + inv[c + 6] * b[2];
    shift[c] = floor(b0 - a0 + 0.5);
  }
  for (int site = 0; site < 3; site++)
  {
    for (int c = 0; c < 3; c++)
      frac[c] = (inv[c] * b[3 * site] + inv[c + 3] * b[3 * site + 1] + inv[c + 6] * b[3 * site + 2]) - shift[c];
    for (int c = 0; c < 3; c++)
      second[3 * site + c] = cell[c] * frac[0] + cell[c + 3] * frac[1] + cell[c + 6] * frac[2];
  }
  if (species == 2) return device_co2::dimer590(a, second);
  return species == 1 ? device_water::dimer(a, second) : device_co2::dimer(a, second);
}
__device__ double dimerValue(int i, int j, int species, const double* xyz, const double* cell, const double* inv)
{
  return dimerAt(xyz+size_t(i)*9, xyz+size_t(j)*9, species, cell, inv);
}
__global__ void rawEnergies(int n, int species, int npairs, const int* keys, const double* xyz, const double* cell,
                            const double* inv, double* energies)
{
  const int k = blockDim.x * blockIdx.x + threadIdx.x;
  if (k >= npairs) return;
  const int i = keys[2 * k], j = keys[2 * k + 1];
  const double en = dimerValue(i, j, species, xyz, cell, inv);
  energies[size_t(i) * n + j] = en;
}
__global__ void rowSums(int n, const double* ledger, double* rows)
{
  const int i = blockIdx.x;
  __shared__ double sums[128], magnitudes[128];
  double sum = 0, mag = 0;
  for (int j = threadIdx.x; j < n; j += blockDim.x)
  {
    const double v = ledger[size_t(i) * n + j];
    sum += v;
    mag += fabs(v);
  }
  sums[threadIdx.x] = sum;
  magnitudes[threadIdx.x] = mag;
  __syncthreads();
  for (int j = 64; j; j /= 2)
  {
    if (threadIdx.x < j)
    {
      sums[threadIdx.x] += sums[threadIdx.x + j];
      magnitudes[threadIdx.x] += magnitudes[threadIdx.x + j];
    }
    __syncthreads();
  }
  if (!threadIdx.x)
  {
    rows[i] = sums[0];
    rows[n + i] = magnitudes[0];
  }
}
__global__ void result(int n, const double* row, double* out)
{
  if (threadIdx.x || blockIdx.x) return;
  double sum = 0, mag = 0;
  for (int i = 0; i < n; i++)
  {
    sum += row[i];
    mag += row[n + i];
  }
  out[0] = sum;
  out[1] = mag;
}
// The first atom (oxygen or carbon) anchors the MBX cluster search. The caller
// checks the single-image condition using the three reciprocal plane spacings,
// and has put the anchors into the central cell (FixMonomerCoordinates): the
// guard, that of linearPairs in accepted_pair_pip.hpp, depends on the cell only.
__device__ bool inRangeAt(const double* a, const double* b, const double* cell, const double* inv, double r2, int* count)
{
  double d[3], image[3];
  for (int c = 0; c < 3; ++c) d[c] = b[c] - a[c];
  for (int c = 0; c < 3; ++c) image[c] = floor(inv[c] * d[0] + inv[c + 3] * d[1] + inv[c + 6] * d[2] + 0.5);
  for (int c = 0; c < 3; ++c) d[c] -= cell[c] * image[0] + cell[c + 3] * image[1] + cell[c + 6] * image[2];
  double r = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  double scale = r2;
  for (int c = 0; c < 9; c++) scale += cell[c] * cell[c];
  if (fabs(r - r2) <= 256 * 2.2204460492503131e-16 * scale) atomicExch(count + 1, 1);
  return r < r2;
}

__device__ bool inRange(int i, int j, const double* xyz, const double* cell, const double* inv, double r2, int* count)
{
  return inRangeAt(xyz+9*i,xyz+9*j,cell,inv,r2,count);
}
__global__ void assignGeometryIds(int n, int removed, int added, int fresh, const int* old, int* dest)
{
  const int i = blockDim.x * blockIdx.x + threadIdx.x;
  if (i >= n) return;
  if (!old)
  {
    dest[i] = i;
    return;
  }
  int p = oldId(i, removed, added);
  dest[i] = p < 0 ? fresh : old[p];
}
__device__ size_t entry(int i, int j, const int* ids, int stride)
{
  if (ids)
  {
    i = ids[i];
    j = ids[j];
  }
  return size_t(min(i, j)) * stride + max(i, j);
}
__global__ void evaluateRow(int n, int moved, int species, double r2, const double* xyz, const double* cell,
                            const double* inv, const int* ids, int stride, double* ledger, int* memberships, int* count)
{
  const int j = blockDim.x * blockIdx.x + threadIdx.x;
  if (j >= n) return;
  const bool use = j != moved && inRange(moved, j, xyz, cell, inv, r2, count);
  if (memberships) memberships[j] = int(use);
  if (!use) return;
  const int a = min(j, moved), b = max(j, moved);
  ledger[entry(a, b, ids, stride)] = dimerValue(a, b, species, xyz, cell, inv);
  atomicAdd(count, 1);
}

// Compact candidates on the device. Pair-table writes are disjoint and its
// canonical reduction is independent of the order of the compact output.
__global__ void compactRow(int n, int moved, double r2, const double* xyz, const double* box, const double* inv,
                           int* keys, int* members, int* count)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= n) return;
  const bool use = j != moved && inRange(moved, j, xyz, box, inv, r2, count);
  if (members) members[j] = int(use);
  if (use)
  {
    int k = atomicAdd(count, 1);
    keys[2 * k] = min(moved, j);
    keys[2 * k + 1] = max(moved, j);
  }
}
__global__ void compactEnergies(int n, int species, const int* count, const int* keys, const double* xyz,
                                const double* box, const double* inv, const int* ids, int stride, double* ledger)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n || k >= count[0]) return;
  const int a = keys[2 * k], b = keys[2 * k + 1];
  ledger[entry(a, b, ids, stride)] = dimerValue(a, b, species, xyz, box, inv);
}

__global__ void evaluateKeys(int species, int npairs, const int* keys, const double* xyz, const double* cell,
                             const double* inv, const int* ids, int stride, double* ledger)
{
  const int k = blockDim.x * blockIdx.x + threadIdx.x;
  if (k >= npairs) return;
  const int a = keys[2 * k], b = keys[2 * k + 1];
  ledger[entry(a, b, ids, stride)] = dimerValue(a, b, species, xyz, cell, inv);
}
// Four outputs are reduced independently in a fixed order. Old and new energy
// never cancel in device arithmetic. A double-precision value for each pair is
// written once per geometry epoch, and rejection cannot overwrite siblings.
__global__ void incident(int n, int removed, const int* oldIds, int oldN, int added, const int* newIds, int stride,
                         const double* ledger, double* out)
{
  __shared__ double part[4][128];
  const int t = threadIdx.x;
  double oldSum = 0, oldAbs = 0, newSum = 0, newAbs = 0;
  if (removed >= 0)
    for (int i = t; i < oldN; i += 128)
      if (i != removed)
      {
        double v = ledger[entry(removed, i, oldIds, stride)];
        oldSum += v;
        oldAbs += fabs(v);
      }
  if (added >= 0)
    for (int i = t; i < n; i += 128)
      if (i != added)
      {
        double v = ledger[entry(added, i, newIds, stride)];
        newSum += v;
        newAbs += fabs(v);
      }
  part[0][t] = oldSum;
  part[1][t] = oldAbs;
  part[2][t] = newSum;
  part[3][t] = newAbs;
  __syncthreads();
  for (int d = 64; d; d /= 2)
  {
    if (t < d)
      for (int k = 0; k < 4; k++) part[k][t] += part[k][t + d];
    __syncthreads();
  }
  if (t < 4) out[t] = part[t][0];
}
__global__ void initialRows(int n, int stride, const double* ledger, double* rows)
{
  const int i = blockIdx.x, t = threadIdx.x;
  __shared__ double s[128], a[128];
  double sum = 0, mag = 0;
  for (int j = i + 1 + t; j < n; j += 128)
  {
    double v = ledger[size_t(i) * stride + j];
    sum += v;
    mag += fabs(v);
  }
  s[t] = sum;
  a[t] = mag;
  __syncthreads();
  for (int d = 64; d; d /= 2)
  {
    if (t < d)
    {
      s[t] += s[t + d];
      a[t] += a[t + d];
    }
    __syncthreads();
  }
  if (t == 0)
  {
    rows[i] = s[0];
    rows[n + i] = a[0];
  }
}

// Prepare all changed-pair PIPs in contiguous warps. The N*N ledger copy and
// reduction run separately so unchanged entries do not pay the PIP register cost.
__global__ void patchIncidentPairs(int n, int removed, int added, int species, double cutoff2,
    const double* oldXyz, const double* moved, const double* box, const double* inverse,
    double* xyz, double* patch, int* flags, unsigned int* finished, int* members)
{
  const int j=blockIdx.x*blockDim.x + threadIdx.x;
  __shared__ int cutoffStatus[2];
  if (threadIdx.x < 2) cutoffStatus[threadIdx.x]=0;
  if (j==0) *finished=0;
  __syncthreads();
  bool included=false;
  if (j<n)
  {
    const int prev=oldId(j,removed,added);
    const double* site=prev<0 ? moved : oldXyz+9*size_t(prev);
    for (int k=0;k<9;++k) xyz[9*size_t(j)+k]=site[k];
    double value=0.0;
    if (added>=0 && j!=added)
    {
      // Match the canonical order of the pair-table indices.
      const double* a=j<added ? site : moved;
      const double* b=j<added ? moved : site;
      included=inRangeAt(a,b,box,inverse,cutoff2,cutoffStatus);
      if (included) value=dimerAt(a,b,species,box,inverse);
    }
    patch[j]=value;
    if (members) members[j]=int(included);
  }
  __syncthreads();
  if (j<n) flags[j]=int(included) | (cutoffStatus[1] ? 2 : 0);
}

__global__ void commitDimerRows(int n, int previous, int removed, int added,
    const double* oldLedger, const double* patch, const int* flags, double* ledger,
    volatile double* rows, double* result, unsigned int* finished)
{
  const int i=blockIdx.x,lane=threadIdx.x,pi=oldId(i,removed,added);
  __shared__ double values[128],mags[128];
  __shared__ bool last;
  double sum=0.0,mag=0.0;
  for (int j=lane;j<n;j+=128)
  {
    double value=0.0;
    if (i<j)
    {
      const int pj=oldId(j,removed,added);
      value=pi<0 ? patch[j] : pj<0 ? patch[i] : oldLedger[size_t(pi)*previous+pj];
    }
    ledger[size_t(i)*n+j]=value;
    sum+=value;
    mag+=fabs(value);
  }
  values[lane]=sum;
  mags[lane]=mag;
  __syncthreads();
  for (int d=64;d;d/=2)
  {
    if (lane<d) { values[lane]+=values[lane+d]; mags[lane]+=mags[lane+d]; }
    __syncthreads();
  }
  if (lane==0)
  {
    rows[i]=values[0]; rows[n+i]=mags[0];
    // Make both partials visible before this block signals completion.
    __threadfence();
    last=atomicInc(finished,n-1)==unsigned(n-1);
    // And the partials of the other blocks visible to this one before it sums them: the count is relaxed, and the
    // fence of a block that writes orders nothing for the one that reads.
    if (last) __threadfence();
  }
  __syncthreads();
  if (last && lane<4)
  {
    double value=0.0;
    for (int j=0;j<n;++j)
      value+=lane<2 ? rows[size_t(lane)*n+j] : double((flags[j]>>(lane-2))&1);
    result[lane]=value;
  }
}
}  // namespace pp
extern "C" int raspa_pair_pip_supports_cm590() { return 1; }
extern "C" void* raspa_pair_pip_create() { return new (std::nothrow) pp::Workspace; }
extern "C" void raspa_pair_pip_destroy(void* p)
{
  auto* w = static_cast<pp::Workspace*>(p);
  if (!w) return;
  int previous = -1;
  const bool changed = w->device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != w->device;
  if (changed) cudaSetDevice(w->device);
  delete w;
  if (changed) cudaSetDevice(previous);
}
// (status of both evaluations when the current device is not that of the workspace; 1 and 2 ask the host to start
// again from the native energy)
static constexpr int pairPIPWrongDevice = 3;
extern "C" int raspa_pair_pip_evaluate(void* opaque, int water, int slot, int base, int n, int prev, int removed,
                                       int added, const double* xyz, const double* box, const double* inv, int npairs,
                                       const int* keys, double* values)
{
  auto& w = *static_cast<pp::Workspace*>(opaque);
  if (!w.onOwnDevice()) return pairPIPWrongDevice;
  const cudaStream_t stream = raspa_term_returns::shortRangeStream();
  w.bindStream(stream);
  auto& target = w.slot[slot];
  w.reserveOnStream(target.xyz, 9 * size_t(n), stream);
  w.reserveOnStream(target.energy, size_t(n) * n, stream);
  const bool updateCell = !w.geometry || !std::equal(w.savedBox.begin(), w.savedBox.end(), box);
  const size_t xyzCount = base < 0 ? 9 * size_t(n) : (added >= 0 ? size_t(9) : size_t(0));
  if (stream && (updateCell || xyzCount || npairs))
  {
    if (updateCell)
    {
      w.reserveOnStream(w.box, 9, stream);
      w.reserveOnStream(w.inv, 9, stream);
    }
    if (base >= 0 && added >= 0) w.reserveOnStream(w.moved, 9, stream);
    if (npairs) w.reserveOnStream(w.keys, 2 * size_t(npairs), stream);
    double* staged = (updateCell || xyzCount) ? w.ensureHostDoubles((updateCell ? 18 : 0) + xyzCount) : nullptr;
    int* stagedKeys = npairs ? w.ensureHostInts(2 * size_t(npairs)) : nullptr;
    w.ensureH2DEvent();
    struct H2DFailGuard {
      cudaStream_t s;
      ~H2DFailGuard() { if (s && cudaStreamSynchronize(s) != cudaSuccess) cudaGetLastError(); }
    } h2dGuard{stream};
    if (updateCell || xyzCount)
    {
      size_t off = 0;
      if (updateCell)
      {
        // The cell on the device is not the saved one from here until both of its halves are up: were the upload
        // of the inverse to fail after that of the cell, the saved cell still named the old one, and a later call
        // with the old cell found it 'unchanged' and evaluated with the new cell and the old inverse.
        w.geometry = false;
        std::memcpy(staged, box, 9 * sizeof(double));
        std::memcpy(staged + 9, inv, 9 * sizeof(double));
        pp::checkCuda(cudaMemcpyAsync(w.box.p, staged, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                      "upload PIP box");
        pp::checkCuda(cudaMemcpyAsync(w.inv.p, staged + 9, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                      "upload PIP inverse box");
        std::copy_n(box, 9, w.savedBox.begin());
        w.geometry = true;
        off = 18;
      }
      if (base < 0)
      {
        std::memcpy(staged + off, xyz, xyzCount * sizeof(double));
        pp::checkCuda(cudaMemcpyAsync(target.xyz.p, staged + off, xyzCount * sizeof(double), cudaMemcpyHostToDevice,
                                      stream),
                      "upload PIP coordinates");
      }
      else if (added >= 0)
      {
        std::memcpy(staged + off, xyz, 9 * sizeof(double));
        pp::checkCuda(cudaMemcpyAsync(w.moved.p, staged + off, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                      "upload moved PIP coordinates");
      }
    }
    if (npairs)
    {
      std::memcpy(stagedKeys, keys, 2 * size_t(npairs) * sizeof(int));
      pp::checkCuda(cudaMemcpyAsync(w.keys.p, stagedKeys, 2 * size_t(npairs) * sizeof(int), cudaMemcpyHostToDevice,
                                    stream),
                    "upload PIP pair keys");
    }
    w.recordH2D(stream);
    h2dGuard.s = nullptr;
  }
  else
  {
    if (updateCell)
    {
      w.geometry = false;  // (not the saved cell until both halves are up, see raspa_pair_pip_evaluate)
      w.box.upload(box, 9);
      w.inv.upload(inv, 9);
      std::copy_n(box, 9, w.savedBox.begin());
      w.geometry = true;
    }
    if (base < 0)
      target.xyz.upload(xyz, 9 * size_t(n));
    else if (added >= 0)
      w.moved.upload(xyz, 9);
    if (npairs) w.keys.upload(keys, 2 * size_t(npairs));
  }
  if (base < 0)
  {
    pp::checkCuda(stream ? cudaMemsetAsync(target.energy.p, 0, size_t(n) * n * sizeof(double), stream)
                         : cudaMemset(target.energy.p, 0, size_t(n) * n * sizeof(double)),
                  "clear PIP pair ledger");
  }
  else
  {
    pp::coordinates<<<(9 * n + 127) / 128, 128, 0, stream>>>(n, w.slot[base].xyz.p, w.moved.p, target.xyz.p, removed,
                                                             added);
    pp::copySurvivors<<<(size_t(n) * n + 127) / 128, 128, 0, stream>>>(n, prev, removed, added,
                                                                       w.slot[base].energy.p, target.energy.p);
  }
  if (npairs)
  {
    pp::rawEnergies<<<(npairs + 63) / 64, 64, 0, stream>>>(n, water, npairs, w.keys.p, target.xyz.p, w.box.p, w.inv.p,
                                                           target.energy.p);
  }
  w.reserveOnStream(w.row, 2 * size_t(n), stream);
  w.reserveOnStream(w.result, 2, stream);
  pp::rowSums<<<n, 128, 0, stream>>>(n, target.energy.p, w.row.p);
  pp::result<<<1, 1, 0, stream>>>(n, w.row.p, w.result.p);
  pp::checkCuda(cudaGetLastError(), "launch PIP pair ledger");
  pp::checkCuda(raspa_term_returns::read(raspa_term_returns::Pair,values,w.result.p,2),
                "read PIP energy and rounding bound");
  return 0;
}

// In an epoch each molecule geometry has a unique, immutable ID. Trial states
// share this table and retain only N IDs per slot. Rebase clears all host states.
extern "C" int raspa_pair_pip_evaluate_v2(void* opaque, int water, int slot, int base, int n, int prev, int removed,
                                          int added, const double* xyz, const double* box, const double* inv,
                                          int npairs, const int* keys, double cutoff, int deviceList, int incremental,
                                          int* members, double* values, int* newPairs)
{
  auto& w = *static_cast<pp::Workspace*>(opaque);
  if (!w.onOwnDevice()) return pairPIPWrongDevice;
  const cudaStream_t baseStream = raspa_term_returns::shortRangeStream();
  w.bindStream(baseStream);
  auto& target = w.slot[slot];
  w.reserveOnStream(target.xyz, size_t(9) * n, baseStream);
  const bool updateCell = !w.geometry || !std::equal(w.savedBox.begin(), w.savedBox.end(), box);
  const bool local = base >= 0;
  if (deviceList == 3 && local && !incremental && n > 0)
  {
    w.reserveOnStream(target.energy, size_t(n)*n, baseStream);
    w.reserveOnStream(w.row, size_t(4)*n, baseStream);
    w.reserveOnStream(w.result, 4, baseStream);
    if (added >= 0) w.reserveOnStream(w.moved, 9, baseStream);
    if (members) w.reserveOnStream(w.members, n, baseStream);
    w.reserveOnStream(w.keys, n, baseStream);
    w.reserveOnStream(w.count, 1, baseStream);
    auto* finished=reinterpret_cast<unsigned int*>(w.count.p);
    double* patch=w.row.p+2*size_t(n);
    const unsigned paths=water==1 ? mbx_water_current_modes() : 0u;
    // The short-range stream remains the trimer/dispersion stream. Wait at the
    // collector, including before reading any dimer membership data on the host.
    // The evaluation graph already has a parallel dimer branch. Stage inputs
    // on its parent stream so they are visible before any graph node executes.
    auto* nodes=water==1 ? raspa_term_returns::reserveGraphNodes(raspa_term_returns::Pair,baseStream) : nullptr;
    // The reserved nodes are taken back where this evaluation does not complete (an error below is thrown): see
    // raspa_term_returns::cancelGraphNodes.
    struct NodeGuard {
        bool reserved;
        ~NodeGuard(){ if(reserved) raspa_term_returns::cancelGraphNodes(raspa_term_returns::Pair); }
    } graphNodes{nodes!=nullptr};
    const bool useSide = !nodes && (paths & WaterConcurrentPIP) != 0;
    cudaStream_t stream = baseStream;
    if (useSide) { w.prepareSide(baseStream); stream = w.side; }
    struct SideGuard {
        cudaStream_t stream;
        ~SideGuard(){ if(stream) cudaStreamSynchronize(stream); }
    } pending{useSide ? stream : nullptr};
    if (stream)
    {
      if (updateCell || added >= 0)
      {
        if (updateCell)
        {
          w.reserveOnStream(w.box, 9, baseStream);
          w.reserveOnStream(w.inv, 9, baseStream);
        }
        double* staged = w.ensureHostDoubles((updateCell ? 18 : 0) + (added >= 0 ? 9 : 0));
        w.ensureH2DEvent();
        // An upload that fails half-way leaves the copies before it on the stream, reading the staged host memory:
        // the stream is waited for before the error leaves (the side stream has the guard above; the stream of
        // the caller had none here, unlike the staging of the separate path below).
        struct H2DFailGuard {
          cudaStream_t s;
          ~H2DFailGuard() { if (s && cudaStreamSynchronize(s) != cudaSuccess) cudaGetLastError(); }
        } h2dGuard{useSide ? nullptr : stream};
        size_t off = 0;
        if (updateCell)
        {
          w.geometry = false;  // (not the saved cell until both halves are up, see raspa_pair_pip_evaluate)
          std::memcpy(staged, box, 9 * sizeof(double));
          std::memcpy(staged + 9, inv, 9 * sizeof(double));
          pp::checkCuda(cudaMemcpyAsync(w.box.p, staged, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                        "upload PIP box");
          pp::checkCuda(cudaMemcpyAsync(w.inv.p, staged + 9, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                        "upload PIP inverse box");
          std::copy_n(box, 9, w.savedBox.begin());
          w.geometry = true;
          off = 18;
        }
        if (added >= 0)
        {
          std::memcpy(staged + off, xyz, 9 * sizeof(double));
          pp::checkCuda(cudaMemcpyAsync(w.moved.p, staged + off, 9 * sizeof(double), cudaMemcpyHostToDevice, stream),
                        "upload moved PIP coordinates");
        }
        w.recordH2D(stream);
        h2dGuard.s = nullptr;
      }
    }
    else
    {
      if (updateCell)
      {
        w.geometry = false;  // (not the saved cell until both halves are up, see raspa_pair_pip_evaluate)
        w.box.upload(box, 9);
        w.inv.upload(inv, 9);
        std::copy_n(box, 9, w.savedBox.begin());
        w.geometry = true;
      }
      if (added >= 0) w.moved.upload(xyz, 9);
    }
    const int width=paths & WaterDimerWarps ? 4 : 32;
    if(width==4) ++w.spread;
    if(nodes) {
      nodes[0].set((n+width-1)/width,width,0,pp::patchIncidentPairs,n,removed,added,water,cutoff*cutoff,
                   w.slot[base].xyz.p,w.moved.p,w.box.p,w.inv.p,target.xyz.p,patch,w.keys.p,finished,
                   members ? w.members.p : nullptr);
      nodes[1].set(n,128,0,pp::commitDimerRows,n,prev,removed,added,w.slot[base].energy.p,patch,w.keys.p,
                   target.energy.p,w.row.p,w.result.p,finished);
    } else {
      pp::patchIncidentPairs<<<(n+width-1)/width,width,0,stream>>>(n,removed,added,water,cutoff*cutoff,
        w.slot[base].xyz.p,w.moved.p,w.box.p,w.inv.p,target.xyz.p,patch,w.keys.p,finished,
        members ? w.members.p : nullptr);
      pp::commitDimerRows<<<n,128,0,stream>>>(n,prev,removed,added,w.slot[base].energy.p,patch,w.keys.p,
        target.energy.p,w.row.p,w.result.p,finished);
    }
    pp::checkCuda(cudaGetLastError(),"launch changed dimer rows");
    if(useSide) {
        pp::checkCuda(cudaEventRecord(w.done,stream),"record pending dimer result");
        if(!raspa_term_returns::deferPair(w.done))
            pp::checkCuda(cudaStreamWaitEvent(baseStream,w.done,0),"join unbatched dimer");
        else ++w.forks;
    }
    double summary[4]{};
    pp::checkCuda(raspa_term_returns::read(raspa_term_returns::Pair,summary,w.result.p,4),"read dimer rows");
    graphNodes.reserved=false;
    pending.stream=nullptr;
    values[0]=summary[0]; values[1]=summary[1]; *newPairs=static_cast<int>(summary[2]);
    if (summary[3]!=0.0) return 2;
    if (members) pp::checkCuda(cudaMemcpy(members,w.members.p,n*sizeof(int),cudaMemcpyDeviceToHost),"check dimer row membership");
    return 0;
  }
  const bool uploadKeys = !(deviceList && local && added >= 0) && npairs > 0;
  const size_t xyzCount = !local ? size_t(9) * n : (added >= 0 ? size_t(9) : size_t(0));
  if (baseStream)
  {
    if (updateCell || xyzCount || uploadKeys)
    {
      if (updateCell)
      {
        w.reserveOnStream(w.box, 9, baseStream);
        w.reserveOnStream(w.inv, 9, baseStream);
      }
      if (local && added >= 0) w.reserveOnStream(w.moved, 9, baseStream);
      if (uploadKeys) w.reserveOnStream(w.keys, 2 * size_t(npairs), baseStream);
      double* staged = (updateCell || xyzCount) ? w.ensureHostDoubles((updateCell ? 18 : 0) + xyzCount) : nullptr;
      int* stagedKeys = uploadKeys ? w.ensureHostInts(2 * size_t(npairs)) : nullptr;
      w.ensureH2DEvent();
      struct H2DFailGuard {
        cudaStream_t s;
        ~H2DFailGuard() { if (s && cudaStreamSynchronize(s) != cudaSuccess) cudaGetLastError(); }
      } h2dGuard{baseStream};
      if (updateCell || xyzCount)
      {
        size_t off = 0;
        if (updateCell)
        {
          w.geometry = false;  // (not the saved cell until both halves are up, see raspa_pair_pip_evaluate)
          std::memcpy(staged, box, 9 * sizeof(double));
          std::memcpy(staged + 9, inv, 9 * sizeof(double));
          pp::checkCuda(cudaMemcpyAsync(w.box.p, staged, 9 * sizeof(double), cudaMemcpyHostToDevice, baseStream),
                        "upload PIP box");
          pp::checkCuda(cudaMemcpyAsync(w.inv.p, staged + 9, 9 * sizeof(double), cudaMemcpyHostToDevice, baseStream),
                        "upload PIP inverse box");
          std::copy_n(box, 9, w.savedBox.begin());
          w.geometry = true;
          off = 18;
        }
        if (!local)
        {
          std::memcpy(staged + off, xyz, xyzCount * sizeof(double));
          pp::checkCuda(cudaMemcpyAsync(target.xyz.p, staged + off, xyzCount * sizeof(double), cudaMemcpyHostToDevice,
                                        baseStream),
                        "upload PIP coordinates");
        }
        else if (added >= 0)
        {
          std::memcpy(staged + off, xyz, 9 * sizeof(double));
          pp::checkCuda(cudaMemcpyAsync(w.moved.p, staged + off, 9 * sizeof(double), cudaMemcpyHostToDevice, baseStream),
                        "upload moved PIP coordinates");
        }
      }
      if (uploadKeys)
      {
        std::memcpy(stagedKeys, keys, 2 * size_t(npairs) * sizeof(int));
        pp::checkCuda(cudaMemcpyAsync(w.keys.p, stagedKeys, 2 * size_t(npairs) * sizeof(int), cudaMemcpyHostToDevice,
                                      baseStream),
                      "upload PIP pair keys");
      }
      w.recordH2D(baseStream);
      h2dGuard.s = nullptr;
    }
  }
  else
  {
    if (updateCell)
    {
      w.geometry = false;  // (not the saved cell until both halves are up, see raspa_pair_pip_evaluate)
      w.box.upload(box, 9);
      w.inv.upload(inv, 9);
      std::copy_n(box, 9, w.savedBox.begin());
      w.geometry = true;
    }
    if (!local)
      target.xyz.upload(xyz, size_t(9) * n);
    else if (added >= 0)
      w.moved.upload(xyz, 9);
    if (uploadKeys) w.keys.upload(keys, 2 * size_t(npairs));
  }
  if (local)
  {
    pp::coordinates<<<(9 * n + 127) / 128, 128, 0, baseStream>>>(n, w.slot[base].xyz.p, w.moved.p, target.xyz.p,
                                                                 removed, added);
  }
  double* ledger = nullptr;
  const int* ids = nullptr;
  int stride = n;
  if (incremental)
  {
    if (!local)
    {
      if (n > INT_MAX - 128) return 1;
      w.stride = n + 128;
      w.nextId = n;
      w.reserveOnStream(w.epoch, size_t(w.stride) * w.stride, baseStream);
      pp::checkCuda(baseStream ? cudaMemsetAsync(w.epoch.p, 0, size_t(w.stride) * w.stride * sizeof(double), baseStream)
                               : cudaMemset(w.epoch.p, 0, size_t(w.stride) * w.stride * sizeof(double)),
                    "clear geometry epoch");
    }
    if (local && added >= 0 && w.nextId >= w.stride) return 1;
    int fresh = local && added >= 0 ? w.nextId++ : -1;
    w.reserveOnStream(w.geometryIds[slot], n, baseStream);
    pp::assignGeometryIds<<<(n + 127) / 128, 128, 0, baseStream>>>(
        n, removed, added, fresh, local ? w.geometryIds[base].p : nullptr, w.geometryIds[slot].p);
    ledger = w.epoch.p;
    stride = w.stride;
    ids = w.geometryIds[slot].p;
  }
  else
  {
    w.reserveOnStream(target.energy, size_t(n) * n, baseStream);
    ledger = target.energy.p;
    if (local)
      pp::copySurvivors<<<(size_t(n) * n + 127) / 128, 128, 0, baseStream>>>(n, prev, removed, added,
                                                                             w.slot[base].energy.p, ledger);
    else
      pp::checkCuda(baseStream ? cudaMemsetAsync(ledger, 0, size_t(n) * n * sizeof(double), baseStream)
                               : cudaMemset(ledger, 0, size_t(n) * n * sizeof(double)),
                    "clear dimer ledger");
  }
  *newPairs = npairs;
  if (deviceList && local && added >= 0)
  {
    w.reserveOnStream(w.count, 2, baseStream);
    pp::checkCuda(baseStream ? cudaMemsetAsync(w.count.p, 0, 2 * sizeof(int), baseStream)
                             : cudaMemset(w.count.p, 0, 2 * sizeof(int)),
                  "clear dimer count");
    if (members) w.reserveOnStream(w.members, n, baseStream);
    if (deviceList == 2)
    {
      w.reserveOnStream(w.keys, 2 * size_t(n), baseStream);
      pp::compactRow<<<(n + 127) / 128, 128, 0, baseStream>>>(n, added, cutoff * cutoff, target.xyz.p, w.box.p,
                                                              w.inv.p, w.keys.p, members ? w.members.p : nullptr,
                                                              w.count.p);
      pp::compactEnergies<<<(n + 63) / 64, 64, 0, baseStream>>>(n, water, w.count.p, w.keys.p, target.xyz.p, w.box.p,
                                                                w.inv.p, ids, stride, ledger);
    }
    else
      pp::evaluateRow<<<(n + 63) / 64, 64, 0, baseStream>>>(n, added, water, cutoff * cutoff, target.xyz.p, w.box.p,
                                                            w.inv.p, ids, stride, ledger,
                                                            members ? w.members.p : nullptr, w.count.p);
  }
  else if (npairs)
  {
    pp::evaluateKeys<<<(npairs + 63) / 64, 64, 0, baseStream>>>(water, npairs, w.keys.p, target.xyz.p, w.box.p,
                                                                w.inv.p, ids, stride, ledger);
  }
  w.reserveOnStream(w.result, 4, baseStream);
  if (incremental && local)
  {
    pp::incident<<<1, 128, 0, baseStream>>>(n, removed, w.geometryIds[base].p, prev, added, ids, stride, ledger,
                                            w.result.p);
  }
  else
  {
    w.reserveOnStream(w.row, size_t(n) * 2, baseStream);
    if (incremental)
      pp::initialRows<<<n, 128, 0, baseStream>>>(n, stride, ledger, w.row.p);
    else
      pp::rowSums<<<n, 128, 0, baseStream>>>(n, ledger, w.row.p);
    pp::result<<<1, 1, 0, baseStream>>>(n, w.row.p, w.result.p);
  }
  pp::checkCuda(cudaGetLastError(), "evaluate local dimer route");
  int counts[2]{};
  const bool needCounts=deviceList && local && added>=0;
  pp::checkCuda(raspa_term_returns::read(raspa_term_returns::Pair,values,w.result.p,incremental&&local ? 4 : 2,
                                        needCounts ? counts : nullptr,needCounts ? w.count.p : nullptr),"read dimer summary");
  if (needCounts)
  {
    *newPairs = counts[0];
    if (counts[1]) return 2;
    if (members)
      pp::checkCuda(cudaMemcpy(members, w.members.p, n * sizeof(int), cudaMemcpyDeviceToHost),
                    "verify local dimer membership");
  }
  return 0;
}
