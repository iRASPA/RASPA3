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
  Slot slot[4];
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
__device__ double dimerValue(int i, int j, int species, const double* xyz, const double* cell, const double* inv)
{
  const double *a = xyz + size_t(i) * 9, *b = xyz + size_t(j) * 9;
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
  return species ? device_water::dimer(a, second) : device_co2::dimer(a, second);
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
// checks the single-image condition using the three reciprocal plane spacings.
__device__ bool inRange(int i, int j, const double* xyz, const double* cell, const double* inv, double r2, int* count)
{
  double d[3], image[3];
  for (int c = 0; c < 3; ++c) d[c] = xyz[9 * j + c] - xyz[9 * i + c];
  for (int c = 0; c < 3; ++c) image[c] = floor(inv[c] * d[0] + inv[c + 3] * d[1] + inv[c + 6] * d[2] + 0.5);
  for (int c = 0; c < 3; ++c) d[c] -= cell[c] * image[0] + cell[c + 3] * image[1] + cell[c + 6] * image[2];
  double r = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  double scale = r2;
  for (int c = 0; c < 9; c++) scale += cell[c] * cell[c];
  if (fabs(r - r2) <= 256 * 2.2204460492503131e-16 * scale) atomicExch(count + 1, 1);
  return r < r2;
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

}  // namespace pp
extern "C" void* raspa_pair_pip_create() { return new (std::nothrow) pp::Workspace; }
extern "C" void raspa_pair_pip_destroy(void* p) { delete static_cast<pp::Workspace*>(p); }
extern "C" int raspa_pair_pip_evaluate(void* opaque, int water, int slot, int base, int n, int prev, int removed,
                                       int added, const double* xyz, const double* box, const double* inv, int npairs,
                                       const int* keys, double* values)
{
  auto& w = *static_cast<pp::Workspace*>(opaque);
  auto& target = w.slot[slot];
  target.xyz.reserve(9 * size_t(n));
  target.energy.reserve(size_t(n) * n);
  if (!w.geometry || !std::equal(w.savedBox.begin(), w.savedBox.end(), box))
  {
    w.box.upload(box, 9);
    w.inv.upload(inv, 9);
    std::copy_n(box, 9, w.savedBox.begin());
    w.geometry = true;
  }
  if (base < 0)
  {
    target.xyz.upload(xyz, 9 * size_t(n));
    pp::checkCuda(cudaMemset(target.energy.p, 0, size_t(n) * n * sizeof(double)), "clear PIP pair ledger");
  }
  else
  {
    if (added >= 0) w.moved.upload(xyz, 9);
    pp::coordinates<<<(9 * n + 127) / 128, 128>>>(n, w.slot[base].xyz.p, w.moved.p, target.xyz.p, removed, added);
    pp::copySurvivors<<<(size_t(n) * n + 127) / 128, 128>>>(n, prev, removed, added, w.slot[base].energy.p,
                                                            target.energy.p);
  }
  if (npairs)
  {
    w.keys.upload(keys, 2 * size_t(npairs));
    pp::rawEnergies<<<(npairs + 63) / 64, 64>>>(n, water, npairs, w.keys.p, target.xyz.p, w.box.p, w.inv.p,
                                                target.energy.p);
  }
  w.row.reserve(2 * size_t(n));
  w.result.reserve(2);
  pp::rowSums<<<n, 128>>>(n, target.energy.p, w.row.p);
  pp::result<<<1, 1>>>(n, w.row.p, w.result.p);
  pp::checkCuda(cudaGetLastError(), "launch PIP pair ledger");
  pp::checkCuda(cudaMemcpy(values, w.result.p, 2 * sizeof(double), cudaMemcpyDeviceToHost),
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
  auto& target = w.slot[slot];
  target.xyz.reserve(size_t(9) * n);
  if (!w.geometry || !std::equal(w.savedBox.begin(), w.savedBox.end(), box))
  {
    w.box.upload(box, 9);
    w.inv.upload(inv, 9);
    std::copy_n(box, 9, w.savedBox.begin());
    w.geometry = true;
  }
  const bool local = base >= 0;
  if (!local)
    target.xyz.upload(xyz, size_t(9) * n);
  else
  {
    if (added >= 0) w.moved.upload(xyz, 9);
    pp::coordinates<<<(9 * n + 127) / 128, 128>>>(n, w.slot[base].xyz.p, w.moved.p, target.xyz.p, removed, added);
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
      w.epoch.reserve(size_t(w.stride) * w.stride);
      pp::checkCuda(cudaMemset(w.epoch.p, 0, size_t(w.stride) * w.stride * sizeof(double)), "clear geometry epoch");
    }
    if (local && added >= 0 && w.nextId >= w.stride) return 1;
    int fresh = local && added >= 0 ? w.nextId++ : -1;
    w.geometryIds[slot].reserve(n);
    pp::assignGeometryIds<<<(n + 127) / 128, 128>>>(n, removed, added, fresh, local ? w.geometryIds[base].p : nullptr,
                                                    w.geometryIds[slot].p);
    ledger = w.epoch.p;
    stride = w.stride;
    ids = w.geometryIds[slot].p;
  }
  else
  {
    target.energy.reserve(size_t(n) * n);
    ledger = target.energy.p;
    if (local)
      pp::copySurvivors<<<(size_t(n) * n + 127) / 128, 128>>>(n, prev, removed, added, w.slot[base].energy.p, ledger);
    else
      pp::checkCuda(cudaMemset(ledger, 0, size_t(n) * n * sizeof(double)), "clear dimer ledger");
  }
  *newPairs = npairs;
  if (deviceList && local && added >= 0)
  {
    w.count.reserve(2);
    pp::checkCuda(cudaMemset(w.count.p, 0, 2 * sizeof(int)), "clear dimer count");
    if (members) w.members.reserve(n);
    if (deviceList == 2)
    {
      w.keys.reserve(2 * size_t(n));
      pp::compactRow<<<(n + 127) / 128, 128>>>(n, added, cutoff * cutoff, target.xyz.p, w.box.p, w.inv.p, w.keys.p,
                                               members ? w.members.p : nullptr, w.count.p);
      pp::compactEnergies<<<(n + 63) / 64, 64>>>(n, water, w.count.p, w.keys.p, target.xyz.p, w.box.p, w.inv.p, ids,
                                                 stride, ledger);
    }
    else
      pp::evaluateRow<<<(n + 63) / 64, 64>>>(n, added, water, cutoff * cutoff, target.xyz.p, w.box.p, w.inv.p, ids,
                                             stride, ledger, members ? w.members.p : nullptr, w.count.p);
  }
  else if (npairs)
  {
    w.keys.upload(keys, 2 * size_t(npairs));
    pp::evaluateKeys<<<(npairs + 63) / 64, 64>>>(water, npairs, w.keys.p, target.xyz.p, w.box.p, w.inv.p, ids, stride,
                                                 ledger);
  }
  w.result.reserve(4);
  if (incremental && local)
  {
    pp::incident<<<1, 128>>>(n, removed, w.geometryIds[base].p, prev, added, ids, stride, ledger, w.result.p);
  }
  else
  {
    w.row.reserve(size_t(n) * 2);
    if (incremental)
      pp::initialRows<<<n, 128>>>(n, stride, ledger, w.row.p);
    else
      pp::rowSums<<<n, 128>>>(n, ledger, w.row.p);
    pp::result<<<1, 1>>>(n, w.row.p, w.result.p);
  }
  pp::checkCuda(cudaGetLastError(), "evaluate local dimer route");
  pp::checkCuda(cudaMemcpy(values, w.result.p, (incremental && local ? 4 : 2) * sizeof(double), cudaMemcpyDeviceToHost),
                "read dimer reduction");
  if (deviceList && local && added >= 0)
  {
    int counts[2]{};
    pp::checkCuda(cudaMemcpy(counts, w.count.p, sizeof(counts), cudaMemcpyDeviceToHost), "read local dimer count");
    *newPairs = counts[0];
    if (counts[1]) return 2;
    if (members)
      pp::checkCuda(cudaMemcpy(members, w.members.p, n * sizeof(int), cudaMemcpyDeviceToHost),
                    "verify local dimer membership");
  }
  return 0;
}
