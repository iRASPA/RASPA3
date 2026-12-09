#include <algorithm>
#include <array>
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
  Buffer<int> keys;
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
__global__ void rawEnergies(int n, int species, int npairs, const int* keys, const double* xyz, const double* cell,
                            const double* inv, double* energies)
{
  const int k = blockDim.x * blockIdx.x + threadIdx.x;
  if (k >= npairs) return;
  const int i = keys[2 * k], j = keys[2 * k + 1];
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
  const double en = species ? device_water::dimer(a, second) : device_co2::dimer(a, second);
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
