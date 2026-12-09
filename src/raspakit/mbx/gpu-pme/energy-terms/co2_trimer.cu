// Energy-only GPU evaluation on native MBX-imaged CO2 trimers.
#include <cuda_runtime.h>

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
