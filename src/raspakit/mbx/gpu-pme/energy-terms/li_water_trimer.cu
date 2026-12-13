// Energy-only companion for the MB-nrg H2O/H2O/Li+ polynomial.
// Coordinates are canonical and already imaged as an MBX trimer. Distances are in A.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <new>
#include <vector>

#include "li_water_trimer_model.cuh"

namespace {
__global__ void evaluate(std::size_t count, const double* a, const double* b,
                         const double* li, double* energies)
{
    const std::size_t i = static_cast<std::size_t>(blockDim.x) * blockIdx.x + threadIdx.x;
    if (i < count)
        energies[i] = li_water_trimer_model::energy(a + 9*i, b + 9*i, li + 3*i);
}

struct Workspace {
    double* deviceData = nullptr;
    std::size_t capacity = 0;
    int device = -1;
    std::vector<double> hostEnergies;

    ~Workspace() {
        if (deviceData) {
            int previous = -1;
            const bool changed = device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != device;
            if (changed) cudaSetDevice(device);
            cudaFree(deviceData);
            if (changed) cudaSetDevice(previous);
        }
    }

    bool reserve(std::size_t count, int active) {
        if (count <= capacity) return true;
        hostEnergies.resize(count);
        double* fresh = nullptr;
        if (cudaMalloc(reinterpret_cast<void**>(&fresh), 22 * count * sizeof(double)) != cudaSuccess) {
            cudaGetLastError();
            return false;
        }
        if (deviceData) cudaFree(deviceData);
        deviceData = fresh;
        capacity = count;
        device = active;
        return true;
    }
};
}

// Input water arrays contain one O,H,H record per trimer. Output is summed in
// MBX list order. Nonzero status leaves output unchanged and clears sticky CUDA errors.
extern "C" int raspa_li_water_trimer_batch(std::size_t count, const double* waterA,
                                           const double* waterB, const double* lithium,
                                           double* energy) noexcept
{
    if (!energy) return 1;
    if (count == 0) {
        *energy = 0.0;
        return 0;
    }
    constexpr unsigned block = 64;
    if (!waterA || !waterB || !lithium ||
        count > std::numeric_limits<std::size_t>::max() / (22 * sizeof(double)) ||
        (count - 1) / block >= std::numeric_limits<int>::max()) return 1;
    const auto fail = [](int code) {
        cudaGetLastError();
        return code;
    };
    int active = -1;
    if (cudaGetDevice(&active) != cudaSuccess) return fail(2);
    // One workspace per CUDA device used by this host thread so device switches succeed cleanly.
    thread_local std::map<int, Workspace> workspaces;
    Workspace* workspace = nullptr;
    try {
        workspace = &workspaces[active];
        if (!workspace->reserve(count, active)) return 2;
    } catch (const std::bad_alloc&) {
        return 2;
    }
    double* a = workspace->deviceData;
    double* b = a + 9 * count;
    double* li = b + 9 * count;
    double* values = li + 3 * count;
    if (cudaMemcpy(a, waterA, 9*count*sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(b, waterB, 9*count*sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(li, lithium, 3*count*sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) return fail(3);
    evaluate<<<static_cast<unsigned>(1 + (count-1)/block), block>>>(count, a, b, li, values);
    if (cudaGetLastError() != cudaSuccess ||
        cudaMemcpy(workspace->hostEnergies.data(), values, count*sizeof(double),
                   cudaMemcpyDeviceToHost) != cudaSuccess) return fail(4);
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i) sum += workspace->hostEnergies[i];
    *energy = sum;
    return 0;
}
