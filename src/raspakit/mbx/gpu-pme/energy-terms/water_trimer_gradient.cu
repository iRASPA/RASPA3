#include "water_trimer_gradient.h"

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <new>

namespace {
// Give the private copy of the model internal linkage when this file is built
// into the same companion as the Monte Carlo water trimer implementation.
#include "water_trimer_model.cuh"

namespace model = water_trimer_model;
namespace program = water_trimer_program;
constexpr int cartesian = 27;
constexpr int values_per_slot = 32;  // lane 0 holds energy, lanes 1..27 its Cartesian derivatives
constexpr int outputs = cartesian + 1;
constexpr int threads = 256;

__device__ double directional_distance(const double* xyz, int first, int second, int component,
                                       double distance) {
    const int atom = component / 3;
    if (atom != first && atom != second) return 0.0;
    const int axis = component % 3;
    const double delta = xyz[3*first + axis] - xyz[3*second + axis];
    return (atom == first ? delta : -delta) / distance;
}

__device__ double switch_slope(double r) {
    if (r <= model::r3i || r >= model::r3f) return 0.0;
    constexpr double frequency = 3.14159265358979323846 / (model::r3f - model::r3i);
    return -0.5 * frequency * sin((r - model::r3i) * frequency);
}

// Propagate the 27 tangent vectors through the exact operation graph of the
// native MB-pol energy polynomial. The native cutoff and its derivative enter
// once, via the product rule at the root. All arithmetic is FP64.
__global__ void water_trimer_cartesian(const double* xyz, double* slots, double* result, bool with_virial) {
    const int stride = with_virial ? outputs + 9 : outputs;
    xyz += blockIdx.x * cartesian;
    slots += static_cast<std::size_t>(blockIdx.x) * program::slots * values_per_slot;
    result += blockIdx.x * stride;
    __shared__ double oo[3], switches[3], switching;
    __shared__ double variables[36], distances[36];
    if (threadIdx.x == 0) {
        oo[0] = model::distance(xyz, xyz + 9);
        oo[1] = model::distance(xyz, xyz + 18);
        oo[2] = model::distance(xyz + 9, xyz + 18);
        for (int i = 0; i < 3; ++i) switches[i] = model::switched(oo[i]);
        switching = switches[0]*switches[1] + switches[0]*switches[2] + switches[1]*switches[2];
    }
    __syncthreads();
    if (switching == 0.0) {
        if (threadIdx.x < stride) result[threadIdx.x] = 0.0;
        return;
    }
    if (threadIdx.x < 36) {
        const int i = threadIdx.x;
        const auto p = model::gradient_pairs[i];
        distances[i] = model::distance(xyz + 3*p.first, xyz + 3*p.second);
        variables[i] = exp(-p.decay*(distances[i] - p.reference));
    }
    __syncthreads();
    for (int offset = threadIdx.x; offset < (36 + 1163)*values_per_slot; offset += blockDim.x) {
        const int i = offset / values_per_slot, lane = offset % values_per_slot;
        if (lane >= outputs) continue;
        if (i >= 36) {
            slots[offset] = lane == 0 ? model::coeffs[i - 36] : 0.0;
        } else if (lane == 0) {
            slots[offset] = variables[i];
        } else {
            const auto p = model::gradient_pairs[i];
            slots[offset] = -p.decay * variables[i] *
                directional_distance(xyz, p.first, p.second, lane - 1, distances[i]);
        }
    }
    __syncthreads();
    for (int level = 0; level < program::levels; ++level) {
        const int begin = program::offsets[level], end = program::offsets[level + 1];
        const int lane = threadIdx.x % values_per_slot;
        if (lane < outputs) {
            for (int i = begin + threadIdx.x/values_per_slot; i < end; i += blockDim.x/values_per_slot) {
                const ushort4 op = program::ops[i];
                const double* left = slots + op.x*values_per_slot;
                const double* right = slots + op.y*values_per_slot;
                double value;
                if (!op.w) value = left[lane] + right[lane];
                else if (lane == 0) value = left[0] * right[0];
                else value = left[lane]*right[0] + left[0]*right[lane];
                slots[op.z*values_per_slot + lane] = value;
            }
        }
        __syncthreads();  // the generated schedule reuses slots only across completed dependency levels
    }
    const double* polynomial = slots + program::output*values_per_slot;
    if (threadIdx.x == 0) result[0] = switching * polynomial[0];
    else if (threadIdx.x < outputs) {
        const int c = threadIdx.x - 1;
        const double d_ab = switch_slope(oo[0]) * directional_distance(xyz, 0, 3, c, oo[0]);
        const double d_ac = switch_slope(oo[1]) * directional_distance(xyz, 0, 6, c, oo[1]);
        const double d_bc = switch_slope(oo[2]) * directional_distance(xyz, 3, 6, c, oo[2]);
        const double ds = (switches[1]+switches[2])*d_ab + (switches[0]+switches[2])*d_ac
                        + (switches[0]+switches[1])*d_bc;
        result[threadIdx.x] = switching*polynomial[threadIdx.x] + ds*polynomial[0];
    }
    if (with_virial) {
        __syncthreads();
        if (threadIdx.x < 9) {
            const int row = threadIdx.x / 3, col = threadIdx.x % 3;
            const int a = row < col ? row : col, b = row < col ? col : row;
            double value = 0.0;
            for (int atom = 0; atom < 9; ++atom)
                value -= xyz[3 * atom + a] * result[1 + 3 * atom + b];
            result[outputs + threadIdx.x] = value;
        }
    }
}
}

extern "C" int raspa_gpu_water_trimer_energy_gradient(const double* xyz, double* energy, double* gradient) {
    if (!xyz || !energy || !gradient ||
        !std::all_of(xyz, xyz + cartesian, [](double v) { return std::isfinite(v); })) return 1;
    double* storage = nullptr;
    constexpr std::size_t count = program::slots * values_per_slot + cartesian + outputs;
    if (cudaMalloc(&storage, count * sizeof(double)) != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    double* device_xyz = storage + program::slots * values_per_slot;
    double* device_result = device_xyz + cartesian;
    double host_result[outputs];
    cudaError_t status = cudaMemcpy(device_xyz, xyz, cartesian*sizeof(double), cudaMemcpyHostToDevice);
    if (status == cudaSuccess) {
        water_trimer_cartesian<<<1, threads>>>(device_xyz, storage, device_result, false);
        status = cudaGetLastError();
    }
    if (status == cudaSuccess)
        status = cudaMemcpy(host_result, device_result, sizeof(host_result), cudaMemcpyDeviceToHost);
    const cudaError_t released = cudaFree(storage);
    if (status != cudaSuccess || released != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    if (!std::all_of(host_result, host_result + outputs, [](double v) { return std::isfinite(v); })) return 3;
    *energy = host_result[0];
    std::copy(host_result + 1, host_result + outputs, gradient);
    return 0;
}
namespace {
constexpr std::size_t slots_per_trimer = program::slots * values_per_slot;
constexpr unsigned int fields = outputs + 9;
constexpr std::size_t bytes_per_trimer = (slots_per_trimer + cartesian + fields) * sizeof(double);
struct TrimerWorkspace {
    unsigned int capacity;
    int device;
    double* storage;
    bool pooled;
};
struct CachedTrimerWorkspace {
    TrimerWorkspace state{0, -1, nullptr, true};
    bool in_use = false;
    bool capped = false;
    void releaseStorage() {
        if (!state.storage) return;
        int previous = -1;
        const bool changed = state.device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != state.device;
        if (changed) cudaSetDevice(state.device);
        cudaFree(state.storage);
        if (changed) cudaSetDevice(previous);
        state.storage = nullptr;
        state.capacity = 0;
        state.device = -1;
        capped = false;
    }
    ~CachedTrimerWorkspace() { releaseStorage(); }
};
thread_local CachedTrimerWorkspace cached_workspace;
}

extern "C" int raspa_gpu_water_trimer_workspace_create(unsigned int requested, unsigned int* capacity, void** workspace) {
    if (!capacity || !workspace) return 1;
    *capacity = 0;
    *workspace = nullptr;
    int device = -1;
    if (cudaGetDevice(&device) != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    if (!requested) return 0;
    constexpr std::size_t workspace_limit = 1536 * 1024 * 1024;
    if (!cached_workspace.in_use) {
        if (cached_workspace.state.storage && cached_workspace.state.device == device &&
            (cached_workspace.state.capacity >= requested || cached_workspace.capped)) {
            cached_workspace.in_use = true;
            *capacity = cached_workspace.state.capacity;
            *workspace = &cached_workspace.state;
            return 0;
        }
        // Release an undersized or wrong-device pooled buffer before checking free memory.
        cached_workspace.releaseStorage();
        std::size_t free_bytes = 0, total_bytes = 0;
        if (cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess) {
            cudaGetLastError();
            return 2;
        }
        const std::size_t budget = std::min(workspace_limit, free_bytes / 2);
        const std::size_t max_count = budget / bytes_per_trimer;
        const auto count = static_cast<unsigned int>(std::min<std::size_t>(requested, max_count));
        if (!count) return 2;
        if (cudaMalloc(&cached_workspace.state.storage, count * bytes_per_trimer) != cudaSuccess) {
            cudaGetLastError();
            cached_workspace.state.storage = nullptr;
            return 2;
        }
        cached_workspace.state.capacity = count;
        cached_workspace.state.device = device;
        cached_workspace.state.pooled = true;
        cached_workspace.capped = count < requested;
        cached_workspace.in_use = true;
        *capacity = count;
        *workspace = &cached_workspace.state;
        return 0;
    }
    std::size_t free_bytes = 0, total_bytes = 0;
    if (cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    const std::size_t budget = std::min(workspace_limit, free_bytes / 2);
    const auto count = static_cast<unsigned int>(std::min<std::size_t>(requested, budget / bytes_per_trimer));
    if (!count) return 2;
    auto* state = new (std::nothrow) TrimerWorkspace{count, device, nullptr, false};
    if (!state) return 2;
    if (cudaMalloc(&state->storage, count * bytes_per_trimer) != cudaSuccess) {
        cudaGetLastError();
        delete state;
        return 2;
    }
    *capacity = count;
    *workspace = state;
    return 0;
}

extern "C" int raspa_gpu_water_trimer_workspace_eval(void* workspace, unsigned int count,
                                                     const double* xyz, double* result) {
    auto* state = static_cast<TrimerWorkspace*>(workspace);
    if (!state || !xyz || !result || !count || count > state->capacity) return 1;
    // Input coordinates and returned totals are checked by the engine on the same evaluation.
    double* device_xyz = state->storage + state->capacity * slots_per_trimer;
    double* device_result = device_xyz + state->capacity * cartesian;
    cudaError_t status = cudaMemcpy(device_xyz, xyz, count * cartesian * sizeof(double), cudaMemcpyHostToDevice);
    if (status == cudaSuccess) {
        water_trimer_cartesian<<<count, threads>>>(device_xyz, state->storage, device_result, true);
        status = cudaGetLastError();
    }
    if (status == cudaSuccess)
        status = cudaMemcpy(result, device_result, count * fields * sizeof(double), cudaMemcpyDeviceToHost);
    if (status != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    return 0;
}

extern "C" void raspa_gpu_water_trimer_workspace_release(void* workspace) {
    auto* state = static_cast<TrimerWorkspace*>(workspace);
    if (!state) return;
    if (state->pooled) {
        cached_workspace.in_use = false;
        return;
    }
    int previous = -1;
    const bool changed = state->device >= 0 && cudaGetDevice(&previous) == cudaSuccess && previous != state->device;
    if (changed) cudaSetDevice(state->device);
    cudaFree(state->storage);
    if (changed) cudaSetDevice(previous);
    delete state;
}
