#include "water_trimer_gradient.h"

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <new>
#include <vector>

namespace {
// Give the private copy of the model internal linkage when this file is built
// into the same companion as the Monte Carlo water trimer implementation.
#define RASPA_TRIMER_REVERSE_AD 1
#include "water_trimer_model.cuh"

namespace model = water_trimer_model;
namespace program = water_trimer_program;
constexpr int cartesian = 27;
constexpr int outputs = cartesian + 1;
constexpr int threads = 128;

__device__ __forceinline__ double read_fwd(unsigned short orig_slot, const double* work, const double* coeffs) {
    if (orig_slot < program::rev_nvars) return work[orig_slot];
    if (orig_slot < program::rev_nvars + program::rev_ncoeff) return __ldg(coeffs + (orig_slot - program::rev_nvars));
    return work[orig_slot - program::rev_ncoeff];
}

__global__ void copy_coeffs(double* dst) {
    for (int i = threadIdx.x; i < program::rev_ncoeff; i += blockDim.x) {
        dst[i] = model::coeffs[i];
    }
}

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

// Shared-memory reverse-mode automatic differentiation over the exact MB-pol
// polynomial DAG. Forward computes scalar values (saving only intermediate
// operands of non-constant multiplies); reverse gathers scalar adjoints per
// target slot (race-free, zero atomics, deterministic FP64) reusing the
// compact forward slot array, then contracts into 27 Cartesian derivatives.
// Supports three memory tiers: both work+saved in smem (sm_80/89/90), work in
// smem with global saved, or both in global scratch (<= sm_6x 48 KB limit).
__global__ void water_trimer_cartesian(const double* xyz, double* global_scratch, const double* coeffs,
                                       double* result, bool with_virial, bool work_in_smem, bool saved_in_smem) {
    const int stride = with_virial ? outputs + 9 : outputs;
    xyz += static_cast<std::size_t>(blockIdx.x) * cartesian;
    result += static_cast<std::size_t>(blockIdx.x) * stride;
    extern __shared__ double smem[];
    double* work = work_in_smem
        ? smem
        : (global_scratch +
           static_cast<std::size_t>(blockIdx.x) * (program::rev_work_slots + program::rev_saved_slots));
    double* saved = saved_in_smem
        ? (smem + program::rev_work_slots)
        : (work_in_smem
               ? (global_scratch + static_cast<std::size_t>(blockIdx.x) * program::rev_saved_slots)
               : (work + program::rev_work_slots));
    __shared__ double oo[3], switches[3], switching, poly_val;
    __shared__ double variables[36], distances[36], dpoly_dr[36];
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
        const double v = exp(-p.decay*(distances[i] - p.reference));
        variables[i] = v;
        work[i] = v;
    }
    __syncthreads();
    for (int level = 0; level < program::levels; ++level) {
        const int begin = program::offsets[level], end = program::offsets[level + 1];
        for (int i = begin + threadIdx.x; i < end; i += blockDim.x) {
            const ushort4 op = program::ops[i];
            const double l = read_fwd(op.x, work, coeffs);
            const double r = read_fwd(op.y, work, coeffs);
            const double v = op.w ? (l * r) : (l + r);
            work[op.z - program::rev_ncoeff] = v;
            const unsigned short s = program::rev_save_slot[i];
            if (s != 0xFFFFu) saved[s] = v;
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        poly_val = read_fwd(static_cast<unsigned short>(program::output), work, coeffs);
    }
    __syncthreads();
    // Reuse work[] as adjoint storage: reverse live intervals mirror forward
    // slot lifetimes, so clearing each completed level's outputs keeps slots clean.
    for (int i = threadIdx.x; i < program::rev_work_slots; i += blockDim.x) {
        work[i] = 0.0;
    }
    __syncthreads();
    if (threadIdx.x == 0 && program::rev_output != 0xFFFF) {
        work[program::rev_output] = 1.0;
    }
    __syncthreads();
    for (int step = 0; step < program::levels; ++step) {
        const int level = program::levels - 1 - step;
        const int n_begin = program::rev_level_offsets[step];
        const int n_end = program::rev_level_offsets[step + 1];
        for (int m = n_begin + threadIdx.x; m < n_end; m += blockDim.x) {
            const int target = program::rev_targets[m];
            const int e_begin = program::rev_edge_offsets[m];
            const int e_end = program::rev_edge_offsets[m + 1];
            double acc = work[target];
            for (int e = e_begin; e < e_end; ++e) {
                const ushort2 edge = program::rev_edges[e];
                const double dz = work[edge.x];
                if (edge.y == 0xFFFFu) {
                    acc += dz;
                } else if (edge.y < program::rev_nvars) {
                    acc += dz * variables[edge.y];
                } else if (edge.y < program::rev_nvars + program::rev_ncoeff) {
                    acc += dz * __ldg(coeffs + (edge.y - program::rev_nvars));
                } else {
                    acc += dz * saved[edge.y - (program::rev_nvars + program::rev_ncoeff)];
                }
            }
            work[target] = acc;
        }
        __syncthreads();
        const int f_begin = program::offsets[level];
        const int f_end = program::offsets[level + 1];
        for (int i = f_begin + threadIdx.x; i < f_end; i += blockDim.x) {
            work[program::ops[i].z - program::rev_ncoeff] = 0.0;
        }
        __syncthreads();
    }
    if (threadIdx.x < 36) {
        const auto p = model::gradient_pairs[threadIdx.x];
        dpoly_dr[threadIdx.x] = -p.decay * variables[threadIdx.x] * work[threadIdx.x];
    }
    __syncthreads();
    if (threadIdx.x == 0) {
        result[0] = switching * poly_val;
    } else if (threadIdx.x < outputs) {
        const int c = threadIdx.x - 1;
        const int atom = c / 3;
        const int axis = c % 3;
        double dpoly = 0.0;
        for (int i = 0; i < 36; ++i) {
            const auto p = model::gradient_pairs[i];
            if (atom == p.first || atom == p.second) {
                const double delta = xyz[3 * p.first + axis] - xyz[3 * p.second + axis];
                const double dr = (atom == p.first ? delta : -delta) / distances[i];
                dpoly += dpoly_dr[i] * dr;
            }
        }
        const double d_ab = switch_slope(oo[0]) * directional_distance(xyz, 0, 3, c, oo[0]);
        const double d_ac = switch_slope(oo[1]) * directional_distance(xyz, 0, 6, c, oo[1]);
        const double d_bc = switch_slope(oo[2]) * directional_distance(xyz, 3, 6, c, oo[2]);
        const double ds = (switches[1]+switches[2])*d_ab + (switches[0]+switches[2])*d_ac
                        + (switches[0]+switches[1])*d_bc;
        result[threadIdx.x] = switching*dpoly + ds*poly_val;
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

struct KernelConfig {
    int device = -1;
    unsigned int smem_bytes = 0;
    std::size_t scratch_stride = 0;
    bool work_in_smem = false;
    bool saved_in_smem = false;
    const double* coeffs = nullptr;
};
struct CachedKernelConfig {
    struct Entry {
        KernelConfig cfg{};
        double* owned_coeffs = nullptr;
    };
    std::vector<Entry> entries;
    ~CachedKernelConfig() {
        int previous = -1;
        const bool has_prev = cudaGetDevice(&previous) == cudaSuccess;
        int current = previous;
        for (auto& e : entries) {
            if (!e.owned_coeffs) continue;
            // Track the device actually current, not only the one at entry.
            if (e.cfg.device >= 0 && e.cfg.device != current && cudaSetDevice(e.cfg.device) == cudaSuccess)
                current = e.cfg.device;
            cudaFree(e.owned_coeffs);
            e.owned_coeffs = nullptr;
        }
        if (has_prev && current != previous) cudaSetDevice(previous);
        cudaGetLastError();
    }
};
thread_local CachedKernelConfig cached_kernel_config;

bool configure_kernel(int device, KernelConfig& out) {
    for (const auto& e : cached_kernel_config.entries) {
        if (e.cfg.device == device && e.owned_coeffs != nullptr) {
            out = e.cfg;
            return true;
        }
    }
    int default_max = 0, optin_max = 0;
    if (cudaDeviceGetAttribute(&default_max, cudaDevAttrMaxSharedMemoryPerBlock, device) != cudaSuccess ||
        cudaDeviceGetAttribute(&optin_max, cudaDevAttrMaxSharedMemoryPerBlockOptin, device) != cudaSuccess) {
        cudaGetLastError();
        return false;
    }
    constexpr std::size_t static_overhead = 2048;
    const std::size_t work_bytes = static_cast<std::size_t>(program::rev_work_slots) * sizeof(double);
    const std::size_t full_bytes =
        static_cast<std::size_t>(program::rev_work_slots + program::rev_saved_slots) * sizeof(double);
    double* device_coeffs = nullptr;
    if (cudaMalloc(&device_coeffs, static_cast<std::size_t>(program::rev_ncoeff) * sizeof(double)) != cudaSuccess) {
        cudaGetLastError();
        return false;
    }
    copy_coeffs<<<1, threads>>>(device_coeffs);
    if (cudaGetLastError() != cudaSuccess) {
        cudaGetLastError();
        cudaFree(device_coeffs);
        return false;
    }
    KernelConfig next{};
    next.device = device;
    next.coeffs = device_coeffs;
    if (full_bytes + static_overhead <= static_cast<std::size_t>(default_max)) {
        next.smem_bytes = static_cast<unsigned int>(full_bytes);
        next.scratch_stride = 0;
        next.work_in_smem = true;
        next.saved_in_smem = true;
    } else if (full_bytes + static_overhead <= static_cast<std::size_t>(optin_max)) {
        if (cudaFuncSetAttribute(water_trimer_cartesian, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                 static_cast<int>(full_bytes)) != cudaSuccess) {
            cudaGetLastError();
            cudaFree(device_coeffs);
            return false;
        }
        next.smem_bytes = static_cast<unsigned int>(full_bytes);
        next.scratch_stride = 0;
        next.work_in_smem = true;
        next.saved_in_smem = true;
    } else if (work_bytes + static_overhead <= static_cast<std::size_t>(optin_max)) {
        if (work_bytes + static_overhead > static_cast<std::size_t>(default_max) &&
            cudaFuncSetAttribute(water_trimer_cartesian, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                 static_cast<int>(work_bytes)) != cudaSuccess) {
            cudaGetLastError();
            cudaFree(device_coeffs);
            return false;
        }
        next.smem_bytes = static_cast<unsigned int>(work_bytes);
        next.scratch_stride = static_cast<std::size_t>(program::rev_saved_slots);
        next.work_in_smem = true;
        next.saved_in_smem = false;
    } else {
        // <= sm_6x 48 KB shared-memory fallback: keep work+saved in global scratch (~78 KB/trimer).
        next.smem_bytes = 0;
        next.scratch_stride =
            static_cast<std::size_t>(program::rev_work_slots + program::rev_saved_slots);
        next.work_in_smem = false;
        next.saved_in_smem = false;
    }
    cached_kernel_config.entries.push_back({next, device_coeffs});
    out = next;
    return true;
}
}

extern "C" int raspa_gpu_water_trimer_energy_gradient(const double* xyz, double* energy, double* gradient) {
    if (!xyz || !energy || !gradient ||
        !std::all_of(xyz, xyz + cartesian, [](double v) { return std::isfinite(v); })) return 1;
    int device = -1;
    if (cudaGetDevice(&device) != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    KernelConfig cfg{};
    if (!configure_kernel(device, cfg)) return 2;
    double* storage = nullptr;
    const std::size_t count = cfg.scratch_stride + cartesian + outputs;
    if (cudaMalloc(&storage, count * sizeof(double)) != cudaSuccess) {
        cudaGetLastError();
        return 2;
    }
    double* global_scratch = cfg.scratch_stride ? storage : nullptr;
    double* device_xyz = storage + cfg.scratch_stride;
    double* device_result = device_xyz + cartesian;
    double host_result[outputs];
    cudaError_t status = cudaMemcpy(device_xyz, xyz, cartesian*sizeof(double), cudaMemcpyHostToDevice);
    if (status == cudaSuccess) {
        water_trimer_cartesian<<<1, threads, cfg.smem_bytes>>>(device_xyz, global_scratch, cfg.coeffs,
                                                               device_result, false, cfg.work_in_smem,
                                                               cfg.saved_in_smem);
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
constexpr unsigned int fields = outputs + 9;
struct TrimerWorkspace {
    unsigned int capacity;
    int device;
    double* storage;
    bool pooled;
    std::size_t scratch_stride;
    unsigned int smem_bytes;
    bool work_in_smem;
    bool saved_in_smem;
    const double* coeffs;
};
struct CachedTrimerWorkspace {
    TrimerWorkspace state{0, -1, nullptr, true, 0, 0, false, false, nullptr};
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
        state.scratch_stride = 0;
        state.smem_bytes = 0;
        state.work_in_smem = false;
        state.saved_in_smem = false;
        state.coeffs = nullptr;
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
    KernelConfig cfg{};
    if (!configure_kernel(device, cfg)) return 2;
    const double* device_coeffs = cfg.coeffs;
    const std::size_t bytes_per_trimer = (cfg.scratch_stride + cartesian + fields) * sizeof(double);
    constexpr std::size_t workspace_limit = 1536 * 1024 * 1024;
    if (!cached_workspace.in_use) {
        if (cached_workspace.state.storage && cached_workspace.state.device == device &&
            cached_workspace.state.scratch_stride == cfg.scratch_stride &&
            cached_workspace.state.coeffs == device_coeffs &&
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
        cached_workspace.state.scratch_stride = cfg.scratch_stride;
        cached_workspace.state.smem_bytes = cfg.smem_bytes;
        cached_workspace.state.work_in_smem = cfg.work_in_smem;
        cached_workspace.state.saved_in_smem = cfg.saved_in_smem;
        cached_workspace.state.coeffs = device_coeffs;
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
    auto* state = new (std::nothrow) TrimerWorkspace{count, device, nullptr, false, cfg.scratch_stride,
                                                     cfg.smem_bytes, cfg.work_in_smem, cfg.saved_in_smem,
                                                     device_coeffs};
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
    // The storage and the coefficients are on the device the workspace was made for.
    int active = -1;
    if (cudaGetDevice(&active) != cudaSuccess || active != state->device) {
        cudaGetLastError();
        return 2;
    }
    // Input coordinates and returned totals are checked by the engine on the same evaluation.
    double* global_scratch = state->scratch_stride ? state->storage : nullptr;
    double* device_xyz = state->storage + static_cast<std::size_t>(state->capacity) * state->scratch_stride;
    double* device_result = device_xyz + static_cast<std::size_t>(state->capacity) * cartesian;
    cudaError_t status = cudaMemcpy(device_xyz, xyz, static_cast<std::size_t>(count) * cartesian * sizeof(double),
                                    cudaMemcpyHostToDevice);
    if (status == cudaSuccess) {
        water_trimer_cartesian<<<count, threads, state->smem_bytes>>>(device_xyz, global_scratch, state->coeffs,
                                                                      device_result, true, state->work_in_smem,
                                                                      state->saved_in_smem);
        status = cudaGetLastError();
    }
    if (status == cudaSuccess)
        status = cudaMemcpy(result, device_result, static_cast<std::size_t>(count) * fields * sizeof(double),
                            cudaMemcpyDeviceToHost);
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
