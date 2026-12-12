#include "water_trimer_gradient.h"

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstddef>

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
__global__ void water_trimer_cartesian(const double* xyz, double* slots, double* result) {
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
        if (threadIdx.x < outputs) result[threadIdx.x] = 0.0;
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
}
}

extern "C" int raspa_gpu_water_trimer_energy_gradient(const double* xyz, double* energy, double* gradient) {
    if (!xyz || !energy || !gradient ||
        !std::all_of(xyz, xyz + cartesian, [](double v) { return std::isfinite(v); })) return 1;
    double* storage = nullptr;
    constexpr std::size_t count = program::slots * values_per_slot + cartesian + outputs;
    if (cudaMalloc(&storage, count * sizeof(double)) != cudaSuccess) return 2;
    double* device_xyz = storage + program::slots * values_per_slot;
    double* device_result = device_xyz + cartesian;
    double host_result[outputs];
    cudaError_t status = cudaMemcpy(device_xyz, xyz, cartesian*sizeof(double), cudaMemcpyHostToDevice);
    if (status == cudaSuccess) {
        water_trimer_cartesian<<<1, threads>>>(device_xyz, storage, device_result);
        status = cudaGetLastError();
    }
    if (status == cudaSuccess)
        status = cudaMemcpy(host_result, device_result, sizeof(host_result), cudaMemcpyDeviceToHost);
    const cudaError_t released = cudaFree(storage);
    if (status != cudaSuccess || released != cudaSuccess) return 2;
    if (!std::all_of(host_result, host_result + outputs, [](double v) { return std::isfinite(v); })) return 3;
    *energy = host_result[0];
    std::copy(host_result + 1, host_result + outputs, gradient);
    return 0;
}