#pragma once

#include "../guest_pme_cuda.h"
#include <cuda_runtime.h>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace full_electrostatics {

// The Ewald parts of the pair functions without their 1/r singularities, for a = alpha r, and (1 - exp(-u)) / u:
// the functions of the same names in device/kernel_source.cpp, in double precision. The differences they replace
// are 1 - 1 over r^3 and r^5 where two damped sites are close.
//   ewald_first(a)  = (erf(a) / a - 2 exp(-a^2) / sqrt(pi)) / a^2
//   ewald_second(a) = (3 ewald_first(a) - 4 exp(-a^2) / sqrt(pi)) / a^2
__device__ inline double ewald_first(double a) {
    const double two_inv_sqrt_pi = 1.12837916709551257390;
    const double a2 = a * a;
    if (a < 0.5)
        return two_inv_sqrt_pi *
               (2.0 / 3.0 + a2 * (-2.0 / 5.0 + a2 * (1.0 / 7.0 + a2 * (-1.0 / 27.0 + a2 * (1.0 / 132.0 +
                a2 * (-1.0 / 780.0 + a2 * (1.0 / 5400.0 + a2 * (-1.0 / 42840.0 + a2 * (1.0 / 383040.0 +
                a2 * (-1.0 / 3810240.0 + a2 * (1.0 / 41731200.0)))))))))));
    return (erf(a) / a - two_inv_sqrt_pi * exp(-a2)) / a2;
}

__device__ inline double ewald_second(double a) {
    const double two_inv_sqrt_pi = 1.12837916709551257390;
    const double a2 = a * a;
    if (a < 0.5)
        return two_inv_sqrt_pi *
               (4.0 / 5.0 + a2 * (-4.0 / 7.0 + a2 * (2.0 / 9.0 + a2 * (-2.0 / 33.0 + a2 * (1.0 / 78.0 +
                a2 * (-1.0 / 450.0 + a2 * (1.0 / 3060.0 + a2 * (-1.0 / 23940.0 + a2 * (1.0 / 211680.0 +
                a2 * (-1.0 / 2086560.0 + a2 * (1.0 / 22680000.0)))))))))));
    return (3.0 * ewald_first(a) - 2.0 * two_inv_sqrt_pi * exp(-a2)) / a2;
}

// (5 ewald_second(a) - 8 exp(-a^2) / sqrt(pi)) / a^2, expanded at the origin.
__device__ inline double ewald_third(double a) {
    const double two_inv_sqrt_pi = 1.12837916709551257390;
    const double x = a*a;
    if (a >= 0.5) return (5.0*ewald_second(a) - 4.0*two_inv_sqrt_pi*exp(-x))/x;
    double sum = 0.0;
    for (int k = 11; k >= 0; --k) sum = 1.0/(7 + 2*k) - x*sum/(k + 1);
    return 8.0*two_inv_sqrt_pi*sum;
}

__device__ inline double decay(double u) {
    if (u < 0.25)
        return 1.0 + u * (-1.0 / 2.0 + u * (1.0 / 6.0 + u * (-1.0 / 24.0 + u * (1.0 / 120.0 + u * (-1.0 / 720.0 +
               u * (1.0 / 5040.0 + u * (-1.0 / 40320.0 + u * (1.0 / 362880.0 + u * (-1.0 / 3628800.0 +
               u * (1.0 / 39916800.0 + u * (-1.0 / 479001600.0)))))))))));
    return (1.0 - exp(-u)) / u;
}

inline void checkCuda(cudaError_t status, const char* operation) {
    if (status == cudaSuccess) return;
    // (the runtime keeps the error of this thread until it is read: it is read here, or the next call, which can
    // be a valid one after the caller caught this, finds it at its first kernel launch)
    cudaGetLastError();
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

template<class T> struct Buffer {
    T* p = nullptr;
    size_t capacity = 0;
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { if (p) cudaFree(p); }

    void reserve(size_t count) {
        if (count <= capacity) return;
        if (count > std::numeric_limits<size_t>::max() / sizeof(T))
            throw std::overflow_error("Full GPU electrostatics allocation exceeds addressable memory");
        T* fresh = nullptr;
        checkCuda(cudaMalloc(reinterpret_cast<void**>(&fresh), count * sizeof(T)), "allocate electrostatics buffer");
        if (p) cudaFree(p);
        p = fresh;
        capacity = count;
    }

    // Exact SCF stores one neighbor row per site. Reserve the dominant quadratic
    // buffer before entering the solver so a larger guest population can use
    // native real space if the selected GPU cannot hold the new allocation.
    bool tryReservePairs(size_t sites) {
        if (sites == 0 || sites > std::numeric_limits<size_t>::max() / sizeof(T) / sites) return false;
        const size_t count = sites * sites;
        if (count <= capacity) return true;
        size_t freeBytes, totalBytes;
        checkCuda(cudaMemGetInfo(&freeBytes, &totalBytes), "query electrostatics device memory");
        if (count > freeBytes / sizeof(T)) return false;
        T* fresh = nullptr;
        const cudaError_t status = cudaMalloc(reinterpret_cast<void**>(&fresh), count * sizeof(T));
        if (status == cudaErrorMemoryAllocation) {
            cudaGetLastError();
            return false;
        }
        checkCuda(status, "allocate electrostatics neighbor rows");
        if (p) cudaFree(p);
        p = fresh;
        capacity = count;
        return true;
    }

    void upload(const T* data, size_t count) {
        reserve(count);
        checkCuda(cudaMemcpy(p, data, count * sizeof(T), cudaMemcpyHostToDevice), "upload electrostatics inputs");
    }
};

// One exact host mirror per device workspace. It contains only arrays the solver treats as inputs.
// Reset validity before copying so a failed transfer cannot leave a reusable entry.
struct SiteParameters {
    struct Mirror {
        std::vector<double> host;
        bool valid = false;
    };
    Mirror charges, polarizabilities, damping;
    unsigned long long hits{}, uploads{}, skipped{};
    void upload(Buffer<double>& buffer, Mirror& mirror, const double* data, size_t size, bool reuse) {
        if (reuse && mirror.valid && mirror.host.size() == size &&
            std::memcmp(mirror.host.data(), data, size * sizeof(double)) == 0) {
            ++hits;
            skipped += size * sizeof(double);
            return;
        }
        mirror.valid = false;
        buffer.upload(data, size);
        if (reuse) {
            mirror.host.assign(data, data + size);
            mirror.valid = true;
        }
        ++uploads;
    }
    void update(Buffer<double>& q, Buffer<double>& pol, Buffer<double>& factor, const double* nextQ,
                const double* nextPol, const double* nextFactor, size_t size) {
        const bool reuse = mbx_gpu::fullSetupReuse();
        upload(q, charges, nextQ, size, reuse);
        upload(pol, polarizabilities, nextPol, size, reuse);
        upload(factor, damping, nextFactor, size, reuse);
    }
    ~SiteParameters() {
        const char* flag = std::getenv("MBX_GPU_PME_REUSE_STATS");
        if (flag && std::strcmp(flag, "1") == 0)
            std::fprintf(stderr, "MBX_GPU_FULL_TRANSFER_STATS parameter_hits=%llu parameter_uploads=%llu bytes_skipped=%llu\n",
                         hits, uploads, skipped);
    }
};

// cuFFT plans and device pointers belong to the device on which they were created.
template<class Work> struct Release {
    int device;
    void operator()(Work* value) const noexcept {
        int previous = device;
        const bool switched = cudaGetDevice(&previous) == cudaSuccess && previous != device;
        if (switched) cudaSetDevice(device);
        delete value;
        if (switched) cudaSetDevice(previous);
    }
};

template<class Work> Work& workspace() {
    int device;
    checkCuda(cudaGetDevice(&device), "select electrostatics device");
    using Entry = std::unique_ptr<Work, Release<Work>>;
    static thread_local std::vector<Entry> entries;
    for (auto& entry : entries)
        if (entry.get_deleter().device == device) return *entry;
    Entry entry(new Work, Release<Work>{device});
    entries.push_back(std::move(entry));
    return *entries.back();
}

}  // namespace full_electrostatics
