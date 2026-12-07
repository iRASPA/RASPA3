#pragma once

#include <cuda_runtime.h>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace full_electrostatics {

inline void checkCuda(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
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
