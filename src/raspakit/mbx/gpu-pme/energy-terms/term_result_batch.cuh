#pragma once
#include <cuda_runtime.h>
#include <cstring>
#include <type_traits>
namespace raspa_term_returns {
enum Kind { Pair, Trimer, Real, Reciprocal };
cudaError_t read(Kind kind, double* host, const double* device, int words,
                 int* countHost=nullptr, const int* countDevice=nullptr);

// The packed scheduler runs nested host callbacks before returning the scalar
// values. Copy kernel arguments here, including cell data passed by value.
// Device buffers remain owned by the calling workspaces through read().
struct PendingKernel {
    cudaKernelNodeParams params{};
    void* arguments[16]{};
    alignas(16) unsigned char storage[768];
    template<class T> struct Identity { using type = T; };
    template<class... A>
    void set(dim3 grid, dim3 block, unsigned shared, void (*fn)(A...), typename Identity<A>::type... args) {
        static_assert(sizeof...(A) <= 16 && (((sizeof(A) + 15u) + ... + 0u) <= 768));
        static_assert(((std::is_trivially_copyable_v<A> && alignof(A) <= 16) && ...));
        params.func=reinterpret_cast<void*>(fn);
        params.gridDim=grid;
        params.blockDim=block;
        params.sharedMemBytes=shared;
        params.kernelParams=arguments;
        unsigned offset=0, i=0;
        const auto store=[&](const auto& v) {
            arguments[i++]=std::memcpy(storage+offset,&v,sizeof(v));
            offset=(offset+sizeof(v)+15u)&~15u;
        };
        (store(args),...);
    }
};
// Reserve nodes only for the common local-update topology. Full rebuilds,
// unusual layouts and non-packed evaluations use the ordinary launch path.
PendingKernel* reserveGraphNodes(Kind kind, cudaStream_t stream);
// Takes reserved nodes back. A unit that fails after reserving them returns to a caller that may free the device
// buffers the nodes point at and go on without the device: left queued, the nodes were launched on that freed
// memory by the flush of the frame, together with the terms of the other units.
void cancelGraphNodes(Kind kind) noexcept;
}
