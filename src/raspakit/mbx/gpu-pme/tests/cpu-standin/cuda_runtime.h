// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme/tests. Stand-in for the part of the CUDA runtime that
// guest_pme_cuda.cu uses. check-cpu-standin.sh compiles the companion source as host C++ with this header.
// This is not a CUDA implementation:
// - Device memory is host memory. New device memory contains NaN, so that a read of data that was never
//   uploaded gives a wrong result.
// - A kernel launch runs at most 3 blocks, with all their threads, one after the other on the calling host
//   thread. The kernels use grid-stride loops, so the result does not change. The test meshes are small.
//   With all blocks, each element is done in the first pass of the loop. With 3 blocks, each kernel must
//   step to the next stride.
// - A failed call records its error for the calling host thread, and cudaGetLastError() returns the record
//   and clears it. The CUDA runtime does the same for errors that are not sticky.
// - A kernel fault is asynchronous: the launch succeeds, and the next cudaStreamSynchronize() or
//   device-to-host copy reports cudaErrorLaunchFailure (719). The stand-in then clears the fault. On a
//   device, 719 is sticky: all later CUDA calls of the process fail. Thus check-standin-faults.cpp does not
//   check the calls after a kernel fault.
// - mbx_standin_fail() makes one later call fail, for the retry tests (check-standin-faults.cpp).
// Include this header in one translation unit only.
#ifndef MBX_GPU_PME_STANDIN_CUDA_RUNTIME_H
#define MBX_GPU_PME_STANDIN_CUDA_RUNTIME_H

#include <math.h>
#include <cstddef>
#include <cstdlib>
#include <cstring>

#define __device__
#define __global__
#define __host__

typedef enum cudaError {
    cudaSuccess = 0,
    cudaErrorInvalidValue = 1,
    cudaErrorMemoryAllocation = 2,
    cudaErrorLaunchFailure = 719,
    cudaErrorStreamCaptureUnsupported = 900,
    cudaErrorStreamCaptureInvalidated = 901
} cudaError_t;

enum cudaMemcpyKind { cudaMemcpyHostToHost = 0, cudaMemcpyHostToDevice = 1, cudaMemcpyDeviceToHost = 2 };

typedef struct MbxStandinStream* cudaStream_t;

// The reciprocal test compiles the PCG graph header. Graphs require a real
// CUDA device, so signal unsupported capture and never emulate a replay.
using cudaGraph_t = struct MbxStandinGraph*;
using cudaGraphExec_t = struct MbxStandinGraphExec*;
constexpr unsigned cudaStreamNonBlocking = 1;
constexpr unsigned cudaStreamCaptureModeThreadLocal = 1;
inline cudaError_t cudaStreamCreateWithFlags(cudaStream_t*, unsigned) { return cudaErrorStreamCaptureUnsupported; }
inline cudaError_t cudaStreamDestroy(cudaStream_t) { return cudaErrorInvalidValue; }
inline cudaError_t cudaStreamBeginCapture(cudaStream_t, unsigned) { return cudaErrorStreamCaptureUnsupported; }
inline cudaError_t cudaStreamEndCapture(cudaStream_t, cudaGraph_t*) { return cudaErrorStreamCaptureInvalidated; }
inline cudaError_t cudaGraphDestroy(cudaGraph_t) { return cudaErrorInvalidValue; }
inline cudaError_t cudaGraphGetNodes(cudaGraph_t, void*, std::size_t*) { return cudaErrorInvalidValue; }
inline cudaError_t cudaGraphInstantiate(cudaGraphExec_t*, cudaGraph_t, void*, char*, std::size_t)
{
    return cudaErrorStreamCaptureUnsupported;
}
inline cudaError_t cudaGraphExecDestroy(cudaGraphExec_t) { return cudaErrorInvalidValue; }
inline cudaError_t cudaGraphLaunch(cudaGraphExec_t, cudaStream_t) { return cudaErrorInvalidValue; }

struct MbxStandinDim3 {
    unsigned x = 1, y = 1, z = 1;
};
inline thread_local MbxStandinDim3 blockIdx, threadIdx, blockDim, gridDim;

namespace mbx_standin {

// Operations that mbx_standin_fail() can make fail.
enum Operation { malloc_call, upload_call, kernel_call, plan_call, operation_count };

struct State {
    cudaError_t last = cudaSuccess;     // error record of this host thread
    cudaError_t pending = cudaSuccess;  // kernel fault, reported at the next synchronization
    long countdown[operation_count] = {-1, -1, -1, -1};  // -1: no failure requested
    int device = 0;
};
inline thread_local State state;

// True if this call of the operation must fail.
inline bool fails(Operation operation) {
    long& n = state.countdown[operation];
    if (n < 0) return false;
    return n-- == 0;
}

inline cudaError_t record(cudaError_t error) {
    state.last = error;
    return error;
}

inline cudaError_t synchronize() {
    const cudaError_t error = state.pending;
    state.pending = cudaSuccess;
    return error == cudaSuccess ? cudaSuccess : record(error);
}

}  // namespace mbx_standin

// Makes call n (0 is the next call) of one operation of the calling thread fail. operation is "malloc",
// "upload" (host-to-device copy), "kernel" (asynchronous fault) or "plan" (cufftPlan3d). Returns 0, or -1
// for an unknown operation. A failed upload writes NaN to the destination: after a failed copy the
// contents of the destination are not defined.
extern "C" __attribute__((used)) inline int mbx_standin_fail(const char* operation, long n) {
    const char* names[] = {"malloc", "upload", "kernel", "plan"};
    for (int i = 0; i < mbx_standin::operation_count; ++i) {
        if (std::strcmp(operation, names[i]) == 0) {
            mbx_standin::state.countdown[i] = n;
            return 0;
        }
    }
    return -1;
}

inline const char* cudaGetErrorString(cudaError_t error) {
    switch (error) {
        case cudaSuccess: return "no error";
        case cudaErrorMemoryAllocation: return "out of memory (stand-in)";
        case cudaErrorLaunchFailure: return "unspecified launch failure (stand-in)";
        default: return "invalid argument (stand-in)";
    }
}

inline cudaError_t cudaGetLastError() {
    const cudaError_t error = mbx_standin::state.last;
    mbx_standin::state.last = cudaSuccess;
    return error;
}

inline cudaError_t cudaMalloc(void** pointer, std::size_t bytes) {
    *pointer = nullptr;
    if (mbx_standin::fails(mbx_standin::malloc_call)) return mbx_standin::record(cudaErrorMemoryAllocation);
    *pointer = std::malloc(bytes ? bytes : 1);
    if (!*pointer) return mbx_standin::record(cudaErrorMemoryAllocation);
    std::memset(*pointer, 0xff, bytes);  // all bits set: NaN in every double
    return cudaSuccess;
}

inline cudaError_t cudaFree(void* pointer) {
    std::free(pointer);
    return cudaSuccess;
}

inline cudaError_t cudaMemcpy(void* destination, const void* source, std::size_t bytes, cudaMemcpyKind kind) {
    if (kind == cudaMemcpyHostToDevice && mbx_standin::fails(mbx_standin::upload_call)) {
        std::memset(destination, 0xff, bytes);
        return mbx_standin::record(cudaErrorInvalidValue);
    }
    if (kind == cudaMemcpyDeviceToHost) {
        if (const cudaError_t error = mbx_standin::synchronize()) return error;  // the copy synchronizes
    }
    std::memcpy(destination, source, bytes);
    return cudaSuccess;
}

inline cudaError_t cudaStreamSynchronize(cudaStream_t) { return mbx_standin::synchronize(); }

inline cudaError_t cudaMemGetInfo(std::size_t* freeBytes, std::size_t* totalBytes) {
    *freeBytes = *totalBytes = std::size_t(1) << 30;
    return cudaSuccess;
}

inline cudaError_t cudaGetDevice(int* device) {
    *device = mbx_standin::state.device;
    return cudaSuccess;
}

inline cudaError_t cudaSetDevice(int device) {
    mbx_standin::state.device = device;
    return cudaSuccess;
}

// Replaces kernel<<<blocks, threads>>>(arguments); check-cpu-standin.sh rewrites each launch to this call.
template <class Kernel, class... Arguments>
void shim_launch(Kernel kernel, int blocks, int threads, Arguments... arguments) {
    if (mbx_standin::fails(mbx_standin::kernel_call)) {
        mbx_standin::state.pending = cudaErrorLaunchFailure;
        return;
    }
    // Run at most 3 blocks, so that each kernel goes through its grid-stride loop more than once.
    // Use more than 1 block, so that a stride without gridDim also gives a wrong result.
    if (blocks > 3) blocks = 3;
    gridDim.x = static_cast<unsigned>(blocks);
    blockDim.x = static_cast<unsigned>(threads);
    for (int block = 0; block < blocks; ++block) {
        for (int thread = 0; thread < threads; ++thread) {
            blockIdx.x = static_cast<unsigned>(block);
            threadIdx.x = static_cast<unsigned>(thread);
            kernel(arguments...);
        }
    }
}

#endif
