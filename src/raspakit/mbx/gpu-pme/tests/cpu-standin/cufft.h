// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme/tests. Stand-in for the part of cuFFT that
// guest_pme_cuda.cu uses: 3D double-precision D2Z and Z2D plans. FFTW does the transforms. Test use only.
// - Plan handles are small integers, as in cuFFT. cufftDestroy() of a handle that is not a live plan
//   stops the program, because in cuFFT such a call can destroy the plan of another workspace.
// - The FFTW planner is not thread safe. A global lock serializes all FFTW calls of this stand-in. The
//   test program must not plan with FFTW or call fftw_cleanup() on another thread at the same time.
// - cuFFT does not specify the result of Z2D for input that is not Hermitian on the planes x = 0 and
//   x = a/2 (even a). Before the inverse transform, the stand-in makes these planes Hermitian from one
//   member of each conjugate pair: the member with the lower index (default), or the member with the
//   higher index if the environment variable MBX_STANDIN_C2R is "upper". Thus a missing or wrong
//   Hermitian projection in the companion changes the result. MBX_STANDIN_C2R=fftw gives the input to
//   FFTW without this step.
#ifndef MBX_GPU_PME_STANDIN_CUFFT_H
#define MBX_GPU_PME_STANDIN_CUFFT_H

#include "cuda_runtime.h"

#include <fftw3.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>

typedef struct {
    double x, y;
} cufftDoubleComplex;

typedef int cufftHandle;

typedef enum cufftResult_t {
    CUFFT_SUCCESS = 0,
    CUFFT_INVALID_PLAN = 1,
    CUFFT_ALLOC_FAILED = 2,
    CUFFT_INVALID_VALUE = 4
} cufftResult;

typedef enum cufftType_t { CUFFT_D2Z = 0x6a, CUFFT_Z2D = 0x6c } cufftType;

namespace mbx_standin {

struct Plan {
    int n0, n1, n2;  // slowest to fastest dimension
    cufftType type;
};

inline std::mutex fft_lock;
inline std::map<int, Plan> plans;  // live plans by handle
inline int next_handle = 1;

// Copies the members of each conjugate pair of the end planes from the selected member.
inline void make_end_planes_hermitian(const Plan& plan, cufftDoubleComplex* data) {
    static const char* const selected = std::getenv("MBX_STANDIN_C2R");
    const bool upper = selected && std::strcmp(selected, "upper") == 0;
    if (selected && std::strcmp(selected, "fftw") == 0) return;
    const long c = plan.n0, b = plan.n1, a = plan.n2, half = a / 2 + 1;
    const long planes[] = {0, a / 2};
    for (int plane = 0; plane < (a % 2 == 0 ? 2 : 1); ++plane) {
        const long x = planes[plane];
        for (long z = 0; z < c; ++z) {
            for (long y = 0; y < b; ++y) {
                const long i = (z * b + y) * half + x;
                const long j = (((c - z) % c) * b + (b - y) % b) * half + x;
                if (i == j) {
                    data[i].y = 0;
                } else if (upper ? i > j : i < j) {
                    data[j].x = data[i].x;
                    data[j].y = -data[i].y;
                }
            }
        }
    }
}

inline const Plan* find(cufftHandle handle, cufftType type) {
    const auto plan = plans.find(handle);
    return plan == plans.end() || plan->second.type != type ? nullptr : &plan->second;
}

}  // namespace mbx_standin

inline cufftResult cufftPlan3d(cufftHandle* handle, int n0, int n1, int n2, cufftType type) {
    if (mbx_standin::fails(mbx_standin::plan_call)) return CUFFT_ALLOC_FAILED;
    if (n0 <= 0 || n1 <= 0 || n2 <= 0) return CUFFT_INVALID_VALUE;
    std::lock_guard<std::mutex> lock(mbx_standin::fft_lock);
    *handle = mbx_standin::next_handle++;
    mbx_standin::plans[*handle] = {n0, n1, n2, type};
    return CUFFT_SUCCESS;
}

inline cufftResult cufftDestroy(cufftHandle handle) {
    std::lock_guard<std::mutex> lock(mbx_standin::fft_lock);
    if (!mbx_standin::plans.erase(handle)) {
        std::fprintf(stderr, "cuFFT stand-in: cufftDestroy of handle %d, which is not a live plan\n", handle);
        std::abort();
    }
    return CUFFT_SUCCESS;
}

inline cufftResult cufftExecD2Z(cufftHandle handle, double* input, cufftDoubleComplex* output) {
    std::lock_guard<std::mutex> lock(mbx_standin::fft_lock);
    const mbx_standin::Plan* plan = mbx_standin::find(handle, CUFFT_D2Z);
    if (!plan) return CUFFT_INVALID_PLAN;
    auto* out = reinterpret_cast<fftw_complex*>(output);
    fftw_plan transform = fftw_plan_dft_r2c_3d(plan->n0, plan->n1, plan->n2, input, out, FFTW_ESTIMATE);
    fftw_execute_dft_r2c(transform, input, out);
    fftw_destroy_plan(transform);
    return CUFFT_SUCCESS;
}

// As cuFFT's out-of-place C2R, this transform can overwrite its input.
inline cufftResult cufftExecZ2D(cufftHandle handle, cufftDoubleComplex* input, double* output) {
    std::lock_guard<std::mutex> lock(mbx_standin::fft_lock);
    const mbx_standin::Plan* plan = mbx_standin::find(handle, CUFFT_Z2D);
    if (!plan) return CUFFT_INVALID_PLAN;
    mbx_standin::make_end_planes_hermitian(*plan, input);
    auto* in = reinterpret_cast<fftw_complex*>(input);
    fftw_plan transform = fftw_plan_dft_c2r_3d(plan->n0, plan->n1, plan->n2, in, output, FFTW_ESTIMATE);
    fftw_execute_dft_c2r(transform, in, output);
    fftw_destroy_plan(transform);
    return CUFFT_SUCCESS;
}

#endif
