// Per-system option for the installed CUDA full-induction companion.
#pragma once

#if !defined(MBX_GPU_PME_COMPANION) && !defined(_WIN32) && (defined(__GNUC__) || defined(__clang__))
extern "C" __attribute__((weak)) int mbx_gpu_pme_set_batched_induction_checks(int enabled) noexcept;
#else
extern "C" int mbx_gpu_pme_set_batched_induction_checks(int enabled) noexcept;
#endif

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
inline thread_local bool batchInductionChecks = false;
}
#endif
