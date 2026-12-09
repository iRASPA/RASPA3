#pragma once
#if !defined(MBX_GPU_PME_COMPANION) && defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" __attribute__((weak)) unsigned long long mbx_gpu_pme_induction_stream_overlap_calls() noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_pme_set_induction_stream_overlap(int enabled) noexcept;
#else
extern "C" unsigned long long mbx_gpu_pme_induction_stream_overlap_calls() noexcept;
extern "C" int mbx_gpu_pme_set_induction_stream_overlap(int enabled) noexcept;
#endif

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
inline thread_local unsigned long long inductionStreamOverlapCalls=0;
inline thread_local bool inductionStreamOverlap = false;
}
#endif
