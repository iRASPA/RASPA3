#pragma once

#if !defined(MBX_GPU_PME_COMPANION) && !defined(_WIN32) && (defined(__GNUC__) || defined(__clang__))
#define RASPA_MBX_PCG_IMPORT __attribute__((weak))
#else
#define RASPA_MBX_PCG_IMPORT
#endif

extern "C" RASPA_MBX_PCG_IMPORT int mbx_gpu_pme_set_molecular_pcg(int enabled) noexcept;
extern "C" RASPA_MBX_PCG_IMPORT unsigned long long mbx_gpu_pme_molecular_pcg_calls() noexcept;
extern "C" RASPA_MBX_PCG_IMPORT int mbx_gpu_pme_set_induction_geometry_guess(int enabled) noexcept;
extern "C" RASPA_MBX_PCG_IMPORT unsigned long long mbx_gpu_pme_induction_geometry_guess_calls() noexcept;
#undef RASPA_MBX_PCG_IMPORT

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
inline thread_local bool molecularPCG = false;
inline thread_local bool inductionGeometryGuess = false;
inline thread_local unsigned long long completedMolecularPCGCalls{};
inline thread_local unsigned long long completedFullSCFSolves{};
inline thread_local unsigned long long completedFullSCFIterations{};
}
#endif
