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
// Thread-local scalar solve controls. The all-zero mask is the original FP64 path.
struct MBXPcgTrialDiagnostics {
    int innerSteps{}, corrections{}, fallbacks{};
    double residual2{}, energyCorrection{};  // physical squared residual and kcal/mol
    bool completed{};
};
extern "C" RASPA_MBX_PCG_IMPORT int mbx_gpu_pme_set_trial_pcg(int flags) noexcept;
extern "C" RASPA_MBX_PCG_IMPORT void mbx_gpu_pme_get_trial_pcg(MBXPcgTrialDiagnostics* result) noexcept;
#undef RASPA_MBX_PCG_IMPORT

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
inline thread_local bool molecularPCG = false;
inline thread_local bool fp32DefectCorrection = false;
inline thread_local bool hylleraasEnergy = false;
inline thread_local MBXPcgTrialDiagnostics lastTrialPCG{};
inline thread_local bool inductionGeometryGuess = false;
inline thread_local unsigned long long completedMolecularPCGCalls{};
inline thread_local unsigned long long completedFullSCFSolves{};
inline thread_local unsigned long long completedFullSCFIterations{};
}
#endif
