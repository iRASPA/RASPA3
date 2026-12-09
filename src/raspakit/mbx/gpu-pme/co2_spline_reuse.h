// Run-time policy of the RASPA CO2 PME workspace. This optional host-side extension
// does not change the structures or symbols used by the patched MBX PME bridge.
#pragma once

#if !defined(MBX_GPU_PME_COMPANION) && !defined(_WIN32) && (defined(__GNUC__) || defined(__clang__))
#define RASPA_MBX_OPTIONAL_SPLINE __attribute__((weak))
#else
#define RASPA_MBX_OPTIONAL_SPLINE
#endif

// Return the prior setting on this thread. A negative value selects the stand-alone environment.
extern "C" RASPA_MBX_OPTIONAL_SPLINE int mbx_gpu_pme_set_co2_spline_reuse(int requested) noexcept;
#undef RASPA_MBX_OPTIONAL_SPLINE

#ifdef MBX_GPU_PME_COMPANION
#include <cstdlib>
#include <cstring>

namespace mbx_gpu {
inline thread_local int co2SplineReuse = -1;
inline int setCO2SplineReuse(int value) noexcept {
    const int previous = co2SplineReuse;
    co2SplineReuse = value;
    return previous;
}
inline bool co2SplineReuseEnabled() noexcept {
    if (co2SplineReuse >= 0) return co2SplineReuse != 0;
    const char* value = std::getenv("MBX_GPU_CO2_SPLINE_REUSE");
    return value && std::strcmp(value, "1") == 0;
}
} // namespace mbx_gpu
#endif
