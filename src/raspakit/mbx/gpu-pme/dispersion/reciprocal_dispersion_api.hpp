#pragma once
struct RaspaReciprocalSite
{
  int start[3], identifier;
  double weight[48], charge, original;
};
// All routines return zero on success. One device context tracks one helPME geometry and reference configuration.
#if defined(RASPA_RECIPROCAL_CUDA_IMPLEMENTATION) || (defined(__ELF__) && (defined(__GNUC__) || defined(__clang__)))
#ifdef RASPA_RECIPROCAL_CUDA_IMPLEMENTATION
#define RASPA_RECIPROCAL_IMPORT
#else
#define RASPA_RECIPROCAL_IMPORT __attribute__((weak))
#endif
extern "C" int raspa_reciprocal_create(void**, const int*, int, const double*) RASPA_RECIPROCAL_IMPORT;
extern "C" int raspa_reciprocal_update_kernel(void*, const double*) RASPA_RECIPROCAL_IMPORT;
extern "C" void raspa_reciprocal_destroy(void*) RASPA_RECIPROCAL_IMPORT;
extern "C" int raspa_reciprocal_base(void*, int, const RaspaReciprocalSite*, double, double,
                                     double*) RASPA_RECIPROCAL_IMPORT;
extern "C" int raspa_reciprocal_delta(void*, int, const RaspaReciprocalSite*, double, double,
                                      double*) RASPA_RECIPROCAL_IMPORT;
extern "C" int raspa_reciprocal_invalidate_pairs(void*) RASPA_RECIPROCAL_IMPORT;
#undef RASPA_RECIPROCAL_IMPORT
#else
inline constexpr auto raspa_reciprocal_create = static_cast<int (*)(void**, const int*, int, const double*)>(nullptr);
inline constexpr auto raspa_reciprocal_update_kernel = static_cast<int (*)(void*, const double*)>(nullptr);
inline constexpr auto raspa_reciprocal_destroy = static_cast<void (*)(void*)>(nullptr);
inline constexpr auto raspa_reciprocal_base =
    static_cast<int (*)(void*, int, const RaspaReciprocalSite*, double, double, double*)>(nullptr);
inline constexpr auto raspa_reciprocal_delta =
    static_cast<int (*)(void*, int, const RaspaReciprocalSite*, double, double, double*)>(nullptr);
inline constexpr auto raspa_reciprocal_invalidate_pairs = static_cast<int (*)(void*)>(nullptr);
#endif
