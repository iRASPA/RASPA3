#pragma once

#include <stdexcept>

// Optional hooks in prepared MBX. Keep ordinary MBX and non-CUDA builds linkable.
#if defined(__ELF__)
extern "C" int raspa_mbx_set_mixed_pcg(int) noexcept __attribute__((weak));
extern "C" unsigned long long raspa_mbx_mixed_pcg_gpu_calls() noexcept __attribute__((weak));
extern "C" unsigned long long raspa_mbx_mixed_pcg_gpu_fallbacks() noexcept __attribute__((weak));
extern "C" unsigned long long raspa_mbx_mixed_pcg_calls() noexcept __attribute__((weak));
extern "C" unsigned long long raspa_mbx_mixed_pcg_fallbacks() noexcept __attribute__((weak));
extern "C" unsigned long long raspa_mbx_mixed_pcg_iterations() noexcept __attribute__((weak));
#endif

namespace raspa_mbx
{
inline bool mixedPCGAvailable() noexcept
{
#if defined(__ELF__)
  return raspa_mbx_mixed_pcg_gpu_calls && raspa_mbx_mixed_pcg_gpu_fallbacks && raspa_mbx_set_mixed_pcg && raspa_mbx_mixed_pcg_calls && raspa_mbx_mixed_pcg_fallbacks &&
         raspa_mbx_mixed_pcg_iterations;
#else
  return false;
#endif
}

class MixedPCGScope
{
 public:
  explicit MixedPCGScope(bool enable, bool gpu = false)
  {
    if (enable && !mixedPCGAvailable())
      throw std::invalid_argument("Molecular PCG on the native operator requires the prepared MBX hooks");
#if defined(__ELF__)
    if (mixedPCGAvailable()) previous_ = raspa_mbx_set_mixed_pcg(enable ? (gpu ? 2 : 1) : 0);
#else
    (void)gpu;
#endif
  }

  MixedPCGScope(const MixedPCGScope&) = delete;
  MixedPCGScope& operator=(const MixedPCGScope&) = delete;
  ~MixedPCGScope() noexcept
  {
#if defined(__ELF__)
    if (previous_ >= 0) raspa_mbx_set_mixed_pcg(previous_);
#endif
  }

 private:
  int previous_ = -1;
};
}  // namespace raspa_mbx
