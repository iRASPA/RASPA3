#pragma once

#include <climits>
#include <cstddef>
#if __has_include("raspa_model_traits.hpp")  // prepared MBX
#include "raspa_model_traits.hpp"
#else
#include "../model_traits.hpp"
#endif

namespace raspa_mbx
{
// Capabilities of the full scalar kernels. A declined request leaves native MBX
// in charge of real space and induction, including all helPME reciprocal calls.
// The framework, solver and ESP option checks at the call site still apply.
struct ElectrostaticsCapabilities
{
  bool water{}, co2{}, cm590{}, molecularPCG{};

  constexpr bool carbonDioxide() const noexcept { return co2 || cm590; }
  // The built-in cm590 charges and intramolecular dipole layout admit the CO2
  // block factorization. Its reference path and ESP stay on native CG.
  constexpr bool defaultPCG() const noexcept { return molecularPCG && !cm590; }
  constexpr bool supportsESP(bool pcg) const noexcept { return pcg ? co2 : cm590; }
};

// The caller passes an empty model for mixtures, custom models or invalid atom
// counts. Only MBX knows the actual site count, including any virtual sites.
constexpr ElectrostaticsCapabilities electrostaticsCapabilities(ModelTraits model, std::size_t molecules,
                                                               bool framework) noexcept
{
  if (!molecules || molecules >= (INT_MAX - 128) / 12 || model.atoms != 3) return {};
  const bool water = model.water && model.sites == 4 && !framework && molecules <= 512;
  const bool co2 = model.co2 && model.sites == 3 && framework;
  const bool cm590 = model.cm590 && model.sites == 3 && framework;
  return {water, co2, cm590, water || co2 || cm590};
}
}  // namespace raspa_mbx
