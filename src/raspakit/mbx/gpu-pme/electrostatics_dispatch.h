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
  bool water{}, co2{}, cm590{}, molecularPCG{}, frameworkWater{}, bulkCO2{};

  constexpr bool carbonDioxide() const noexcept { return co2 || cm590; }
  // The built-in cm590 charges and intramolecular dipole layout admit the CO2
  // block factorization. Its reference path and ESP stay on native CG.
  // Match native MBX CG by default for adsorbed water. At loose tolerances
  // PCG can stop at a different iterate even for the same electric field.
  constexpr bool defaultPCG() const noexcept { return molecularPCG && !cm590 && !frameworkWater; }
  constexpr bool supportsESP(bool pcg) const noexcept
  {
    return !bulkCO2 && (pcg ? ((water && !frameworkWater) || co2) : cm590);
  }
};

// The caller passes an empty model for mixtures, custom models or invalid atom
// counts. Only MBX knows the actual site count, including any virtual sites.
constexpr ElectrostaticsCapabilities electrostaticsCapabilities(ModelTraits model, std::size_t molecules,
                                                               bool framework, bool allowBulkCO2 = false) noexcept
{
  if (!molecules || molecules >= (INT_MAX - 128) / 12 || model.atoms != 3) return {};
  // MB-pol has three atoms and four electrostatic sites. The CUDA solver
  // checks pair storage at the actual population before each exact solve.
  const bool water = model.water && model.sites == 4;
  const bool co2Host = framework || allowBulkCO2;
  const bool co2 = model.co2 && model.sites == 3 && co2Host;
  const bool cm590 = model.cm590 && model.sites == 3 && co2Host;
  return {water, co2, cm590, water || co2 || cm590, water && framework, (co2 || cm590) && !framework};
}
}  // namespace raspa_mbx
