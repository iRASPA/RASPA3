#pragma once

#include <cstddef>
#include <string_view>

// Physical atoms belong to RASPA. Electrostatic sites are in MBX order and
// may include virtual sites. A zero count means "read it from the model".
namespace raspa_mbx
{
struct ModelTraits
{
  bool water{}, co2{}, cm590{};
  std::size_t atoms{}, sites{};
  constexpr bool carbonDioxide() const noexcept { return co2 || cm590; }
  constexpr bool known() const noexcept { return water || carbonDioxide(); }
  constexpr unsigned atomicNumber(std::size_t index) const noexcept
  {
    if (index >= atoms) return 0;
    if (water) return index == 0 ? 8u : 1u;
    if (carbonDioxide()) return index == 0 ? 6u : 8u;
    return 0;
  }
};

constexpr ModelTraits modelTraits(std::string_view name) noexcept
{
  if (name == "h2o") return {true, false, false, 3, 4};
  if (name == "co2") return {false, true, false, 3, 3};
  if (name == "co2cm590") return {false, false, true, 3, 3};
  return {};
}
}  // namespace raspa_mbx
