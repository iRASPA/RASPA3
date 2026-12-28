#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "bblock/system.h"
#if __has_include("potential/1b/energy1b.h")
#include "potential/1b/energy1b.h"
#define RASPA_LOCAL_1B_NATIVE_DISPATCH 1
#endif

namespace raspa_mbx
{
/// One ledger per MBX slot (fixed monomer type and population). Every row is
/// keyed by the exact, PBC-imaged real coordinates used by the native 1B call.
class MonomerLedger
{
  struct Row
  {
    std::array<double, 9> xyz{};
    double energy{};
    bool valid{};
  };
  std::vector<Row> rows_;

 public:
  template<class System> static bool supported(System& system)
  {
#if defined(RASPA_LOCAL_1B_NATIVE_DISPATCH)
    if constexpr (requires { system.Get1bIgnorePoly(); system.GetFFMons(); })
      return system.GetFFMons().empty() && system.Get1bIgnorePoly().empty();
#endif
    return false;
  }

  template<class System> static bool fourBodyDisabled(System& system)
  {
    if constexpr (requires { system.Get4bCutoff(); })
      return system.Get4bCutoff() <= std::numeric_limits<double>::epsilon();
    return false;
  }

  double evaluate(bblock::System& system, const std::string& monomer)
  {
#if defined(RASPA_LOCAL_1B_NATIVE_DISPATCH)
    // GetRealXyz applies native SetPBC, just as OneBodyEnergy(false) does.
    const auto xyz = system.GetRealXyz();
    const std::size_t count = xyz.size() / 9;
    rows_.resize(count);
    double total = 0.0;
    // The native Get1B accumulates ordered groups of 16 monomers.
    // Re-summing the groups avoids drift over translations, reversals and rollback.
    for (std::size_t first = 0; first < count; first += 16)
    {
      double batch = 0.0;
      for (std::size_t i = first; i < std::min(first + 16, count); ++i)
      {
        const auto position = xyz.begin() + 9 * i;
        auto& row = rows_[i];
        if (!row.valid || !std::equal(row.xyz.begin(), row.xyz.end(), position))
        {
          std::vector<std::size_t> outOfRange;
          const double value = e1b::get_1b_energy(monomer, 1, {position, position + 9}, outOfRange);
          if (!outOfRange.empty() || !std::isfinite(value))
            return system.OneBodyEnergy(false);
          std::copy_n(position, 9, row.xyz.begin());
          row.energy = value;
          row.valid = true;
        }
        batch += row.energy;
      }
      total += batch;
    }
    return total;
#else
    return system.OneBodyEnergy(false);
#endif
  }
};
}  // namespace raspa_mbx
