#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "bblock/system.h"

namespace raspa_mbx
{
// The MBX 1.4.0 scalar polynomial API consumes real atoms in the order of
// GetPairList, after GetClose*Image. Keep that order, including the trimer
// anchor. A key includes every coordinate, so it survives insertions, deletions
// and rejected moves without assuming a fixed atom count or a rigid geometry.
class NativeClusterLedger
{
  using Coordinates = std::vector<double>;
  std::map<Coordinates, double> terms_;
  Coordinates cell_;
  std::string monomer_;
  double cutoff_{};
  std::size_t atoms_{};
  bool checked_{}, disabled_{};

 public:
  // One instance per order. Settings changes and restart invalidate the owning
  // engine cache. The cell and monomer can also change within an environment.
  double evaluate(bblock::System& system, const std::string& monomer, std::size_t atoms, std::size_t order,
                  std::size_t& reused, std::size_t& evaluated, std::size_t& fallbacks)
  {
    Coordinates beforePBC;
    const auto native = [&] {
      // A second fractional-coordinate round trip could move a pair across a cutoff.
      // Restore all input sites before MBX performs its own SetPBC on a fallback.
      if (!beforePBC.empty()) system.SetXyz(std::move(beforePBC));
      return order == 2 ? system.TwoBodyEnergy(false) : system.ThreeBodyEnergy(false);
    };
    const auto fallback = [&] {
      ++fallbacks;
      return native();
    };
    const auto cell = system.GetBox();
    const auto cutoff = order == 2 ? system.Get2bCutoff() : system.Get3bCutoff();
    if (monomer != monomer_ || atoms != atoms_ || cell != cell_ || cutoff != cutoff_)
    {
      terms_.clear();
      monomer_ = monomer;
      atoms_ = atoms;
      cell_ = cell;
      cutoff_ = cutoff;
      checked_ = disabled_ = false;
    }
    const auto n = system.GetNumMon();
    if (disabled_ || std::strcmp(MBX_VERSION, "1.4.0") != 0 || cell.size() != 9 || !atoms || n < order ||
        !(cutoff > 0.0) || !system.GetTTMnrgPairs().empty() || !system.GetFFMons().empty() ||
        (order == 2 ? !system.Get2bIgnorePoly().empty() : !system.Get3bIgnorePoly().empty()))
      return fallback();
    for (std::size_t i = 0; i < n; ++i)
      if (system.GetMonId(i) != monomer || system.GetMonNumAt(i) != atoms) return fallback();
    const auto inverse = InvertUnitCell(cell);
    for (std::size_t i = 0; i < 3; ++i)
    {
      const double length = std::hypot(inverse[i], inverse[i + 3], inverse[i + 6]);
      if (!(length > 0.0 && 2 * cutoff * length < 1.0)) return fallback();
    }

    // GetRealXyz applies SetPBC, as in TwoBodyEnergy and ThreeBodyEnergy.
    beforePBC = system.GetXyz();
    const auto xyz = system.GetRealXyz();
    const auto stride = 3 * atoms;
    if (xyz.size() != stride * n) return fallback();
    const auto list = system.GetPairList(order, cutoff, 0, n, false);
    // Bound the coordinate storage to 8 MiB per order. Keep native behavior for
    // very dense systems instead of churning the entire ledger every proposal.
    const std::size_t capacity = (1u << 20) / (stride * order);
    if (list.empty() || list.size() % order || list.size() / order > capacity) return fallback();
    if (terms_.size() + list.size() / order > capacity) terms_.clear();

    std::array<Coordinates, 3> r{Coordinates(stride), Coordinates(stride), Coordinates(stride)};
    Coordinates key(stride * order);
    long double sum = 0, magnitude = 0;
    for (std::size_t k = 0; k < list.size(); k += order)
    {
      for (std::size_t j = 0; j < order; ++j)
      {
        if (list[k + j] >= n) return fallback();
        std::copy_n(xyz.data() + stride * list[k + j], stride, r[j].data());
      }
      if (order == 2)
        systools::GetCloseDimerImage(cell, inverse, atoms, atoms, 1, r[0].data(), r[1].data());
      else
        systools::GetCloseTrimerImage(cell, inverse, atoms, atoms, atoms, 1, r[0], r[1], r[2]);
      for (std::size_t j = 0; j < order; ++j)
        std::copy_n(r[j].data(), stride, key.data() + stride * j);
      if (!std::all_of(key.begin(), key.end(), [](double x) { return std::isfinite(x); })) return fallback();
      auto entry = terms_.find(key);
      if (entry == terms_.end())
      {
        const double energy = order == 2 ? e2b::get_2b_energy(monomer, monomer, 1, r[0], r[1])
                                         : e3b::get_3b_energy(monomer, monomer, monomer, 1, r[0], r[1], r[2]);
        ++evaluated;
        if (!std::isfinite(energy)) return fallback();
        entry = terms_.emplace(key, energy).first;
      }
      else
        ++reused;
      sum += entry->second;
      magnitude += std::abs(entry->second);
    }
    // No successive energy deltas. Check the first nonempty sum against the
    // native batched calculation and allow every proposal to be checked in CI.
    constexpr double tolerance = 1.e-8;  // kcal/mol
    if (!((64 + list.size() / order) * std::numeric_limits<double>::epsilon() * magnitude < tolerance))
      return fallback();
    const double value = static_cast<double>(sum);
    const auto flag = std::getenv("MBX_VERIFY_NATIVE_CLUSTERS");
    const bool verify = flag && std::strcmp(flag, "1") == 0;
    if (!checked_ || verify)
    {
      const double reference = native();
      if (!(std::abs(value - reference) <= tolerance))
      {
        disabled_ = true;
        terms_.clear();
        ++fallbacks;
        if (verify) throw std::runtime_error("MBX native cluster cache disagrees with the full scalar energy");
        return reference;
      }
      checked_ = true;
    }
    return value;
  }
};
}  // namespace raspa_mbx
