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
#include "gpu-pme/generated_dispatch.h"

namespace raspa_mbx
{
// The MBX 1.4.0 scalar polynomial API consumes real atoms in the order of
// GetPairList, after GetClose*Image. Keep that order, including the trimer
// anchor. A key includes every coordinate, so it survives insertions, deletions
// and rejected moves without assuming a fixed atom count or a rigid geometry.
class NativeClusterLedger
{
  using Coordinates = std::vector<double>;
  struct Family
  {
    std::array<std::string, 3> models;
    std::array<std::size_t, 3> atoms{};
    bool operator<(const Family& b) const
    {
      return models != b.models ? models < b.models : atoms < b.atoms;
    }
  };
  struct Pending
  {
    std::array<Coordinates,3> xyz;
    std::vector<Coordinates> keys;
    std::vector<std::size_t> indices;
  };
  using Tables = std::map<Family, std::map<Coordinates,double>>;
  Tables terms_;
  Coordinates cell_;
  double cutoff_{};
  std::size_t storage_{};
  bool checked_{}, disabled_{}, generated_{};

 public:
  double evaluate(bblock::System& system, std::size_t order, bool generated, bool retain,
                  std::size_t& reused, std::size_t& evaluated, std::size_t& fallbacks, std::size_t& gpuTerms)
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
    if (cell != cell_ || cutoff != cutoff_ || generated_ != generated)
    {
      terms_.clear();
      storage_ = 0;
      cell_ = cell;
      cutoff_ = cutoff;
      generated_ = generated;
      checked_ = disabled_ = false;
    }
    const std::size_t n = system.GetNumMon();
    if (disabled_ || std::strcmp(MBX_VERSION, "1.4.0") != 0 || cell.size() != 9 || n < order ||
        !(cutoff > 0.0) || !system.GetTTMnrgPairs().empty() || !system.GetFFMons().empty() ||
        (order == 2 ? !system.Get2bIgnorePoly().empty() : !system.Get3bIgnorePoly().empty()))
      return fallback();
    std::vector<std::size_t> offset(n+1);
    std::vector<std::string> models(n);
    std::size_t maxStride = 0;
    for (std::size_t i=0; i<n; ++i)
    {
      const auto stride = 3 * system.GetMonNumAt(i);
      models[i] = system.GetMonId(i);
      if (!stride || models[i].empty()) return fallback();
      offset[i+1] = offset[i]+stride;
      maxStride = std::max(maxStride,stride);
    }
    const auto inverse = InvertUnitCell(cell);
    for (std::size_t i = 0; i < 3; ++i)
    {
      const double length = std::hypot(inverse[i], inverse[i + 3], inverse[i + 6]);
      if (!(length > 0.0 && 2 * cutoff * length < 1.0)) return fallback();
    }

    // GetRealXyz applies SetPBC, as in TwoBodyEnergy and ThreeBodyEnergy.
    beforePBC = system.GetXyz();
    const auto xyz = system.GetRealXyz();
    if (xyz.size() != offset.back()) return fallback();
    const auto list = system.GetPairList(order, cutoff, 0, n, false);
    constexpr std::size_t capacity = 1u << 20; // Coordinate doubles per order.
    if (list.empty() || list.size()%order || list.size()>capacity/maxStride) return fallback();
    if (!retain || storage_ + list.size()*maxStride > capacity)
    {
      terms_.clear();
      storage_=0;
    }
    // Preserve native list order when reducing. The same number of atoms
    // does not imply the same potential, even at identical coordinates.
    std::map<Family, Pending> batches;
    Coordinates energies(list.size()/order);
    bool newFamily=false;
    std::array<Coordinates,3> r;
    Coordinates key;
    for (std::size_t k=0; k<list.size(); k+=order)
    {
      Family family;
      auto& atoms=family.atoms;
      for (std::size_t j=0; j<order; ++j)
      {
        const auto i=list[k+j];
        if (i>=n) return fallback();
        family.models[j]=models[i];
        atoms[j]=(offset[i+1]-offset[i])/3;
        r[j].assign(xyz.data()+offset[i],xyz.data()+offset[i+1]);
      }
      if (order==2)
        systools::GetCloseDimerImage(cell,inverse,atoms[0],atoms[1],1,r[0].data(),r[1].data());
      else
        systools::GetCloseTrimerImage(cell,inverse,atoms[0],atoms[1],atoms[2],1,r[0],r[1],r[2]);
      key.clear();
      for (std::size_t j=0; j<order; ++j) key.insert(key.end(),r[j].begin(),r[j].end());
      if (!std::all_of(key.begin(),key.end(),[](double x){return std::isfinite(x);})) return fallback();
      auto table=terms_.find(family);
      if (retain && table!=terms_.end())
      {
        const auto it=table->second.find(key);
        if (it!=table->second.end())
        {
          ++reused;
          energies[k/order]=it->second;
          continue;
        }
      }
      if (retain && table==terms_.end()) newFamily=true;
      auto& batch=batches[family];
      for (std::size_t j=0; j<order; ++j)
        batch.xyz[j].insert(batch.xyz[j].end(),r[j].begin(),r[j].end());
      batch.keys.push_back(key);
      batch.indices.push_back(k/order);
    }
    for (auto& [family,batch] : batches)
    {
      const auto& id=family.models;
      const auto count=batch.indices.size();
      Coordinates values(count);
      const auto& x=batch.xyz;
      const bool device=generated && raspa_pip::batch(id[0],id[1],id[2],count,x[0],x[1],x[2],values);
      if (device) gpuTerms+=count;
      if (generated && !device) ++fallbacks;
      for (std::size_t t=0;t<count;++t)
      {
        if (!device)
        {
          for (std::size_t j=0; j<order; ++j)
          {
            auto d=3*family.atoms[j];
            r[j].assign(x[j].data()+t*d,x[j].data()+(t+1)*d);
          }
          values[t]=order==2 ? e2b::get_2b_energy(id[0],id[1],1,r[0],r[1])
                             : e3b::get_3b_energy(id[0],id[1],id[2],1,r[0],r[1],r[2]);
        }
        if (!std::isfinite(values[t])) return fallback();
        ++evaluated;
        energies[batch.indices[t]]=values[t];
        if (retain)
        {
          storage_+=batch.keys[t].size();
          terms_[family].emplace(std::move(batch.keys[t]),values[t]);
        }
      }
    }
    long double sum=0, magnitude=0;
    for (double e : energies)
    {
      sum+=e;
      magnitude+=std::abs(e);
    }
    // No successive energy deltas. Check the first nonempty sum against the
    // native batched calculation and allow every proposal to be checked in CI.
    constexpr double tolerance = 1.e-8;  // kcal/mol
    if (!((64 + list.size() / order) * std::numeric_limits<double>::epsilon() * magnitude < tolerance))
      return fallback();
    const double value = static_cast<double>(sum);
    const auto flag = std::getenv("MBX_VERIFY_NATIVE_CLUSTERS");
    const bool verify = flag && std::strcmp(flag, "1") == 0;
    if (!checked_ || newFamily || verify)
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
