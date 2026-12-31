#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <set>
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
    bool operator==(const Family& b) const { return models == b.models && atoms == b.atoms; }
    bool operator<(const Family& b) const
    {
      return models != b.models ? models < b.models : atoms < b.atoms;
    }
  };
  struct Pending
  {
    std::array<Coordinates, 3> xyz;
    Coordinates keys;
    std::vector<std::size_t> indices;
  };
  struct FlatClusterTable
  {
    static constexpr std::uint32_t empty = std::numeric_limits<std::uint32_t>::max();
    std::size_t stride{};
    Coordinates coords;
    Coordinates values;
    std::vector<std::uint32_t> buckets;

    static std::uint64_t hashKey(const double* data, std::size_t n)
    {
      std::uint64_t h = 0x9e3779b97f4a7c15ull;
      for (std::size_t i = 0; i < n; ++i)
      {
        double v = data[i];
        if (v == 0.0) v = 0.0;  // canonicalize -0.0 -> +0.0 to match std::map equivalence
        std::uint64_t bits = 0;
        std::memcpy(&bits, &v, sizeof(bits));
        bits ^= bits >> 30;
        bits *= 0xbf58476d1ce4e5b9ull;
        bits ^= bits >> 27;
        bits *= 0x94d049bb133111ebull;
        bits ^= bits >> 31;
        h ^= bits + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
      }
      return h;
    }

    static bool equalKey(const double* a, const double* b, std::size_t n)
    {
      for (std::size_t i = 0; i < n; ++i)
        if (a[i] != b[i]) return false;
      return true;
    }

    void rehash(std::size_t newSize)
    {
      buckets.assign(newSize, empty);
      const std::size_t mask = newSize - 1;
      const std::size_t count = values.size();
      for (std::uint32_t id = 0; id < count; ++id)
      {
        const double* key = coords.data() + static_cast<std::size_t>(id) * stride;
        std::size_t slot = static_cast<std::size_t>(hashKey(key, stride)) & mask;
        while (buckets[slot] != empty) slot = (slot + 1) & mask;
        buckets[slot] = id;
      }
    }

    bool find(const double* key, std::size_t n, double& out) const
    {
      if (buckets.empty() || n != stride) return false;
      const std::size_t mask = buckets.size() - 1;
      std::size_t slot = static_cast<std::size_t>(hashKey(key, n)) & mask;
      while (true)
      {
        const std::uint32_t id = buckets[slot];
        if (id == empty) return false;
        if (equalKey(coords.data() + static_cast<std::size_t>(id) * stride, key, n))
        {
          out = values[id];
          return true;
        }
        slot = (slot + 1) & mask;
      }
    }

    void emplace(const double* key, std::size_t n, double value)
    {
      if (stride == 0) stride = n;
      if (buckets.empty())
        rehash(256);
      else if ((values.size() + 1) * 2 > buckets.size())
        rehash(buckets.size() * 2);
      const std::size_t mask = buckets.size() - 1;
      std::size_t slot = static_cast<std::size_t>(hashKey(key, n)) & mask;
      while (true)
      {
        const std::uint32_t id = buckets[slot];
        if (id == empty)
        {
          const auto nextId = static_cast<std::uint32_t>(values.size());
          coords.insert(coords.end(), key, key + n);
          values.push_back(value);
          buckets[slot] = nextId;
          return;
        }
        if (equalKey(coords.data() + static_cast<std::size_t>(id) * stride, key, n)) return;
        slot = (slot + 1) & mask;
      }
    }
  };
  using Tables = std::map<Family, FlatClusterTable>;
  Tables terms_;
  // The families whose energies have been compared with the native calculation. Without a cache ('retain' off)
  // there is no table of a family to tell a new one by, and only the very first sum was compared: a family of
  // dimers or trimers that came up later was never checked.
  std::set<Family> verified_;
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
      verified_.clear();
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
    Family family;
    bool hasLastFamily = false;
    Family lastFamily;
    Tables::iterator lastTable = terms_.end();
    Pending* lastBatch = nullptr;
    // The families of this list that have not been compared with the native calculation.
    std::set<Family> unverified;
    for (std::size_t k=0; k<list.size(); k+=order)
    {
      family.atoms = {};
      for (std::size_t j = order; j < 3; ++j) family.models[j].clear();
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
      if (!hasLastFamily || !(family == lastFamily))
      {
        lastFamily = family;
        lastTable = terms_.find(family);
        lastBatch = nullptr;
        hasLastFamily = true;
        // Asked before the table is: a remembered energy is trusted only for a family that has been compared, and
        // a family that has not asks for the comparison of this sum, also when the table has each of its clusters.
        if (!verified_.contains(family))
        {
          newFamily = true;
          unverified.insert(family);
        }
      }
      if (retain && lastTable!=terms_.end())
      {
        double cached = 0.0;
        if (lastTable->second.find(key.data(), key.size(), cached))
        {
          ++reused;
          energies[k/order]=cached;
          continue;
        }
      }
      if (retain && lastTable==terms_.end()) newFamily=true;
      if (!lastBatch) lastBatch = &batches[family];
      auto& batch = *lastBatch;
      for (std::size_t j=0; j<order; ++j)
        batch.xyz[j].insert(batch.xyz[j].end(),r[j].begin(),r[j].end());
      batch.keys.insert(batch.keys.end(), key.begin(), key.end());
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
        verified_.clear();
        ++fallbacks;
        if (verify) throw std::runtime_error("MBX native cluster cache disagrees with the full scalar energy");
        return reference;
      }
      checked_ = true;
      verified_.insert(unverified.begin(), unverified.end());
    }
    // The new energies are remembered only here, after every one of them was found finite, their sum well
    // conditioned and, with a family that had not been compared, equal to the native sum. No return above leaves an
    // energy of this list in the tables: one that was written as it was computed stayed behind when a later cluster
    // sent the sum to the native calculation, and was found, unchecked, by the next list that held its cluster.
    if (retain)
      for (const auto& [evaluatedFamily, batch] : batches)
      {
        const auto& atoms = evaluatedFamily.atoms;
        const std::size_t keyStride = 3 * (atoms[0] + atoms[1] + atoms[2]);
        auto& table = terms_[evaluatedFamily];
        for (std::size_t t = 0; t < batch.indices.size(); ++t)
        {
          storage_ += keyStride;
          table.emplace(batch.keys.data() + t * keyStride, keyStride, energies[batch.indices[t]]);
        }
      }
    return value;
  }
};
}  // namespace raspa_mbx
