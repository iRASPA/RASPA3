// Short-range, energy-only CO2 MB-nrg terms. The host contributes to other terms.
#pragma once

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>

#include "bblock/system.h"

#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int raspa_gpu_co2_trimer_batch(int, const double*, double*) __attribute__((weak));
#else
inline constexpr auto raspa_gpu_co2_trimer_batch = static_cast<int (*)(int, const double*, double*)>(nullptr);
#endif

namespace raspa_co2_clusters
{
using Coordinates = std::vector<double>;
constexpr std::size_t noMolecule = std::numeric_limits<std::size_t>::max();

inline bool supported(bblock::System& system)
{
  if (std::strcmp(MBX_VERSION, "1.4.0") != 0) return false;
  const auto box = system.GetBox();
  const double r2 = system.Get2bCutoff(), r3 = system.Get3bCutoff();
  if (box.size() != 9 || !(r2 > 0.0 && r3 > 0.0)) return false;
  const auto ignored = [](const auto& lists, std::size_t order)
  {
    return std::any_of(lists.begin(), lists.end(),
                       [&](const auto& group)
                       {
                         return group.size() == order &&
                                std::all_of(group.begin(), group.end(), [](const auto& id) { return id == "co2"; });
                       });
  };
  if (ignored(system.Get2bIgnorePoly(), 2) || ignored(system.Get3bIgnorePoly(), 3)) return false;
  for (const auto& pair : system.GetTTMnrgPairs())
    if (pair.first == "co2" && pair.second == "co2") return false;
  const auto inverse = InvertUnitCell(box);
  for (std::size_t axis = 0; axis < 3; ++axis)
  {
    const double reciprocalLength = std::hypot(inverse[axis], inverse[axis + 3], inverse[axis + 6]);
    // MBX's periodic cluster list assumes no image duplicates within the search sphere.
    if (!(reciprocalLength > 0.0 && 2.0 * std::max(r2, r3) * reciprocalLength < 1.0)) return false;
  }
  return true;
}

struct Change
{
  std::size_t removed{noMolecule}, added{noMolecule};
};

// RASPA preserves component order, replaces in place, appends insertions, and erases deletions.
// Match each surviving nine-coordinate record exactly; more than one change triggers a rebuild.
inline std::optional<Change> singleChange(const Coordinates& from, const Coordinates& to)
{
  const std::size_t n = from.size() / 9, m = to.size() / 9;
  if (n > m + 1 || m > n + 1) return {};
  const std::size_t common = std::min(n, m) * 9;
  const auto different = std::mismatch(from.begin(), from.begin() + common, to.begin()).first;
  const auto i = static_cast<std::size_t>(different - from.begin()) / 9;
  if (i == n && i == m) return Change{};
  const auto removed = m <= n ? i : noMolecule, added = n <= m ? i : noMolecule;
  if (!std::equal(from.begin() + 9 * (i + (removed != noMolecule)), from.end(),
                  to.begin() + 9 * (i + (added != noMolecule))))
    return {};
  return Change{removed, added};
}

struct Cluster
{
  std::array<std::size_t, 3> members{};
  double energy{};
};
enum class ClusterState
{
  Native,
  SingleChangeSeen,
  Ready,
  IllConditioned
};

struct Snapshot
{
  Coordinates xyz;
  std::vector<Cluster> clusters;
  double energy{};
  ClusterState state{ClusterState::Native};
  unsigned depth{};  ///< Single-molecule updates since the energy of MBX itself.
};

// The distance from a periodic neighbor projected on each reciprocal lattice vector bounds
// its wrapped fractional displacement. This selects a superset of native centers in a
// triclinic cell; the two bonds defining an open trimer need not meet at the moved molecule.
inline std::vector<std::size_t> candidateCenters(const Coordinates& xyz, std::size_t added, double cutoff,
                                                 const Coordinates& inv)
{
  const std::size_t n = xyz.size() / 9;
  std::vector<std::size_t> centers;
  if (added == noMolecule)
  {
    centers.resize(n);
    std::iota(centers.begin(), centers.end(), 0);
    return centers;
  }
  std::array<double, 3> limits;
  for (std::size_t k = 0; k < 3; ++k)
    limits[k] = cutoff * std::hypot(inv[k], inv[k + 3], inv[k + 6]) + 128 * std::numeric_limits<double>::epsilon();
  for (std::size_t i = 0; i < n; ++i)
  {
    const double x = xyz[9 * i] - xyz[9 * added], y = xyz[9 * i + 1] - xyz[9 * added + 1],
                 z = xyz[9 * i + 2] - xyz[9 * added + 2];
    bool near = true;
    for (std::size_t k = 0; k < 3; ++k)
    {
      const double f = inv[k] * x + inv[k + 3] * y + inv[k + 6] * z;
      if (std::abs(f - std::nearbyint(f)) > limits[k])
      {
        near = false;
        break;
      }
    }
    if (near) centers.push_back(i);
  }
  return centers;
}

struct TrimerFallbacks
{
  std::size_t native{}, missedParent{}, warmup{}, numerical{};
  ~TrimerFallbacks()
  {
    if (native)
      std::fprintf(stderr, "MBX_GPU_CO2_TRIMER_NATIVE calls=%zu missing=%zu warmup=%zu numerical=%zu\n", native,
                   missedParent, warmup, numerical);
  }
};
inline TrimerFallbacks& trimerFallbacks()
{
  static thread_local TrimerFallbacks value;
  return value;
}
struct TrimerVerification
{
  std::size_t compared{};
  double maximum{};
  ~TrimerVerification()
  {
    if (compared)
      std::fprintf(stderr, "MBX_GPU_CO2_TRIMER_CHECKS compared=%zu max_abs_error=%.17g\n", compared, maximum);
  }
};

inline void addGPUTrimers(Snapshot& next, const std::vector<std::size_t>& clusters, std::size_t added,
                          const Coordinates& box, const Coordinates& inverse)
{
  if (!raspa_gpu_co2_trimer_batch) throw std::runtime_error("CO2 trimer CUDA companion is unavailable");
  const auto insertion = next.clusters.size();
  std::vector<double> packed;
  std::array<Coordinates, 3> coords{Coordinates(9), Coordinates(9), Coordinates(9)};
  for (std::size_t at = 0; at < clusters.size(); at += 3)
  {
    const auto first = clusters.begin() + at;
    if (added != noMolecule && std::find(first, first + 3, added) == first + 3) continue;
    Cluster term;
    for (std::size_t k = 0; k < 3; ++k)
    {
      term.members[k] = clusters[at + k];
      std::copy_n(next.xyz.data() + 9 * term.members[k], 9, coords[k].data());
    }
    systools::GetCloseTrimerImage(box, inverse, 3, 3, 3, 1, coords[0], coords[1], coords[2]);
    for (const auto& monomer : coords) packed.insert(packed.end(), monomer.begin(), monomer.end());
    next.clusters.push_back(term);
  }
  const auto n = next.clusters.size() - insertion;
  if (!n) return;
  if (n > static_cast<std::size_t>(INT_MAX)) throw std::length_error("CO2 trimer batch is too large");
  std::vector<double> values(n);
  if (raspa_gpu_co2_trimer_batch(static_cast<int>(n), packed.data(), values.data()) != 0)
    throw std::runtime_error("CO2 trimer CUDA kernel or transfer failed");
  const static bool verify = []
  {
    const char* v = std::getenv("MBX_VERIFY_GPU_CO2_TRIMERS");
    return v && std::strcmp(v, "1") == 0;
  }();
  for (std::size_t i = 0; i < n; ++i)
  {
    if (verify)
    {
      for (std::size_t k = 0; k < 3; ++k) std::copy_n(packed.data() + 27 * i + 9 * k, 9, coords[k].data());
      const auto reference = e3b::get_3b_energy("co2", "co2", "co2", 1, coords[0], coords[1], coords[2]);
      const auto residual = std::abs(values[i] - reference);
      static thread_local TrimerVerification stats;
      ++stats.compared;
      stats.maximum = std::max(stats.maximum, residual);
      if (!std::isfinite(residual) || residual > 1e-8)
        throw std::runtime_error("CO2 trimer GPU/native 3B energy difference exceeds tolerance");
    }
    next.clusters[insertion + i].energy = values[i];
  }
}

inline void addTerms(Snapshot& next, std::size_t order, std::size_t added, double cutoff, const Coordinates& box,
                     const Coordinates& inv, const std::vector<std::size_t>& first, bool gpuTrimers)
{
  const auto& xyz = next.xyz;
  const std::size_t n = xyz.size() / 9;
  if (n < order) return;
  std::vector<int> tags(3 * n);
  std::iota(tags.begin(), tags.end(), 1);
  std::vector<std::size_t> clusters;
  systools::AddClusters(order, cutoff, candidateCenters(xyz, added, cutoff, inv), n, true, box, inv, xyz, first,
                        std::vector<std::size_t>(n, 1), tags, clusters, false);
  if (gpuTrimers && order == 3)
  {
    addGPUTrimers(next, clusters, added, box, inv);
    return;
  }
  std::array<Coordinates, 3> coords{Coordinates(9), Coordinates(9), Coordinates(9)};
  for (std::size_t at = 0; at < clusters.size(); at += order)
  {
    const auto start = clusters.begin() + at, end = start + order;
    if (added != noMolecule && std::find(start, end, added) == end) continue;
    Cluster term;
    for (std::size_t k = 0; k < order; ++k)
    {
      term.members[k] = clusters[at + k];
      std::copy_n(xyz.data() + 9 * term.members[k], 9, coords[k].data());
    }
    // Keep MBX's anchor and its native dimer/trimer images, particularly for wedges across PBC.
    if (order == 2)
    {
      systools::GetCloseDimerImage(box, inv, 3, 3, 1, coords[0].data(), coords[1].data());
      term.energy = e2b::get_2b_energy("co2", "co2", 1, coords[0], coords[1]);
    }
    else
    {
      systools::GetCloseTrimerImage(box, inv, 3, 3, 3, 1, coords[0], coords[1], coords[2]);
      term.energy = e3b::get_3b_energy("co2", "co2", "co2", 1, coords[0], coords[1], coords[2]);
    }
    next.clusters.push_back(term);
  }
}

inline std::vector<std::size_t> firstAtoms(std::size_t n)
{
  std::vector<std::size_t> first(n);
  for (std::size_t k = 0; k < n; ++k) first[k] = 3 * k;
  return first;
}

inline std::optional<double> sumTerms(const std::vector<Cluster>& clusters)
{
  // Sum the stored values directly, independent of the number of proposals since rebuilding.
  long double sum = 0, magnitude = 0;
  for (const auto& term : clusters)
  {
    sum += term.energy;
    magnitude += std::abs(term.energy);
  }
  if (!(64 * std::numeric_limits<double>::epsilon() * magnitude < 1.e-8)) return {};
  return static_cast<double>(sum);
}

struct Cache
{
  std::array<std::vector<Snapshot>, 2> states;
  Coordinates box;
  std::array<double, 2> cutoffs{};

  double evaluate(bblock::System& system, std::size_t order, std::size_t& updates, std::size_t& rebuilds,
                  bool gpuTrimers = false)
  {
    const auto cell = system.GetBox(), inverse = InvertUnitCell(cell);
    const std::array<double, 2> radii{system.Get2bCutoff(), system.Get3bCutoff()};
    if (cell != box || radii != cutoffs)
    {
      states = {};
      box = cell;
      cutoffs = radii;
    }
    const double cutoff = radii.at(order - 2);
    auto& history = states[order - 2];
    Snapshot next{system.GetRealXyz(), {}, 0.0};
    const std::size_t n = next.xyz.size() / 9;
    if (!n) return 0.0;
    const auto first = firstAtoms(n);
    // Preview the native SetPBC side effect once. On the fallback path MBX performs it itself.
    systools::FixMonomerCoordinates(next.xyz, cell, inverse, std::vector<std::size_t>(n, 3), first);
    auto base = history.end();
    Change change;
    for (auto it = history.begin(); it != history.end(); ++it)
    {
      const auto delta = singleChange(it->xyz, next.xyz);
      if (!delta) continue;
      if (delta->added == noMolecule && delta->removed == noMolecule)
      {
        std::rotate(history.begin(), it, it + 1);
        system.SetPBC(cell);
        return history.front().energy;
      }
      if (it->state == ClusterState::IllConditioned) continue;
      // (of two states alike, the one of the least depth: of a refused trial and the state it was made from,
      // both one molecule away, the state, which then is not the one that a third trial drops)
      if (base == history.end() || it->state > base->state || (it->state == base->state && it->depth < base->depth))
      {
        base = it;
        change = *delta;
      }
    }

    const auto remember = [&]()
    {
      if (history.size() == 3) history.pop_back();
      history.insert(history.begin(), std::move(next));
      return history.front().energy;
    };
    const auto native = [&]()
    {
      next.clusters.clear();
      if (gpuTrimers) ++trimerFallbacks().native;
      next.energy = order == 2 ? system.TwoBodyEnergy(false) : system.ThreeBodyEnergy(false);
      ++rebuilds;
      // (an energy that is not a number is the answer for this configuration, and no state to update from)
      if (!std::isfinite(next.energy)) return next.energy;
      return remember();
    };
    // Consecutive block endpoints may share no single-molecule parent. MBX evaluates such a
    // state with its normal threaded full sum. Save only geometry and energy until local
    // moves recur. A one-off single change between full endpoints need not build a ledger.
    if (base == history.end())
    {
      if (gpuTrimers) ++trimerFallbacks().missedParent;
      return native();
    }

    // Keep the compatible parent near the front, even if several rejected sibling trials
    // are evaluated consecutively and their original state is supplied by the outer memo.
    std::rotate(history.begin(), base, base + 1);
    auto& parent = history.front();
    if (parent.state == ClusterState::Native)
    {
      parent.state = ClusterState::SingleChangeSeen;
      next.state = ClusterState::SingleChangeSeen;
      if (gpuTrimers) ++trimerFallbacks().warmup;
      return native();
    }
    if (parent.state == ClusterState::SingleChangeSeen)
    {
      parent.clusters.clear();  // Discard any partial enumeration left by a failed MBX evaluation.
      addTerms(parent, order, noMolecule, cutoff, cell, inverse, firstAtoms(parent.xyz.size() / 9), gpuTrimers);
      const auto sum = sumTerms(parent.clusters);
      if (!sum || !(std::abs(*sum - parent.energy) < 1.e-8))
      {
        parent.clusters.clear();
        parent.state = ClusterState::IllConditioned;
        if (gpuTrimers) ++trimerFallbacks().numerical;
        return native();
      }
      parent.state = ClusterState::Ready;
    }
    next.clusters.reserve(parent.clusters.size());
    for (auto term : parent.clusters)
    {
      auto end = term.members.begin() + order;
      if (std::find(term.members.begin(), end, change.removed) != end) continue;
      // Surviving tags preserve their relative order under an insertion or deletion.
      if (change.removed == noMolecule)
      {
        for (auto k = term.members.begin(); k != end; ++k)
          if (*k >= change.added) ++*k;
      }
      else if (change.added == noMolecule)
      {
        for (auto k = term.members.begin(); k != end; ++k)
          if (*k > change.removed) --*k;
      }
      next.clusters.push_back(term);
    }
    if (change.added != noMolecule) addTerms(next, order, change.added, cutoff, cell, inverse, first, gpuTrimers);
    const auto sum = sumTerms(next.clusters);
    if (!sum)
    {
      next.state = ClusterState::IllConditioned;
      if (gpuTrimers) ++trimerFallbacks().numerical;
      return native();
    }
    system.SetPBC(cell);
    next.energy = *sum;
    next.state = ClusterState::Ready;
    next.depth = parent.depth + 1;
    ++updates;
    return remember();
  }
};
}  // namespace raspa_co2_clusters
