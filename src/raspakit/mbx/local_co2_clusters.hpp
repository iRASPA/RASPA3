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
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "bblock/system.h"

#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int raspa_gpu_co2_trimer_batch(int, const double*, double*) __attribute__((weak));
extern "C" int raspa_gpu_co2_trimer_sites(int, const double*, int, const int*, const double*, const double*, double*) __attribute__((weak));
extern "C" void* raspa_co2_trimer_create() __attribute__((weak));
extern "C" void raspa_co2_trimer_destroy(void*) __attribute__((weak));
extern "C" int raspa_gpu_co2_trimer_state(void*, int, const double*, const double*, const double*, int, int, int, int,
                                          int, int, const int*, double*) __attribute__((weak));
#else
inline constexpr auto raspa_gpu_co2_trimer_sites = static_cast<int (*)(int,const double*,int,const int*,const double*,const double*,double*)>(nullptr);
inline constexpr auto raspa_gpu_co2_trimer_batch = static_cast<int (*)(int, const double*, double*)>(nullptr);
inline constexpr auto raspa_co2_trimer_create = static_cast<void* (*)()>(nullptr);
inline constexpr auto raspa_co2_trimer_destroy = static_cast<void (*)(void*)>(nullptr);
inline constexpr auto raspa_gpu_co2_trimer_state =
    static_cast<int (*)(void*, int, const double*, const double*, const double*, int, int, int, int, int, int,
                        const int*, double*)>(nullptr);
#endif

namespace raspa_co2_clusters
{
inline bool gpuCO2TrimerStateAvailable()
{
  return raspa_co2_trimer_create && raspa_co2_trimer_destroy && raspa_gpu_co2_trimer_state;
}
using Coordinates = std::vector<double>;
constexpr std::size_t noMolecule = std::numeric_limits<std::size_t>::max();

// Pair and trimer exclusions are independent MBX input settings.
inline bool ignoredHomogeneousTerm(const auto& groups, std::size_t order, const std::string& monomer)
{
  return std::any_of(groups.begin(), groups.end(), [&](const auto& group) {
    return group.size() == order && std::all_of(group.begin(), group.end(),
                                                [&](const auto& id) { return id == monomer; });
  });
}

inline bool supported(bblock::System& system, const std::string& monomer = "co2", bool includeTrimer = true)
{
  if (std::strcmp(MBX_VERSION, "1.4.0") != 0) return false;
  if (monomer != "co2" && (includeTrimer || monomer != "co2cm590")) return false;
  const auto box = system.GetBox();
  const double r2 = system.Get2bCutoff(), r3 = includeTrimer ? system.Get3bCutoff() : 0.0;
  if (box.size() != 9 || !(r2 > 0.0) || (includeTrimer && !(r3 > 0.0))) return false;
  if (!system.GetFFMons().empty() || ignoredHomogeneousTerm(system.Get2bIgnorePoly(), 2, monomer) ||
      (includeTrimer && ignoredHomogeneousTerm(system.Get3bIgnorePoly(), 3, monomer))) return false;
  for (const auto& pair : system.GetTTMnrgPairs())
    if (pair.first == monomer && pair.second == monomer) return false;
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
// The margin of 128 eps is for carbons in the central cell, where every caller has put them with
// systools::FixMonomerCoordinates, however far a molecule has drifted in RASPA. The fractions then round off by a
// few eps; those of coordinates many cells away would need a margin that grows with that distance.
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
  static const bool verify = [] {
    const char* v=std::getenv("MBX_VERIFY_GPU_CO2_TRIMERS");
    return v && std::strcmp(v,"1")==0;
  }();
  std::vector<double> packed;
  std::vector<int> keys;
  const bool keyed = raspa_gpu_co2_trimer_sites && next.xyz.size()/9 <= static_cast<std::size_t>(INT_MAX);
  std::array<Coordinates,3> coords{Coordinates(9), Coordinates(9), Coordinates(9)};
  for (std::size_t at=0; at<clusters.size(); at+=3) {
    const auto start=clusters.begin()+at;
    if(added!=noMolecule && std::find(start,start+3,added)==start+3)continue;
    Cluster term;
    std::copy_n(start,3,term.members.begin());
    if(keyed)for(auto id:term.members)keys.push_back(static_cast<int>(id));
    if(!keyed || verify) {
      for(std::size_t k=0;k<3;++k)std::copy_n(next.xyz.data()+9*term.members[k],9,coords[k].data());
      systools::GetCloseTrimerImage(box,inverse,3,3,3,1,coords[0],coords[1],coords[2]);
      for(auto& coord:coords)packed.insert(packed.end(),coord.begin(),coord.end());
    }
    next.clusters.push_back(term);
  }
  const auto n=next.clusters.size()-insertion;
  if(!n)return;
  if(n>static_cast<std::size_t>(INT_MAX))throw std::length_error("CO2 trimer batch is too large");
  std::vector<double> values(n);
  const int status=keyed ? raspa_gpu_co2_trimer_sites(static_cast<int>(next.xyz.size()/9),next.xyz.data(),
                              static_cast<int>(n),keys.data(),box.data(),inverse.data(),values.data()) :
                          raspa_gpu_co2_trimer_batch(static_cast<int>(n),packed.data(),values.data());
  if(status)throw std::runtime_error("CO2 trimer CUDA evaluation failed");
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

// Native MBX orders neighbors by distance from their central atom. Preserve this
// order for the CO2 PIP. Under supported(), any neighbor inside the cutoff has
// one periodic image and all three fractional separations have magnitude < 1/2.
inline bool incidentCO2Trimers(const Coordinates& xyz, std::size_t moved, double cutoff,
                               const Coordinates& box, const Coordinates& inv, std::vector<std::size_t>& list)
{
  using Point = std::array<double,3>;
  struct Neighbor { std::size_t id; Point dr; double squared; };
  const std::size_t n=xyz.size()/9;
  std::vector<Point> frac(n);
  const auto project=[](const Coordinates& mat,const double* v,std::size_t k){
    return mat[k]*v[0]+mat[k+3]*v[1]+mat[k+6]*v[2];
  };
  double scale=1.;
  for(auto length:box)scale=std::max(scale,std::abs(length));
  for(std::size_t i=0;i<n;++i)for(std::size_t k=0;k<3;++k){
    frac[i][k]=project(inv,xyz.data()+9*i,k);
    if(!std::isfinite(frac[i][k])||std::abs(frac[i][k])>4.)return false;
  }
  const double r2=cutoff*cutoff;
  const double guard=1024*std::numeric_limits<double>::epsilon()*scale*std::max(1.,cutoff);
  const auto relative=[&](std::size_t i,std::size_t j){
    Point offset{},dr{};
    for(std::size_t a=0;a<3;++a)offset[a]=std::nearbyint(frac[j][a]-frac[i][a]);
    for(std::size_t a=0;a<3;++a)dr[a]=xyz[9*j+a]-xyz[9*i+a]-project(box,offset.data(),a);
    return dr;
  };
  const auto norm2=[](const Point& p){return p[0]*p[0]+p[1]*p[1]+p[2]*p[2];};
  std::vector<Neighbor> neighbors;
  for(std::size_t c=0;c<n;++c){
    if(c!=moved){
      const double d2=norm2(relative(c,moved));
      if(std::abs(d2-r2)<=guard){list.clear();return false;}
      if(d2>r2)continue;
    }
    neighbors.clear();
    for(std::size_t j=0;j<n;++j)if(j!=c){
      const auto dr=relative(c,j);const double d2=norm2(dr);
      if(std::abs(d2-r2)<=guard){list.clear();return false;}
      if(d2<r2)neighbors.push_back({j,dr,d2});
    }
    std::sort(neighbors.begin(),neighbors.end(),[](const auto& a,const auto& b){return a.squared<b.squared;});
    for(std::size_t k=1;k<neighbors.size();++k)if(neighbors[k].squared-neighbors[k-1].squared<=guard){
      list.clear();return false;
    }
    for(std::size_t j=0;j<neighbors.size();++j)for(std::size_t k=j+1;k<neighbors.size();++k){
      const auto& a=neighbors[j];const auto& b=neighbors[k];
      if(c!=moved&&a.id!=moved&&b.id!=moved)continue;
      Point diff{};for(std::size_t axis=0;axis<3;++axis)diff[axis]=a.dr[axis]-b.dr[axis];
      const auto d2=norm2(diff);
      if(std::abs(d2-r2)<=guard){list.clear();return false;}
      if(d2>r2||(c<a.id&&c<b.id))list.insert(list.end(),{c,a.id,b.id});
    }
  }
  return true;
}

inline void addTerms(Snapshot& next, std::size_t order, std::size_t added, double cutoff, const Coordinates& box,
                     const Coordinates& inv, const std::vector<std::size_t>& first, bool gpuTrimers)
{
  const auto& xyz = next.xyz;
  const std::size_t n = xyz.size() / 9;
  if (n < order) return;
  std::vector<std::size_t> clusters;
  const bool direct=order==3 && gpuTrimers && raspa_gpu_co2_trimer_sites && added!=noMolecule &&
                    incidentCO2Trimers(xyz,added,cutoff,box,inv,clusters);
  if (!direct) {
    std::vector<int> tags(3*n);
    std::iota(tags.begin(),tags.end(),1);
    systools::AddClusters(order,cutoff,candidateCenters(xyz,added,cutoff,inv),n,true,box,inv,xyz,first,
                          std::vector<std::size_t>(n,1),tags,clusters,false);
  }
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

// Device-resident 4-slot CO2 3B state ledger matching water_trimer's packed
// stream-return interface so active CO2 trimers overlap with electrostatics.
struct GPUTrimerCache
{
  struct Term
  {
    std::array<std::size_t, 3> key{};
    int gpuIndex{};
    bool operator<(const Term& other) const { return key < other.key; }
    bool touches(std::size_t id) const { return key[0] == id || key[1] == id || key[2] == id; }
  };
  using Row = std::vector<Term>;
  struct State
  {
    Coordinates xyz;
    std::vector<std::shared_ptr<const Row>> byCenter;
    double total{};
    int gpuSlot{-1};
    unsigned depth{};
  };
  struct Scratch
  {
    std::vector<int> packed, centers, offsets, ids;
    Row terms;
    void clear()
    {
      packed.clear();
      centers.clear();
      offsets.clear();
      ids.clear();
      terms.clear();
    }
  };

  std::vector<State> states_;
  Coordinates box_;
  double cutoff_{};
  std::shared_ptr<void> gpu_;
  std::size_t nextTerm_{}, arenaLimit_{};
  bool nativeChecked_{false};

  static void enumerateNew(const Coordinates& xyz, std::size_t added, double cutoff, const Coordinates& box,
                           const Coordinates& inverse, const std::vector<std::size_t>& first,
                           std::vector<std::size_t>& clusters)
  {
    clusters.clear();
    const std::size_t n = xyz.size() / 9;
    if (n < 3) return;
    if (added != noMolecule && incidentCO2Trimers(xyz, added, cutoff, box, inverse, clusters)) return;
    std::vector<int> tags(3 * n);
    std::iota(tags.begin(), tags.end(), 1);
    systools::AddClusters(3, cutoff, candidateCenters(xyz, added, cutoff, inverse), n, true, box, inverse, xyz, first,
                          std::vector<std::size_t>(n, 1), tags, clusters, false);
  }

  static void gpuKeys(const std::vector<std::size_t>& clusters, std::size_t added, std::size_t first,
                      std::vector<int>& packed, Row& terms)
  {
    terms.reserve(clusters.size() / 3);
    packed.reserve(clusters.size());
    for (std::size_t at = 0; at < clusters.size(); at += 3)
    {
      // Preserve native MBX distance-ordered neighbors (key[1], key[2]) for CO2 PIP.
      Term term{{clusters[at], clusters[at + 1], clusters[at + 2]}, 0};
      if (added != noMolecule && !term.touches(added)) continue;
      if (first + terms.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("CO2 trimer GPU ledger capacity");
      term.gpuIndex = static_cast<int>(first + terms.size());
      terms.push_back(term);
      for (const auto id : term.key) packed.push_back(static_cast<int>(id));
    }
    std::sort(terms.begin(), terms.end());
  }

  // Surviving molecule indices shift monotonically on GCMC insertion/deletion,
  // preserving MBX neighbor order and surviving device ledger energies.
  static void reindexRows(const State& parent, State& next, std::size_t n, const Change& change)
  {
    const auto reindex = [&](std::size_t id)
    {
      if (change.removed != noMolecule && id > change.removed) --id;
      if (change.added != noMolecule && id >= change.added) ++id;
      return id;
    };
    next.byCenter.resize(n);
    if (change.added != noMolecule) next.byCenter[change.added] = std::make_shared<const Row>();
    for (std::size_t i = 0; i < parent.byCenter.size(); ++i)
    {
      if (i == change.removed) continue;
      const auto& old = *parent.byCenter[i];
      Row row;
      row.reserve(old.size());
      for (auto term : old)
      {
        if (change.removed != noMolecule && term.touches(change.removed)) continue;
        for (auto& id : term.key) id = reindex(id);
        row.push_back(term);
      }
      next.byCenter[reindex(i)] = std::make_shared<const Row>(std::move(row));
    }
  }

  double evaluate(bblock::System& system, std::size_t& updates, std::size_t& rebuilds)
  {
    const auto cell = system.GetBox(), inverse = InvertUnitCell(cell);
    const double cutoff = system.Get3bCutoff();
    if (gpu_ && gpu_.use_count() > 1)
    {
      states_.clear();
      gpu_.reset();
      nextTerm_ = arenaLimit_ = 0;
      nativeChecked_ = false;
    }
    if (box_ != cell || cutoff_ != cutoff)
    {
      states_.clear();
      nextTerm_ = arenaLimit_ = 0;
      if (cutoff_ != cutoff) nativeChecked_ = false;
      box_ = cell;
      cutoff_ = cutoff;
    }
    auto xyz = system.GetRealXyz();
    const std::size_t n = xyz.size() / 9;
    if (n < 3)
    {
      if (n) system.SetPBC(cell);
      return 0.0;
    }
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max() / 9))
      throw std::overflow_error("CO2 trimer molecule count");
    if (!gpu_)
    {
      gpu_ = std::shared_ptr<void>(raspa_co2_trimer_create(), raspa_co2_trimer_destroy);
      if (!gpu_) throw std::bad_alloc();
    }
    const auto first = firstAtoms(n);
    systools::FixMonomerCoordinates(xyz, cell, inverse, std::vector<std::size_t>(n, 3), first);

    auto base = states_.end();
    Change change;
    for (auto it = states_.begin(); it != states_.end(); ++it)
    {
      const auto delta = singleChange(it->xyz, xyz);
      if (!delta) continue;
      if (delta->added == noMolecule && delta->removed == noMolecule)
      {
        std::rotate(states_.begin(), it, it + 1);
        system.SetPBC(cell);
        return states_.front().total;
      }
      if (base == states_.end() || it->depth < base->depth)
      {
        base = it;
        change = *delta;
      }
    }
    if (arenaLimit_ && nextTerm_ >= arenaLimit_)
    {
      states_.clear();
      nextTerm_ = 0;
      base = states_.end();
    }

    const bool local = base != states_.end();
    const bool population = local && (change.removed == noMolecule || change.added == noMolecule);
    State next;
    std::vector<std::size_t> clusters;
    int parentSlot = -1;
    if (local)
    {
      std::rotate(states_.begin(), base, base + 1);
      const auto& parent = states_.front();
      next.depth = parent.depth + 1;
      if (population)
      {
        reindexRows(parent, next, n, change);
        if (change.added != noMolecule) enumerateNew(xyz, change.added, cutoff, cell, inverse, first, clusters);
      }
      else
      {
        parentSlot = parent.gpuSlot;
        next.byCenter = parent.byCenter;
        enumerateNew(xyz, change.added, cutoff, cell, inverse, first, clusters);
      }
      ++updates;
    }
    else
    {
      enumerateNew(xyz, noMolecule, cutoff, cell, inverse, first, clusters);
      next.byCenter.resize(n);
      ++rebuilds;
    }

    std::array<bool, 4> used{};
    for (const auto& state : states_) used[state.gpuSlot] = true;
    next.gpuSlot = static_cast<int>(std::find(used.begin(), used.end(), false) - used.begin());
    if (next.gpuSlot == 4) throw std::logic_error("CO2 trimer candidate slots exhausted");

    thread_local Scratch scratch;
    scratch.clear();
    auto& packed = scratch.packed;
    auto& gpuCenters = scratch.centers;
    auto& rowOffsets = scratch.offsets;
    auto& termIDs = scratch.ids;
    auto& newTerms = scratch.terms;
    rowOffsets.push_back(0);
    gpuKeys(clusters, local ? change.added : noMolecule, nextTerm_, packed, newTerms);

    std::vector<bool> affected(n, !local || population);
    if (local && !population)
    {
      const auto& parent = states_.front();
      for (const auto c : candidateCenters(parent.xyz, change.removed, cutoff, inverse)) affected[c] = true;
      for (const auto c : candidateCenters(xyz, change.added, cutoff, inverse)) affected[c] = true;
      for (const auto& t : newTerms) affected[t.key[0]] = true;
    }

    next.xyz = std::move(xyz);
    auto firstNew = newTerms.begin();
    for (std::size_t i = 0; i < n; ++i)
    {
      if (!affected[i]) continue;
      auto endNew = firstNew;
      while (endNew != newTerms.end() && endNew->key[0] == i) ++endNew;
      Row row;
      if (local && !population)
      {
        const auto& old = *next.byCenter[i];
        if (firstNew == endNew &&
            std::none_of(old.begin(), old.end(), [&](const Term& term) { return term.touches(change.removed); }))
          continue;
        row.reserve(old.size() + static_cast<std::size_t>(endNew - firstNew));
        auto candidate = firstNew;
        for (const auto& entry : old)
        {
          if (entry.touches(change.removed)) continue;
          while (candidate != endNew && *candidate < entry) row.push_back(*candidate++);
          row.push_back(entry);
        }
        row.insert(row.end(), candidate, endNew);
      }
      else if (population)
      {
        const auto& old = *next.byCenter[i];
        row.reserve(old.size() + static_cast<std::size_t>(endNew - firstNew));
        auto candidate = firstNew;
        for (const auto& entry : old)
        {
          while (candidate != endNew && *candidate < entry) row.push_back(*candidate++);
          row.push_back(entry);
        }
        row.insert(row.end(), candidate, endNew);
      }
      else
      {
        row.assign(firstNew, endNew);
      }
      gpuCenters.push_back(static_cast<int>(i));
      if (row.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()) - termIDs.size())
        throw std::overflow_error("CO2 trimer row count");
      for (const auto& term : row) termIDs.push_back(term.gpuIndex);
      rowOffsets.push_back(static_cast<int>(termIDs.size()));
      next.byCenter[i] = std::make_shared<const Row>(std::move(row));
      firstNew = endNew;
    }

    packed.insert(packed.end(), gpuCenters.begin(), gpuCenters.end());
    packed.insert(packed.end(), rowOffsets.begin(), rowOffsets.end());
    packed.insert(packed.end(), termIDs.begin(), termIDs.end());
    double out[2]{};
    const int status = raspa_gpu_co2_trimer_state(
        gpu_.get(), static_cast<int>(n), next.xyz.data(), cell.data(), inverse.data(), next.gpuSlot, parentSlot,
        static_cast<int>(nextTerm_), static_cast<int>(newTerms.size()), static_cast<int>(gpuCenters.size()),
        static_cast<int>(termIDs.size()), packed.data(), out);
    if (status) throw std::runtime_error("CO2 trimer CUDA state evaluation failed");
    nextTerm_ += newTerms.size();
    if (!local) arenaLimit_ = std::max<std::size_t>(1u << 20, 8 * newTerms.size());
    if (!std::isfinite(out[0]) || !std::isfinite(out[1]) ||
        !(64 * std::numeric_limits<double>::epsilon() * out[1] < 1.e-8))
    {
      ++trimerFallbacks().numerical;
      ++trimerFallbacks().native;
      ++rebuilds;
      return system.ThreeBodyEnergy(false);
    }
    system.SetPBC(cell);
    static const bool verify = []
    {
      const char* v = std::getenv("MBX_VERIFY_GPU_CO2_TRIMERS");
      return v && std::strcmp(v, "1") == 0;
    }();
    if (verify || (!local && !nativeChecked_))
    {
      const double reference = system.ThreeBodyEnergy(false);
      const double residual = std::abs(out[0] - reference);
      if (verify)
      {
        static thread_local TrimerVerification stats;
        ++stats.compared;
        stats.maximum = std::max(stats.maximum, residual);
      }
      const double tolerance = std::max(1.e-8, 256.0 * std::numeric_limits<double>::epsilon() * out[1]);
      if (!std::isfinite(residual) || residual > tolerance)
        throw std::runtime_error("CO2 trimer GPU/native 3B energy difference exceeds tolerance");
      nativeChecked_ = true;
    }
    next.total = out[0];
    if (states_.size() == 3) states_.pop_back();
    states_.insert(states_.begin(), std::move(next));
    return states_.front().total;
  }
};

struct Cache
{
  std::array<std::vector<Snapshot>, 2> states;
  Coordinates box;
  std::array<double, 2> cutoffs{};
  GPUTrimerCache gpuTrimers_;

  double evaluate(bblock::System& system, std::size_t order, std::size_t& updates, std::size_t& rebuilds,
                  bool gpuTrimers = false)
  {
    if (order == 3 && gpuTrimers && gpuCO2TrimerStateAvailable())
      return gpuTrimers_.evaluate(system, updates, rebuilds);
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
