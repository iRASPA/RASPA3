module;

module framework_pairs;

import std;
import framework;
import connectivity_table;
import intra_molecular_exclusions;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;

namespace
{
// Old checkpoints and custom frameworks can lack an exclusion table. Their
// public connectivity, definitions and groups can change in place. Compare
// those inputs exactly before reusing a derived topology on this thread.
struct ExplicitTopology
{
  using Pair = std::array<std::size_t, 2>;
  ConnectivityTable graph;
  std::vector<std::size_t> key, scratch;
  std::vector<Pair> special;
  std::vector<std::array<std::uint32_t, 2>> excluded;

  void update(const Framework& framework);
};

void ExplicitTopology::update(const Framework& framework)
{
  const auto& connectivity = framework.connectivityTable;
  const auto& terms = framework.intraMolecularPotentials;
  scratch.clear();
  scratch.insert(scratch.end(), {framework.rigid, framework.mixed, framework.excludeIntra12Interactions,
                                 framework.excludeIntra13Interactions, framework.excludeIntraBondInteractions,
                                 framework.excludeIntraBendInteractions, framework.intra14ChargeChargeScaling != 1.0,
                                 terms.bonds.size(), terms.bends.size(), framework.groups.size()});
  for (const auto& bond : terms.bonds)
    scratch.insert(scratch.end(), bond.identifiers.begin(), bond.identifiers.end());
  for (const auto& bend : terms.bends)
    scratch.insert(scratch.end(), {bend.identifiers[0], bend.identifiers[2]});
  for (const auto& group : framework.groups)
  {
    scratch.insert(scratch.end(), {static_cast<std::size_t>(group.type), group.atoms.size()});
    scratch.insert(scratch.end(), group.atoms.begin(), group.atoms.end());
  }
  scratch.insert(scratch.end(), framework.atomGroupIds.begin(), framework.atomGroupIds.end());
  if (key == scratch && graph.numberOfBeads == connectivity.numberOfBeads &&
      graph.table == connectivity.table && graph.adjacency == connectivity.adjacency) return;

  key.clear();
  graph = connectivity;
  std::set<Pair> excludedPairs;
  // A bonded pair is excluded when the construction leaves it out of the Coulomb pairs (Framework, the 1-2 / bond and
  // 1-3 / bend exclusion flags, and a rigid group) or scales it (the 1-4 pairs at a scaling other than one); decided
  // from the topology and not from the list, which holds a pair once per periodic image in a small cell
  // (regenerateVanDerWaalsImageList) and so lists an excluded pair at its other images.
  std::set<std::array<std::size_t, 2>> pairs12;
  std::set<std::array<std::size_t, 2>> pairs13;
  std::set<std::array<std::size_t, 2>> definedBondPairs;
  std::set<std::array<std::size_t, 2>> definedBendPairs;
  for (const BondPotential& bond : framework.intraMolecularPotentials.bonds)
  {
    definedBondPairs.insert(
        {std::min(bond.identifiers[0], bond.identifiers[1]), std::max(bond.identifiers[0], bond.identifiers[1])});
  }
  for (const BendPotential& bend : framework.intraMolecularPotentials.bends)
  {
    definedBendPairs.insert(
        {std::min(bend.identifiers[0], bend.identifiers[2]), std::max(bend.identifiers[0], bend.identifiers[2])});
  }
  const auto excludeIfLeftOutOrScaled = [&](const std::array<std::size_t, 2>& pair)
  {
    if (framework.isFixedAtom(pair[0]) && framework.isFixedAtom(pair[1])) return;
    const bool is12 = pairs12.contains(pair);
    const bool is13 = !is12 && pairs13.contains(pair);
    const bool leftOut = (framework.excludeIntra12Interactions && is12) ||
                         (framework.excludeIntraBondInteractions && definedBondPairs.contains(pair)) ||
                         (framework.excludeIntra13Interactions && is13) ||
                         (framework.excludeIntraBendInteractions && definedBendPairs.contains(pair)) ||
                         framework.isInsideFixedOrRigidGroup(pair);
    const bool scaled14 = !is12 && !is13 && framework.intra14ChargeChargeScaling != 1.0;
    if (leftOut || scaled14) excludedPairs.insert(pair);
  };
  if (framework.excludeIntraBondInteractions)
    for (const auto& pair : definedBondPairs) excludeIfLeftOutOrScaled(pair);
  if (framework.excludeIntraBendInteractions)
    for (const auto& pair : definedBendPairs) excludeIfLeftOutOrScaled(pair);
  special.clear();
  if (!framework.connectivityTable.empty())
  {
    for (const std::array<std::size_t, 2>& bond : framework.connectivityTable.findAllBonds())
    {
      pairs12.insert({std::min(bond[0], bond[1]), std::max(bond[0], bond[1])});
    }
    for (const std::array<std::size_t, 3>& bend : framework.connectivityTable.findAllBends())
    {
      pairs13.insert({std::min(bend[0], bend[2]), std::max(bend[0], bend[2])});
    }
    for (const std::array<std::size_t, 2>& pair : pairs12) excludeIfLeftOutOrScaled(pair);
    for (const std::array<std::size_t, 2>& pair : pairs13) excludeIfLeftOutOrScaled(pair);
    for (const std::array<std::size_t, 4>& torsion : framework.connectivityTable.findAllTorsions())
    {
      const Pair pair{std::min(torsion[0], torsion[3]), std::max(torsion[0], torsion[3])};
      if (pair[0] == pair[1] || pairs12.contains(pair) || pairs13.contains(pair)) continue;
      special.push_back(pair);
      excludeIfLeftOutOrScaled(pair);
    }
  }
  for (const FrameworkGroup& group : framework.groups)
  {
    if (!group.isRigidBody()) continue;
    for (std::size_t a = 0; a < group.atoms.size(); ++a)
    {
      for (std::size_t b = a + 1; b < group.atoms.size(); ++b)
      {
        excludedPairs.insert({std::min(group.atoms[a], group.atoms[b]), std::max(group.atoms[a], group.atoms[b])});
      }
    }
  }
  std::ranges::sort(special);
  special.erase(std::ranges::unique(special).begin(), special.end());
  excluded.clear();
  for (auto [i, j] : excludedPairs)
    excluded.push_back({static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j)});
  key = scratch;
}

const ExplicitTopology& explicitTopology(const Framework& host)
{
  thread_local ExplicitTopology state;
  state.update(host);
  return state;
}
}  // namespace

std::span<const std::array<std::size_t, 2>> Interactions::explicitFramework14Pairs(const Framework& host)
{
  return explicitTopology(host).special;
}

std::span<const std::array<std::uint32_t, 2>> Interactions::frameworkChargePairs(const Framework& host)
{
  if (!host.usesImplicitPairs()) return explicitTopology(host).excluded;
  const auto& topology = host.intraMolecularPotentials.exclusions;
  const auto fixed = host.numberOfFixedAtoms();
  if (fixed < 2 && topology.scaledPairs.empty()) return topology.pairs;

  // Both inputs are sorted and disjoint. A scaled host charge has its
  // own Coulomb completion and must also be excluded from the Fourier sum.
  struct ChargeCache
  {
    std::size_t fixed{};
    std::vector<std::array<std::uint32_t, 2>> excluded, merged;
    std::vector<IntraMolecularExclusions::ScaledPair> scaled;
    bool valid{};
  };
  thread_local ChargeCache cache;
  if (cache.valid && cache.fixed == fixed && cache.excluded == topology.pairs && cache.scaled == topology.scaledPairs)
    return cache.merged;

  cache.valid = false;
  auto& pairs = cache.merged;
  pairs.clear();
  pairs.reserve(topology.pairs.size() + topology.scaledPairs.size());
  auto next = topology.pairs.begin();
  const auto append = [&](const std::array<std::uint32_t, 2>& pair)
  {
    if (pair[1] >= fixed) pairs.push_back(pair);
  };
  for (const auto& scaled : topology.scaledPairs)
  {
    if (scaled.scalingCoulomb == 1.0) continue;
    const std::array pair{scaled.atomA, scaled.atomB};
    while (next != topology.pairs.end() && *next < pair) append(*next++);
    append(pair);
  }
  while (next != topology.pairs.end()) append(*next++);
  cache.fixed = fixed;
  cache.excluded = topology.pairs;
  cache.scaled = topology.scaledPairs;
  cache.valid = true;
  return pairs;
}
