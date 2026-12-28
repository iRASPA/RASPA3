#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import double3;
import atom;
import molecule;
import forcefield;
import component;
import system;
import monte_carlo;
import molecular_dynamics;
import simulationbox;
import running_energy;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import move_statistics;
import fragment;
import fragment_graph;
import cbmc_growth_plan;
import cbmc;
import cbmc_results;
import randomnumbers;
import mc_moves_reinsertion;
import intra_molecular_potentials;
import chiral_center;

// Tests for flexible rings grown with ring-closure CBMC. Rings are inferred from cycles in the
// molecule's connectivity graph. The reference molecules are united-atom cyclohexane (six cyclic
// CH2 beads, one simple ring) and trans-decalin (two fused six-membered rings).

namespace
{

ForceField makeCyclohexaneForceField()
{
  return ForceField({{"CH2_c", false, 14.02658, 0.0, 0.0, 6, false}}, {{52.5, 3.91}},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
}

Component makeCyclohexane(const ForceField& forceField, std::size_t componentId,
                          const MCMoveProbabilities& probabilities)
{
  TemporaryFile file("cyclohexane.json", molecule_fixtures::kCyclohexaneJson);
  return Component(Component::Type::Adsorbate, componentId, forceField, "cyclohexane", file.stemPath().string(), 5, 21,
                   probabilities, std::nullopt, false);
}

constexpr double kRingBondLength = 1.54;

// Every consecutive pair around the ring (including the closure bond 5-0) must stay close to the
// stiff harmonic equilibrium length; the ring must remain closed throughout the sampling.
void expectRingClosedAndReasonable(const System& system)
{
  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  constexpr std::size_t moleculeSize = 6;
  ASSERT_EQ(atoms.size() % moleculeSize, 0uz);

  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (std::size_t i = 0; i != 6; ++i)
    {
      double3 p0 = atoms[offset + i].position;
      double3 p1 = atoms[offset + (i + 1) % 6].position;
      EXPECT_NEAR((p1 - p0).length(), kRingBondLength, 0.4);
    }

    // The ring bends stay in a physically reasonable window around their harmonic equilibrium.
    for (std::size_t i = 0; i != 6; ++i)
    {
      double angle = double3::angle(atoms[offset + (i + 5) % 6].position, atoms[offset + i].position,
                                    atoms[offset + (i + 1) % 6].position);
      EXPECT_GT(angle, 90.0 * (std::numbers::pi / 180.0));
      EXPECT_LT(angle, 135.0 * (std::numbers::pi / 180.0));
    }
  }
}

void expectNoEnergyDrift(System& system)
{
  RunningEnergy recomputedEnergies = system.computeTotalEnergies();
  RunningEnergy drift = system.runningEnergies - recomputedEnergies;

  EXPECT_NEAR(drift.potentialEnergy(), 0.0, 1e-6);
  EXPECT_NEAR(drift.moleculeMoleculeVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.intraVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.intraCoul, 0.0, 1e-6);
  EXPECT_NEAR(drift.tail, 0.0, 1e-6);
}

// Mean ring bond length and bend angle over all molecules; used to cross-check the ring geometry
// distribution sampled by CBMC against the one sampled by molecular dynamics.
std::pair<double, double> meanRingGeometry(const System& system)
{
  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  constexpr std::size_t moleculeSize = 6;

  double bondSum{};
  double bendSum{};
  std::size_t count{};
  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (std::size_t i = 0; i != 6; ++i)
    {
      double3 pm = atoms[offset + (i + 5) % 6].position;
      double3 p0 = atoms[offset + i].position;
      double3 pp = atoms[offset + (i + 1) % 6].position;
      bondSum += (pp - p0).length();
      bendSum += double3::angle(pm, p0, pp);
      ++count;
    }
  }
  return {bondSum / static_cast<double>(count), bendSum / static_cast<double>(count)};
}

constexpr std::array<std::array<std::size_t, 2>, 11> kDecalinBonds{
    {{0, 1}, {0, 5}, {0, 9}, {1, 2}, {1, 6}, {2, 3}, {3, 4}, {4, 5}, {6, 7}, {7, 8}, {8, 9}}};

constexpr std::array<std::array<std::size_t, 2>, 8> kNorbornaneBonds{
    {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 6}, {3, 6}}};

constexpr std::array<std::array<std::size_t, 2>, 7> kMethylcyclohexaneBonds{
    {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 6}}};

// Every listed bond of every molecule must stay close to the stiff harmonic equilibrium length:
// all rings of the molecule (simple, fused, or bridged) remain closed throughout the sampling.
template <std::size_t N>
void expectBondsIntact(const System& system, std::size_t moleculeSize,
                       const std::array<std::array<std::size_t, 2>, N>& bonds)
{
  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size() % moleculeSize, 0uz);

  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (const std::array<std::size_t, 2>& bond : bonds)
    {
      double3 p0 = atoms[offset + bond[0]].position;
      double3 p1 = atoms[offset + bond[1]].position;
      EXPECT_NEAR((p1 - p0).length(), kRingBondLength, 0.4);
    }
  }
}

void expectDecalinRingsClosed(const System& system) { expectBondsIntact(system, 10, kDecalinBonds); }

// Signed volume of a chiral center's tetrahedron; its sign is the center's parity.
double chiralSignedVolume(const std::array<std::size_t, 4>& ids, std::span<const Atom> atoms, std::size_t offset)
{
  double3 p0 = atoms[offset + ids[0]].position;
  double3 d1 = atoms[offset + ids[1]].position - p0;
  double3 d2 = atoms[offset + ids[2]].position - p0;
  double3 d3 = atoms[offset + ids[3]].position - p0;
  return double3::dot(d1, double3::cross(d2, d3));
}

// Every declared chiral center of every molecule must keep the parity it has in the reference
// geometry: the achiral bond/bend/torsion model gives the mirror image the same energy, so only the
// chirality guard in the ring sampler prevents e.g. a trans ring fusion from flipping to cis.
void expectChiralParityPreserved(const System& system, const Component& component, std::size_t moleculeSize)
{
  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size() % moleculeSize, 0uz);

  std::span<const Atom> reference(component.atoms);
  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (const ChiralCenter& center : component.intraMolecularPotentials.chiralCenters)
    {
      double referenceVolume = chiralSignedVolume(center.ids, reference, 0);
      double actualVolume = chiralSignedVolume(center.ids, atoms, offset);
      EXPECT_GT(actualVolume * referenceVolume, 0.0);
    }
  }
}

// Mean bond length and bend angle over all listed bonds and all bonded triples derived from them;
// used to cross-check the geometry distribution sampled by CBMC against molecular dynamics.
template <std::size_t N>
std::pair<double, double> meanMoleculeGeometry(const System& system, std::size_t moleculeSize,
                                               const std::array<std::array<std::size_t, 2>, N>& bonds)
{
  // All bonded triples i-j-k (i < k) with j bonded to both.
  std::vector<std::array<std::size_t, 3>> bends{};
  for (std::size_t j = 0; j != moleculeSize; ++j)
  {
    std::vector<std::size_t> neighbors{};
    for (const std::array<std::size_t, 2>& bond : bonds)
    {
      if (bond[0] == j) neighbors.push_back(bond[1]);
      if (bond[1] == j) neighbors.push_back(bond[0]);
    }
    for (std::size_t a = 0; a != neighbors.size(); ++a)
    {
      for (std::size_t b = a + 1; b != neighbors.size(); ++b)
      {
        bends.push_back({neighbors[a], j, neighbors[b]});
      }
    }
  }

  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  double bondSum{};
  double bendSum{};
  std::size_t bondCount{};
  std::size_t bendCount{};
  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (const std::array<std::size_t, 2>& bond : bonds)
    {
      bondSum += (atoms[offset + bond[1]].position - atoms[offset + bond[0]].position).length();
      ++bondCount;
    }
    for (const std::array<std::size_t, 3>& bend : bends)
    {
      bendSum += double3::angle(atoms[offset + bend[0]].position, atoms[offset + bend[1]].position,
                                atoms[offset + bend[2]].position);
      ++bendCount;
    }
  }
  return {bondSum / static_cast<double>(bondCount), bendSum / static_cast<double>(bendCount)};
}

ForceField makeMethylcyclohexaneForceField()
{
  return ForceField({{"CH2_c", false, 14.02658, 0.0, 0.0, 6, false},
                     {"CH_c", false, 13.01864, 0.0, 0.0, 6, false},
                     {"CH3", false, 15.03452, 0.0, 0.0, 6, false}},
                    {{52.5, 3.91}, {10.0, 4.65}, {98.0, 3.75}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                    12.0, true, true, false);
}

MonteCarlo makeShortMonteCarlo(std::vector<System> systems)
{
  return MonteCarlo({20, 0, 5, 5, 1000, 10000, 5000, 5000}, std::move(systems), 42uz, 5, false);
}

MonteCarlo makeMonteCarlo(std::vector<System> systems, std::size_t production)
{
  return MonteCarlo({production, 0, 200, 200, 100000, 1000000, 5000, 5000}, std::move(systems), 42uz, 5, false);
}

MolecularDynamics makeMolecularDynamics(std::vector<System> systems, std::size_t production)
{
  return MolecularDynamics({production, 0, 200, 200, 100000, 1000000, 5000, 5000}, std::move(systems), 42uz, 5, false);
}

}  // namespace

TEST(MC_CYCLIC_CBMC, fragment_graph_parsing)
{
  const ForceField forceField = makeCyclohexaneForceField();
  Component cyclohexane = makeCyclohexane(forceField, 0, MCMoveProbabilities());

  const FragmentGraph& graph = cyclohexane.fragmentGraph;

  // Six single-atom flexible fragments; the ring is inferred from the connectivity as one cyclic
  // cluster covering all beads, with one closure bond (a simple cycle has |E| - |V| + 1 = 1).
  ASSERT_EQ(graph.fragments.size(), 6uz);
  for (std::size_t bead = 0; bead != 6; ++bead)
  {
    EXPECT_FALSE(graph.fragments[graph.fragmentContaining(bead)].isRigidBody());
  }

  ASSERT_EQ(graph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(graph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3, 4, 5}));
  EXPECT_EQ(graph.closureBonds.size(), 1uz);

  // A flexible ring keeps all intra-ring interactions: six bonds, six bends and six torsions (one
  // per edge / apex / central bond of the ring).
  EXPECT_EQ(cyclohexane.intraMolecularPotentials.bonds.size(), 6uz);
  EXPECT_EQ(cyclohexane.intraMolecularPotentials.bends.size(), 6uz);
  EXPECT_EQ(cyclohexane.intraMolecularPotentials.torsions.size(), 6uz);

  // A cyclic component with no rigid bodies is fully flexible (integrated per atom).
  EXPECT_FALSE(cyclohexane.isSemiFlexible());
  EXPECT_EQ(graph.numberOfRigidFragments(), 0uz);
}

TEST(MC_CYCLIC_CBMC, growth_plan)
{
  const ForceField forceField = makeCyclohexaneForceField();
  Component cyclohexane = makeCyclohexane(forceField, 0, MCMoveProbabilities());

  std::vector<CBMC::GrowStep> plan = cyclohexane.growthPlan({cyclohexane.startingBead});

  // The whole ring is grown as one ring-closure step hinged on the seed bead: the remaining five
  // beads are grown together, with the closure bond keeping the ring closed.
  ASSERT_EQ(plan.size(), 1uz);

  EXPECT_EQ(plan[0].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_FALSE(plan[0].rigidBody);
  EXPECT_EQ(plan[0].currentBead, cyclohexane.startingBead);
  EXPECT_FALSE(plan[0].previousBead.has_value());
  EXPECT_EQ(plan[0].nextBeads, (std::vector<std::size_t>{1, 2, 3, 4, 5}));

  // The ring-closure step carries all intra-ring bond/bend/torsion potentials (including the
  // closure bond 5-0 and the closure bends/torsions), so the ring is closed during growth.
  EXPECT_EQ(plan[0].intra.bonds.size(), 6uz);
  EXPECT_EQ(plan[0].intra.bends.size(), 6uz);
  EXPECT_EQ(plan[0].intra.torsions.size(), 6uz);
}

// Fused rings are valid input: the whole fused system is one cyclic cluster with two closure bonds,
// grown as a single ring-closure step.
TEST(MC_CYCLIC_CBMC, fused_ring_fragment_graph_and_growth_plan)
{
  const ForceField forceField = makeCyclohexaneForceField();
  TemporaryFile file("decalin.json", molecule_fixtures::kDecalinJson);
  Component decalin = Component(Component::Type::Adsorbate, 0, forceField, "decalin", file.stemPath().string(), 5, 21,
                                MCMoveProbabilities(), std::nullopt, false);

  const FragmentGraph& graph = decalin.fragmentGraph;
  ASSERT_EQ(graph.fragments.size(), 10uz);
  ASSERT_EQ(graph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(graph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3, 4, 5, 6, 7, 8, 9}));
  // Two independent cycles: |E| - |V| + 1 = 11 - 10 + 1 = 2 closure bonds.
  EXPECT_EQ(graph.closureBonds.size(), 2uz);

  std::vector<CBMC::GrowStep> plan = decalin.growthPlan({decalin.startingBead});
  ASSERT_EQ(plan.size(), 1uz);
  EXPECT_EQ(plan[0].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(plan[0].nextBeads.size(), 9uz);

  // All eleven bonds (nine tree bonds plus two closure bonds) are sampled during ring closure.
  EXPECT_EQ(plan[0].intra.bonds.size(), 11uz);

  // The two declared bridgehead chiral centers are parsed; their handedness follows from the
  // reference geometry.
  ASSERT_EQ(decalin.intraMolecularPotentials.chiralCenters.size(), 2uz);
  EXPECT_EQ(decalin.intraMolecularPotentials.chiralCenters[0].ids, (std::array<std::size_t, 4>{0, 1, 5, 9}));
  EXPECT_EQ(decalin.intraMolecularPotentials.chiralCenters[1].ids, (std::array<std::size_t, 4>{1, 0, 2, 6}));

  // The minimal fused system (two three-membered rings sharing an edge) was a parse error under the
  // old 'Cycle' group model; under the fragment graph it is a valid molecule.
  TemporaryFile fusedFile("fused_ring.json", molecule_fixtures::kFusedRingJson);
  Component fused = Component(Component::Type::Adsorbate, 0, forceField, "fused_ring", fusedFile.stemPath().string(),
                              5, 21, MCMoveProbabilities(), std::nullopt, false);
  ASSERT_EQ(fused.fragmentGraph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(fused.fragmentGraph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3}));
  EXPECT_EQ(fused.fragmentGraph.closureBonds.size(), 2uz);
}

// Fused-ring growth: NVT sampling of trans-decalin with CBMC reinsertion. The running energies must
// stay consistent with a full recomputation and both fused rings must remain closed.
TEST(MC_CYCLIC_CBMC, fused_ring_nvt_drift_and_geometry)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  TemporaryFile file("decalin.json", molecule_fixtures::kDecalinJson);
  Component decalin = Component(Component::Type::Adsorbate, 0, forceField, "decalin", file.stemPath().string(), 5, 21,
                                probabilities, std::nullopt, false);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {decalin}, {}, {10}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectDecalinRingsClosed(s);
    expectChiralParityPreserved(s, s.components[0], 10);
  }
}

TEST(MC_CYCLIC_CBMC, nvt_drift_and_ring_geometry_cbmc)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  Component cyclohexane = makeCyclohexane(forceField, 0, probabilities);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {20}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectRingClosedAndReasonable(s);
  }
}

// A cyclohexane whose ring bonds are FIXED (holonomic constraints) rather than stiff harmonic: the
// ring must still pucker (flexible bends/torsions), but every ring bond length must be held exactly,
// which only the constraint-preserving ring-closure moves can do (a free displacement would stretch a
// zero-energy Fixed bond without penalty). After a short reinsertion run every ring bond of every
// molecule must equal 1.54 Å to a tight tolerance -- far tighter than the loose window that the
// stiff-harmonic rings satisfy -- and the running energies must stay drift-free.
TEST(MC_CYCLIC_CBMC, fixed_bond_ring_bonds_preserved)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  TemporaryFile file("fixed-bond-cyclohexane.json", molecule_fixtures::kFixedBondCyclohexaneJson);
  Component cyclohexane(Component::Type::Adsorbate, 0, forceField, "fixed-bond-cyclohexane",
                        file.stemPath().string(), 5, 21, probabilities, std::nullopt, false);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {20}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);

    std::span<const Atom> atoms = std::as_const(s).spanOfMoleculeAtoms();
    ASSERT_EQ(atoms.size() % 6uz, 0uz);
    for (std::size_t offset = 0; offset < atoms.size(); offset += 6)
    {
      for (std::size_t i = 0; i != 6; ++i)
      {
        double bond = (atoms[offset + (i + 1) % 6].position - atoms[offset + i].position).length();
        EXPECT_NEAR(bond, 1.54, 1e-6) << "molecule at offset " << offset << " bond " << i;
      }
    }
  }
}

// Parse-time diagnostic for an over-constrained ring topology: a flexible ring atom with three or
// more FIXED bonds (here the two norbornane bridgeheads, atoms 0 and 3, when every ring bond is
// FIXED) cannot be moved by any constraint-preserving single-atom rotation, so its conformation is
// never sampled. Reading such a component must warn on stderr, naming each pinned atom; the ordinary
// fixed-bond cyclohexane (two Fixed bonds per atom) must stay silent.
TEST(MC_CYCLIC_CBMC, fixed_bond_overconstrained_ring_atom_warns_at_parse_time)
{
  const ForceField forceField = makeCyclohexaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();

  {
    TemporaryFile file("fixed-bond-norbornane.json", molecule_fixtures::kFixedBondNorbornaneJson);
    testing::internal::CaptureStderr();
    Component norbornane(Component::Type::Adsorbate, 0, forceField, "fixed-bond-norbornane",
                         file.stemPath().string(), 5, 21, probabilities, std::nullopt, false);
    std::string output = testing::internal::GetCapturedStderr();
    EXPECT_NE(output.find("flexible ring atom 0 has 3 FIXED bonds"), std::string::npos) << output;
    EXPECT_NE(output.find("flexible ring atom 3 has 3 FIXED bonds"), std::string::npos) << output;
  }

  {
    TemporaryFile file("fixed-bond-cyclohexane.json", molecule_fixtures::kFixedBondCyclohexaneJson);
    testing::internal::CaptureStderr();
    Component cyclohexane(Component::Type::Adsorbate, 0, forceField, "fixed-bond-cyclohexane",
                          file.stemPath().string(), 5, 21, probabilities, std::nullopt, false);
    std::string output = testing::internal::GetCapturedStderr();
    EXPECT_EQ(output.find("FIXED bonds"), std::string::npos) << output;
  }
}

// The reference coordinates of a FIXED bond inside a ring are load-bearing: ring-closure growth
// takes the ring geometry from the reference conformation, and the constraint-preserving moves only
// ever preserve the length the reference already has. A FIXED bond carries no energy, so a reference
// geometry violating the declared length would silently propagate to every sampled configuration.
// Reading such a component must fail at parse time.
TEST(MC_CYCLIC_CBMC, fixed_ring_bond_violated_by_reference_geometry_is_rejected)
{
  // The cyclohexane reference ring is geometrically 1.54 Angstrom, but the fixed length claims 1.60.
  static constexpr std::string_view kBadFixedBondCyclohexaneJson =
R"({
  "CriticalTemperature" : 553.6,
  "CriticalPressure" : 4073000.0,
  "AcentricFactor" : 0.211,
  "pseudoAtoms" :
    [
      ["CH2_c", [1.465493, 0.000000, 0.236606]],
      ["CH2_c", [0.732747, 1.269154, -0.236606]],
      ["CH2_c", [-0.732747, 1.269154, 0.236606]],
      ["CH2_c", [-1.465493, 0.000000, -0.236606]],
      ["CH2_c", [-0.732747, -1.269154, 0.236606]],
      ["CH2_c", [0.732747, -1.269154, -0.236606]]
    ],
  "Connectivity" : [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 4],
    [4, 5],
    [5, 0]
  ],
  "Bonds" : [
    [["CH2_c", "CH2_c"], "FIXED", [1.60]]
  ],
  "Bends" : [
    [["CH2_c", "CH2_c", "CH2_c"], "HARMONIC", [62500.0, 114.0]]
  ],
  "Torsions" : [
    [["CH2_c", "CH2_c", "CH2_c", "CH2_c"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
  ],
  "VanDerWaals" : "auto"
}
)";

  const ForceField forceField = makeCyclohexaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  TemporaryFile file("bad-fixed-bond-cyclohexane.json", kBadFixedBondCyclohexaneJson);
  EXPECT_THROW(Component(Component::Type::Adsorbate, 0, forceField, "bad-fixed-bond-cyclohexane",
                         file.stemPath().string(), 5, 21, probabilities, std::nullopt, false),
               std::runtime_error);
}

TEST(MC_CYCLIC_CBMC, nvt_drift_and_ring_geometry_recoil_growth)
{
  ForceField forceField = makeCyclohexaneForceField();
  forceField.settings.useRecoilGrowth = true;

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  Component cyclohexane = makeCyclohexane(forceField, 0, probabilities);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {20}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectRingClosedAndReasonable(s);
  }
}

// Grand-canonical swap (CBMC insertion/deletion) of whole flexible rings: the running energies must
// stay consistent with a full recomputation (grow and retrace weights are mirrored) and both an
// insertion and a deletion must be accepted so that both directions of the ring growth are exercised.
TEST(MC_CYCLIC_CBMC, muvt_swap_cbmc_drift)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);

  Component cyclohexane = makeCyclohexane(forceField, 0, probabilities);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e6, 1.0, {}, {cyclohexane}, {}, {20}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectRingClosedAndReasonable(s);
  }
}

// Widom test-particle insertion of a flexible ring: the ghost ring is grown with ring-closure CBMC
// but never inserted, so the state is untouched and the sampled Rosenbluth weight is finite/positive.
TEST(MC_CYCLIC_CBMC, widom_rosenbluth_weight)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::Widom, 1.0);

  Component cyclohexane = makeCyclohexane(forceField, 0, probabilities);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e6, 1.0, {}, {cyclohexane}, {}, {20}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    const double rosenbluthWeight = s.components[0].averageRosenbluthWeights.averagedRosenbluthWeight();
    EXPECT_TRUE(std::isfinite(rosenbluthWeight));
    EXPECT_GT(rosenbluthWeight, 0.0);

    expectNoEnergyDrift(s);
    expectRingClosedAndReasonable(s);
  }
}

TEST(MC_CYCLIC_CBMC, nve_ring_geometry_molecular_dynamics)
{
  const ForceField forceField = makeCyclohexaneForceField();

  Component cyclohexane = makeCyclohexane(forceField, 0, MCMoveProbabilities());

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {10}, 5);
  system.timeStep = 1e-4;

  MolecularDynamics md = MolecularDynamics({20, 0, 5, 5, 1000, 10000, 5000, 5000}, {std::move(system)}, 42uz, 5, false);
  md.run();

  for (System& s : md.systems)
  {
    expectRingClosedAndReasonable(s);
    EXPECT_TRUE(std::isfinite(s.runningEnergies.conservedEnergy()));
  }
}

// Bridged rings are valid input: norbornane (bicyclo[2.2.1]heptane) is one cyclic cluster covering
// all seven beads with two closure bonds, grown as a single ring-closure step.
TEST(MC_CYCLIC_CBMC, norbornane_fragment_graph_and_growth_plan)
{
  const ForceField forceField = makeCyclohexaneForceField();
  TemporaryFile file("norbornane.json", molecule_fixtures::kNorbornaneJson);
  Component norbornane = Component(Component::Type::Adsorbate, 0, forceField, "norbornane", file.stemPath().string(),
                                   5, 21, MCMoveProbabilities(), std::nullopt, false);

  const FragmentGraph& graph = norbornane.fragmentGraph;
  ASSERT_EQ(graph.fragments.size(), 7uz);
  ASSERT_EQ(graph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(graph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3, 4, 5, 6}));
  // Two independent cycles: |E| - |V| + 1 = 8 - 7 + 1 = 2 closure bonds.
  EXPECT_EQ(graph.closureBonds.size(), 2uz);

  std::vector<CBMC::GrowStep> plan = norbornane.growthPlan({norbornane.startingBead});
  ASSERT_EQ(plan.size(), 1uz);
  EXPECT_EQ(plan[0].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(plan[0].nextBeads.size(), 6uz);

  // All eight bonds (six tree bonds plus two closure bonds) are sampled during ring closure.
  EXPECT_EQ(plan[0].intra.bonds.size(), 8uz);
}

// Bridged-ring growth: NVT sampling of norbornane with CBMC reinsertion. The running energies must
// stay consistent with a full recomputation and both bridged rings must remain closed.
TEST(MC_CYCLIC_CBMC, bridged_ring_nvt_drift_and_geometry)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  TemporaryFile file("norbornane.json", molecule_fixtures::kNorbornaneJson);
  Component norbornane = Component(Component::Type::Adsorbate, 0, forceField, "norbornane", file.stemPath().string(),
                                   5, 21, probabilities, std::nullopt, false);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {norbornane}, {}, {10}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectBondsIntact(s, 7, kNorbornaneBonds);
  }
}

namespace
{
Component makeRigidUnitRing(const ForceField& forceField, const MCMoveProbabilities& probabilities)
{
  TemporaryFile file("rigid_unit_ring.json", molecule_fixtures::kRigidUnitRingJson);
  return Component(Component::Type::Adsorbate, 0, forceField, "rigid_unit_ring", file.stemPath().string(), 5, 21,
                   probabilities, std::nullopt, false);
}

// The internal geometry of the rigid unit {0,1,2} must match the component reference geometry to
// high precision for every molecule: the ring-closure sampler moves the unit only as a rigid body.
void expectRigidUnitGeometryExact(const System& system, const Component& component)
{
  static constexpr std::array<std::array<std::size_t, 2>, 3> kUnitPairs{{{0, 1}, {1, 2}, {0, 2}}};

  std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
  constexpr std::size_t moleculeSize = 6;
  ASSERT_EQ(atoms.size() % moleculeSize, 0uz);

  for (std::size_t offset = 0; offset < atoms.size(); offset += moleculeSize)
  {
    for (const std::array<std::size_t, 2>& pair : kUnitPairs)
    {
      double reference = (component.atoms[pair[1]].position - component.atoms[pair[0]].position).length();
      double actual = (atoms[offset + pair[1]].position - atoms[offset + pair[0]].position).length();
      EXPECT_NEAR(actual, reference, 1e-8);
    }
  }
}
}  // namespace

// A flexible ring passing through a rigid body: the cyclic cluster covers the rigid unit {0,1,2}
// and the flexible bridges {3,4,5}. Seeded from flexible bead 3, the whole cluster (including the
// rigid unit) is grown in one ring-closure step; seeded from rigid bead 0, the rigid unit is placed
// first and the flexible remainder closes the ring.
TEST(MC_CYCLIC_CBMC, rigid_unit_in_ring_fragment_graph_and_growth_plan)
{
  const ForceField forceField = makeCyclohexaneForceField();
  Component molecule = makeRigidUnitRing(forceField, MCMoveProbabilities());

  const FragmentGraph& graph = molecule.fragmentGraph;
  ASSERT_EQ(graph.fragments.size(), 4uz);
  EXPECT_TRUE(graph.fragments[0].isRigidBody());
  EXPECT_EQ(graph.fragments[0].atoms, (std::vector<std::size_t>{0, 1, 2}));
  EXPECT_EQ(graph.numberOfRigidFragments(), 1uz);
  EXPECT_TRUE(molecule.isSemiFlexible());

  ASSERT_EQ(graph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(graph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3, 4, 5}));
  EXPECT_EQ(graph.closureBonds.size(), 1uz);

  // Bonds internal to the rigid unit (0-1, 1-2) are dropped; the four junction/bridge bonds remain.
  EXPECT_EQ(molecule.intraMolecularPotentials.bonds.size(), 4uz);

  // Seeded on the flexible side: one ring-closure step containing the whole rigid unit.
  std::vector<CBMC::GrowStep> planFromFlexible = molecule.growthPlan({3});
  ASSERT_EQ(planFromFlexible.size(), 1uz);
  EXPECT_EQ(planFromFlexible[0].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(planFromFlexible[0].currentBead, 3uz);
  EXPECT_EQ(planFromFlexible[0].nextBeads, (std::vector<std::size_t>{0, 1, 2, 4, 5}));

  // Seeded inside the rigid unit: the unit is placed as the rigid seed, the ring closes afterwards.
  std::vector<CBMC::GrowStep> planFromRigid = molecule.growthPlan({0});
  ASSERT_EQ(planFromRigid.size(), 2uz);
  EXPECT_EQ(planFromRigid[0].kind, CBMC::GrowStep::Kind::PlaceSeedFragment);
  EXPECT_TRUE(planFromRigid[0].rigidBody);
  EXPECT_EQ(planFromRigid[0].nextBeads, (std::vector<std::size_t>{1, 2}));
  EXPECT_EQ(planFromRigid[1].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(planFromRigid[1].nextBeads, (std::vector<std::size_t>{3, 4, 5}));
}

// NVT sampling of the rigid-unit ring with CBMC reinsertion: the running energies must stay
// consistent with a full recomputation, the ring must stay closed, and the rigid unit's internal
// geometry must be preserved exactly through every regrowth.
TEST(MC_CYCLIC_CBMC, rigid_unit_in_ring_nvt_drift_and_geometry)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  Component molecule = makeRigidUnitRing(forceField, probabilities);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {molecule}, {}, {10}, 5);

  MonteCarlo mc = makeShortMonteCarlo({system});
  mc.run();

  for (System& s : mc.systems)
  {
    expectNoEnergyDrift(s);
    expectRingClosedAndReasonable(s);
    expectRigidUnitGeometryExact(s, s.components[0]);
  }
}

// NVE molecular dynamics of the rigid-unit ring: the rigid unit is integrated as a rigid body and
// its geometry must be preserved; the flexible bridges keep the ring closed through the potentials.
TEST(MC_CYCLIC_CBMC, rigid_unit_in_ring_nve_molecular_dynamics)
{
  const ForceField forceField = makeCyclohexaneForceField();

  Component molecule = makeRigidUnitRing(forceField, MCMoveProbabilities());

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {molecule}, {}, {10}, 5);
  system.timeStep = 1e-4;

  MolecularDynamics md = MolecularDynamics({20, 0, 5, 5, 1000, 10000, 5000, 5000}, {std::move(system)}, 42uz, 5, false);
  md.run();

  for (System& s : md.systems)
  {
    expectRingClosedAndReasonable(s);
    expectRigidUnitGeometryExact(s, s.components[0]);
    EXPECT_TRUE(std::isfinite(s.runningEnergies.conservedEnergy()));
  }
}

// A ring with a flexible tail: the ring is grown first as a ring-closure step from the seed bead;
// the tail is then grown off the closed ring as an ordinary flexible attachment whose anchor (the
// ring atom) has two placed ring neighbors.
TEST(MC_CYCLIC_CBMC, ring_with_tail_growth_plan)
{
  const ForceField forceField = makeMethylcyclohexaneForceField();
  TemporaryFile file("methylcyclohexane.json", molecule_fixtures::kMethylcyclohexaneJson);
  Component methylcyclohexane = Component(Component::Type::Adsorbate, 0, forceField, "methylcyclohexane",
                                          file.stemPath().string(), 5, 21, MCMoveProbabilities(), std::nullopt, false);

  const FragmentGraph& graph = methylcyclohexane.fragmentGraph;
  ASSERT_EQ(graph.fragments.size(), 7uz);
  ASSERT_EQ(graph.cyclicClusters.size(), 1uz);
  EXPECT_EQ(graph.cyclicClusters[0], (std::vector<std::size_t>{0, 1, 2, 3, 4, 5}));
  EXPECT_EQ(graph.closureBonds.size(), 1uz);

  std::vector<CBMC::GrowStep> plan = methylcyclohexane.growthPlan({methylcyclohexane.startingBead});
  ASSERT_EQ(plan.size(), 2uz);

  EXPECT_EQ(plan[0].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(plan[0].currentBead, 0uz);
  EXPECT_EQ(plan[0].nextBeads, (std::vector<std::size_t>{1, 2, 3, 4, 5}));
  EXPECT_EQ(plan[0].intra.bonds.size(), 6uz);

  EXPECT_EQ(plan[1].kind, CBMC::GrowStep::Kind::AttachFragment);
  EXPECT_EQ(plan[1].currentBead, 0uz);
  EXPECT_EQ(plan[1].previousBead, std::optional<std::size_t>{1});
  EXPECT_EQ(plan[1].nextBeads, (std::vector<std::size_t>{6}));
}

// The central consistency check: a flexible ring is a genuine flexible molecule, so the internal
// ring geometry (bonds and bends) sampled by ring-closure CBMC reinsertion must agree with the
// geometry sampled by molecular dynamics of the same molecule.
TEST(MC_CYCLIC_CBMC, ring_geometry_matches_molecular_dynamics)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  Component cyclohexaneMC = makeCyclohexane(forceField, 0, probabilities);
  System mcSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {cyclohexaneMC}, {}, {8}, 5);
  MonteCarlo mc = makeMonteCarlo({mcSystem}, 400);
  mc.run();

  Component cyclohexaneMD = makeCyclohexane(forceField, 0, MCMoveProbabilities());
  System mdSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {cyclohexaneMD}, {}, {8}, 5);
  mdSystem.timeStep = 5e-4;
  MolecularDynamics md = makeMolecularDynamics({mdSystem}, 2000);
  md.run();

  auto [mcBond, mcBend] = meanRingGeometry(mc.systems[0]);
  auto [mdBond, mdBend] = meanRingGeometry(md.systems[0]);

  // The instantaneous end-of-run geometry is only a single sample of a stiff distribution, so the
  // tolerances are generous; the point is that CBMC does not systematically distort the ring.
  EXPECT_NEAR(mcBond, mdBond, 0.05);
  EXPECT_NEAR(mcBond, kRingBondLength, 0.1);
  EXPECT_NEAR(mcBend, mdBend, 8.0 * (std::numbers::pi / 180.0));
}

// Grow/retrace weight symmetry (ring-closure Jacobian sanity): the average Rosenbluth weight of
// freshly grown ghost rings must match the average retrace weight of Boltzmann-sampled ring
// configurations — both estimate the same ideal-gas Rosenbluth weight of the molecule. A
// bookkeeping asymmetry between the grow and retrace branches of the ring-closure operator (e.g. a
// bias factor entering only one direction) would systematically shift the two estimators apart.
TEST(MC_CYCLIC_CBMC, grow_retrace_weight_symmetry)
{
  const ForceField forceField = makeCyclohexaneForceField();

  // One molecule in a huge box: external (inter-molecular) energies are negligible, so both
  // averages reduce to the internal-sampling normalization of the ring-closure growth.
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  Component cyclohexane = makeCyclohexane(forceField, 0, probabilities);
  System system =
      System(forceField, SimulationBox(200.0, 200.0, 200.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(12);
  double growSum{};
  double retraceSum{};
  std::size_t growCount{};
  std::size_t retraceCount{};

  constexpr std::size_t samples = 400;
  for (std::size_t i = 0; i != samples; ++i)
  {
    // Advance the Boltzmann sampler: regrow the molecule with CBMC reinsertion.
    (void)MC_Moves::reinsertionMove(random, system, 0, 0);

    const CBMC::GrowContext context = system.makeGrowContext(CBMC::CutOffMode::Full);

    // Grow a ghost ring (never inserted).
    std::optional<CBMC::GrowResult> growData =
        CBMC::growNewMolecule(random, context, system.components[0], {.componentId = 0, .moleculeId = 1});
    if (growData.has_value())
    {
      growSum += growData->rosenbluthWeight();
      ++growCount;
    }

    // Retrace the current (Boltzmann-sampled) configuration.
    CBMC::RetraceResult retraceData =
        CBMC::retraceMolecule(random, context, system.components[0], system.spanOfMolecule(0, 0));
    retraceSum += retraceData.rosenbluthWeight();
    ++retraceCount;
  }

  ASSERT_GT(growCount, samples / 2);
  const double growMean = growSum / static_cast<double>(growCount);
  const double retraceMean = retraceSum / static_cast<double>(retraceCount);

  EXPECT_TRUE(std::isfinite(growMean));
  EXPECT_TRUE(std::isfinite(retraceMean));
  EXPECT_GT(growMean, 0.0);
  EXPECT_GT(retraceMean, 0.0);
  EXPECT_NEAR(growMean / retraceMean, 1.0, 0.15);
}

// Chirality guard of the ring sampler: the bond/bend/torsion model is achiral (the cis and trans
// ring fusions are mirror-related basins connected by affordable bend distortions), so without the
// parity guard the ring-closure MC occasionally inverts a bridgehead. Growing many independent
// ghost decalins at high temperature, every declared chiral center must keep the trans parity of
// the reference geometry.
TEST(MC_CYCLIC_CBMC, fused_ring_chirality_preserved_in_fresh_growth)
{
  const ForceField forceField = makeCyclohexaneForceField();

  TemporaryFile file("decalin.json", molecule_fixtures::kDecalinJson);
  Component decalin = Component(Component::Type::Adsorbate, 0, forceField, "decalin", file.stemPath().string(), 5, 21,
                                MCMoveProbabilities(), std::nullopt, false);

  // One molecule in a huge box at high temperature: bend distortions towards the inversion pathway
  // are thermally affordable, making an unprotected sampler flip parity within a few hundred grows.
  System system =
      System(forceField, SimulationBox(200.0, 200.0, 200.0), false, 2000.0, 1e4, 1.0, {}, {decalin}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();

  const CBMC::GrowContext context = system.makeGrowContext(CBMC::CutOffMode::Full);

  RandomNumber random(1848);
  std::span<const Atom> reference(system.components[0].atoms);
  std::size_t flipped{};
  constexpr std::size_t samples = 500;
  for (std::size_t i = 0; i != samples; ++i)
  {
    std::optional<CBMC::GrowResult> growData =
        CBMC::growNewMolecule(random, context, system.components[0], {.componentId = 0, .moleculeId = 1});
    if (!growData.has_value()) continue;

    std::span<const Atom> grown(growData->atoms);
    for (const ChiralCenter& center : system.components[0].intraMolecularPotentials.chiralCenters)
    {
      double referenceVolume = chiralSignedVolume(center.ids, reference, 0);
      double actualVolume = chiralSignedVolume(center.ids, grown, 0);
      if (actualVolume * referenceVolume < 0.0) ++flipped;
    }
  }

  EXPECT_EQ(flipped, 0uz);
}

// Same CBMC-vs-MD ensemble comparison for a fused-ring molecule: trans-decalin regrown with
// ring-closure CBMC must sample the same internal geometry distribution as molecular dynamics.
TEST(MC_CYCLIC_CBMC, fused_ring_geometry_matches_molecular_dynamics)
{
  const ForceField forceField = makeCyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  TemporaryFile mcFile("decalin.json", molecule_fixtures::kDecalinJson);
  Component decalinMC = Component(Component::Type::Adsorbate, 0, forceField, "decalin", mcFile.stemPath().string(), 5,
                                  21, probabilities, std::nullopt, false);
  System mcSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {decalinMC}, {}, {8}, 5);
  MonteCarlo mc = makeMonteCarlo({mcSystem}, 400);
  mc.run();

  TemporaryFile mdFile("decalin.json", molecule_fixtures::kDecalinJson);
  Component decalinMD = Component(Component::Type::Adsorbate, 0, forceField, "decalin", mdFile.stemPath().string(), 5,
                                  21, MCMoveProbabilities(), std::nullopt, false);
  System mdSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {decalinMD}, {}, {8}, 5);
  mdSystem.timeStep = 5e-4;
  MolecularDynamics md = makeMolecularDynamics({mdSystem}, 2000);
  md.run();

  expectDecalinRingsClosed(mc.systems[0]);
  expectDecalinRingsClosed(md.systems[0]);
  expectChiralParityPreserved(mc.systems[0], mc.systems[0].components[0], 10);

  auto [mcBond, mcBend] = meanMoleculeGeometry(mc.systems[0], 10, kDecalinBonds);
  auto [mdBond, mdBend] = meanMoleculeGeometry(md.systems[0], 10, kDecalinBonds);

  EXPECT_NEAR(mcBond, mdBond, 0.05);
  EXPECT_NEAR(mcBond, kRingBondLength, 0.1);
  EXPECT_NEAR(mcBend, mdBend, 8.0 * (std::numbers::pi / 180.0));
}

// Same CBMC-vs-MD ensemble comparison for a ring with a flexible tail: methylcyclohexane regrown
// with ring-closure CBMC plus a flexible tail attachment must sample the same internal geometry
// distribution as molecular dynamics.
TEST(MC_CYCLIC_CBMC, ring_with_tail_geometry_matches_molecular_dynamics)
{
  const ForceField forceField = makeMethylcyclohexaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  TemporaryFile mcFile("methylcyclohexane.json", molecule_fixtures::kMethylcyclohexaneJson);
  Component moleculeMC = Component(Component::Type::Adsorbate, 0, forceField, "methylcyclohexane",
                                   mcFile.stemPath().string(), 5, 21, probabilities, std::nullopt, false);
  System mcSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {moleculeMC}, {}, {8}, 5);
  MonteCarlo mc = makeMonteCarlo({mcSystem}, 400);
  mc.run();

  TemporaryFile mdFile("methylcyclohexane.json", molecule_fixtures::kMethylcyclohexaneJson);
  Component moleculeMD = Component(Component::Type::Adsorbate, 0, forceField, "methylcyclohexane",
                                   mdFile.stemPath().string(), 5, 21, MCMoveProbabilities(), std::nullopt, false);
  System mdSystem =
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {moleculeMD}, {}, {8}, 5);
  mdSystem.timeStep = 5e-4;
  MolecularDynamics md = makeMolecularDynamics({mdSystem}, 2000);
  md.run();

  expectBondsIntact(mc.systems[0], 7, kMethylcyclohexaneBonds);
  expectBondsIntact(md.systems[0], 7, kMethylcyclohexaneBonds);

  auto [mcBond, mcBend] = meanMoleculeGeometry(mc.systems[0], 7, kMethylcyclohexaneBonds);
  auto [mdBond, mdBend] = meanMoleculeGeometry(md.systems[0], 7, kMethylcyclohexaneBonds);

  EXPECT_NEAR(mcBond, mdBond, 0.05);
  EXPECT_NEAR(mcBond, kRingBondLength, 0.1);
  EXPECT_NEAR(mcBend, mdBend, 8.0 * (std::numbers::pi / 180.0));
}

namespace
{
// United-atom trans-1,2-dimethylcyclohexane: both methyl groups equatorial in the reference geometry, the two
// ring carbons that carry them declared as chiral centres, so that the methyl groups stay trans.
constexpr std::string_view kTransDimethylJson = R"({
  "CriticalTemperature" : 572.2, "CriticalPressure" : 3470000.0, "AcentricFactor" : 0.235,
  "pseudoAtoms" : [
      ["CH_c",  [1.465493, 0.000000, 0.236606]],
      ["CH_c",  [0.732747, 1.269154, -0.236606]],
      ["CH2_c", [-0.732747, 1.269154, 0.236606]],
      ["CH2_c", [-1.465493, 0.000000, -0.236606]],
      ["CH2_c", [-0.732747, -1.269154, 0.236606]],
      ["CH2_c", [0.732747, -1.269154, -0.236606]],
      ["CH3",   [2.905493, 0.000000, 0.786606]],
      ["CH3",   [1.452747, 2.516231, -0.786606]]
    ],
  "Connectivity" : [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0], [0, 6], [1, 7]],
  "ChiralCenters" : [[0, 1, 5, 6], [1, 0, 2, 7]],
  "Bonds" : [
    [["CH2_c", "CH2_c"], "HARMONIC", [96500.0, 1.54]],
    [["CH_c", "CH2_c"],  "HARMONIC", [96500.0, 1.54]],
    [["CH_c", "CH_c"],   "HARMONIC", [96500.0, 1.54]],
    [["CH_c", "CH3"],    "HARMONIC", [96500.0, 1.54]]
  ],
  "Bends" : [
    [["CH2_c", "CH2_c", "CH2_c"], "HARMONIC", [62500.0, 114.0]],
    [["CH_c", "CH2_c", "CH2_c"],  "HARMONIC", [62500.0, 114.0]],
    [["CH2_c", "CH_c", "CH_c"],   "HARMONIC", [62500.0, 114.0]],
    [["CH3", "CH_c", "CH2_c"],    "HARMONIC", [62500.0, 114.0]],
    [["CH3", "CH_c", "CH_c"],     "HARMONIC", [62500.0, 114.0]]
  ],
  "Torsions" : [
    [["CH2_c", "CH2_c", "CH2_c", "CH2_c"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH_c", "CH2_c", "CH2_c", "CH2_c"],  "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH_c", "CH_c", "CH2_c", "CH2_c"],   "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH2_c", "CH_c", "CH_c", "CH2_c"],   "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH3", "CH_c", "CH2_c", "CH2_c"],    "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH3", "CH_c", "CH_c", "CH2_c"],     "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH3", "CH_c", "CH_c", "CH3"],       "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
  ],
  "VanDerWaals" : "auto"
})";

bool isDiaxial(std::span<const Atom> a)
{
  double3 centre(0.0, 0.0, 0.0);
  for (std::size_t i = 0; i != 6; ++i) centre += a[i].position / 6.0;
  double3 normal(0.0, 0.0, 0.0);
  for (std::size_t i = 0; i != 6; ++i) normal += double3::cross(a[i].position - centre, a[(i + 1) % 6].position - centre);
  normal = normal.normalized();
  const double c0 = std::abs(double3::dot((a[6].position - a[0].position).normalized(), normal));
  const double c1 = std::abs(double3::dot((a[7].position - a[1].position).normalized(), normal));
  return c0 > 0.7 && c1 > 0.7;
}
}  // namespace

// The two chairs of a six-ring are each other's mirror image and the same to the ring-closure step, which
// samples the bonded terms of the ring alone. On a trans-1,2-disubstituted ring one of them carries the
// substituents equatorial and the other axial, and the growth of the substituents weighs the two. The seeds of
// the ring are conformations of the whole molecule, nearly all with the equatorial chair, and the walk of the
// step seldom inverts a ring: the axial chair was proposed as rarely as the molecule shows it and then weighted
// down again by the substituents, a fraction of 0.001 at 450 K where a twelve times longer walk gave 0.008 and
// a seventy times longer one 0.021. The seed is now taken or mirrored with equal probability, and the fraction
// is 0.035 for either walk.
TEST(MC_CYCLIC_CBMC, a_ring_is_seeded_with_either_mirror_image)
{
  const ForceField forceField({{"CH_c", false, 13.019, 0.0, 0.0, 6, false},
                               {"CH2_c", false, 14.02658, 0.0, 0.0, 6, false},
                               {"CH3", false, 15.04, 0.0, 0.0, 6, false}},
                              {{0.0, 4.68}, {0.0, 3.91}, {0.0, 3.75}}, ForceField::MixingRule::Lorentz_Berthelot,
                              12.0, 12.0, 12.0, true, true, false);
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  TemporaryFile file("trans-dimethyl.json", kTransDimethylJson);
  Component molecule(Component::Type::Adsorbate, 0, forceField, "trans-dimethyl", file.stemPath().string(), 5, 21,
                     probabilities, std::nullopt, false);
  System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 450.0, 1e4, 1.0, {}, {molecule}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;

  RandomNumber random(3);
  const std::size_t steps = 8000;
  std::size_t diaxial = 0;
  for (std::size_t step = 0; step < steps; ++step)
  {
    if (const std::optional<RunningEnergy> difference = MC_Moves::reinsertionMove(random, system, 0, 0))
    {
      system.runningEnergies += difference.value();
    }
    if (isDiaxial(std::as_const(system).spanOfMoleculeAtoms())) ++diaxial;
  }
  const double fraction = static_cast<double>(diaxial) / static_cast<double>(steps);
  EXPECT_GT(fraction, 0.022);
  EXPECT_LT(fraction, 0.050);

  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR((system.runningEnergies - recomputed).potentialEnergy(), 0.0, 1e-6);
}

// The same for a ring closed onto a rigid unit it contains: here three ring atoms opposite the methyl groups are
// one rigid body, placed first, and the other three close the ring onto both of its ends. Such a ring has no
// orientation to draw and was seeded as the conformation of the whole molecule came, without its mirror image:
// the diaxial chair had a fraction of 0.001 at 700 K, where the ring that is flexible throughout has 0.10. The
// mirror image in the plane of the unit stays closed onto it, and is now taken as often as the seed.
TEST(MC_CYCLIC_CBMC, a_ring_closed_onto_a_rigid_unit_is_seeded_with_either_mirror_image)
{
  ForceField forceField({{"CH_c", false, 13.019, 0.0, 0.0, 6, false},
                               {"CH2_c", false, 14.02658, 0.0, 0.0, 6, false},
                               {"CH3", false, 15.04, 0.0, 0.0, 6, false}},
                              {{0.0, 4.68}, {0.0, 3.91}, {0.0, 3.75}}, ForceField::MixingRule::Lorentz_Berthelot,
                              12.0, 12.0, 12.0, true, true, false);
  // (a shorter walk than the default: every trial of this step walks a ring of its own, and the seeds are the matter here)
  forceField.settings.numberOfTrialMovesPerOpenBead = 50;
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  std::string json(kTransDimethylJson);
  const std::string_view centres = "\"ChiralCenters\"";
  json.insert(json.find(centres), "\"RigidBodies\" : [[3, 4, 5]], \"StartingBead\" : 3,\n  ");
  TemporaryFile file("trans-dimethyl-rigid-unit.json", json);
  Component molecule(Component::Type::Adsorbate, 0, forceField, "trans-dimethyl-rigid-unit", file.stemPath().string(),
                     5, 21, probabilities, std::nullopt, false);

  const std::vector<CBMC::GrowStep> plan = molecule.growthPlan({molecule.startingBead});
  ASSERT_EQ(plan.size(), 4uz);
  ASSERT_EQ(plan[1].kind, CBMC::GrowStep::Kind::CloseRing);
  ASSERT_TRUE(plan[1].ring.anchored());

  System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 700.0, 1e4, 1.0, {}, {molecule}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;

  // Every trial direction of this step is a walk of its own, and the isolated molecule the reservoir is built from
  // has no surroundings for the directions to choose among: the reservoir of such a component is built with one
  // direction. Its 256 members of 21 regrowths walk the ring once each (twice as long while the reservoir is
  // empty); with the ten directions of the growth and the nine of the retrace it was nineteen times that.
  double ringMoves = 0.0;
  for (const auto& statistics : system.components[0].cbmcMoveStatistics)
  {
    ringMoves += statistics.ringDisplacementChange.totalCounts + statistics.ringRotationChange.totalCounts +
                 statistics.ringCrankshaftMove.totalCounts;
  }
  const double oneWalkEach = 256.0 * 21.0 * 2.0 * (2.0 * 50.0 * 3.0);
  EXPECT_GT(ringMoves, 0.25 * oneWalkEach);
  EXPECT_LT(ringMoves, 1.5 * oneWalkEach);

  RandomNumber random(3);
  const std::size_t steps = 3000;
  std::size_t diaxial = 0;
  for (std::size_t step = 0; step < steps; ++step)
  {
    if (const std::optional<RunningEnergy> difference = MC_Moves::reinsertionMove(random, system, 0, 0))
    {
      system.runningEnergies += difference.value();
    }
    const std::span<const Atom> atoms = std::as_const(system).spanOfMoleculeAtoms();
    if (isDiaxial(atoms)) ++diaxial;
    // the unit keeps the geometry of the reference
    ASSERT_NEAR((atoms[3].position - atoms[5].position).length(),
                (molecule.atoms[3].position - molecule.atoms[5].position).length(), 1.0e-8);
  }
  const double fraction = static_cast<double>(diaxial) / static_cast<double>(steps);
  EXPECT_GT(fraction, 0.06);
  EXPECT_LT(fraction, 0.15);

  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR((system.runningEnergies - recomputed).potentialEnergy(), 0.0, 1e-6);
}

// A flexible ring and a rigid unit that share one atom (a spiro atom). With the unit placed first, the ring is closed
// onto the shared atom with the unit as its reference. It was closed as if nothing were placed yet: without a spin
// about the shared atom, and without the bends and the torsions across it in any weight.
TEST(MC_CYCLIC_CBMC, a_ring_on_a_spiro_atom_of_a_rigid_unit_feels_the_unit)
{
  constexpr std::string_view spiroJson = R"({
  "CriticalTemperature" : 553.6,
  "CriticalPressure" : 4073000.0,
  "AcentricFactor" : 0.211,
  "pseudoAtoms" :
    [
      ["CH2_c", [0.0, 0.0, 0.0]],
      ["CH2_c", [-0.86, 0.0, 1.277]],
      ["CH2_c", [-0.86, 0.0, -1.277]],
      ["CH2_c", [0.77, 1.333679, 0.0]],
      ["CH2_c", [2.31, 1.333679, 0.0]],
      ["CH2_c", [3.08, 0.0, 0.0]],
      ["CH2_c", [2.31, -1.333679, 0.0]],
      ["CH2_c", [0.77, -1.333679, 0.0]]
    ],
  "Connectivity" : [[0, 1], [0, 2], [0, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 0]],
  "RigidBodies" : [[1, 0, 2]],
  "StartingBead" : 1,
  "Bonds" : [[["CH2_c", "CH2_c"], "HARMONIC", [96500.0, 1.54]]],
  "Bends" : [[["CH2_c", "CH2_c", "CH2_c"], "HARMONIC", [62500.0, 112.0]]],
  "Torsions" : [[["CH2_c", "CH2_c", "CH2_c", "CH2_c"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]],
  "VanDerWaals" : "auto"
}
)";
  const ForceField forceField = makeCyclohexaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  TemporaryFile file("spiro.json", spiroJson);
  const Component spiro(Component::Type::Adsorbate, 0, forceField, "spiro", file.stemPath().string(), 5, 21,
                        probabilities, std::nullopt, false);

  const std::vector<CBMC::GrowStep> plan = spiro.growthPlan({1});
  ASSERT_EQ(plan.size(), 2uz);
  EXPECT_EQ(plan[0].kind, CBMC::GrowStep::Kind::PlaceSeedFragment);
  EXPECT_EQ(plan[1].kind, CBMC::GrowStep::Kind::CloseRing);
  EXPECT_EQ(plan[1].currentBead, 0uz);
  ASSERT_TRUE(plan[1].previousBead.has_value());
  EXPECT_TRUE(plan[1].previousBead == 1uz || plan[1].previousBead == 2uz);

  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {spiro}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  RandomNumber random(21);
  std::size_t accepted = 0;
  double sum = 0.0, lowest = 180.0, highest = 0.0;
  std::size_t count = 0;
  for (std::size_t i = 0; i != 2000; ++i)
  {
    if (const std::optional<RunningEnergy> difference = MC_Moves::reinsertionMove(random, system, 0, 0);
        difference.has_value())
    {
      system.runningEnergies += difference.value();
      ++accepted;
    }
    if (i < 200) continue;
    const std::span<const Atom> atoms = std::as_const(system).spanOfMolecule(0, 0);
    for (const std::size_t unit : {1uz, 2uz})
    {
      for (const std::size_t ring : {3uz, 7uz})
      {
        const double3 a = (atoms[unit].position - atoms[0].position).normalized();
        const double3 b = (atoms[ring].position - atoms[0].position).normalized();
        const double angle = std::acos(std::clamp(double3::dot(a, b), -1.0, 1.0)) * 180.0 / std::numbers::pi;
        sum += angle;
        ++count;
        lowest = std::min(lowest, angle);
        highest = std::max(highest, angle);
      }
    }
  }
  EXPECT_GT(accepted, 20uz);
  // k = 62500 K: the bends stay within some degrees of 112 at 300 K, less what the ring and the unit ask of them
  EXPECT_NEAR(sum / static_cast<double>(count), 109.0, 5.0);
  EXPECT_GT(lowest, 85.0);
  EXPECT_LT(highest, 135.0);
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), system.computeTotalEnergies().potentialEnergy(), 1.0e-6);
}
