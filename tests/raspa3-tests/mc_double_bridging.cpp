#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import double3;
import bend_potential;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import running_energy;
import randomnumbers;
import units;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_pivot;
import mc_moves_translation;
import mc_moves_double_bridging;
import mc_moves_double_rebridging;
import mc_moves_bead_displacement;
import mc_moves_bead_flip;
import mc_moves_crankshaft;
import mc_moves_concerted_rotation;
import chiral_center;

// Tests for the connectivity-altering bridging moves of Karayiannis, Mavrantzas and Theodorou:
// double bridging (DB, two chains exchange tails) and intramolecular double rebridging (IDR, a chain
// segment is reversed). On chains with fixed bonds and bends and no non-bonded interactions the
// torsion angles are independent and uniform, and the mean square end-to-end distance is that of
// the freely rotating chain, which gives exact references that are sensitive to the closure
// Jacobians and the partner-selection factor in the acceptance rules. The energy bookkeeping of the
// tail exchange (pairs changing between intra- and intermolecular, Ewald exclusions) is checked
// against full recomputation in a dense system with Lennard-Jones and charged beads.

namespace
{

constexpr double kBondLength = 1.54;
constexpr double kBendAngleDegrees = 114.0;

// Linear chain of 'beads' united atoms with FIXED bonds and bends. With 'alternating' the beads
// alternate between the pseudo-atoms CHA and CHB (used to give the chain alternating charges).
std::string chainJson(std::size_t beads, std::string_view torsionParameters, bool alternating = false)
{
  std::string pseudoAtoms{};
  std::string connectivity{};
  for (std::size_t i = 0; i != beads; ++i)
  {
    const std::string type = alternating ? (i % 2 == 0 ? "CHA" : "CHB") : "CH2";
    pseudoAtoms +=
        std::format("{}[\"{}\", [{}, 0.0, 0.0]]", i == 0 ? "" : ", ", type, kBondLength * static_cast<double>(i));
    if (i + 1 != beads) connectivity += std::format("{}[{}, {}]", i == 0 ? "" : ", ", i, i + 1);
  }
  std::string bonds, bends, torsions;
  if (alternating)
  {
    bonds = R"([["CHA", "CHB"], "FIXED", [1.54]])";
    bends = R"([["CHA", "CHB", "CHA"], "FIXED", [114.0]], [["CHB", "CHA", "CHB"], "FIXED", [114.0]])";
    torsions = std::format(R"([["CHA", "CHB", "CHA", "CHB"], "TRAPPE", [{}]])", torsionParameters);
  }
  else
  {
    bonds = R"([["CH2", "CH2"], "FIXED", [1.54]])";
    bends = R"([["CH2", "CH2", "CH2"], "FIXED", [114.0]])";
    torsions = std::format(R"([["CH2", "CH2", "CH2", "CH2"], "TRAPPE", [{}]])", torsionParameters);
  }
  return std::format(R"({{
  "CriticalTemperature" : 617.7,
  "CriticalPressure" : 2110000.0,
  "AcentricFactor" : 0.492,
  "pseudoAtoms" : [{}],
  "Connectivity" : [{}],
  "Bonds" : [{}],
  "Bends" : [{}],
  "Torsions" : [{}],
  "VanDerWaals" : "auto"
}}
)",
                     pseudoAtoms, connectivity, bonds, bends, torsions);
}

// Branched chain: a CH3 side group on backbone atoms 2 and 5 of an 8-bead backbone.
constexpr std::string_view kBranchedJson =
    R"({
  "CriticalTemperature" : 617.7,
  "CriticalPressure" : 2110000.0,
  "AcentricFactor" : 0.492,
  "pseudoAtoms" :
    [
      ["CH2", [0.0, 0.0, 0.0]], ["CH2", [1.54, 0.0, 0.0]], ["CH2", [3.08, 0.0, 0.0]], ["CH2", [4.62, 0.0, 0.0]],
      ["CH2", [6.16, 0.0, 0.0]], ["CH2", [7.70, 0.0, 0.0]], ["CH2", [9.24, 0.0, 0.0]], ["CH2", [10.78, 0.0, 0.0]],
      ["CH3", [3.08, 1.54, 0.0]], ["CH3", [7.70, 1.54, 0.0]]
    ],
  "Connectivity" : [
    [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [2, 8], [5, 9]
  ],
  "Bonds" : [
    [["CH2", "CH2"], "FIXED", [1.54]],
    [["CH2", "CH3"], "FIXED", [1.54]]
  ],
  "Bends" : [
    [["CH2", "CH2", "CH2"], "HARMONIC", [62500.0, 114.0]],
    [["CH2", "CH2", "CH3"], "HARMONIC", [62500.0, 112.0]]
  ],
  "Torsions" : [
    [["CH2", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
    [["CH3", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
  ],
  "VanDerWaals" : "auto"
}
)";

// Polypropylene-like chain: a 16-bead zigzag backbone (bond 1.54 A, bend 114 degrees, in the xy-plane) with a
// CH3 side atom on the interior backbone atoms in 'sideUnits' (listed in increasing order; side atom number p
// is backbone atom 16 + p), all on the +z side of the zigzag plane (isotactic in the planar-zigzag sense). A
// chiral centre [i, i-1, i+1, side] is declared on every substituted backbone atom; with the chain direction as
// reference its handedness alternates along the chain. 'bondType' and 'bendType' select FIXED or HARMONIC
// bonded terms.
std::string polypropyleneJson(std::string_view bondType, std::string_view bendType,
                              const std::vector<std::size_t>& sideUnits)
{
  constexpr std::size_t backbone = 16;
  constexpr double dx = 1.2916, dy = 0.8387;  // 1.54 A bonds, 114 degree bends
  std::string pseudoAtoms{}, connectivity{}, chiralCenters{};
  for (std::size_t i = 0; i != backbone; ++i)
  {
    pseudoAtoms += std::format("{}[\"CH2\", [{}, {}, 0.0]]", i == 0 ? "" : ", ", dx * static_cast<double>(i),
                               (i % 2 == 1) ? dy : 0.0);
    if (i + 1 != backbone) connectivity += std::format("{}[{}, {}]", i == 0 ? "" : ", ", i, i + 1);
  }
  for (std::size_t p = 0; p != sideUnits.size(); ++p)
  {
    const std::size_t i = sideUnits[p];
    const std::size_t side = backbone + p;
    // 112 degrees to both backbone neighbours, pointing away from the bend bisector and up
    const double y = ((i % 2 == 1) ? dy : 0.0) + ((i % 2 == 1) ? 1.059 : -1.059);
    pseudoAtoms += std::format(", [\"CH3\", [{}, {}, 1.118]]", dx * static_cast<double>(i), y);
    connectivity += std::format(", [{}, {}]", i, side);
    chiralCenters += std::format("{}[{}, {}, {}, {}]", p == 0 ? "" : ", ", i, i - 1, i + 1, side);
  }
  std::string bondParameters = bondType == "FIXED" ? "1.54" : "96500.0, 1.54";
  std::string bendParameters = bendType == "FIXED" ? "" : "62500.0, ";
  std::string sideBendParameters = bendType == "FIXED" ? "" : "62500.0, ";
  return std::format(R"({{
  "CriticalTemperature" : 617.7,
  "CriticalPressure" : 2110000.0,
  "AcentricFactor" : 0.492,
  "pseudoAtoms" : [{}],
  "Connectivity" : [{}],
  "ChiralCenters" : [{}],
  "Bonds" : [
    [["CH2", "CH2"], "{}", [{}]],
    [["CH2", "CH3"], "{}", [{}]]
  ],
  "Bends" : [
    [["CH2", "CH2", "CH2"], "{}", [{}114.0]],
    [["CH2", "CH2", "CH3"], "{}", [{}112.0]]
  ],
  "Torsions" : [
    [["CH2", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH3", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH3", "CH2", "CH2", "CH3"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]]
  ],
  "VanDerWaals" : "auto"
}}
)",
                     pseudoAtoms, connectivity, chiralCenters, bondType, bondParameters, bondType, bondParameters,
                     bendType, bendParameters, bendType, sideBendParameters);
}

// The declared handedness of every chiral centre of 'component' in 'atoms'.
std::vector<double> chiralSigns(const Component& component, std::span<const Atom> atoms)
{
  std::vector<double> signs{};
  for (const ChiralCenter& center : component.intraMolecularPotentials.chiralCenters)
  {
    const double3 p0 = atoms[center.ids[0]].position;
    const double volume =
        double3::dot(atoms[center.ids[1]].position - p0,
                     double3::cross(atoms[center.ids[2]].position - p0, atoms[center.ids[3]].position - p0));
    signs.push_back(volume > 0.0 ? 1.0 : -1.0);
  }
  return signs;
}

ForceField makeZeroForceField()
{
  return ForceField({{"CH2", false, 14.03, 0.0, 0.0, 6, false},
                     {"CH3", false, 15.04, 0.0, 0.0, 6, false},
                     {"CHA", false, 14.03, 0.0, 0.0, 6, false},
                     {"CHB", false, 14.03, 0.0, 0.0, 6, false}},
                    {{0.0, 3.95}, {0.0, 3.75}, {0.0, 3.95}, {0.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot,
                    12.0, 12.0, 12.0, true, true, false);
}

// Small Lennard-Jones beads with alternating charges (the chain is neutral) and Ewald summation.
ForceField makeChargedForceField()
{
  return ForceField({{"CHA", false, 14.03, 0.05, 0.0, 6, false}, {"CHB", false, 14.03, -0.05, 0.0, 6, false}},
                    {{40.0, 2.5}, {40.0, 2.5}}, ForceField::MixingRule::Lorentz_Berthelot, 6.0, 6.0, 6.0, true, false,
                    true);
}

Component makeComponent(const ForceField& forceField, std::string name, std::string_view json)
{
  TemporaryFile file(name + ".json", json);
  return Component(Component::Type::Adsorbate, 0, forceField, name, file.stemPath().string(), 5, 21,
                   MCMoveProbabilities(), std::nullopt, false);
}

// Signed dihedral angle of the atom sequence a-b-c-d, in [-pi, pi].
double dihedralAngle(const double3& a, const double3& b, const double3& c, const double3& d)
{
  double3 b1 = b - a;
  double3 b2 = c - b;
  double3 b3 = d - c;
  double3 n1 = double3::cross(b1, b2);
  double3 n2 = double3::cross(b2, b3);
  double3 m1 = double3::cross(n1, b2.normalized());
  return std::atan2(double3::dot(m1, n2), double3::dot(n1, n2));
}

double cosBendAngle(const double3& a, const double3& b, const double3& c)
{
  return double3::dot((a - b).normalized(), (c - b).normalized());
}

// Largest deviation of the backbone bond lengths and bend cosines of a linear chain from the fixed
// values.
std::pair<double, double> backboneDeviation(std::span<const Atom> atoms)
{
  double bondDeviation = 0.0, bendDeviation = 0.0;
  const double cosFixed = std::cos(kBendAngleDegrees * std::numbers::pi / 180.0);
  for (std::size_t i = 0; i + 1 < atoms.size(); ++i)
  {
    bondDeviation =
        std::max(bondDeviation, std::abs((atoms[i + 1].position - atoms[i].position).length() - kBondLength));
  }
  for (std::size_t i = 0; i + 2 < atoms.size(); ++i)
  {
    bendDeviation =
        std::max(bendDeviation,
                 std::abs(cosBendAngle(atoms[i].position, atoms[i + 1].position, atoms[i + 2].position) - cosFixed));
  }
  return {bondDeviation, bendDeviation};
}

// Torsion-angle statistics collected in blocks. Successive samples of a Metropolis chain are
// strongly correlated (the bridging moves have acceptance ratios of a few percent), so a plain
// Pearson chi-squared against the expected bin probabilities is inflated by an unknown factor. The
// blocked statistic uses the block-to-block variance of every bin fraction instead and is
// approximately chi-squared with (bins - 1) degrees of freedom for an unbiased sampler when the
// blocks are long compared with the correlation time.
struct BlockedTorsionStatistics
{
  std::size_t torsions, bins, blocks;
  std::vector<std::vector<std::vector<std::size_t>>> counts;  // [block][torsion][bin]
  std::vector<std::vector<double>> sumCos, sumSin;            // [block][torsion]
  std::vector<std::size_t> samples;                           // [block]

  BlockedTorsionStatistics(std::size_t torsions_, std::size_t bins_, std::size_t blocks_)
      : torsions(torsions_),
        bins(bins_),
        blocks(blocks_),
        counts(blocks_, std::vector<std::vector<std::size_t>>(torsions_, std::vector<std::size_t>(bins_, 0uz))),
        sumCos(blocks_, std::vector<double>(torsions_, 0.0)),
        sumSin(blocks_, std::vector<double>(torsions_, 0.0)),
        samples(blocks_, 0uz)
  {
  }

  void sample(std::size_t block, std::span<const Atom> atoms)
  {
    ++samples[block];
    for (std::size_t torsion = 0; torsion != torsions; ++torsion)
    {
      double phi = dihedralAngle(atoms[torsion].position, atoms[torsion + 1].position, atoms[torsion + 2].position,
                                 atoms[torsion + 3].position);
      sumCos[block][torsion] += std::cos(phi);
      sumSin[block][torsion] += std::sin(phi);
      std::size_t bin = std::min(
          bins - 1,
          static_cast<std::size_t>((phi + std::numbers::pi) / (2.0 * std::numbers::pi) * static_cast<double>(bins)));
      ++counts[block][torsion][bin];
    }
  }

  std::size_t totalSamples() const { return std::accumulate(samples.begin(), samples.end(), 0uz); }

  // Chi-squared of the mean bin fractions against 'probabilities', with the variance of every bin
  // fraction estimated from the block values.
  double blockedChiSquared(std::size_t torsion, const std::vector<double>& probabilities) const
  {
    double statistic = 0.0;
    for (std::size_t bin = 0; bin != bins; ++bin)
    {
      double mean = 0.0, meanSquare = 0.0;
      for (std::size_t block = 0; block != blocks; ++block)
      {
        double fraction = static_cast<double>(counts[block][torsion][bin]) / static_cast<double>(samples[block]);
        mean += fraction;
        meanSquare += fraction * fraction;
      }
      mean /= static_cast<double>(blocks);
      meanSquare /= static_cast<double>(blocks);
      double variance = (meanSquare - mean * mean) * static_cast<double>(blocks) / static_cast<double>(blocks - 1);
      double deviation = mean - probabilities[bin];
      statistic += deviation * deviation / (variance / static_cast<double>(blocks));
    }
    return statistic;
  }

  double meanCos(std::size_t torsion) const
  {
    double sum = 0.0;
    for (std::size_t block = 0; block != blocks; ++block) sum += sumCos[block][torsion];
    return sum / static_cast<double>(totalSamples());
  }

  double meanSin(std::size_t torsion) const
  {
    double sum = 0.0;
    for (std::size_t block = 0; block != blocks; ++block) sum += sumSin[block][torsion];
    return sum / static_cast<double>(totalSamples());
  }

  // The standard error of 'meanSin', from the spread of the block means.
  double meanSinStandardError(std::size_t torsion) const
  {
    double mean = 0.0, meanSquare = 0.0;
    for (std::size_t block = 0; block != blocks; ++block)
    {
      const double value = sumSin[block][torsion] / static_cast<double>(samples[block]);
      mean += value;
      meanSquare += value * value;
    }
    mean /= static_cast<double>(blocks);
    meanSquare /= static_cast<double>(blocks);
    return std::sqrt(std::max(0.0, meanSquare - mean * mean) / static_cast<double>(blocks - 1));
  }

  // Fraction of samples in bins whose centres satisfy 'predicate' (angle in [-pi, pi]).
  double fraction(std::size_t torsion, std::predicate<double> auto predicate) const
  {
    std::size_t selected = 0;
    for (std::size_t block = 0; block != blocks; ++block)
    {
      for (std::size_t bin = 0; bin != bins; ++bin)
      {
        double centre =
            -std::numbers::pi + (static_cast<double>(bin) + 0.5) * 2.0 * std::numbers::pi / static_cast<double>(bins);
        if (predicate(centre)) selected += counts[block][torsion][bin];
      }
    }
    return static_cast<double>(selected) / static_cast<double>(totalSamples());
  }
};

// Bin probabilities and <cos phi> of a single torsion with the TraPPE potential
// U(phi) = p1 (1 + cos phi) + p2 (1 - cos 2 phi) + p3 (1 + cos 3 phi) at temperature T (midpoint
// quadrature; the integrand is smooth and periodic, so the rule converges exponentially).
struct TorsionReference
{
  std::vector<double> binProbabilities;
  double meanCos;
};

TorsionReference torsionReference(double p1, double p2, double p3, double temperature, std::size_t bins)
{
  constexpr std::size_t points = 36000;
  std::vector<double> weights(bins, 0.0);
  double partition = 0.0, cosine = 0.0;
  for (std::size_t i = 0; i != points; ++i)
  {
    double phi =
        -std::numbers::pi + (static_cast<double>(i) + 0.5) * 2.0 * std::numbers::pi / static_cast<double>(points);
    double energy = p1 * (1.0 + std::cos(phi)) + p2 * (1.0 - std::cos(2.0 * phi)) + p3 * (1.0 + std::cos(3.0 * phi));
    double weight = std::exp(-energy / temperature);
    partition += weight;
    cosine += weight * std::cos(phi);
    weights[std::min(bins - 1, i * bins / points)] += weight;
  }
  for (double& weight : weights) weight /= partition;
  return {weights, cosine / partition};
}

// Mean square end-to-end distance of the freely rotating chain with 'bonds' bonds of length l and
// bend angle theta (uniform torsions): <R^2> = l^2 [n (1+a)/(1-a) - 2a (1-a^n)/(1-a)^2], a = -cos theta.
double freelyRotatingMeanSquareEndToEnd(std::size_t bonds)
{
  const double a = -std::cos(kBendAngleDegrees * std::numbers::pi / 180.0);
  const double n = static_cast<double>(bonds);
  return kBondLength * kBondLength *
         (n * (1.0 + a) / (1.0 - a) - 2.0 * a * (1.0 - std::pow(a, n)) / ((1.0 - a) * (1.0 - a)));
}

double squareEndToEnd(std::span<const Atom> atoms)
{
  const double3 r = atoms.back().position - atoms.front().position;
  return double3::dot(r, r);
}

}  // namespace

// A linear chain of M beads has the sites s = 1 ... M-6 (the trimer s+1 .. s+3 needs the anchors
// s-1, s and s+4, s+5) and the pairs (a, b) with b >= a + 5. Side groups belong to the unit of the
// backbone atom they hang off.
TEST(MC_DOUBLE_BRIDGING, topology_sites_pairs_and_units)
{
  const ForceField forceField = makeZeroForceField();

  Component decane = makeComponent(forceField, "db-decane", chainJson(10, "0.0, 0.0, 0.0, 0.0"));
  const Component::BridgingTopology& decaneTopology = decane.bridgingTopology();
  ASSERT_EQ(decaneTopology.units.size(), 10uz);
  EXPECT_EQ(decaneTopology.sites, (std::vector<std::size_t>{1, 2, 3, 4}));
  EXPECT_TRUE(decaneTopology.sitePairs.empty());
  EXPECT_NEAR(decaneTopology.maximumBridgeDistance, 4.0 * kBondLength, 1e-12);
  for (const Component::BridgingTopology::Unit& unit : decaneTopology.units) EXPECT_TRUE(unit.sideAtoms.empty());

  Component c16 = makeComponent(forceField, "db-c16", chainJson(16, "0.0, 0.0, 0.0, 0.0"));
  const Component::BridgingTopology& c16Topology = c16.bridgingTopology();
  EXPECT_EQ(c16Topology.sites.size(), 10uz);
  std::size_t expectedPairs = 0;
  for (std::size_t a : c16Topology.sites)
    for (std::size_t b : c16Topology.sites)
      if (b >= a + 5) ++expectedPairs;
  EXPECT_EQ(c16Topology.sitePairs.size(), expectedPairs);
  EXPECT_GT(expectedPairs, 0uz);

  // Alternating bead types: a segment of units a+4 .. b is congruent under reversal only when the
  // mirror unit has the same type, i.e. when a + b is even.
  Component alternating = makeComponent(forceField, "db-alt", chainJson(16, "0.0, 0.0, 0.0, 0.0", true));
  for (const std::array<std::size_t, 2>& pair : alternating.bridgingTopology().sitePairs)
  {
    EXPECT_EQ((pair[0] + pair[1]) % 2, 0uz);
  }
  EXPECT_LT(alternating.bridgingTopology().sitePairs.size(), expectedPairs);
  EXPECT_GT(alternating.bridgingTopology().sitePairs.size(), 0uz);

  Component branched = makeComponent(forceField, "db-branched", kBranchedJson);
  const Component::BridgingTopology& branchedTopology = branched.bridgingTopology();
  ASSERT_EQ(branchedTopology.units.size(), 8uz);
  EXPECT_EQ(branchedTopology.units[2].sideAtoms, (std::vector<std::size_t>{8}));
  EXPECT_EQ(branchedTopology.units[5].sideAtoms, (std::vector<std::size_t>{9}));
  EXPECT_EQ(branchedTopology.sites, (std::vector<std::size_t>{1, 2}));
}

// U = 0 sampler test of the intramolecular double rebridging on a 16-bead chain: torsions uniform,
// bonds and bends preserved exactly, <R^2> of the freely rotating chain. Pivot moves (exact at
// U = 0) are mixed in for ergodicity of the chain ends; the rebridging refreshes the torsions about
// three times as often as the pivots. The acceptance ratio of the rebridging is only ~2% (the two
// new closures must both have solutions), so the samples are strongly correlated and the blocked
// chi-squared is used. Dropping the closure Jacobians from the acceptance rule raises the mean
// blocked chi-squared from ~14 to ~80 with these settings; the solution-count ratio hardly affects
// the torsion marginals (as for the concerted rotation).
TEST(MC_DOUBLE_BRIDGING, idr_u0_torsions_uniform_and_constraints_preserved)
{
  const ForceField forceField = makeZeroForceField();
  Component chain = makeComponent(forceField, "idr-c16-u0", chainJson(16, "0.0, 0.0, 0.0, 0.0"));

  System system =
      System(forceField, SimulationBox(200.0, 200.0, 200.0), false, 300.0, 1e4, 1.0, {}, {chain}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 1.0;

  RandomNumber random(2024);
  std::span<Atom> atoms = system.spanOfMolecule(0, 0);
  ASSERT_EQ(atoms.size(), 16uz);

  constexpr std::size_t numberOfMoves = 1000000;
  constexpr std::size_t burnIn = 10000;
  constexpr std::size_t sampleEvery = 5;
  constexpr std::size_t pivotEvery = 20;
  constexpr std::size_t bins = 12;
  constexpr std::size_t blocks = 20;
  constexpr std::size_t torsions = 13;
  constexpr std::size_t blockLength = (numberOfMoves - burnIn) / blocks;
  BlockedTorsionStatistics statistics(torsions, bins, blocks);
  std::size_t attempts = 0, accepted = 0;
  double maxBond = 0.0, maxBend = 0.0, sumR2 = 0.0;
  for (std::size_t i = 0; i != numberOfMoves; ++i)
  {
    std::optional<RunningEnergy> energyDifference;
    if (i % pivotEvery == 0)
    {
      energyDifference = MC_Moves::pivotMove(random, system, 0, 0);
    }
    else
    {
      ++attempts;
      energyDifference = MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, 0);
      if (energyDifference.has_value()) ++accepted;
    }
    if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();

    if (i < burnIn || i % sampleEvery != 0) continue;
    statistics.sample(std::min(blocks - 1, (i - burnIn) / blockLength), atoms);
    sumR2 += squareEndToEnd(atoms);
    auto [bond, bend] = backboneDeviation(atoms);
    maxBond = std::max(maxBond, bond);
    maxBend = std::max(maxBend, bend);
  }

  EXPECT_GT(accepted, attempts / 100);
  EXPECT_LT(maxBond, 1e-9);
  EXPECT_LT(maxBend, 1e-8);  // round-off accumulated over the trajectory, not a constraint violation

  const std::vector<double> uniform(bins, 1.0 / static_cast<double>(bins));
  double meanChiSquared = 0.0;
  for (std::size_t torsion = 0; torsion != torsions; ++torsion)
  {
    const double chiSquared = statistics.blockedChiSquared(torsion, uniform);
    meanChiSquared += chiSquared / static_cast<double>(torsions);
    EXPECT_LT(chiSquared, 60.0) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanCos(torsion), 0.0, 0.04) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanSin(torsion), 0.0, 0.04) << "torsion " << torsion;
  }
  EXPECT_LT(meanChiSquared, 30.0);

  const double meanR2 = sumR2 / static_cast<double>(statistics.totalSamples());
  EXPECT_NEAR(meanR2, freelyRotatingMeanSquareEndToEnd(15), 0.04 * freelyRotatingMeanSquareEndToEnd(15));

  RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(), 1e-6);
}

// Boltzmann sampler test of the rebridging with a torsion potential U = p1 (1 + cos phi), p1 = T/2
// (a single well at trans, <cos phi> = -I1(1/2)/I0(1/2) = -0.2425): every torsion is independently
// Boltzmann distributed. The full TraPPE potential at 600 K gives an acceptance ratio below 0.1%
// (six to twelve torsions are re-drawn at once), which leaves too few accepted moves for a test; the
// weaker potential keeps ~1%. The pivots alone sample the same distribution, so the test is
// sensitive to the energy difference entering the rebridging acceptance only in proportion to the
// fraction of torsion refreshes it performs (roughly one half here): an IDR ignoring the torsion
// energy shifts <cos phi> by about +0.1.
TEST(MC_DOUBLE_BRIDGING, idr_torsion_potential_follows_boltzmann_distribution)
{
  constexpr double temperature = 600.0;
  constexpr double p1 = 300.0;
  constexpr std::size_t bins = 12;
  const TorsionReference reference = torsionReference(p1, 0.0, 0.0, temperature, bins);
  ASSERT_NEAR(reference.meanCos, -0.242504, 1e-5);

  const ForceField forceField = makeZeroForceField();
  Component chain = makeComponent(forceField, "idr-c16-torsion", chainJson(16, std::format("0.0, {}, 0.0, 0.0", p1)));
  System system =
      System(forceField, SimulationBox(200.0, 200.0, 200.0), false, temperature, 1e4, 1.0, {}, {chain}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 1.0;

  RandomNumber random(31337);
  std::span<Atom> atoms = system.spanOfMolecule(0, 0);

  constexpr std::size_t numberOfMoves = 1000000;
  constexpr std::size_t burnIn = 10000;
  constexpr std::size_t sampleEvery = 5;
  constexpr std::size_t pivotEvery = 20;
  constexpr std::size_t blocks = 20;
  constexpr std::size_t torsions = 13;
  constexpr std::size_t blockLength = (numberOfMoves - burnIn) / blocks;
  BlockedTorsionStatistics statistics(torsions, bins, blocks);
  std::size_t attempts = 0, accepted = 0;
  for (std::size_t i = 0; i != numberOfMoves; ++i)
  {
    std::optional<RunningEnergy> energyDifference;
    if (i % pivotEvery == 0)
    {
      energyDifference = MC_Moves::pivotMove(random, system, 0, 0);
    }
    else
    {
      ++attempts;
      energyDifference = MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, 0);
      if (energyDifference.has_value()) ++accepted;
    }
    if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();

    if (i < burnIn || i % sampleEvery != 0) continue;
    statistics.sample(std::min(blocks - 1, (i - burnIn) / blockLength), atoms);
  }

  EXPECT_GT(accepted, attempts / 400);

  double meanCos = 0.0, meanChiSquared = 0.0;
  for (std::size_t torsion = 0; torsion != torsions; ++torsion)
  {
    const double chiSquared = statistics.blockedChiSquared(torsion, reference.binProbabilities);
    meanChiSquared += chiSquared / static_cast<double>(torsions);
    meanCos += statistics.meanCos(torsion) / static_cast<double>(torsions);
    EXPECT_LT(chiSquared, 60.0) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanCos(torsion), reference.meanCos, 0.04) << "torsion " << torsion;
    // The symmetry of the distribution, against the error of the mean from the blocks: that error is some 0.014
    // here, so the fixed bound of 0.04 this was held to is under three of them, which one of thirteen torsions
    // crosses in one run out of twenty (and did, with the sign changing from seed to seed, when an unrelated change
    // moved the trajectory of this seed).
    const double sinError = statistics.meanSinStandardError(torsion);
    EXPECT_LT(sinError, 0.03) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanSin(torsion), 0.0, 5.0 * sinError) << "torsion " << torsion;
  }
  EXPECT_LT(meanChiSquared, 30.0);
  EXPECT_NEAR(meanCos, reference.meanCos, 0.015);

  RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy() * Units::EnergyToKelvin,
              recomputed.potentialEnergy() * Units::EnergyToKelvin, 1e-6);
}

// U = 0 sampler test of the double bridging: six decane chains in a small periodic box (so that
// bridging partners exist) without any non-bonded interaction. Every accepted move must change
// exactly two chains, all bonds and bends stay fixed, the torsions of every chain are uniform and
// <R^2> is that of the freely rotating chain. Pivot and translation moves (exact at U = 0) provide
// ergodicity of the chain ends and of the positions; the double bridging dominates.
// The tails do not move in a double-bridging move: the two chains exchange them. The persistent tags of the tail
// atoms go with them to the other chain, so after an accepted move only the two re-bridged trimers hold atoms
// whose tags name another position.
TEST(MC_DOUBLE_BRIDGING, db_tags_travel_with_the_exchanged_tails)
{
  const ForceField forceField = makeZeroForceField();
  Component decane = makeComponent(forceField, "db-decane-tags", chainJson(10, "0.0, 0.0, 0.0, 0.0"));
  constexpr std::size_t numberOfChains = 6;
  System system = System(forceField, SimulationBox(14.0, 14.0, 14.0), false, 300.0, 1e4, 1.0, {}, {decane}, {},
                         {numberOfChains}, 5);
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(4711);
  std::size_t accepted = 0;
  for (std::size_t attempt = 0; attempt != 20000 && accepted < 20; ++attempt)
  {
    std::map<std::uint32_t, double3> positionOfTag;
    for (std::size_t i = 0; i < system.atomTags.size(); ++i)
    {
      positionOfTag[system.atomTags[i]] = system.atomData[i].position;
    }
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
    if (!MC_Moves::doubleBridgingMove(random, system, 0, molecule).has_value()) continue;
    ++accepted;

    ASSERT_NO_THROW(system.checkAtomTags());
    std::size_t movedTags = 0;
    for (const auto& [tag, position] : positionOfTag)
    {
      const std::uint32_t index = system.atomIndexOfTag[tag];
      ASSERT_NE(index, System::noAtom);
      // an exchanged tail joins its new chain in that chain's image: the same atom up to a lattice vector
      if (system.simulationBox.applyPeriodicBoundaryConditions(system.atomData[index].position - position).length() >
          1e-9)
      {
        ++movedTags;
      }
    }
    // the two trimers of three backbone atoms were placed anew; every other atom is where it was
    EXPECT_GT(movedTags, 0uz);
    EXPECT_LE(movedTags, 6uz) << "attempt " << attempt;
  }
  EXPECT_GE(accepted, 20uz);
}

// The reversed segment of a double rebridging does not move: the chain runs through it the other way. The
// persistent tags of its atoms go with them to the mirrored slots, so after an accepted move only the two
// re-bridged trimers hold atoms whose tags name another position.
TEST(MC_DOUBLE_BRIDGING, idr_tags_stay_with_the_reversed_segment)
{
  const ForceField forceField = makeZeroForceField();
  Component chain = makeComponent(forceField, "idr-c16-tags", chainJson(16, "0.0, 0.0, 0.0, 0.0"));
  System system =
      System(forceField, SimulationBox(200.0, 200.0, 200.0), false, 300.0, 1e4, 1.0, {}, {chain}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(1234);
  std::size_t accepted = 0;
  for (std::size_t attempt = 0; attempt != 20000 && accepted < 20; ++attempt)
  {
    std::map<std::uint32_t, double3> positionOfTag;
    for (std::size_t i = 0; i < system.atomTags.size(); ++i)
    {
      positionOfTag[system.atomTags[i]] = system.atomData[i].position;
    }
    if (!MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, 0).has_value()) continue;
    ++accepted;

    ASSERT_NO_THROW(system.checkAtomTags());
    std::size_t movedTags = 0;
    for (const auto& [tag, position] : positionOfTag)
    {
      const std::uint32_t index = system.atomIndexOfTag[tag];
      ASSERT_NE(index, System::noAtom);
      if ((system.atomData[index].position - position).length() > 1e-9) ++movedTags;
    }
    // the two trimers of three backbone atoms were placed anew; every other atom is where it was
    EXPECT_GT(movedTags, 0uz);
    EXPECT_LE(movedTags, 6uz) << "attempt " << attempt;
  }
  EXPECT_GE(accepted, 20uz);
}

TEST(MC_DOUBLE_BRIDGING, db_u0_torsions_uniform_and_tails_exchanged)
{
  const ForceField forceField = makeZeroForceField();
  Component decane = makeComponent(forceField, "db-decane-u0", chainJson(10, "0.0, 0.0, 0.0, 0.0"));

  constexpr std::size_t numberOfChains = 6;
  System system = System(forceField, SimulationBox(14.0, 14.0, 14.0), false, 300.0, 1e4, 1.0, {}, {decane}, {},
                         {numberOfChains}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 1.0;

  RandomNumber random(4711);

  constexpr std::size_t numberOfMoves = 600000;
  constexpr std::size_t burnIn = 10000;
  constexpr std::size_t sampleEvery = 10;
  constexpr std::size_t bins = 12;
  constexpr std::size_t blocks = 20;
  constexpr std::size_t torsions = 7;
  constexpr std::size_t blockLength = (numberOfMoves - burnIn) / blocks;
  BlockedTorsionStatistics statistics(torsions, bins, blocks);
  std::size_t attempts = 0, accepted = 0;
  double maxBond = 0.0, maxBend = 0.0, sumR2 = 0.0;
  std::size_t r2Samples = 0;
  std::vector<Atom> snapshot{};
  for (std::size_t i = 0; i != numberOfMoves; ++i)
  {
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
    std::optional<RunningEnergy> energyDifference;
    if (i % 20 == 0)
    {
      energyDifference = MC_Moves::pivotMove(random, system, 0, molecule);
    }
    else if (i % 20 == 10)
    {
      energyDifference = MC_Moves::translationMove(random, system, 0, molecule);
    }
    else
    {
      ++attempts;
      const std::span<const Atom> all = system.spanOfMoleculeAtoms();
      snapshot.assign(all.begin(), all.end());
      energyDifference = MC_Moves::doubleBridgingMove(random, system, 0, molecule);
      if (energyDifference.has_value())
      {
        ++accepted;
        std::size_t changedChains = 0;
        for (std::size_t m = 0; m != numberOfChains; ++m)
        {
          std::span<const Atom> atoms = system.spanOfMolecule(0, m);
          bool changed = false;
          for (std::size_t k = 0; k != atoms.size(); ++k)
          {
            if ((atoms[k].position - snapshot[m * 10 + k].position).length() > 1e-12) changed = true;
            EXPECT_EQ(atoms[k].moleculeId, snapshot[m * 10 + k].moleculeId);
            EXPECT_EQ(atoms[k].type, snapshot[m * 10 + k].type);
          }
          if (changed) ++changedChains;
        }
        EXPECT_EQ(changedChains, 2uz);
      }
    }
    if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();

    if (i < burnIn || i % sampleEvery != 0) continue;
    const std::size_t block = std::min(blocks - 1, (i - burnIn) / blockLength);
    for (std::size_t m = 0; m != numberOfChains; ++m)
    {
      std::span<const Atom> atoms = system.spanOfMolecule(0, m);
      statistics.sample(block, atoms);
      sumR2 += squareEndToEnd(atoms);
      ++r2Samples;
      auto [bond, bend] = backboneDeviation(atoms);
      maxBond = std::max(maxBond, bond);
      maxBend = std::max(maxBend, bend);
    }
  }

  EXPECT_GT(accepted, attempts / 100);
  EXPECT_LT(maxBond, 1e-9);
  EXPECT_LT(maxBend, 1e-8);  // round-off accumulated over the trajectory, not a constraint violation

  const std::vector<double> uniform(bins, 1.0 / static_cast<double>(bins));
  double meanChiSquared = 0.0;
  for (std::size_t torsion = 0; torsion != torsions; ++torsion)
  {
    const double chiSquared = statistics.blockedChiSquared(torsion, uniform);
    meanChiSquared += chiSquared / static_cast<double>(torsions);
    EXPECT_LT(chiSquared, 60.0) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanCos(torsion), 0.0, 0.03) << "torsion " << torsion;
    EXPECT_NEAR(statistics.meanSin(torsion), 0.0, 0.03) << "torsion " << torsion;
  }
  EXPECT_LT(meanChiSquared, 30.0);
  const double meanR2 = sumR2 / static_cast<double>(r2Samples);
  EXPECT_NEAR(meanR2, freelyRotatingMeanSquareEndToEnd(9), 0.03 * freelyRotatingMeanSquareEndToEnd(9));

  system.checkMoleculeIds();
  RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(), 1e-6);
}

TEST(MC_DOUBLE_BRIDGING, bond_dipoles_follow_exchanged_tails_and_reversed_segments)
{
  for (bool moments : {false, true})
  for (auto [polarize, reciprocal, mutual] : {std::tuple{false, false, false}, {true, false, false},
                                              {true, true, false}, {true, true, true}})
  {
    if (!moments && !polarize) continue;
    SCOPED_TRACE(moments);
    SCOPED_TRACE(polarize);
    SCOPED_TRACE(reciprocal);
    auto ff = makeChargedForceField();
    ff.computePolarization = polarize;
    ff.omitInterPolarization = false;
    ff.useEwaldGuestPolarization = reciprocal;
    if (mutual)
    {
      ff.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
      ff.settings.polarization.thole = 0.39;
    }
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.4;
    Component chain = makeComponent(ff, "db-dipoles", chainJson(14, "0.0, 100.0, 0.0, 0.0", true));
    // Unequal directed moments distinguish a reversed segment from a permutation of identical charges.
    if (moments)
      for (std::size_t i = 0; i + 1 < chain.definedAtoms.size(); ++i)
        chain.bondDipoles.push_back({i, i + 1, 0.03 + 0.002 * static_cast<double>(i)});
    for (const auto move : {Move::Types::DoubleBridging, Move::Types::IntramolecularDoubleRebridging})
      chain.mc_moves_probabilities.setProbability(move, 1.0);

    constexpr std::size_t chains = 12;
    System system(ff, SimulationBox(20.0, 20.0, 20.0), false, 600.0, 1e4, 1.0, {}, {chain}, {}, {chains}, 5);
    system.runningEnergies = system.computeTotalEnergies();
    RandomNumber random(8080);
    for (const auto move : {Move::Types::DoubleBridging, Move::Types::IntramolecularDoubleRebridging})
    {
      SCOPED_TRACE(std::to_underlying(move));
      std::size_t accepted = 0;
      for (std::size_t attempt = 0; attempt < 20000 && accepted < 3; ++attempt)
      {
        const auto m = static_cast<std::size_t>(random.uniform() * chains);
        // Refresh both the internal geometry and the relative positions of possible partners.
        if (attempt % 20 == 0)
        {
          if (auto delta = MC_Moves::pivotMove(random, system, 0, m)) system.runningEnergies += *delta;
          if (auto delta = MC_Moves::translationMove(random, system, 0, m)) system.runningEnergies += *delta;
        }
        const auto delta = move == Move::Types::DoubleBridging
                               ? MC_Moves::doubleBridgingMove(random, system, 0, m)
                               : MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, m);
        if (!delta) continue;
        ++accepted;
        system.runningEnergies += *delta;

        // Recompute on a copy so a stale field cannot be repaired between moves.
        System reference = system;
        const auto full = reference.computeTotalEnergies();
        const auto& running = system.runningEnergies;
        ASSERT_NEAR(running.moleculeMoleculeCharge, full.moleculeMoleculeCharge, 1.e-8);
        ASSERT_NEAR(running.ewald_fourier, full.ewald_fourier, 1.e-8);
        ASSERT_NEAR(running.ewald_exclusion, full.ewald_exclusion, 1.e-8);
        ASSERT_NEAR(running.polarization, full.polarization, 1.e-8);
        ASSERT_NEAR(running.potentialEnergy(), full.potentialEnergy(), 1.e-7);
        const auto expected = reference.spanOfMoleculeElectricField();
        const auto stored = system.spanOfMoleculeElectricField();
        ASSERT_EQ(stored.size(), expected.size());
        for (std::size_t i = 0; i < stored.size(); ++i)
          ASSERT_NEAR((stored[i] - expected[i]).length(), 0.0, 1.e-7) << i;
      }
      EXPECT_EQ(accepted, 3uz);
    }
  }
}

// Energy bookkeeping of both moves in a system of twelve interacting chains with Lennard-Jones
// beads carrying alternating charges (Ewald summation) and a weak torsion potential: the tail
// exchange turns intermolecular pairs into intramolecular ones and vice versa (real-space Coulomb
// exclusions, Ewald exclusion terms, intramolecular van der Waals), so the accumulated running
// energy is compared term by term with a full recomputation. The beads are small (sigma = 2.5 A) so
// that the unbiased trimer placement of the bridging moves is accepted often enough at this
// density; with alkane-sized beads the acceptance ratio in a melt is well below 0.1%.
TEST(MC_DOUBLE_BRIDGING, energy_bookkeeping_with_lennard_jones_and_ewald)
{
  const ForceField forceField = makeChargedForceField();
  Component chain = makeComponent(forceField, "db-c14-charged", chainJson(14, "0.0, 100.0, 0.0, 0.0", true));

  constexpr std::size_t numberOfChains = 12;
  System system =
      System(forceField, SimulationBox(20.0, 20.0, 20.0), false, 600.0, 1e4, 1.0, {}, {chain}, {}, {numberOfChains}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 0.5;

  RandomNumber random(8080);
  std::size_t acceptedBridging = 0, acceptedRebridging = 0;
  for (std::size_t i = 0; i != 60000; ++i)
  {
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
    std::optional<RunningEnergy> energyDifference;
    switch (i % 4)
    {
      case 0:
        energyDifference = MC_Moves::pivotMove(random, system, 0, molecule);
        break;
      case 1:
        energyDifference = MC_Moves::translationMove(random, system, 0, molecule);
        break;
      case 2:
        energyDifference = MC_Moves::doubleBridgingMove(random, system, 0, molecule);
        if (energyDifference.has_value()) ++acceptedBridging;
        break;
      default:
        energyDifference = MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, molecule);
        if (energyDifference.has_value()) ++acceptedRebridging;
        break;
    }
    if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();
  }

  EXPECT_GT(acceptedBridging, 20uz);
  EXPECT_GT(acceptedRebridging, 20uz);

  system.checkMoleculeIds();
  const RunningEnergy running = system.runningEnergies;
  const RunningEnergy recomputed = system.computeTotalEnergies();
  const double toKelvin = Units::EnergyToKelvin;
  EXPECT_NEAR(running.moleculeMoleculeVDW * toKelvin, recomputed.moleculeMoleculeVDW * toKelvin, 1e-4);
  EXPECT_NEAR(running.moleculeMoleculeCharge * toKelvin, recomputed.moleculeMoleculeCharge * toKelvin, 1e-4);
  EXPECT_NEAR(running.ewald_fourier * toKelvin, recomputed.ewald_fourier * toKelvin, 1e-4);
  EXPECT_NEAR(running.ewald_exclusion * toKelvin, recomputed.ewald_exclusion * toKelvin, 1e-4);
  EXPECT_NEAR(running.intraVDW * toKelvin, recomputed.intraVDW * toKelvin, 1e-4);
  EXPECT_NEAR(running.torsion * toKelvin, recomputed.torsion * toKelvin, 1e-4);
  EXPECT_NEAR(running.potentialEnergy() * toKelvin, recomputed.potentialEnergy() * toKelvin, 1e-4);
}

// An exchanged tail joins its new chain in that chain's image, so a tail crossing the box carries a lattice
// vector while the heads never leave their images (the reverse move then restores both chains exactly). A
// non-periodic external field sees the shift of the tails: its energy change must be part of the acceptance
// and of the returned difference, not only the trimer contribution. The polynomial test field is non-periodic
// and sensitive to a 14 A shift; the temperature is very high so that the field does not suppress the moves
// and the bookkeeping is checked over many accepted bridgings with wrapped-around chains.
TEST(MC_DOUBLE_BRIDGING, db_external_field_sees_the_lattice_shift_of_the_tails)
{
  ForceField forceField = makeZeroForceField();
  forceField.potentialEnergySurfaceType = ForceField::PotentialEnergySurfaceType::ThirdOrderPolynomialTestFunction;
  Component decane = makeComponent(forceField, "db-decane-field", chainJson(10, "0.0, 0.0, 0.0, 0.0"));

  constexpr std::size_t numberOfChains = 6;
  System system = System(forceField, SimulationBox(14.0, 14.0, 14.0), false, 1.0e7, 1e4, 1.0, {}, {decane}, {},
                         {numberOfChains}, 5);
  system.hasExternalField = true;
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 1.0;
  ASSERT_NE(system.runningEnergies.externalFieldVDW, 0.0);

  RandomNumber random(1234);
  std::size_t accepted = 0, shifted = 0;
  std::vector<Atom> snapshot{};
  for (std::size_t i = 0; i != 60000; ++i)
  {
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
    std::optional<RunningEnergy> energyDifference;
    if (i % 20 == 0)
    {
      energyDifference = MC_Moves::pivotMove(random, system, 0, molecule);
    }
    else if (i % 20 == 10)
    {
      energyDifference = MC_Moves::translationMove(random, system, 0, molecule);
    }
    else
    {
      const std::span<const Atom> all = system.spanOfMoleculeAtoms();
      snapshot.assign(all.begin(), all.end());
      energyDifference = MC_Moves::doubleBridgingMove(random, system, 0, molecule);
      if (energyDifference.has_value())
      {
        ++accepted;
        for (std::size_t m = 0; m != numberOfChains; ++m)
        {
          // a head atom (unit 0 never belongs to a trimer or a tail) stays exactly where it was
          EXPECT_LT((system.spanOfMolecule(0, m)[0].position - snapshot[m * 10].position).length(), 1e-12);
          // a tail atom (the last unit is always a tail) comes from the chain that held it, up to a lattice
          // vector; a tail that crossed the box carries one
          const double3 tail = system.spanOfMolecule(0, m)[9].position;
          for (std::size_t p = 0; p != numberOfChains; ++p)
          {
            const double3 difference = tail - snapshot[p * 10 + 9].position;
            if (p != m && system.simulationBox.applyPeriodicBoundaryConditions(difference).length() < 1e-9 &&
                difference.length() > 1.0)
            {
              ++shifted;
            }
          }
        }
      }
    }
    if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();
  }
  EXPECT_GT(accepted, 100uz);
  EXPECT_GT(shifted, 10uz);

  system.checkMoleculeIds();
  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.externalFieldVDW, recomputed.externalFieldVDW,
              1e-8 * std::max(1.0, std::abs(recomputed.externalFieldVDW)));
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(),
              1e-8 * std::max(1.0, std::abs(recomputed.potentialEnergy())));
}

// A chain whose side groups hold the chiral centres themselves: on every interior backbone atom i a branch atom
// with two different substituents, and the centre [branch, i, first, second] declared, which has neither
// neighbouring backbone atom. The handedness of the centres alternates along the chain ('alternating') or is the
// same on every unit.
std::string branchedSideGroupJson(bool alternating)
{
  constexpr std::size_t backbone = 16;
  constexpr double dx = 1.2916, dy = 0.8387;  // 1.54 A bonds, 114 degree bends
  std::string pseudoAtoms{}, connectivity{}, chiralCenters{};
  for (std::size_t i = 0; i != backbone; ++i)
  {
    pseudoAtoms += std::format("{}[\"CH2\", [{}, {}, 0.0]]", i == 0 ? "" : ", ", dx * static_cast<double>(i),
                               (i % 2 == 1) ? dy : 0.0);
    if (i + 1 != backbone) connectivity += std::format("{}[{}, {}]", i == 0 ? "" : ", ", i, i + 1);
  }
  for (std::size_t i = 1; i + 1 != backbone; ++i)
  {
    const std::size_t branch = backbone + 3 * (i - 1);
    const double x = dx * static_cast<double>(i);
    const double y = ((i % 2 == 1) ? dy : 0.0) + ((i % 2 == 1) ? 1.059 : -1.059);
    // The two substituents at -x and +x of the branch atom. The branch points away from the bend, to +y or -y in
    // turn, so that the same placement on every unit alternates in handedness; interchanging the two on the even
    // units makes it uniform.
    const double side = (alternating || i % 2 == 1) ? 1.0 : -1.0;
    pseudoAtoms += std::format(", [\"CH3\", [{}, {}, 1.118]], [\"CHA\", [{}, {}, 1.918]], [\"CHB\", [{}, {}, 1.918]]",
                               x, y, x + side * 1.3, y, x - side * 1.3, y);
    connectivity += std::format(", [{}, {}], [{}, {}], [{}, {}]", i, branch, branch, branch + 1, branch, branch + 2);
    chiralCenters += std::format("{}[{}, {}, {}, {}]", i == 1 ? "" : ", ", branch, i, branch + 1, branch + 2);
  }
  return std::format(R"({{
  "CriticalTemperature" : 617.7,
  "CriticalPressure" : 2110000.0,
  "AcentricFactor" : 0.492,
  "pseudoAtoms" : [{}],
  "Connectivity" : [{}],
  "ChiralCenters" : [{}],
  "Bonds" : [
    [["CH2", "CH2"], "FIXED", [1.54]],
    [["CH2", "CH3"], "FIXED", [1.54]],
    [["CH3", "CHA"], "HARMONIC", [96500.0, 1.526]],
    [["CH3", "CHB"], "HARMONIC", [96500.0, 1.526]]
  ],
  "Bends" : [
    [["CH2", "CH2", "CH2"], "HARMONIC", [62500.0, 114.0]],
    [["CH2", "CH2", "CH3"], "HARMONIC", [62500.0, 112.0]],
    [["CH2", "CH3", "CHA"], "HARMONIC", [62500.0, 112.0]],
    [["CH2", "CH3", "CHB"], "HARMONIC", [62500.0, 112.0]],
    [["CHA", "CH3", "CHB"], "HARMONIC", [62500.0, 112.0]]
  ],
  "Torsions" : [
    [["CH2", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH3", "CH2", "CH2", "CH2"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH3", "CH2", "CH2", "CH3"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH2", "CH2", "CH3", "CHA"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH2", "CH2", "CH3", "CHB"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]]
  ],
  "VanDerWaals" : "auto"
}}
)",
                     pseudoAtoms, connectivity, chiralCenters);
}

// A chiral centre that lies wholly in a side group (the backbone atom of its unit and side atoms, neither
// neighbouring backbone atom) is carried as a whole by both maps of the side groups: the re-projection through
// the local frames and the copy in place are proper rigid motions of the backbone atom with its side atoms. It
// keeps the handedness of the unit it comes from under either, so it decides nothing between the two, and a pair
// (a, b) whose slots k and a+4+b-k differ in declared handedness can not keep the pattern. Such a centre was
// read as a backbone centre: the pairs with a + b odd of the alternating chain were kept, with the copy in
// place, and every trial on them was refused by the check of the centres.
TEST(MC_DOUBLE_BRIDGING, idr_side_group_centres_do_not_select_the_side_group_map)
{
  const ForceField forceField = makeZeroForceField();

  Component uniform = makeComponent(forceField, "idr-branch-uniform", branchedSideGroupJson(false));
  ASSERT_EQ(uniform.intraMolecularPotentials.chiralCenters.size(), 14uz);
  const std::vector<double> uniformSigns = chiralSigns(uniform, uniform.atoms);
  for (std::size_t i = 1; i < uniformSigns.size(); ++i) EXPECT_EQ(uniformSigns[i], uniformSigns[0]);
  const Component::BridgingTopology& uniformTopology = uniform.bridgingTopology();
  ASSERT_GT(uniformTopology.sitePairs.size(), 0uz);
  std::size_t odd = 0;
  for (std::size_t p = 0; p != uniformTopology.sitePairs.size(); ++p)
  {
    // every slot has the handedness of its image: every pair is kept, and nothing asks for the copy in place
    EXPECT_TRUE(uniformTopology.sitePairReprojectsSideGroups[p]);
    odd += (uniformTopology.sitePairs[p][0] + uniformTopology.sitePairs[p][1]) % 2;
  }
  ASSERT_GT(odd, 0uz);

  Component alternating = makeComponent(forceField, "idr-branch-alternating", branchedSideGroupJson(true));
  const std::vector<double> alternatingSigns = chiralSigns(alternating, alternating.atoms);
  for (std::size_t i = 1; i < alternatingSigns.size(); ++i) EXPECT_EQ(alternatingSigns[i], -alternatingSigns[i - 1]);
  const Component::BridgingTopology& alternatingTopology = alternating.bridgingTopology();
  ASSERT_GT(alternatingTopology.sitePairs.size(), 0uz);
  EXPECT_LT(alternatingTopology.sitePairs.size(), uniformTopology.sitePairs.size());
  for (std::size_t p = 0; p != alternatingTopology.sitePairs.size(); ++p)
  {
    // slot k and its image a+4+b-k have the same handedness exactly when a + b is even
    EXPECT_EQ((alternatingTopology.sitePairs[p][0] + alternatingTopology.sitePairs[p][1]) % 2, 0uz);
    EXPECT_TRUE(alternatingTopology.sitePairReprojectsSideGroups[p]);
  }
}

// The reversed segment of the rebridging runs through its units in the opposite direction. The side groups
// are therefore either re-projected through the local frames (handedness with respect to the chain direction
// kept) or copied in place (handedness inverted); which map takes the declared stereo pattern onto itself is
// a property of the pair (a, b). With the alternating pattern of the isotactic zigzag, a slot k and its source
// a+4+b-k have the same declared handedness exactly when a + b is even.
TEST(MC_DOUBLE_BRIDGING, idr_side_group_map_follows_the_declared_stereo_pattern)
{
  const ForceField forceField = makeZeroForceField();
  std::vector<std::size_t> allInterior(14);
  std::iota(allInterior.begin(), allInterior.end(), 1uz);
  Component chain = makeComponent(forceField, "idr-pp-topology", polypropyleneJson("FIXED", "HARMONIC", allInterior));
  ASSERT_EQ(chain.intraMolecularPotentials.chiralCenters.size(), 14uz);

  // the reference geometry alternates in handedness along the chain
  const std::vector<double> reference = chiralSigns(chain, chain.atoms);
  for (std::size_t i = 1; i < reference.size(); ++i) EXPECT_EQ(reference[i], -reference[i - 1]);
  EXPECT_TRUE(chain.intraMolecularPotentials.preservesChiralCenters(chain.atoms));

  const Component::BridgingTopology& topology = chain.bridgingTopology();
  ASSERT_EQ(topology.units.size(), 16uz);
  ASSERT_EQ(topology.sitePairs.size(), topology.sitePairReprojectsSideGroups.size());
  ASSERT_GT(topology.sitePairs.size(), 0uz);
  std::size_t reprojected = 0, inPlace = 0;
  for (std::size_t p = 0; p != topology.sitePairs.size(); ++p)
  {
    const bool even = (topology.sitePairs[p][0] + topology.sitePairs[p][1]) % 2 == 0;
    EXPECT_EQ(topology.sitePairReprojectsSideGroups[p], even);
    (even ? reprojected : inPlace) += 1;
  }
  EXPECT_GT(reprojected, 0uz);
  EXPECT_GT(inPlace, 0uz);

  // a chain without declared centres re-projects on every pair
  Component achiral = makeComponent(forceField, "idr-pp-achiral", chainJson(16, "0.0, 0.0, 0.0, 0.0"));
  for (bool flag : achiral.bridgingTopology().sitePairReprojectsSideGroups) EXPECT_TRUE(flag);

  // the predicate: mirroring one side group through the plane of its backbone atom and its two backbone
  // neighbours (the component re-orients its reference atoms) inverts its centre
  std::vector<Atom> mirrored = chain.atoms;
  {
    const double3 c = mirrored[7].position;
    const double3 normal = double3::cross(mirrored[6].position - c, mirrored[8].position - c).normalized();
    const double3 side = mirrored[15 + 7].position - c;
    mirrored[15 + 7].position = c + side - 2.0 * double3::dot(side, normal) * normal;
  }
  EXPECT_FALSE(chain.intraMolecularPotentials.preservesChiralCenters(mirrored));
}

// A backbone A A A A A C B B B C A A A A A (a zigzag) with a methyl on the two C beads: the segment of the pair
// (1, 9) runs C B B B C, a palindrome, so the pair is congruent, and the two C beads have neighbours of different
// types. The side bend to the B neighbour is FIXED, the one to the A neighbour harmonic. 'backboneBends' is the
// type of every backbone bend; 'declareCentres' declares a chiral centre on both C beads (the zigzag puts them
// in the pattern that asks the pair (1, 9) to re-project).
std::string heteropolymerJson(std::string_view backboneBends, bool declareCentres)
{
  constexpr std::array<std::string_view, 15> types{"A", "A", "A", "A", "A", "C", "B", "B",
                                                   "B", "C", "A", "A", "A", "A", "A"};
  constexpr double dx = 1.2916, dy = 0.8387;  // 1.54 A bonds, 114 degree bends
  std::string pseudoAtoms{}, connectivity{};
  for (std::size_t i = 0; i != types.size(); ++i)
  {
    pseudoAtoms += std::format("{}[\"{}\", [{}, {}, 0.0]]", i == 0 ? "" : ", ", types[i], dx * static_cast<double>(i),
                               (i % 2 == 1) ? dy : 0.0);
    if (i + 1 != types.size()) connectivity += std::format("{}[{}, {}]", i == 0 ? "" : ", ", i, i + 1);
  }
  std::string centres{};
  for (std::size_t p = 0; p != 2; ++p)
  {
    const std::size_t i = (p == 0) ? 5 : 9;
    const double y = ((i % 2 == 1) ? dy : 0.0) + ((i % 2 == 1) ? 1.059 : -1.059);
    pseudoAtoms += std::format(", [\"CH3\", [{}, {}, 1.118]]", dx * static_cast<double>(i), y);
    connectivity += std::format(", [{}, {}]", i, 15 + p);
    centres += std::format("{}[{}, {}, {}, {}]", p == 0 ? "" : ", ", i, i - 1, i + 1, 15 + p);
  }
  const std::string backbone = backboneBends == "FIXED" ? "\"FIXED\", [114.0]" : "\"HARMONIC\", [62500.0, 114.0]";
  return std::format(R"({{
  "CriticalTemperature" : 617.7,
  "CriticalPressure" : 2110000.0,
  "AcentricFactor" : 0.492,
  "pseudoAtoms" : [{}],
  "Connectivity" : [{}],
  "ChiralCenters" : [{}],
  "Bonds" : [
    [["A", "A"], "FIXED", [1.54]], [["A", "C"], "FIXED", [1.54]], [["C", "B"], "FIXED", [1.54]],
    [["B", "B"], "FIXED", [1.54]], [["C", "CH3"], "FIXED", [1.54]]
  ],
  "Bends" : [
    [["A", "A", "A"], {}], [["A", "A", "C"], {}], [["A", "C", "B"], {}], [["C", "B", "B"], {}], [["B", "B", "B"], {}],
    [["A", "C", "CH3"], "HARMONIC", [62500.0, 112.0]],
    [["B", "C", "CH3"], "FIXED", [112.0]]
  ],
  "Torsions" : [
    [["A", "A", "A", "A"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]], [["A", "A", "A", "C"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["A", "A", "C", "B"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]], [["A", "C", "B", "B"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["C", "B", "B", "B"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]], [["CH3", "C", "A", "A"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]],
    [["CH3", "C", "B", "B"], "TRAPPE", [0.0, 0.0, 0.0, 0.0]]
  ],
  "VanDerWaals" : "auto"
}}
)",
                     pseudoAtoms, connectivity, declareCentres ? centres : std::string{}, backbone, backbone, backbone,
                     backbone, backbone);
}

ForceField makeHeteropolymerForceField()
{
  return ForceField({{"A", false, 14.03, 0.0, 0.0, 6, false},
                     {"B", false, 14.03, 0.0, 0.0, 6, false},
                     {"C", false, 13.02, 0.0, 0.0, 6, false},
                     {"CH3", false, 15.04, 0.0, 0.0, 6, false}},
                    {{0.0, 3.95}, {0.0, 3.95}, {0.0, 4.68}, {0.0, 3.75}}, ForceField::MixingRule::Lorentz_Berthelot,
                    12.0, 12.0, 12.0, true, false, false);
}

// The reversed segment of the rebridging gives every slot the positions of its mirror unit, and no energy holds a
// rigid body to its reference geometry: a pair is proposed only when the rigid bodies of its segment lie inside
// one unit each and map onto congruent rigid bodies. (The sites alone do not tell: a body inside the segment is
// cut by neither trimer.)
TEST(MC_DOUBLE_BRIDGING, idr_is_not_proposed_where_the_reversal_would_deform_a_rigid_body)
{
  auto withRigidBodies = [](std::string json, std::string_view bodies)
  {
    const std::string_view anchor = "\"VanDerWaals\" : \"auto\"";
    const std::size_t at = json.find(anchor);
    EXPECT_NE(at, std::string::npos);
    json.insert(at, std::format("\"RigidBodies\" : {},\n  ", bodies));
    return json;
  };
  auto hasPair = [](const Component::BridgingTopology& topology, std::array<std::size_t, 2> pair)
  { return std::ranges::find(topology.sitePairs, pair) != topology.sitePairs.end(); };

  {
    // a rigid body over the backbone beads 6, 7, 8 of a chain of 22 with harmonic bends: the sites whose trimer
    // would cut it are gone, and of the pairs of the others those with the body inside the segment
    const ForceField forceField = makeZeroForceField();
    std::string json = chainJson(22, "0.0, 0.0, 0.0, 0.0");
    const std::string_view fixedBend = "\"FIXED\", [114.0]";
    const std::size_t at = json.find(fixedBend);
    ASSERT_NE(at, std::string::npos);
    json.replace(at, fixedBend.size(), "\"HARMONIC\", [62500.0, 114.0]");
    const Component chain = makeComponent(forceField, "idr-rigid-backbone", withRigidBodies(json, "[[6, 7, 8]]"));
    const Component::BridgingTopology& topology = chain.bridgingTopology();
    EXPECT_EQ(topology.sites, (std::vector<std::size_t>{1, 2, 8, 9, 10, 11, 12, 13, 14, 15, 16}));
    EXPECT_EQ(topology.sitePairs.size(), 10uz);
    for (const std::array<std::size_t, 2>& pair : topology.sitePairs) EXPECT_GE(pair[0], 8uz);
  }
  {
    // the methyls on the two C beads of the palindrome C B B B C are mirror images of each other in the pair
    // (1, 9): rigid on one of them only, the reversal would put a flexible methyl in the place of a rigid one
    const ForceField forceField = makeHeteropolymerForceField();
    const std::string json = heteropolymerJson("HARMONIC", false);
    const Component flexible = makeComponent(forceField, "idr-rigid-none", json);
    EXPECT_TRUE(hasPair(flexible.bridgingTopology(), {1, 9}));
    const Component one = makeComponent(forceField, "idr-rigid-one", withRigidBodies(json, "[[5, 15]]"));
    EXPECT_FALSE(hasPair(one.bridgingTopology(), {1, 9}));
    const Component both = makeComponent(forceField, "idr-rigid-both", withRigidBodies(json, "[[5, 15], [9, 16]]"));
    EXPECT_TRUE(hasPair(both.bridgingTopology(), {1, 9}));
  }
}

// At the boundary slot a + 4 the re-projected side group arrives from unit b, and its angle to a + 5 becomes that of
// its source to b + 1, which no site with a FIXED bend there has: a FIXED bend to a + 5 is broken. The pair (1, 9)
// copies its side groups in place when nothing asks for the re-projection, and is dropped when its declared centres
// do.
//
// FIXED backbone bends settle the slot a + 4 and not the other boundary slot, b, whose side group arrives from
// unit a + 4. Its frame is built on b - 1 and its source's on a + 3, so its angle to b - 1 becomes what the
// source's was to a + 3: here the HARMONIC bend A-C-CH3 at unit 5, put in the place of the FIXED bend B-C-CH3 at
// unit 9. The pair is dropped there too when its centres ask for the re-projection.
TEST(MC_DOUBLE_BRIDGING, idr_reprojection_that_would_break_a_fixed_side_bend_is_not_proposed)
{
  const ForceField forceField = makeHeteropolymerForceField();
  const std::array<std::size_t, 2> pair{1, 9};
  auto reprojectionOf = [&](const Component::BridgingTopology& topology) -> std::optional<bool>
  {
    for (std::size_t p = 0; p != topology.sitePairs.size(); ++p)
    {
      if (topology.sitePairs[p] == pair) return topology.sitePairReprojectsSideGroups[p];
    }
    return std::nullopt;
  };

  const Component undecided = makeComponent(forceField, "idr-hetero-undecided", heteropolymerJson("HARMONIC", false));
  EXPECT_EQ(reprojectionOf(undecided.bridgingTopology()), std::optional<bool>(false));

  const Component decided = makeComponent(forceField, "idr-hetero-decided", heteropolymerJson("HARMONIC", true));
  ASSERT_EQ(decided.intraMolecularPotentials.chiralCenters.size(), 2uz);
  EXPECT_EQ(reprojectionOf(decided.bridgingTopology()), std::nullopt);

  const Component holonomic = makeComponent(forceField, "idr-hetero-holonomic", heteropolymerJson("FIXED", true));
  EXPECT_EQ(reprojectionOf(holonomic.bridgingTopology()), std::nullopt);

  const Component holonomicUndecided =
      makeComponent(forceField, "idr-hetero-holonomic-undecided", heteropolymerJson("FIXED", false));
  EXPECT_EQ(reprojectionOf(holonomicUndecided.bridgingTopology()), std::optional<bool>(false));

  // With FIXED backbone bends, and the side bend to the B neighbour FIXED at unit 5 only: the far slot has no bend to
  // break, and the near one takes the angle of the HARMONIC bend A-C-CH3 of unit 9 for its FIXED one. The FIXED
  // backbone bends of one value made it pass. (The copy in place would put the HARMONIC bend B-C-CH3 of unit 9 there.)
  for (const bool declareCentres : {false, true})
  {
    Component oneSided =
        makeComponent(forceField, "idr-hetero-one-sided", heteropolymerJson("FIXED", declareCentres));
    std::size_t softened = 0;
    for (BendPotential& bend : oneSided.intraMolecularPotentials.bends)
    {
      const std::array<std::size_t, 3>& ids = bend.identifiers;
      if (ids != std::array<std::size_t, 3>{8, 9, 16} && ids != std::array<std::size_t, 3>{16, 9, 8}) continue;
      ASSERT_EQ(bend.type, BendType::Fixed);
      bend = BendPotential(ids, BendType::Harmonic, {62500.0, 112.0});
      ++softened;
    }
    ASSERT_EQ(softened, 1uz);
    oneSided.bridgingTopologyCache.reset();
    EXPECT_EQ(reprojectionOf(oneSided.bridgingTopology()), std::nullopt) << declareCentres;
  }
}

// Rebridging of chains with side groups and declared chiral centres in a Lennard-Jones melt: every accepted
// move keeps the declared handedness of every centre (with the segment side groups copied in place on every
// pair, as before, every unit of a re-projected segment would be inverted), the move stays productive, and the
// re-projected side groups are part of the energy bookkeeping (they leave their old positions, so their
// interactions with the other chains change). The side groups sit on interior units of the segment only, so
// that pairs whose four closure anchors carry no side group exist: at an anchor the side group stays while its
// neighbour a3 or a5 moves, which with alkane-stiff side bends rejects nearly every closure (a pre-existing
// property of the move, shared with the concerted rotation). Side groups on units 6, 7, 8 give the pair
// (1, 9) with a + b even (re-projection: 6 <-> 8 and 7 <-> 7 have the same declared handedness); side groups
// on 6, 7 give the pair (1, 8) with a + b odd (in-place copy: 6 <-> 7 have opposite handedness).
TEST(MC_DOUBLE_BRIDGING, idr_keeps_declared_chiral_centres_and_books_the_moved_side_groups)
{
  const ForceField forceField({{"CH2", false, 14.03, 0.0, 0.0, 6, false}, {"CH3", false, 15.04, 0.0, 0.0, 6, false}},
                              {{40.0, 2.5}, {40.0, 2.5}}, ForceField::MixingRule::Lorentz_Berthelot, 6.0, 6.0, 6.0,
                              true, false, false);
  struct Variant
  {
    std::vector<std::size_t> sideUnits;
    std::array<std::size_t, 2> pair;
    bool reprojects;
  };
  for (const Variant& variant : {Variant{{6, 7, 8}, {1, 9}, true}, Variant{{6, 7}, {1, 8}, false}})
  {
    Component chain = makeComponent(forceField, std::format("idr-pp-melt-{}", variant.sideUnits.size()),
                                    polypropyleneJson("FIXED", "HARMONIC", variant.sideUnits));
    const std::vector<double> reference = chiralSigns(chain, chain.atoms);
    const Component::BridgingTopology& topology = chain.bridgingTopology();
    const auto found = std::ranges::find(topology.sitePairs, variant.pair);
    ASSERT_NE(found, topology.sitePairs.end());
    EXPECT_EQ(topology.sitePairReprojectsSideGroups[static_cast<std::size_t>(found - topology.sitePairs.begin())],
              variant.reprojects);

    constexpr std::size_t numberOfChains = 6;
    System system = System(forceField, SimulationBox(26.0, 26.0, 26.0), false, 600.0, 1e4, 1.0, {}, {chain}, {},
                           {numberOfChains}, 5);
    system.runningEnergies = system.computeTotalEnergies();
    system.components[0].pivotRandomizationFraction = 0.5;
    for (std::size_t m = 0; m != numberOfChains; ++m)
    {
      EXPECT_EQ(chiralSigns(system.components[0], system.spanOfMolecule(0, m)), reference) << "chain " << m;
    }

    RandomNumber random(4711);
    std::size_t acceptedRebridging = 0;
    for (std::size_t i = 0; i != 60000; ++i)
    {
      const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
      std::optional<RunningEnergy> energyDifference;
      switch (i % 4)
      {
        case 0:
          energyDifference = MC_Moves::pivotMove(random, system, 0, molecule);
          break;
        case 1:
          energyDifference = MC_Moves::translationMove(random, system, 0, molecule);
          break;
        default:
          energyDifference = MC_Moves::intramolecularDoubleRebridgingMove(random, system, 0, molecule);
          if (energyDifference.has_value())
          {
            ++acceptedRebridging;
            EXPECT_EQ(chiralSigns(system.components[0], system.spanOfMolecule(0, molecule)), reference) << "move " << i;
          }
          break;
      }
      if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();
    }
    EXPECT_GT(acceptedRebridging, 10uz) << "side units " << variant.sideUnits.size();

    system.checkMoleculeIds();
    const RunningEnergy running = system.runningEnergies;
    const RunningEnergy recomputed = system.computeTotalEnergies();
    const double toKelvin = Units::EnergyToKelvin;
    EXPECT_NEAR(running.moleculeMoleculeVDW * toKelvin, recomputed.moleculeMoleculeVDW * toKelvin, 1e-4);
    EXPECT_NEAR(running.intraVDW * toKelvin, recomputed.intraVDW * toKelvin, 1e-4);
    EXPECT_NEAR(running.bend * toKelvin, recomputed.bend * toKelvin, 1e-4);
    EXPECT_NEAR(running.potentialEnergy() * toKelvin, recomputed.potentialEnergy() * toKelvin, 1e-4);
  }
}

// The declared chiral centres are a hard constraint for the moves that change the internal geometry without
// CBMC. Harmonic bonds and bends at a high temperature let the bead displacement, the bead flip (a full
// randomization of the side-atom direction inverts a centre half of the time), the crankshaft and the
// concerted rotation propose inverted centres frequently; none may be accepted.
TEST(MC_DOUBLE_BRIDGING, local_moves_reject_inverted_declared_chiral_centres)
{
  const ForceField forceField = makeZeroForceField();
  std::vector<std::size_t> allInterior(14);
  std::iota(allInterior.begin(), allInterior.end(), 1uz);
  Component chain = makeComponent(forceField, "pp-local-moves", polypropyleneJson("HARMONIC", "HARMONIC", allInterior));
  const std::vector<double> reference = chiralSigns(chain, chain.atoms);
  ASSERT_FALSE(chain.displaceableBeads().empty());
  ASSERT_FALSE(chain.flipBeads().empty());
  ASSERT_FALSE(chain.concertedRotationWindows().empty());

  System system =
      System(forceField, SimulationBox(100.0, 100.0, 100.0), false, 3000.0, 1e4, 1.0, {}, {chain}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.components[0].pivotRandomizationFraction = 1.0;
  const std::span<const Atom> atoms = system.spanOfMolecule(0, 0);

  RandomNumber random(99);
  std::array<std::size_t, 4> accepted{};
  for (std::size_t i = 0; i != 20000; ++i)
  {
    std::optional<RunningEnergy> energyDifference;
    switch (i % 4)
    {
      case 0:
        energyDifference = MC_Moves::beadDisplacementMove(random, system, 0, 0);
        break;
      case 1:
        energyDifference = MC_Moves::beadFlipMove(random, system, 0, 0);
        break;
      case 2:
        energyDifference = MC_Moves::crankshaftMove(random, system, 0, 0);
        break;
      default:
        energyDifference = MC_Moves::concertedRotationMove(random, system, 0, 0);
        break;
    }
    if (energyDifference.has_value())
    {
      ++accepted[i % 4];
      system.runningEnergies += energyDifference.value();
      ASSERT_EQ(chiralSigns(system.components[0], atoms), reference) << "move " << i % 4 << " at step " << i;
    }
  }
  for (std::size_t move = 0; move != 4; ++move) EXPECT_GT(accepted[move], 0uz) << "move " << move;

  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(),
              1e-6 * std::max(1.0, std::abs(recomputed.potentialEnergy())));
}

// The partner's tail is joined through the lattice vector of the minimum image of the two anchors, and the reverse
// move finds that vector again only while a single image of a partner is within reach. In a box narrower than twice
// the bridge distance it could take another image, and the selection probabilities of the move and its reverse
// were not those of one pair: the move is not made there. (It was, and its bridges were accepted.)
TEST(MC_DOUBLE_BRIDGING, a_double_bridge_is_not_made_in_a_box_narrower_than_twice_its_reach)
{
  const ForceField forceField = makeZeroForceField();
  Component decane = makeComponent(forceField, "db-decane-narrow", chainJson(10, "0.0, 0.0, 0.0, 0.0"));
  const double reach = decane.bridgingTopology().maximumBridgeDistance;
  ASSERT_GT(reach, 3.0);

  constexpr std::size_t numberOfChains = 6;
  for (const bool narrow : {true, false})
  {
    const double width = narrow ? 1.9 * reach : 14.0;
    System system = System(forceField, SimulationBox(width, width, width), false, 300.0, 1e4, 1.0, {}, {decane}, {},
                           {numberOfChains}, 5);
    system.runningEnergies = system.computeTotalEnergies();
    system.components[0].pivotRandomizationFraction = 1.0;

    RandomNumber random(4711);
    std::size_t accepted = 0;
    for (std::size_t i = 0; i != 20000; ++i)
    {
      const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfChains));
      std::optional<RunningEnergy> energyDifference;
      if (i % 20 == 0) energyDifference = MC_Moves::pivotMove(random, system, 0, molecule);
      else if (i % 20 == 10) energyDifference = MC_Moves::translationMove(random, system, 0, molecule);
      else
      {
        energyDifference = MC_Moves::doubleBridgingMove(random, system, 0, molecule);
        if (energyDifference.has_value()) ++accepted;
      }
      if (energyDifference.has_value()) system.runningEnergies += energyDifference.value();
    }
    if (narrow) EXPECT_EQ(accepted, 0uz);
    else EXPECT_GT(accepted, 0uz);
  }
}
