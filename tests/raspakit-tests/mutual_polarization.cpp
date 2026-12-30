#include <gtest/gtest.h>

import std;
import int3;
import double3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import component;
import system;
import simulationbox;
import running_energy;
import energy_status;
import integrators;
import interactions_mutual_polarization;
import interactions_polarization_operator;
import input_reader;
import mc_moves_move_types;
import mc_moves_volume;
import mc_moves_probabilities;
import mc_cell_list;
import double3x3;
import connectivity_table;
import intra_molecular_potentials;
import finite_value;

namespace
{
using P = ForceFieldSettings::Polarization;
namespace Pol = Interactions::Polarization;

ForceField mutualField()
{
  ForceField ff({{"Na+", false, 22.99, 1.0, 1.5, 11, false}, {"Cl-", false, 35.45, -1.0, 3.0, 17, false}},
                {{15.0966, 2.65755}, {142.562, 3.51932}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                true, false, true);
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = {9, 9, 9};
  ff.settings.polarization = {P::Model::Mutual, P::Damping::Thole, 0.39, 1.e-12, 100};
  return ff;
}

System ions(double size = 26.0)
{
  auto ff = mutualField();
  const auto na = Component::makeIon(ff, 0, "Na+", 0, 1.0);
  const auto cl = Component::makeIon(ff, 1, "Cl-", 1, -1.0);
  const std::vector<std::vector<double3>> positions{{{5, 5, 5}}, {{8.5, 6, 5.2}}};
  return System(ff, SimulationBox(size, size, size), false, 300.0, 1e5, 1.0, {}, {na, cl}, positions, {0, 0}, 5);
}
}  // namespace

TEST(MutualPolarization, DenseReference)
{
  auto s = ions();
  auto& ff = s.forceField;
  // Zero reciprocal modes and a vanishing splitting parameter reduce the
  // free-space dimer to three independent, analytically invertible 2x2 blocks.
  ff.numberOfWaveVectors = {0, 0, 0};
  ff.EwaldAlpha = 1.e-10;
  auto atoms = s.spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size(), 2uz);
  const double r = 1.7;
  atoms[1].position = atoms[0].position + double3(r, 0, 0);
  const std::array field{double3(2, 1, -3), double3(-1, 0, 4)};
  const double c = Units::CoulombicConversionFactor;
  for (auto damping : {P::Damping::None, P::Damping::Thole})
  {
    ff.settings.polarization.damping = damping;
    const auto solution = Pol::solve(ff, s.simulationBox, atoms, field);
    EXPECT_LE(solution.relativeResidual, 1.e-12);
    EXPECT_GT(solution.iterations, 1uz);
    const double v = r * r * r;
    const double t = 0.39 * v / std::sqrt(1.5 * 3.0);
    const double decay = damping == P::Damping::None ? 0.0 : std::exp(-t);
    for (std::size_t k = 0; k < 3; ++k)
    {
      const double a = 1.0 / 1.5, b = 1.0 / 3.0;
      const double off = (1.0 - decay - (k == 0 ? 3.0 * (1.0 - (1.0 + t) * decay) : 0.0)) / v;
      const double det = a * b - off * off;
      EXPECT_NEAR(c * solution.moments[0][k], (b * field[0][k] - off * field[1][k]) / det, 1.e-10);
      EXPECT_NEAR(c * solution.moments[1][k], (a * field[1][k] - off * field[0][k]) / det, 1.e-10);
    }
  }
  ff.settings.polarization.maximumIterations = 1;
  EXPECT_THROW(Pol::solve(ff, s.simulationBox, atoms, field), std::runtime_error);
  ff.settings.polarization.damping = P::Damping::None;
  atoms[1].position = atoms[0].position + double3(0.5, 0, 0);
  const std::array unstable{double3(1, 0, 0), double3(1, 0, 0)};
  EXPECT_THROW(Pol::solve(ff, s.simulationBox, atoms, unstable), std::runtime_error);
  for (auto& atom : atoms) atom.scalingCoulomb = 0.0;
  EXPECT_EQ(Pol::solve(ff, s.simulationBox, atoms, field).energy, 0.0);
}

TEST(MutualPolarization, PermanentChargeFieldAndPointSourceLimit)
{
  auto s = ions();
  auto& ff = s.forceField;
  // Use analytic factors for the undamped reference as well.
  ff.useEwaldRealSpaceTable = false;
  ff.updateEwaldRealSpaceTable();
  const auto atoms = s.spanOfMoleculeAtoms();
  const double3 r = atoms[0].position - atoms[1].position;
  const double distance = r.length();
  for (const double source : {3.0, 0.0})
  {
    ff.pseudoAtoms[1].polarizability = source;
    ff.settings.polarization.damping = P::Damping::Thole;
    s.computeTotalElectricField();
    const auto bare = s.spanOfMoleculeElectricField()[0];
    const auto energy = s.computeTotalEnergies();
    ff.settings.polarization.damping = P::Damping::TholeFull;
    const auto damped = s.computeTotalEnergies();
    const double volume = source > 0.0 ? std::sqrt(1.5 * source) : 1.5;
    const double cube = distance * distance * distance;
    const auto correction = (Units::CoulombicConversionFactor * std::exp(-0.39 * cube / volume) / cube) * r;
    EXPECT_NEAR((s.spanOfMoleculeElectricField()[0] - bare - correction).length(), 0.0, 1.e-8);
    EXPECT_GT(damped.polarization, energy.polarization);
    EXPECT_NEAR(damped.potentialEnergy() - damped.polarization, energy.potentialEnergy() - energy.polarization, 1.e-9);
  }
}

TEST(MutualPolarization, AutomaticEwaldControlsBothDipoleTails)
{
  auto ff = mutualField();
  ff.automaticEwald = true;
  ff.computePolarization = false;
  ff.settings.polarization.model = P::Model::Direct;
  const SimulationBox box(29.0, 31.0, 34.0, 1.22, 1.37, 1.44);
  ff.initializeEwaldParameters(box);
  const auto chargeAlpha = ff.EwaldAlpha;
  const auto chargeKK = ff.reciprocalCutOffSquared;
  ff.computePolarization = true;
  ff.useEwaldGuestPolarization = false;
  ff.initializeEwaldParameters(box);
  EXPECT_EQ(ff.EwaldAlpha, chargeAlpha);
  EXPECT_EQ(ff.reciprocalCutOffSquared, chargeKK);
  ff.useEwaldGuestPolarization = true;
  for (bool bonds : {false, true})
  {
    ff.computePolarization = !bonds;
    ff.hasPermanentDipoles = bonds;
    ff.initializeEwaldParameters(box);
    EXPECT_GT(ff.EwaldAlpha, chargeAlpha);
    EXPECT_GT(ff.reciprocalCutOffSquared, chargeKK);
    const double x = ff.EwaldAlpha * ff.cutOffCoulomb;
    const double t = ff.reciprocalCutOffSquared / (4.0 * ff.EwaldAlpha * ff.EwaldAlpha);
    const double real = std::erfc(x) + std::exp(-x * x) * x * std::numbers::inv_sqrtpi *
                       (2.0 + 4.0 / 3.0 * x * x * (1.0 + x * x));
    EXPECT_LE(real, ff.EwaldPrecision * (1.0 + 1.e-12));
    EXPECT_LE((1.0 + t) * std::exp(-t), ff.EwaldPrecision * (1.0 + 1.e-12));
  }
  ff.cutOffCoulombAutomatic = true;
  ff.initializeAutomaticCutOff(box);
  const auto alpha = ff.EwaldAlpha;
  const auto kk = ff.reciprocalCutOffSquared;
  ff.initializeEwaldParameters(box);
  EXPECT_EQ(ff.EwaldAlpha, alpha);
  EXPECT_EQ(ff.reciprocalCutOffSquared, kk);
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.28;
  ff.initializeAutomaticCutOff(box);
  ff.initializeEwaldParameters(box);
  EXPECT_EQ(ff.EwaldAlpha, 0.28);
  EXPECT_EQ(ff.reciprocalCutOffSquared, kk);
}

TEST(MutualPolarization, EwaldSplitting)
{
  auto s = ions();
  auto& ff = s.forceField;
  ff.numberOfWaveVectors = {18, 18, 18};
  ff.reciprocalCutOffSquared = 100.0;
  ff.reciprocalIntegerCutOffSquared = 3 * 18 * 18;
  ff.EwaldAlpha = 0.28;
  s.precomputeTotalGradients();
  const auto energy = s.runningEnergies.polarization;
  const auto gradient = s.spanOfMoleculeDynamics()[0].gradient;
  EXPECT_LT(energy, 0.0);
  ff.EwaldAlpha = 0.38;
  s.precomputeTotalGradients();
  EXPECT_NEAR(energy, s.runningEnergies.polarization, 1.e-7);
  EXPECT_NEAR((gradient - s.spanOfMoleculeDynamics()[0].gradient).length(), 0.0, 1.e-6);
}

TEST(MutualPolarization, AutomaticFullTholeMatchesTightEwald)
{
  auto s = ions();
  auto& ff = s.forceField;
  ff.settings.polarization.damping = P::Damping::TholeFull;
  ff.settings.polarization.thole = 0.06;
  ff.automaticEwald = true;
  ff.EwaldPrecision = 1.e-6;
  ff.initializeEwaldParameters(s.simulationBox);
  s.precomputeTotalGradients();
  const auto energy = s.runningEnergies.polarization;
  const auto gradient = s.spanOfMoleculeDynamics()[0].gradient;
  ff.EwaldPrecision = 1.e-10;
  ff.initializeEwaldParameters(s.simulationBox);
  s.precomputeTotalGradients();
  ASSERT_LT(energy, 0.0);
  EXPECT_NEAR(energy, s.runningEnergies.polarization, 1.e-6 * std::abs(energy));
  EXPECT_LT((gradient - s.spanOfMoleculeDynamics()[0].gradient).length(), 1.e-6 * gradient.length());
}

TEST(MutualPolarization, NVE)
{
  auto s = ions();
  s.precomputeTotalGradients();
  const auto initial = s.runningEnergies.potentialEnergy();
  const auto start = s.spanOfMoleculeAtoms()[0].position;
  double drift{};
  for (std::size_t step = 0; step < 100; ++step)
  {
    const auto e = Integrators::velocityVerlet(
        s.moleculeData, s.spanOfMoleculeAtoms(), s.spanOfMoleculeDynamics(), s.components, 1.e-4, s.thermostat,
        s.spanOfFrameworkAtoms(), s.forceField, s.simulationBox, s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.trialEik,
        s.fixedFrameworkStoredEik, s.interpolationGrids, s.numberOfMoleculesPerComponent, s.framework,
        s.spanOfFrameworkDynamics());
    drift = std::max(drift, std::abs(e.conservedEnergy() - initial));
    if (step % 10 == 0)
      EXPECT_NEAR(e.polarization, s.computeMolecularPressure(false).first.polarizationEnergy.energy, 1.e-7);
  }
  EXPECT_GT((s.spanOfMoleculeAtoms()[0].position - start).length(), 1.e-5);
  EXPECT_LT(drift / std::abs(initial), 1.e-6);
}

TEST(MutualPolarization, DriverValidation)
{
  using D = InputReader::SimulationType;
  auto s = ions();
  EXPECT_NO_THROW(InputReader::validateElectrostatics(s, D::EnergyEvaluation));
  EXPECT_NO_THROW(InputReader::validateElectrostatics(s, D::MolecularDynamics));
  EXPECT_NO_THROW(InputReader::validateElectrostatics(s, D::MolecularDynamicsSpatialDecomposition));
  auto& moves = s.components.front().mc_moves_probabilities;
  moves.setProbability(Move::Types::SwapCBMC, 1.0);
  EXPECT_NO_THROW(InputReader::validateElectrostatics(s, D::MonteCarlo));
  moves.setProbability(Move::Types::TranslationSmartMC, 1.0);
  EXPECT_THROW(InputReader::validateElectrostatics(s, D::MonteCarlo), std::runtime_error);
  moves.setProbability(Move::Types::TranslationSmartMC, 0.0);
  for (auto driver : {D::MonteCarloTransitionMatrix, D::Minimization, D::DynamicallyCorrectedTST})
    EXPECT_THROW(InputReader::validateElectrostatics(s, driver), std::runtime_error);
  auto& ff = s.forceField;
  ff.settings.polarization.thole = 0.0;
  EXPECT_THROW(ff.validatePolarization(), std::runtime_error);
  ff.settings.polarization.damping = P::Damping::None;
  ff.useEwaldGuestPolarization = false;
  EXPECT_THROW(ff.validatePolarization(), std::runtime_error);
}

TEST(MutualPolarization, OverlapPrecedesSolveAndRefreshPropagatesFailure)
{
  auto s = ions(60.0);
  s.runningEnergies = s.computeTotalEnergies();
  s.forceField.settings.polarization.maximumIterations = 1;
  EXPECT_THROW(s.refreshStoredEwaldStructureFactors(), std::runtime_error);
  // The compressed configuration should be rejected before the same
  // one-iteration budget can trigger an exception in the trial solve.
  s.forceField.energyOverlapCriteria = 1.e4;
  const auto saved = MC_Moves::saveVolumeState(s);
  EXPECT_FALSE(MC_Moves::applyTrialVolume(s, SimulationBox(24, 24, 24)).has_value());
  MC_Moves::restoreVolumeState(s, saved);
  s.forceField.settings.polarization.maximumIterations = 100;
  EXPECT_NEAR(s.computeTotalEnergies().polarization, s.runningEnergies.polarization, 1.e-10);
}

TEST(MutualPolarization, PrimaryExclusionMustNotHideAPeriodicImage)
{
  auto s = ions();
  auto atoms = s.spanOfMoleculeAtoms();
  atoms[1].componentId = atoms[0].componentId;
  atoms[1].moleculeId = atoms[0].moleculeId;
  Pol::Operator op;
  atoms[1].position = atoms[0].position + double3(13.5, 0, 0);
  EXPECT_NO_THROW(op.prepare(s.forceField, s.simulationBox, atoms));
  atoms[1].position.x += 1.0;
  EXPECT_THROW(op.prepare(s.forceField, s.simulationBox, atoms), std::runtime_error);
  s.forceField.pseudoAtoms[atoms[1].type].polarizability = 0.0;
  EXPECT_THROW(op.prepare(s.forceField, s.simulationBox, atoms), std::runtime_error);
  atoms[1].moleculeId = 1;
  EXPECT_NO_THROW(op.prepare(s.forceField, s.simulationBox, atoms));
}

TEST(MutualPolarization, SparseSitesAndPeriodicCellList)
{
  auto s = ions();
  auto& ff = s.forceField;
  ff.numberOfWaveVectors = {3, 4, 5};
  const SimulationBox box(45.0, 46.0, 47.0, 1.36, 1.48, 1.61);
  std::vector<Atom> atoms;
  std::vector<double3> x, y;
  for (std::size_t i = 0; i < 216; ++i)
  {
    auto& a = atoms.emplace_back(s.spanOfMoleculeAtoms()[i % 2]);
    a.moleculeId = static_cast<std::uint32_t>(i);
    a.position = box.cell * double3(static_cast<double>(i % 6) / 6, static_cast<double>(i / 6 % 6) / 6,
                                    static_cast<double>(i / 36) / 6);
    if (i % 4 == 0) a.scalingCoulomb = 0.0;
    x.emplace_back(1.0, std::sin(static_cast<double>(i)), -1.0);
    y.emplace_back(std::cos(static_cast<double>(i)), 0.75, 0.5);
  }
  Pol::Operator op;
  op.prepare(ff, box, atoms);
  ASSERT_TRUE(op.cells.enabled);
  std::size_t count{};
  for (auto i : op.active)
    for (auto j : op.active)
      if (i < j &&
          box.applyPeriodicBoundaryConditions(atoms[i].position - atoms[j].position).length() < ff.cutOffCoulomb)
        ++count;
  EXPECT_EQ(op.pairs.size(), count);
  auto ax = y, ay = x;
  op.apply(x, ax);
  op.apply(y, ay);
  double lhs{}, rhs{};
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    lhs += double3::dot(x[i], ay[i]);
    rhs += double3::dot(y[i], ax[i]);
    if (i % 4 == 0) EXPECT_EQ(ax[i].length_squared(), 0.0);
  }
  EXPECT_NEAR(lhs, rhs, 1.e-12 * std::abs(rhs));
  const auto solution = Pol::solve(ff, box, atoms, x);
  op.apply(solution.moments, ax);
  for (auto i : op.active) EXPECT_NEAR((x[i] - ax[i]).length(), 0.0, 1.e-10);
}

// Two sites of two molecules at one place, neither of them polarizable (charges without a Van der Waals interaction,
// which nothing keeps apart): with the full Thole damping the permanent field of the one at the other is taken
// without damping, as that of two sites without a damping volume, and its radial factors were those of a distance
// of nought, one over nought, times a displacement of nought. The field at the two sites was no number. Such a pair
// gives no field at each other.
TEST(MutualPolarization, CoincidentSitesWithoutPolarizabilityUnderFullThole)
{
  ForceField ff({{"Na+", false, 22.99, 1.0, 1.5, 11, false},
                 {"Qp", false, 12.0, 0.5, 0.0, 6, false},
                 {"Qm", false, 12.0, -0.5, 0.0, 6, false}},
                {{15.0966, 2.65755}, {0.0, 1.0}, {0.0, 1.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                12.0, true, false, true);
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = {9, 9, 9};
  ff.settings.polarization = {P::Model::Mutual, P::Damping::TholeFull, 0.39, 1.e-12, 100};

  const auto na = Component::makeIon(ff, 0, "Na+", 0, 1.0);
  const auto plus = Component::makeIon(ff, 1, "Qp", 1, 0.5);
  const auto minus = Component::makeIon(ff, 2, "Qm", 2, -0.5);
  const std::vector<std::vector<double3>> positions{{{5.0, 5.0, 5.0}}, {{8.5, 6.0, 5.2}}, {{8.5, 6.0, 5.2}}};
  System s(ff, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e5, 1.0, {}, {na, plus, minus}, positions, {0, 0, 0},
           5);

  s.computeTotalElectricField();
  const auto field = s.spanOfMoleculeElectricField();
  ASSERT_EQ(field.size(), 3uz);
  for (std::size_t i = 0; i < field.size(); ++i)
  {
    EXPECT_TRUE(isFiniteValue(field[i].x) && isFiniteValue(field[i].y) && isFiniteValue(field[i].z)) << "site " << i;
  }
  // (the two charges cancel: the ion feels nothing of them but the tails of the sums)
  EXPECT_LT(field[0].length(), 1.0e-6 * Units::CoulombicConversionFactor);
}
