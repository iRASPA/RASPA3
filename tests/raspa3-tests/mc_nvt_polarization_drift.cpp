#include <gtest/gtest.h>

import std;

import int3;
import uint3;
import double3;
import double3x3;
import randomnumbers;
import units;
import atom;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import monte_carlo;
import simulationbox;
import running_energy;
import mc_moves_statistics;
import mc_moves;
import mc_cell_list;
import molecule;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;

// These drift tests validate the incremental polarization bookkeeping of the translation and rotation moves.
// Polarization is enabled together with molecule-molecule polarization (omitInterPolarization == false), so the
// electric field on the moved molecule *and* the change of the field on every other molecule have to be tracked
// incrementally. After the run the running polarization energy must still agree with a full recomputation.

static System makePolarizableCO2System(MCMoveProbabilities probabilities, double pressure,
                                       std::size_t numberOfMolecules, bool requestFrameworkGrids = false)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  forceField.omitEwaldFourier = false;

  Framework f = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component c = Component::makeCO2(forceField, 0, true);
  c.mc_moves_probabilities = probabilities;

  if (requestFrameworkGrids)
  {
    forceField.settings.gridPseudoAtomIndices = {static_cast<std::size_t>(c.atoms[0].type),
                                                 static_cast<std::size_t>(c.atoms[1].type)};
    forceField.settings.numberOfVDWGridPoints = uint3(32, 32, 32);
    forceField.settings.numberOfCoulombGridPoints = uint3(32, 32, 32);
    forceField.settings.numberOfGridTestPoints = 10;
  }

  return System(forceField, std::nullopt, false, 300.0, pressure, 1.0, {f}, {c}, {}, {numberOfMolecules}, 5);
}

static void runAndCheckDrift(MCMoveProbabilities probabilities, double pressure = 1e4,
                             std::size_t numberOfMolecules = 20, bool requestFrameworkGrids = false)
{
  System system = makePolarizableCO2System(probabilities, pressure, numberOfMolecules, requestFrameworkGrids);

  std::vector<System> systems{system};
  std::size_t numberOfProductionCycles{20};
  std::size_t numberOfInitializationCycles{5};
  std::size_t numberOfEquilibrationCycles{5};
  std::size_t printEvery{1000};
  std::size_t writeBinaryRestartEvery{10000};
  std::size_t rescaleWangLandauEvery{5000};
  std::size_t optimizeMCMovesEvery{5000};
  std::size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                 writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 1200uz, numberOfBlocks,
                outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    RunningEnergy recomputedEnergies = s.computeTotalEnergies();
    RunningEnergy drift = s.runningEnergies - recomputedEnergies;

    // polarization is pairwise: requested framework grids are not created
    for (const auto &grid : s.interpolationGrids)
    {
      EXPECT_FALSE(grid.has_value());
    }

    EXPECT_NEAR(drift.polarization, 0.0, 1e-6);
    EXPECT_NEAR(drift.frameworkMoleculeCharge, 0.0, 1e-6);
    EXPECT_NEAR(drift.moleculeMoleculeCharge, 0.0, 1e-6);
    EXPECT_NEAR(drift.ewald_fourier, 0.0, 1e-6);
    EXPECT_NEAR(drift.potentialEnergy(), 0.0, 1e-6);

    // the fixture must actually exercise a non-trivial polarization energy
    EXPECT_LT(recomputedEnergies.polarization, -1e-8);
  }
}

TEST(MC_NVT_POLARIZATION_DRIFT, translation)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  runAndCheckDrift(probabilities);
}

TEST(MC_NVT_POLARIZATION_DRIFT, rotation)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  runAndCheckDrift(probabilities);
}

TEST(MC_NVT_POLARIZATION_DRIFT, translation_and_rotation)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 0.5);
  probabilities.setProbability(Move::Types::Rotation, 0.5);
  runAndCheckDrift(probabilities);
}

TEST(MC_MUVT_POLARIZATION_DRIFT, swap)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::Swap, 1.0);
  runAndCheckDrift(probabilities, 1e5, 4);
}

TEST(MC_MUVT_POLARIZATION_DRIFT, swap_cbmc)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  runAndCheckDrift(probabilities, 1e5, 4);
}

TEST(MC_NVT_POLARIZATION_DRIFT, reinsertion_cbmc)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  runAndCheckDrift(probabilities);
}

// With polarization the framework interaction is evaluated pairwise everywhere (the electric field needs the
// framework atoms), so requested framework grids must not be used by the CBMC growth either: the running energies
// of CBMC moves would otherwise carry the grid interpolation error against the pairwise total.
TEST(MC_MUVT_POLARIZATION_DRIFT, swap_cbmc_with_requested_framework_grids)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  runAndCheckDrift(probabilities, 1e5, 4, true);
}

TEST(MC_MUVT_POLARIZATION_DRIFT, swap_cfcmc)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  runAndCheckDrift(probabilities, 1e5, 4);
}

TEST(MC_MUVT_POLARIZATION_DRIFT, swap_cbcfcmc)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::SwapCBCFCMC, 1.0);
  runAndCheckDrift(probabilities, 1e5, 4);
}

static void checkExchangeFields(System& system)
{
  const auto fields = system.spanOfMoleculeElectricField();
  const std::vector<double3> saved(fields.begin(), fields.end());
  const auto drift = system.runningEnergies - system.computeTotalEnergies();
  ASSERT_NEAR(drift.polarization, 0.0, 1e-6);
  ASSERT_NEAR(drift.potentialEnergy(), 0.0, 1e-6);
  const auto reference = system.spanOfMoleculeElectricField();
  for (std::size_t i = 0; i < saved.size(); ++i)
    ASSERT_NEAR((saved[i] - reference[i]).length(), 0.0, 1e-8) << "atom " << i;
}

static void checkExchangeWithFramework(bool omitInterPolarization)
{
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  auto system = makePolarizableCO2System(probabilities, 1e5, 6);
  system.forceField.omitInterPolarization = omitInterPolarization;
  constexpr auto move = Move::Types::FractionalIdentityExchange;
  auto& component = system.components[0];
  const auto bin = 3 * component.lambdaGC.numberOfSamplePoints / 4;
  component.lambdaGC.setCurrentBin(bin);
  for (Atom& atom : system.spanOfMolecule(0, 0))
    atom.setScalingToFractional(component.lambdaGC.lambdaValue(), component.lambdaGC.dUdlambdaGroupId);
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  ASSERT_LT(system.runningEnergies.polarization, -1e-8);
  RandomNumber random(121);
  std::size_t owner = 0;
  for (int step = 0; step < 40; ++step)
  {
    MC_Moves::performRandomMoveProduction(random, system, system, 0, owner, 0, move);
    // A subsequent translation uses the stored fields of the exchanged molecule and its neighbours.
    MC_Moves::performRandomMoveProduction(random, system, system, 0, owner, 0, Move::Types::Translation);
    checkExchangeFields(system);
  }
  const auto& counts = std::get<MoveStatistics<double>>(component.mc_moves_statistics[move]);
  EXPECT_GT(counts.totalAccepted, 0.0);
  EXPECT_LT(counts.totalAccepted, counts.totalCounts);
}

TEST(MC_MUVT_POLARIZATION_DRIFT, fractional_identity_exchange)
{
  checkExchangeWithFramework(false);
  checkExchangeWithFramework(true);
}

// Every exchange changes the mutual field and the field of a third molecule
// inside both cutoffs. The triangle crosses the periodic boundary. Exercise
// both the direct search and the cell-list search with the same geometry.
TEST(MC_MUVT_POLARIZATION_DRIFT, fractional_exchange_shared_neighbour)
{
  for (const double length : {26.0, 48.0})
  {
    SCOPED_TRACE(length);
    ForceField ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
    ff.computePolarization = true;
    ff.omitInterPolarization = false;
    auto co2 = Component::makeCO2(ff, 0, true);
    co2.mc_moves_probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
    System system(ff, SimulationBox(length, length, length), false, 300.0, 1e5, 1.0, {}, {co2}, {}, {2}, 5);
    const std::array<double3, 3> centres{double3(1, 5, 5), double3(length - 4, 5, 5), double3(2, 11, 5)};
    for (std::size_t m = 0; m < centres.size(); ++m)
    {
      auto atoms = system.spanOfMolecule(0, m);
      auto& centre = system.moleculeData[m].centerOfMassPosition;
      for (auto& atom : atoms) atom.position += centres[m] - centre;
      centre = centres[m];
    }
    system.precomputeTotalRigidEnergy();
    auto& lambda = system.components[0].lambdaGC;
    RandomNumber random(32);
    for (auto bin : {5uz, 15uz, 20uz})
    {
      SCOPED_TRACE(bin);
      lambda.setCurrentBin(bin);
      for (auto& atom : system.spanOfMolecule(0, 0))
        atom.setScalingToFractional(lambda.lambdaValue(), lambda.dUdlambdaGroupId);
      system.runningEnergies = system.computeTotalEnergies();
      ASSERT_EQ(system.cellList().enabled, length > 30.0);
      ASSERT_LT(system.runningEnergies.polarization, -1e-8);
      std::size_t accepted = 0;
      for (int step = 0; step < 20; ++step)
      {
        if (auto delta = MC_Moves::fractionalIdentityExchangeMove(random, system, 0))
        {
          system.runningEnergies += *delta;
          ++accepted;
        }
        checkExchangeFields(system);
      }
      EXPECT_GT(accepted, 0uz);
    }
  }
}
