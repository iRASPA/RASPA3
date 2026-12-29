#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import int3;
import double3;
import double4;
import double3x3;
import units;
import atom;
import molecule;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import reaction;
import system;
import monte_carlo;
import simulationbox;
import running_energy;
import mc_moves_statistics;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_move_types;

import randomnumbers;
import scaling;
import mc_moves_translation;
import mc_moves_volume;
import mc_moves_gibbs_volume;
import mc_moves_gibbs_swap_cfcmc;
import mc_moves_gibbs_swap_cbcfcmc;
import mc_moves_gibbs_conventional_common;
import mc_moves_parallel_tempering_swap;
import property_lambda_probability_histogram;

namespace
{

ForceField makeZeoliteAlkaneForceField()
{
  return ForceField({{"-", false, 0.0, 0.0, 0.0, 0, false},
                     {"Si", true, 28.0855, 2.05, 0.0, 14, false},
                     {"Al", true, 26.982, 2.05, 0.0, 13, false},
                     {"O", true, 15.999, -1.025, 0.0, 8, false},
                     {"Na+", false, 12.0, 1.0, 0.0, 6, false},
                     {"Cl-", false, 15.9994, -1.0, 0.0, 8, false},
                     {"CH4", false, 16.04246, 0.0, 0.0, 6, false},
                     {"C_co2", false, 12.0, 0.6512, 0.0, 6, false},
                     {"O_co2", false, 15.9994, -0.3256, 0.0, 8, false},
                     {"Ow", false, 15.9996, 0.0, 0.0, 8, false},
                     {"Hw", false, 1.0008, 0.241, 0.0, 1, false},
                     {"Lw", false, 0.0, -0.241, 0.0, 0, false},
                     {"probe-He", false, 4.002602, 0.0, 0.0, 2, false},
                     {"probe-Ar", false, 39.948, 0.0, 0.0, 18, false},
                     {"probe-CH4", false, 16.04246, 0.0, 0.0, 6, false},
                     {"probe-N2", false, 14.00674, 0.0, 0.0, 6, false},
                     {"CH3", false, 15.04, 0.0, 0.0, 6, false},
                     {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                    {{1.0, 1.0},
                     {22.0, 2.30},
                     {22.0, 2.30},
                     {53.0, 3.30},
                     {15.0966, 2.65755},
                     {142.562, 3.51932},
                     {158.5, 3.72},
                     {29.933, 2.745},
                     {85.671, 3.017},
                     {89.633, 3.097},
                     {0.0, 1.0},
                     {0.0, 1.0},
                     {10.9, 2.64},
                     {124.070, 3.38},
                     {158.5, 3.72},
                     {91.5, 3.681},
                     {98.0, 3.75},
                     {46.0, 3.95}},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, true);
}

ForceField makeAlkaneForceField()
{
  return ForceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false},
                     {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                    {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                     true, false);
}

Component makeAlkaneFromExample(const ForceField &forceField, std::size_t componentId, std::string_view name,
                                const MCMoveProbabilities &probabilities, bool thermodynamicIntegration = false)
{
  TemporaryFile file(std::string(name) + ".json", molecule_fixtures::alkaneJson(name));
  Component component = Component(Component::Type::Adsorbate, componentId, forceField, std::string(name),
                                  file.stemPath().string(), 5, 21, probabilities, std::nullopt, thermodynamicIntegration);
  if (thermodynamicIntegration)
  {
    component.idealGasRosenbluthWeight = 1.0;
  }
  return component;
}

MCMoveProbabilities makeGibbsCFCMCProbabilities()
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::GibbsSwapCBCFCMC, 1.0);
  return probabilities;
}

MCMoveProbabilities makeGibbsConventionalCFCMCProbabilities()
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::GibbsConventionalCFCMC, 1.0);
  return probabilities;
}

MCMoveProbabilities makeGibbsConventionalCBCFCMCProbabilities()
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::GibbsConventionalCBCFCMC, 1.0);
  return probabilities;
}

void enableThermodynamicIntegration(Component &component)
{
  component.lambdaGC.computeDUdlambda = true;
}

void expectNoEnergyDrift(System &system)
{
  RunningEnergy recomputedEnergies = system.computeTotalEnergies();
  RunningEnergy drift = system.runningEnergies - recomputedEnergies;

  EXPECT_NEAR(drift.potentialEnergy(), 0.0, 1e-6);
  EXPECT_NEAR(drift.externalFieldVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.frameworkMoleculeVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.moleculeMoleculeVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.externalFieldCharge, 0.0, 1e-6);
  EXPECT_NEAR(drift.frameworkMoleculeCharge, 0.0, 1e-6);
  EXPECT_NEAR(drift.moleculeMoleculeCharge, 0.0, 1e-6);
  EXPECT_NEAR(drift.ewald_fourier, 0.0, 1e-6);
  EXPECT_NEAR(drift.ewald_self, 0.0, 1e-6);
  EXPECT_NEAR(drift.ewald_exclusion, 0.0, 1e-6);
  EXPECT_NEAR(drift.intraVDW, 0.0, 1e-6);
  EXPECT_NEAR(drift.intraCoul, 0.0, 1e-6);
  EXPECT_NEAR(drift.tail, 0.0, 1e-6);
  EXPECT_NEAR(drift.polarization, 0.0, 1e-6);
  EXPECT_NEAR(drift.totalDudlambdaVDW(), 0.0, 1e-6);
  EXPECT_NEAR(drift.totalDudlambdaCharge(), 0.0, 1e-6);
  EXPECT_NEAR(drift.totalDudlambdaEwald(), 0.0, 1e-6);
}

// Serial Gibbs CFCMC: active fractional molecule in the first system only (see MonteCarlo::setup).
void setupSerialGibbsCFCMC(std::vector<System> &systems)
{
  MonteCarlo mc = MonteCarlo({0, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 42uz, 5, false);
  mc.setup();
  systems = mc.systems;
  for (System &system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();
  }
}

void setGibbsLambda(System &system, std::size_t componentId, std::size_t bin)
{
  Component &component = system.components[componentId];
  component.lambdaGibbs.setCurrentBin(bin);
  const double lambda = component.lambdaGibbs.lambdaValue();
  const std::size_t fractionalIndex =
      system.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, componentId);
  for (Atom &atom : system.spanOfMolecule(componentId, fractionalIndex))
  {
    atom.setScalingToFractional(lambda, component.lambdaGibbs.dUdlambdaGroupId);
  }
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;
}

void favorAllBinsExceptCurrent(Component &component)
{
  const std::size_t oldBin = component.lambdaGibbs.currentBin;
  std::fill(component.lambdaGibbs.biasFactor.begin(), component.lambdaGibbs.biasFactor.end(), 100.0);
  component.lambdaGibbs.biasFactor[oldBin] = 0.0;
}

void rejectAllBinsExceptCurrent(Component &component)
{
  const std::size_t oldBin = component.lambdaGibbs.currentBin;
  std::fill(component.lambdaGibbs.biasFactor.begin(), component.lambdaGibbs.biasFactor.end(), -100.0);
  component.lambdaGibbs.biasFactor[oldBin] = 0.0;
}

// True when a molecule sits inside a blocking pocket of its component (the pockets do not act on a decoupled
// molecule, so switched-off placeholders never do).
bool anyMoleculeInsideBlockedPockets(const System &system)
{
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    const Component &component = system.components[componentId];
    for (std::size_t moleculeId = 0; moleculeId < system.numberOfMoleculesPerComponent[componentId]; ++moleculeId)
    {
      if (system.insideBlockedPockets(component, system.spanOfMolecule(componentId, moleculeId))) return true;
    }
  }
  return false;
}

// Methane in FAU with a blocking pocket (a sphere of radius 10 A at the cell centre, about a quarter of the unit
// cell) attached before construction, so that the initial configuration respects it. The temperature is very high so
// that the swap/shuffle/insertion sub-moves of the serial Gibbs CFCMC moves are accepted frequently.
std::vector<System> makePocketGibbsSystems(const ForceField &forceField, const MCMoveProbabilities &probabilities,
                                           bool conventional)
{
  const Framework framework = Framework::makeFAU(forceField);
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  methane.blockingPockets.push_back(double4(0.5, 0.5, 0.5, 10.0));
  if (conventional) methane.lambdaGibbs.computeDUdlambda = true;
  else enableThermodynamicIntegration(methane);

  return {System(forceField, std::nullopt, false, 1.0e5, 1e4, 1.0, framework, {methane}, {}, {10}, 5),
          System(forceField, std::nullopt, false, 1.0e5, 1e4, 1.0, framework, {methane}, {}, {10}, 5)};
}

// A few translation moves (which respect the pockets) so that a fractional molecule parked next to a pocket does not
// block the lambda path of the Gibbs moves for the rest of the run.
void translateRandomMolecules(RandomNumber &random, System &system, std::size_t count)
{
  for (std::size_t i = 0; i < count; ++i)
  {
    const std::size_t selectedMolecule = system.randomMoleculeOfComponent(random, 0);
    const std::optional<RunningEnergy> delta = MC_Moves::translationMove(random, system, 0, selectedMolecule);
    if (delta.has_value()) system.runningEnergies += delta.value();
  }
}

}  // namespace

TEST(MC_GIBBS_DRIFT, translation_rotation_reinsertion_volume)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);

  Component co2 = Component(forceField, "CO2", 304.1282, 7377300.0, 0.22394,
                            {Atom({0, 0, 1.149}, -0.3256, 1.0, 0, 4, 0, false, false),
                             Atom({0, 0, 0.000}, 0.6512, 1.0, 0, 3, 0, false, false),
                             Atom({0, 0, -1.149}, -0.3256, 1.0, 0, 4, 0, false, false)},
                            {}, {}, 5, 21, probabilities, std::nullopt, false);

  Component methane =
      Component(forceField, "methane", 190.564, 4599200, 0.01142,
                {Atom({0, 0, 0}, 0.0, 1.0, 0, 2, 1, false, false)}, {}, {}, 5, 21, probabilities, std::nullopt,
                false);

  Component water = Component(
      forceField, "water", 0.0, 0.0, 0.0,
      {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 7, 2, false, false),
       Atom(double3(-0.75695032726366118157, 0.0, -0.58588227661829499395), 0.241, 1.0, 0, 8, 2, false, false),
       Atom(double3(0.75695032726366118157, 0.0, -0.58588227661829499395), 0.241, 1.0, 0, 8, 2, false, false),
       Atom(double3(0.0, -0.57154330164408200866, 0.40415127656087122858), -0.241, 1.0, 0, 9, 2, false, false),
       Atom(double3(0.0, 0.57154330164408200866, 0.40415127656087122858), -0.241, 1.0, 0, 9, 2, false, false)},
      {}, {}, 5, 21, probabilities, std::nullopt, false);

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0, 100.0 * (std::numbers::pi / 180.0),
                                    95.0 * (std::numbers::pi / 180.0), 75.0 * (std::numbers::pi / 180.0));

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  System systemVapor = System(forceField, box, false, 300.0, 1e4, 1.0, {}, {co2, methane, water}, {}, {50, 55, 80},
                              5, systemProbabilities);
  System systemLiquid = System(forceField, box, false, 300.0, 1e4, 1.0, {}, {co2, methane, water}, {}, {50, 55, 80},
                               5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::PartialReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsSwapCBMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsIdentityChangeCBMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities);
  propane.gibbsIdentityChanges = {1};
  butane.gibbsIdentityChanges = {0};

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {50, 50}, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {50, 50}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

// Gibbs identity change in boxes that also hold Gibbs-CFCMC fractional molecules, with tail corrections and
// thermodynamic integration: the tail difference of the transformed molecule must use the scaled (scalingVDW)
// composition of its box and carry the dU/dlambda of the fractional molecules it interacts with.
TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane_cfcmc_identity_change_tail_corrections)
{
  const ForceField forceField = makeAlkaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsSwapCBCFCMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsIdentityChangeCBMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);
  propane.gibbsIdentityChanges = {1};
  butane.gibbsIdentityChanges = {0};

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  System systemVapor =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {30, 30}, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {50, 50}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{20};
  size_t numberOfInitializationCycles{5};
  size_t numberOfEquilibrationCycles{5};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    EXPECT_EQ(s.numberOfFractionalMoleculesPerComponent[0], 1uz);
    EXPECT_EQ(s.numberOfFractionalMoleculesPerComponent[1], 1uz);
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, gibbs_mixture_methane_ethane_co2)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();

  MCMoveProbabilities probabilities_rigid = MCMoveProbabilities();
  probabilities_rigid.setProbability(Move::Types::Translation, 1.0);
  probabilities_rigid.setProbability(Move::Types::Rotation, 1.0);
  probabilities_rigid.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities_rigid.setProbability(Move::Types::GibbsSwapCBMC, 1.0);
  probabilities_rigid.setProbability(Move::Types::GibbsIdentityChangeCBMC, 1.0);

  MCMoveProbabilities probabilities_ethane = probabilities_rigid;

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities_rigid;
  methane.gibbsIdentityChanges = {1, 2};

  Component ethane = makeAlkaneFromExample(forceField, 1, "ethane", probabilities_ethane);
  ethane.gibbsIdentityChanges = {0, 2};

  Component co2 = Component::makeCO2(forceField, 2, true);
  co2.mc_moves_probabilities = probabilities_rigid;
  co2.gibbsIdentityChanges = {0, 1};

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor = System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane, ethane, co2}, {}, {50, 50, 50}, 5,
                              systemProbabilities);
  System systemLiquid = System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane, ethane, co2}, {}, {50, 50, 50},
                               5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane_tail_corrections)
{
  const ForceField forceField = makeAlkaneForceField();

  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::PartialReinsertionCBMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsSwapCBMC, 1.0);
  probabilities.setProbability(Move::Types::GibbsIdentityChangeCBMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities);
  propane.gibbsIdentityChanges = {1};
  butane.gibbsIdentityChanges = {0};

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {50, 50}, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {50, 50}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane_cfcbmc)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsCFCMCProbabilities();

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);
  propane.gibbsIdentityChanges = {1};
  butane.gibbsIdentityChanges = {0};

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {20, 20}, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {20, 20}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{20};
  size_t numberOfInitializationCycles{5};
  size_t numberOfEquilibrationCycles{5};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane_cfcbmc_gibbs_only_single_accept)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::GibbsSwapCBCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  std::vector<System> systems{
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10}, 5, systemProbabilities),
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10}, 5, systemProbabilities)};
  setupSerialGibbsCFCMC(systems);
  System &systemVapor = systems[0];
  System &systemLiquid = systems[1];
  expectNoEnergyDrift(systemVapor);
  expectNoEnergyDrift(systemLiquid);

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem = 0;
  for (int attempt = 0; attempt < 500; ++attempt)
  {
    for (std::size_t component = 0; component < 2; ++component)
    {
      System &systemA = systemVapor.containsTheFractionalMolecule(component) ? systemVapor : systemLiquid;
      System &systemB = systemVapor.containsTheFractionalMolecule(component) ? systemLiquid : systemVapor;

      RunningEnergy beforeA = systemA.computeTotalEnergies();
      RunningEnergy beforeB = systemB.computeTotalEnergies();

      std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
          MC_Moves::GibbsSwapMove_CBCFCMC(random, systemA, systemB, component, fractionalMoleculeSystem);
      if (!delta)
      {
        continue;
      }

      systemA.runningEnergies += delta->first;
      systemB.runningEnergies += delta->second;

      RunningEnergy afterA = systemA.computeTotalEnergies();
      RunningEnergy afterB = systemB.computeTotalEnergies();
      RunningEnergy actualDeltaA = afterA - beforeA;
      RunningEnergy actualDeltaB = afterB - beforeB;

      EXPECT_NEAR(delta->first.potentialEnergy(), actualDeltaA.potentialEnergy(), 1e-6)
          << "attempt=" << attempt << " component=" << component;
      EXPECT_NEAR(delta->first.moleculeMoleculeVDW, actualDeltaA.moleculeMoleculeVDW, 1e-6);
      EXPECT_NEAR(delta->first.totalDudlambdaVDW(), actualDeltaA.totalDudlambdaVDW(), 1e-6);
      EXPECT_NEAR(delta->second.potentialEnergy(), actualDeltaB.potentialEnergy(), 1e-6);
      expectNoEnergyDrift(systemA);
      expectNoEnergyDrift(systemB);
      return;
    }
  }
  FAIL() << "No accepted GibbsSwapCBCFCMC move in 500 attempts";
}

TEST(MC_GIBBS_DRIFT, binary_mixture_propane_butane_cfcbmc_gibbs_only_many_accepts)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::GibbsSwapCBCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  std::vector<System> systems{
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10}, 5, systemProbabilities),
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10}, 5, systemProbabilities)};
  setupSerialGibbsCFCMC(systems);
  System &systemVapor = systems[0];
  System &systemLiquid = systems[1];

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem = 0;
  std::size_t acceptCount = 0;
  for (int attempt = 0; attempt < 2000; ++attempt)
  {
    const std::size_t component = systemVapor.randomComponent(random);
    System &systemA = systemVapor.containsTheFractionalMolecule(component) ? systemVapor : systemLiquid;
    System &systemB = systemVapor.containsTheFractionalMolecule(component) ? systemLiquid : systemVapor;

    RunningEnergy beforeA = systemA.computeTotalEnergies();
    RunningEnergy beforeB = systemB.computeTotalEnergies();

    std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        MC_Moves::GibbsSwapMove_CBCFCMC(random, systemA, systemB, component, fractionalMoleculeSystem);
    if (!delta)
    {
      continue;
    }

    systemA.runningEnergies += delta->first;
    systemB.runningEnergies += delta->second;
    ++acceptCount;

    RunningEnergy afterA = systemA.computeTotalEnergies();
    RunningEnergy afterB = systemB.computeTotalEnergies();
    SCOPED_TRACE("accept=" + std::to_string(acceptCount) + " component=" + std::to_string(component));
    ASSERT_NEAR(delta->first.moleculeMoleculeVDW, (afterA - beforeA).moleculeMoleculeVDW, 1e-6);
    ASSERT_NEAR(delta->first.totalDudlambdaVDW(), (afterA - beforeA).totalDudlambdaVDW(), 1e-6);
    ASSERT_NEAR(delta->second.moleculeMoleculeVDW, (afterB - beforeB).moleculeMoleculeVDW, 1e-6);
    ASSERT_NEAR(delta->second.totalDudlambdaVDW(), (afterB - beforeB).totalDudlambdaVDW(), 1e-6);

    // every component has its own flag: a box that holds the fractional molecule of no component has all its
    // fractional slots switched off with groupId 0, so it must have no dUdlambda contribution at all
    for (const auto &[heldBox, after] : {std::pair<const System *, const RunningEnergy *>{&systemA, &afterA},
                                     std::pair<const System *, const RunningEnergy *>{&systemB, &afterB}})
    {
      bool holdsAFractionalMolecule = false;
      for (std::size_t c = 0; c < heldBox->components.size(); ++c)
      {
        holdsAFractionalMolecule = holdsAFractionalMolecule || heldBox->containsTheFractionalMolecule(c);
      }
      if (!holdsAFractionalMolecule)
      {
        ASSERT_NEAR(after->totalDudlambdaVDW(), 0.0, 1e-8);
      }
    }

    expectNoEnergyDrift(systemA);
    expectNoEnergyDrift(systemB);
  }
  EXPECT_GT(acceptCount, 0u);
}

TEST(MC_GIBBS_DRIFT, methane_gibbs_cfcbmc)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsCFCMCProbabilities();

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(methane);

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

// The serial Gibbs swap moves edit the fractional slots of both boxes in place (the exchange of the active and the
// inactive fractional molecule between the boxes, scalings, restored atoms): after every attempt, accepted or
// rejected, the cell list of each box must still describe its atoms, and a move that leaves the molecule counts
// alone must have kept it current rather than left it for a rebuild.
namespace
{
void runGibbsSwapCellListCheck(Move::Types gibbsSwapMove)
{
  const ForceField forceField = makeAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(gibbsSwapMove, 1.0);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);
  // boxes large enough for the lists to be enabled (several cells of the cut-off per direction)
  SimulationBox box = SimulationBox(60.0, 60.0, 60.0);
  std::vector<System> systems{
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {40, 40}, 5, MCMoveProbabilities()),
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {40, 40}, 5, MCMoveProbabilities())};
  setupSerialGibbsCFCMC(systems);
  ASSERT_TRUE(systems[0].cellList().enabled);
  ASSERT_TRUE(systems[1].cellList().enabled);

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem = 0;
  std::size_t accepted = 0;
  for (int attempt = 0; attempt < 400; ++attempt)
  {
    for (std::size_t component = 0; component < 2; ++component)
    {
      System& systemA = systems[0].containsTheFractionalMolecule(component) ? systems[0] : systems[1];
      System& systemB = systems[0].containsTheFractionalMolecule(component) ? systems[1] : systems[0];
      // current lists before the attempt, so that the move maintains them instead of starting from none
      (void)systemA.cellList();
      (void)systemB.cellList();
      const std::vector<std::size_t> countsA = systemA.numberOfMoleculesPerComponent;
      const std::vector<std::size_t> countsB = systemB.numberOfMoleculesPerComponent;

      const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
          (gibbsSwapMove == Move::Types::GibbsSwapCFCMC)
              ? MC_Moves::GibbsSwapMove_CFCMC(random, systemA, systemB, component, fractionalMoleculeSystem)
              : MC_Moves::GibbsSwapMove_CBCFCMC(random, systemA, systemB, component, fractionalMoleculeSystem);
      accepted += delta.has_value() ? 1 : 0;

      // a changed molecule count rebuilds the list (an insertion or deletion); anything else kept it current
      if (systemA.numberOfMoleculesPerComponent == countsA)
      {
        EXPECT_TRUE(systemA.moleculeCellList.isCurrent(systemA.spanOfMoleculeAtoms(), systemA.simulationBox,
                                                       systemA.cellListCutOff()))
            << "attempt " << attempt << " component " << component << " left the list of A for a rebuild";
      }
      if (systemB.numberOfMoleculesPerComponent == countsB)
      {
        EXPECT_TRUE(systemB.moleculeCellList.isCurrent(systemB.spanOfMoleculeAtoms(), systemB.simulationBox,
                                                       systemB.cellListCutOff()))
            << "attempt " << attempt << " component " << component << " left the list of B for a rebuild";
      }
      EXPECT_TRUE(systemA.verifyCellList()) << "attempt " << attempt << " component " << component << " box A";
      EXPECT_TRUE(systemB.verifyCellList()) << "attempt " << attempt << " component " << component << " box B";
    }
  }
  EXPECT_GT(accepted, 0uz);
}
}  // namespace

TEST(MC_GIBBS_DRIFT, gibbs_cfcmc_keeps_both_cell_lists_current)
{
  runGibbsSwapCellListCheck(Move::Types::GibbsSwapCFCMC);
}

TEST(MC_GIBBS_DRIFT, gibbs_cbcfcmc_keeps_both_cell_lists_current)
{
  runGibbsSwapCellListCheck(Move::Types::GibbsSwapCBCFCMC);
}

// Every component of a serial Gibbs CFCMC swap has its own fractional molecule and its own flag for the box that
// holds it. A move of one component must leave the fractional slots of the other component alone in both boxes
// (their atoms, their flag, their lambda bin): with one flag for the box they followed the transfer and were
// switched on in place at the position of a placeholder -- a copy of a position of the other box, no coordinate of
// the state -- while the volume moves and the weight V_B / V_A of the transfer count a placeholder as drawn anew.
// The two boxes then hold the fractional molecules of different components, and the energy differences of the
// moves must still be those of a recomputation.
namespace
{
void runGibbsSwapLeavesOtherComponentsAlone(Move::Types gibbsSwapMove)
{
  const ForceField forceField = makeAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(gibbsSwapMove, 1.0);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);
  std::vector<System> systems{
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10},
             5, MCMoveProbabilities()),
      System(forceField, SimulationBox(40.0, 40.0, 40.0), false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {10, 10},
             5, MCMoveProbabilities())};
  setupSerialGibbsCFCMC(systems);
  auto fractionalAtoms = [&](const System& system, std::size_t component)
  {
    const std::size_t index = system.indexOfFractionalMoleculeForMove(gibbsSwapMove, component);
    std::span<const Atom> molecule = system.spanOfMolecule(component, index);
    return std::vector<Atom>(molecule.begin(), molecule.end());
  };
  auto expectSameAtoms = [](const std::vector<Atom>& a, const std::vector<Atom>& b)
  {
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t k = 0; k < a.size(); ++k)
    {
      EXPECT_EQ(a[k].position.x, b[k].position.x);
      EXPECT_EQ(a[k].position.y, b[k].position.y);
      EXPECT_EQ(a[k].position.z, b[k].position.z);
      EXPECT_EQ(a[k].scalingVDW, b[k].scalingVDW);
      EXPECT_EQ(a[k].scalingCoulomb, b[k].scalingCoulomb);
      EXPECT_EQ(a[k].groupId, b[k].groupId);
      EXPECT_EQ(a[k].isFractional, b[k].isFractional);
    }
  };

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem = 0;
  std::size_t transfers = 0;
  std::size_t splitOwnership = 0;
  for (int attempt = 0; attempt < 1500; ++attempt)
  {
    const std::size_t component = static_cast<std::size_t>(attempt % 2);
    const std::size_t other = 1 - component;
    const std::size_t a = systems[0].containsTheFractionalMolecule(component) ? 0 : 1;
    System& systemA = systems[a];
    System& systemB = systems[1 - a];

    const std::array<std::vector<Atom>, 2> otherBefore{fractionalAtoms(systems[0], other),
                                                       fractionalAtoms(systems[1], other)};
    const std::array<bool, 2> otherFlagBefore{systems[0].containsTheFractionalMolecule(other),
                                              systems[1].containsTheFractionalMolecule(other)};
    const std::array<std::size_t, 2> otherBinBefore{systems[0].components[other].lambdaGC.currentBin,
                                                    systems[1].components[other].lambdaGC.currentBin};
    const RunningEnergy beforeA = systemA.computeTotalEnergies();
    const RunningEnergy beforeB = systemB.computeTotalEnergies();

    const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        (gibbsSwapMove == Move::Types::GibbsSwapCFCMC)
            ? MC_Moves::GibbsSwapMove_CFCMC(random, systemA, systemB, component, fractionalMoleculeSystem)
            : MC_Moves::GibbsSwapMove_CBCFCMC(random, systemA, systemB, component, fractionalMoleculeSystem);

    SCOPED_TRACE("attempt " + std::to_string(attempt) + " component " + std::to_string(component));
    for (std::size_t box = 0; box < 2; ++box)
    {
      expectSameAtoms(fractionalAtoms(systems[box], other), otherBefore[box]);
      EXPECT_EQ(systems[box].containsTheFractionalMolecule(other), otherFlagBefore[box]);
      EXPECT_EQ(systems[box].components[other].lambdaGC.currentBin, otherBinBefore[box]);
    }
    // exactly one box holds the fractional molecule of each component
    for (std::size_t c = 0; c < 2; ++c)
    {
      EXPECT_NE(systems[0].containsTheFractionalMolecule(c), systems[1].containsTheFractionalMolecule(c));
    }
    if (systems[0].containsTheFractionalMolecule(0) != systems[0].containsTheFractionalMolecule(1)) ++splitOwnership;

    if (delta.has_value())
    {
      if (!systemA.containsTheFractionalMolecule(component)) ++transfers;
      const RunningEnergy afterA = systemA.computeTotalEnergies();
      const RunningEnergy afterB = systemB.computeTotalEnergies();
      ASSERT_NEAR(delta->first.potentialEnergy(), (afterA - beforeA).potentialEnergy(), 1e-6);
      ASSERT_NEAR(delta->second.potentialEnergy(), (afterB - beforeB).potentialEnergy(), 1e-6);
      ASSERT_NEAR(delta->first.totalDudlambdaVDW(), (afterA - beforeA).totalDudlambdaVDW(), 1e-6);
      ASSERT_NEAR(delta->second.totalDudlambdaVDW(), (afterB - beforeB).totalDudlambdaVDW(), 1e-6);
    }

    // the placeholders of the box that does not hold a component's fractional molecule carry no volume factor
    for (std::size_t box = 0; box < 2; ++box)
    {
      std::size_t placeholders = 0;
      for (std::size_t c = 0; c < 2; ++c) placeholders += systems[box].containsTheFractionalMolecule(c) ? 0 : 1;
      EXPECT_DOUBLE_EQ(MC_Moves::numberOfScaledMolecules(systems[box]),
                       static_cast<double>(systems[box].moleculeData.size() - placeholders));
    }
  }
  EXPECT_GT(transfers, 0uz);
  // the fractional molecules of the two components were in different boxes along the way
  EXPECT_GT(splitOwnership, 0uz);
}
}  // namespace

// Ideal-gas components with a serial Gibbs CFCMC swap each, and the Gibbs volume move. Every molecule, the M
// fractional ones included, is then independently in box A with probability x = V_A / V, so with k of the M
// fractional molecules in A the volume fraction is distributed as x^k (1 - x)^(M - k): <x> = (k + 1) / (M + 2),
// each k one part in M + 1 of the time (for two components <x> = 1/4, 1/2 and 3/4, each a third of the time).
// With one flag for the box the fractional molecules of all components changed box together at the weight
// V_B / V_A of one of them, against a volume move that counts all M: no distribution satisfies both for M > 1,
// and the states with the fractional molecules in different boxes did not exist.
// (The seeds are ones at which the unbounded coordinates of a placeholder ended the run.)
namespace
{
void runIdealGasGibbsCFCMCVolume(std::size_t numberOfComponents, std::size_t seed)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}}, {{0.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 2.0, 2.0, 2.0, false, false, false);
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(Move::Types::GibbsSwapCFCMC, 1.0);
  auto makeBox = [&]()
  {
    std::vector<Component> components;
    for (std::size_t c = 0; c != numberOfComponents; ++c)
    {
      components.push_back(Component(forceField, "component" + std::to_string(c), 64.0, 1.0e6, 0.02,
                                     {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21,
                                     probabilities, std::nullopt, false));
    }
    return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, components, {},
                  std::vector<std::size_t>(numberOfComponents, 3), 5);
  };
  std::vector<System> systems{makeBox(), makeBox()};
  setupSerialGibbsCFCMC(systems);
  for (System &system : systems)
  {
    system.mc_moves_statistics.setMaxChange(Move::Types::GibbsVolume, 1.0);
  }

  RandomNumber random(seed);
  std::size_t fractionalMoleculeSystem = 0;
  std::vector<double> sumFraction(numberOfComponents + 1, 0.0);
  std::vector<std::size_t> count(numberOfComponents + 1, 0);
  constexpr std::size_t steps = 400000;
  for (std::size_t step = 0; step != steps; ++step)
  {
    if (random.uniform() < 0.4)
    {
      if (const auto energy = MC_Moves::GibbsVolumeMove(random, systems[0], systems[1], 0))
      {
        systems[0].runningEnergies += energy->first;
        systems[1].runningEnergies += energy->second;
      }
    }
    else
    {
      const std::size_t component = systems[0].randomComponent(random);
      const std::size_t a = systems[0].containsTheFractionalMolecule(component) ? 0 : 1;
      if (const auto energy =
              MC_Moves::GibbsSwapMove_CFCMC(random, systems[a], systems[1 - a], component, fractionalMoleculeSystem))
      {
        systems[a].runningEnergies += energy->first;
        systems[1 - a].runningEnergies += energy->second;
      }
    }
    std::size_t k = 0;
    for (std::size_t c = 0; c != numberOfComponents; ++c) k += systems[0].containsTheFractionalMolecule(c) ? 1 : 0;
    sumFraction[k] += systems[0].simulationBox.volume /
                      (systems[0].simulationBox.volume + systems[1].simulationBox.volume);
    ++count[k];

    // A switched-off placeholder stays inside its box. It enters with the coordinates it had in the other box and
    // is scaled by every volume move of its new box: left there, the coordinates grew without bound over the
    // transfers (and the stencil of the cell list overflowed).
    if (step % 1000 == 0)
    {
      for (const System &system : systems)
      {
        for (std::size_t c = 0; c != numberOfComponents; ++c)
        {
          if (system.containsTheFractionalMolecule(c)) continue;
          const std::size_t index = system.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, c);
          const double3 fractional =
              system.simulationBox.inverseCell * system.spanOfMolecule(c, index).front().position;
          for (const double coordinate : {fractional.x, fractional.y, fractional.z})
          {
            ASSERT_GE(coordinate, -1.0e-9) << "step " << step;
            ASSERT_LE(coordinate, 1.0 + 1.0e-9) << "step " << step;
          }
        }
      }
    }
  }

  const double M = static_cast<double>(numberOfComponents);
  for (std::size_t k = 0; k <= numberOfComponents; ++k)
  {
    SCOPED_TRACE("fractional molecules in the first box: " + std::to_string(k));
    EXPECT_NEAR(static_cast<double>(count[k]) / static_cast<double>(steps), 1.0 / (M + 1.0), 0.05);
    ASSERT_GT(count[k], 0uz);
    EXPECT_NEAR(sumFraction[k] / static_cast<double>(count[k]), static_cast<double>(k + 1) / (M + 2.0), 0.03);
  }
  // six integer molecules of each component in all, wherever the fractional molecules are
  for (std::size_t component = 0; component != numberOfComponents; ++component)
  {
    EXPECT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[component] +
                  systems[1].numberOfIntegerMoleculesPerComponent[component],
              6uz);
  }
}
}  // namespace

TEST(MC_GIBBS_DRIFT, ideal_gas_gibbs_cfcmc_volume_follows_the_fractional_molecule)
{
  runIdealGasGibbsCFCMCVolume(1, 1);
}

TEST(MC_GIBBS_DRIFT, ideal_gas_mixture_gibbs_cfcmc_volume_follows_each_fractional_molecule)
{
  runIdealGasGibbsCFCMCVolume(2, 2);
}

TEST(MC_GIBBS_DRIFT, gibbs_cfcmc_transfer_leaves_the_fractional_molecules_of_other_components_alone)
{
  runGibbsSwapLeavesOtherComponentsAlone(Move::Types::GibbsSwapCFCMC);
}

TEST(MC_GIBBS_DRIFT, gibbs_cbcfcmc_transfer_leaves_the_fractional_molecules_of_other_components_alone)
{
  runGibbsSwapLeavesOtherComponentsAlone(Move::Types::GibbsSwapCBCFCMC);
}

// The transfer sub-move of the serial Gibbs CFCMC swap switches the selected integer molecule of B off and copies it
// into the fractional slot of B, where the copy is evaluated against the cell list of B. The list caches the scaling
// of every atom: unless both molecules are refreshed in it, the copy meets its switched-off original at its own
// position as a fully coupled molecule, and a list built during the move keeps the original switched off after a
// rejection. So every accepted transfer must return the recomputed energy difference, the list must describe the
// atoms after every attempt, whether or not it was current on entry, and transfers must get accepted at all.
TEST(MC_GIBBS_DRIFT, gibbs_cfcmc_transfer_with_cell_lists_returns_the_recomputed_energy_difference)
{
  const ForceField forceField = makeAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::GibbsSwapCFCMC, 1.0);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", probabilities, true);
  SimulationBox box = SimulationBox(60.0, 60.0, 60.0);
  std::vector<System> systems{
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {40, 40}, 5, MCMoveProbabilities()),
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, {40, 40}, 5, MCMoveProbabilities())};
  setupSerialGibbsCFCMC(systems);
  ASSERT_TRUE(systems[0].cellList().enabled);
  ASSERT_TRUE(systems[1].cellList().enabled);

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem = 0;
  for (int attempt = 0; attempt < 1500; ++attempt)
  {
    const std::size_t component = static_cast<std::size_t>(attempt % 2);
    System& systemA = systems[0].containsTheFractionalMolecule(component) ? systems[0] : systems[1];
    System& systemB = systems[0].containsTheFractionalMolecule(component) ? systems[1] : systems[0];

    // the recomputation rebuilds both lists; every other pair of attempts then drops the list of B, so that the move
    // builds it in the middle of the transfer
    const RunningEnergy beforeA = systemA.computeTotalEnergies();
    const RunningEnergy beforeB = systemB.computeTotalEnergies();
    if (attempt % 4 >= 2) systemB.moleculeCellList.invalidate();

    const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        MC_Moves::GibbsSwapMove_CFCMC(random, systemA, systemB, component, fractionalMoleculeSystem);
    SCOPED_TRACE("attempt " + std::to_string(attempt) + " component " + std::to_string(component));
    EXPECT_TRUE(systemA.verifyCellList());
    EXPECT_TRUE(systemB.verifyCellList());
    if (!delta.has_value()) continue;

    systemA.runningEnergies += delta->first;
    systemB.runningEnergies += delta->second;
    ASSERT_NEAR(delta->first.potentialEnergy(), (systemA.computeTotalEnergies() - beforeA).potentialEnergy(), 1e-6);
    ASSERT_NEAR(delta->second.potentialEnergy(), (systemB.computeTotalEnergies() - beforeB).potentialEnergy(), 1e-6);
  }

  // the transfer (x) sub-move got accepted (statistics live on the box holding the fractional molecule at the time)
  double3 accepted{};
  for (const System& system : systems)
  {
    for (const Component& component : system.components)
    {
      accepted +=
          std::get<MoveStatistics<double3>>(component.mc_moves_statistics[Move::Types::GibbsSwapCFCMC]).totalAccepted;
    }
  }
  EXPECT_GT(accepted.x, 0.0);
}

// Serial Gibbs CFCMC in a methane/CO2 mixture whose first component holds a different number of molecules in each
// box: the fractional CO2 molecule then has a different global molecule index in A and B, and the second component
// adds a charged fractional molecule that follows the flag swap of the first. Exercises the cross-system atom
// swaps (molecule ids must be restored per system) and the chained Ewald sub-steps of the swap/shuffle moves.
namespace
{
// 'withArgon': a third swappable component, so that a flag swap switches two fractional molecules besides the
// selected one and the pair term between those two enters the batched energy difference.
void runMixtureGibbsSwapDrift(Move::Types gibbsSwapMove, bool withArgon = false)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(gibbsSwapMove, 1.0);

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(methane);

  Component co2 = Component::makeCO2(forceField, 1, true);
  co2.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(co2);

  std::vector<Component> components{methane, co2};
  std::vector<std::size_t> vaporCounts{30, 20};
  std::vector<std::size_t> liquidCounts{45, 20};
  if (withArgon)
  {
    Component argon = Component::makeSphericalProbe(forceField, 2, "probe-Ar");
    argon.mc_moves_probabilities = probabilities;
    enableThermodynamicIntegration(argon);
    components.push_back(argon);
    vaporCounts.push_back(15);
    liquidCounts.push_back(15);
  }

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  System systemVapor =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, components, {}, vaporCounts, 5, systemProbabilities);
  System systemLiquid =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, components, {}, liquidCounts, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{500};
  size_t numberOfInitializationCycles{100};
  size_t numberOfEquilibrationCycles{200};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  // for every component exactly one box holds the active fractional molecule (each component has its own flag)
  for (std::size_t componentId = 0; componentId < mc.systems[0].components.size(); ++componentId)
  {
    EXPECT_NE(mc.systems[0].containsTheFractionalMolecule(componentId),
              mc.systems[1].containsTheFractionalMolecule(componentId));
  }
  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);

    for (std::size_t componentId = 0; componentId < s.components.size(); ++componentId)
    {
      const Component &component = s.components[componentId];
      const std::size_t index = s.indexOfFractionalMoleculeForMove(gibbsSwapMove, componentId);
      for (const Atom &atom : s.spanOfMolecule(componentId, index))
      {
        Atom expected = atom;
        if (s.containsTheFractionalMolecule(componentId))
        {
          expected.setScalingToFractional(component.lambdaGC.lambdaValue(), component.lambdaGC.dUdlambdaGroupId);
        }
        else
        {
          expected.setScalingToInactiveFractional();
        }
        EXPECT_TRUE(atom.isFractional);
        EXPECT_EQ(atom.groupId, expected.groupId);
        EXPECT_DOUBLE_EQ(atom.scalingVDW, expected.scalingVDW);
        EXPECT_DOUBLE_EQ(atom.scalingCoulomb, expected.scalingCoulomb);
      }
    }
  }
}
}  // namespace

TEST(MC_GIBBS_DRIFT, mixture_gibbs_cfcmc_unequal_molecule_counts)
{
  runMixtureGibbsSwapDrift(Move::Types::GibbsSwapCFCMC);
}

// With three swappable components the flag swap switches two fractional molecules besides the selected one:
// their mutual pair energy must be counted once in the batched difference (not from both sides against the
// stored state of the other, nor not at all when both are switched on).
TEST(MC_GIBBS_DRIFT, ternary_mixture_gibbs_cfcmc_pair_term_of_the_other_fractional_molecules)
{
  runMixtureGibbsSwapDrift(Move::Types::GibbsSwapCFCMC, true);
}

TEST(MC_GIBBS_DRIFT, ternary_mixture_gibbs_cbcfcmc_pair_term_of_the_other_fractional_molecules)
{
  runMixtureGibbsSwapDrift(Move::Types::GibbsSwapCBCFCMC, true);
}

TEST(MC_GIBBS_DRIFT, mixture_gibbs_cbcfcmc_unequal_molecule_counts)
{
  runMixtureGibbsSwapDrift(Move::Types::GibbsSwapCBCFCMC);
}

// Serial Gibbs CFCMC with an external field: the swap, shuffle and lambda sub-steps of the fractional molecule
// used to leave the field out of their energy differences (the conventional Gibbs swap already carried it). The
// polynomial test field depends on position, so an accepted swap or shuffle without it drifts the running
// energy; the temperature is very high so that the field does not suppress the moves.
namespace
{
void runGibbsSwapExternalFieldDrift(Move::Types gibbsSwapMove)
{
  ForceField forceField = makeZeoliteAlkaneForceField();
  forceField.potentialEnergySurfaceType = ForceField::PotentialEnergySurfaceType::ThirdOrderPolynomialTestFunction;
  forceField.settings.useExternalFieldGrid = false;  // evaluate the field analytically
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(gibbsSwapMove, 1.0);

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(methane);

  SimulationBox box = SimulationBox(20.0, 20.0, 20.0);
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();

  System systemA = System(forceField, box, true, 1.0e7, 1e4, 1.0, {}, {methane}, {}, {20}, 5, systemProbabilities);
  System systemB = System(forceField, box, true, 1.0e7, 1e4, 1.0, {}, {methane}, {}, {30}, 5, systemProbabilities);

  std::vector<System> systems{systemA, systemB};
  MonteCarlo mc = MonteCarlo({300, 0, 100, 100, 1000, 10000, 5000, 5000}, systems, 42uz, 5, false);
  mc.run();

  EXPECT_NE(mc.systems[0].containsTheFractionalMolecule(0), mc.systems[1].containsTheFractionalMolecule(0));
  // the swap (x), shuffle (y) and lambda (z) sub-moves all got accepted
  const MoveStatistics<double3> &statistics =
      std::get<MoveStatistics<double3>>(mc.systems[0].components[0].mc_moves_statistics[gibbsSwapMove]);
  EXPECT_GT(statistics.totalAccepted.x, 0.0);
  EXPECT_GT(statistics.totalAccepted.y, 0.0);
  EXPECT_GT(statistics.totalAccepted.z, 0.0);
  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}
}  // namespace

TEST(MC_GIBBS_DRIFT, gibbs_cfcmc_with_external_field)
{
  runGibbsSwapExternalFieldDrift(Move::Types::GibbsSwapCFCMC);
}

TEST(MC_GIBBS_DRIFT, gibbs_cbcfcmc_with_external_field)
{
  runGibbsSwapExternalFieldDrift(Move::Types::GibbsSwapCBCFCMC);
}

TEST(MC_GIBBS_DRIFT, methane_gibbs_conventional_cfcmc)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsConventionalCFCMCProbabilities();

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(methane);
  methane.lambdaGibbs.computeDUdlambda = true;

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);
  EXPECT_TRUE(systemVapor.usesGibbsConventionalCFCMC());

  System systemLiquid =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

TEST(MC_GIBBS_DRIFT, methane_gibbs_conventional_cfcbmc)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsConventionalCBCFCMCProbabilities();

  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = probabilities;
  enableThermodynamicIntegration(methane);
  methane.lambdaGibbs.computeDUdlambda = true;

  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::GibbsVolume, 0.01);

  System systemVapor =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);
  EXPECT_TRUE(systemVapor.usesGibbsConventionalCFCMC());

  System systemLiquid =
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5, systemProbabilities);

  std::vector<System> systems{systemVapor, systemLiquid};
  size_t numberOfProductionCycles{2000};
  size_t numberOfInitializationCycles{500};
  size_t numberOfEquilibrationCycles{1000};
  size_t printEvery{1000};
  size_t writeBinaryRestartEvery{10000};
  size_t rescaleWangLandauEvery{5000};
  size_t optimizeMCMovesEvery{5000};
  size_t numberOfBlocks{5};
  bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System &s : mc.systems)
  {
    expectNoEnergyDrift(s);
  }
}

// The two fractional molecules of the conventional Gibbs CFCMC move share one lambda: bin_A + bin_B = points - 1,
// so that both boxes cross a boundary of the grid in the same step and one gains the molecule the other loses.
// A pair off that rule (a third box paired with one of the two) had one box cross while the other only changed
// its lambda: a molecule was created or destroyed. Such a pair is left alone; a complementary pair conserves the
// number of molecules through every crossing.
TEST(MC_GIBBS_DRIFT, conventional_conserves_the_number_of_molecules)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = makeGibbsConventionalCFCMCProbabilities();
  methane.lambdaGibbs.computeDUdlambda = true;

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5),
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5)};
  setupSerialGibbsCFCMC(systems);
  const std::size_t lastBin = systems[0].components[0].lambdaGibbs.numberOfSamplePoints - 1;
  ASSERT_EQ(lastBin, 20uz);

  const std::size_t total =
      systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0];

  // off the sum rule: 19 + 10 is not 20
  setGibbsLambda(systems[0], 0, 19);
  setGibbsLambda(systems[1], 0, 10);
  RandomNumber random(42);
  for (std::size_t i = 0; i != 200; ++i)
  {
    EXPECT_FALSE(
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false).has_value());
  }
  EXPECT_EQ(systems[0].components[0].lambdaGibbs.currentBin, 19uz);
  EXPECT_EQ(systems[1].components[0].lambdaGibbs.currentBin, 10uz);
  EXPECT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0],
            total);

  // on it: the crossings transfer a molecule, and the rule holds after every step
  setGibbsLambda(systems[0], 0, 19);
  setGibbsLambda(systems[1], 0, 1);
  systems[0].components[0].mc_moves_statistics.setMaxChange(Move::Types::GibbsConventionalCFCMC,
                                                           double3(0.5, 0.5, 0.5));
  std::size_t transfers = 0;
  for (std::size_t i = 0; i != 2000; ++i)
  {
    const std::size_t before = systems[0].numberOfIntegerMoleculesPerComponent[0];
    const auto delta =
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false);
    if (delta.has_value())
    {
      systems[0].runningEnergies += delta->first;
      systems[1].runningEnergies += delta->second;
    }
    if (systems[0].numberOfIntegerMoleculesPerComponent[0] != before) ++transfers;
    ASSERT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0],
              total);
    ASSERT_EQ(systems[0].components[0].lambdaGibbs.currentBin + systems[1].components[0].lambdaGibbs.currentBin,
              lastBin);
  }
  EXPECT_GT(transfers, 0uz);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}

// The conventional Gibbs CFCMC move draws its lambda step from channel 2 of its statistics, which the
// optimizer tunes on the acceptance counted there. The trials are therefore counted by kind, as in the CFCMC
// swap moves: a pure lambda change on channel 2, a transfer of a whole molecule across a lambda boundary on
// channel 0 (towards box A) or 1 (towards box B). Every move is refused by the bias, so the boxes stay at
// the prepared lambdas and the kind of each trial is set by the sign and size of the drawn step alone.
TEST(MC_GIBBS_DRIFT, conventional_counts_its_trials_on_the_channel_of_their_kind)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = makeGibbsConventionalCFCMCProbabilities();
  methane.lambdaGibbs.computeDUdlambda = true;

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> base{System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5),
                           System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5)};
  setupSerialGibbsCFCMC(base);

  struct Scenario
  {
    std::size_t binA;
    std::size_t binB;
    bool towardsA;  // a boundary crossing moves a molecule towards A (channel 0) or towards B (channel 1)
    bool crossings;
  };
  // complementary pairs (bin_A + bin_B = 20): the two boxes cross a boundary of the grid in the same step
  const std::vector<Scenario> scenarios{{10, 10, false, false}, {19, 1, true, true}, {1, 19, false, true}};
  const std::size_t numberOfTrials = 200;
  for (const Scenario &scenario : scenarios)
  {
    std::vector<System> systems = base;
    setGibbsLambda(systems[0], 0, scenario.binA);
    setGibbsLambda(systems[1], 0, scenario.binB);
    rejectAllBinsExceptCurrent(systems[0].components[0]);
    rejectAllBinsExceptCurrent(systems[1].components[0]);
    const std::size_t integersA = systems[0].numberOfIntegerMoleculesPerComponent[0];
    const std::size_t integersB = systems[1].numberOfIntegerMoleculesPerComponent[0];

    RandomNumber random(42);
    for (std::size_t i = 0; i != numberOfTrials; ++i)
    {
      MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false);
    }
    ASSERT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0], integersA);
    ASSERT_EQ(systems[1].numberOfIntegerMoleculesPerComponent[0], integersB);

    const double3 counts = std::get<MoveStatistics<double3>>(
                               systems[0].components[0].mc_moves_statistics[Move::Types::GibbsConventionalCFCMC])
                               .totalCounts;
    EXPECT_EQ(counts.x + counts.y + counts.z, static_cast<double>(numberOfTrials));
    EXPECT_GT(counts.z, 0.0);
    EXPECT_EQ(counts.x > 0.0, scenario.crossings && scenario.towardsA);
    EXPECT_EQ(counts.y > 0.0, scenario.crossings && !scenario.towardsA);
  }
}

TEST(MC_GIBBS_DRIFT, cbmc_insert_and_delete_boundary)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = makeGibbsConventionalCBCFCMCProbabilities();
  methane.lambdaGibbs.computeDUdlambda = true;
  methane.idealGasRosenbluthWeight = 1.0;

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5),
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {12}, 5)};
  setupSerialGibbsCFCMC(systems);

  // a complementary pair near the boundary: a step of three grid points or more inserts into the first box and
  // deletes from the second
  setGibbsLambda(systems[0], 0, 18);
  setGibbsLambda(systems[1], 0, 2);
  systems[0].components[0].mc_moves_statistics.setMaxChange(Move::Types::GibbsConventionalCBCFCMC,
                                                           double3(0.5, 0.5, 0.5));

  const std::size_t integersA = systems[0].numberOfIntegerMoleculesPerComponent[0];
  const std::size_t integersB = systems[1].numberOfIntegerMoleculesPerComponent[0];

  RandomNumber random(42);
  bool transferred = false;
  for (std::size_t attempt = 0; attempt != 2000 && !transferred; ++attempt)
  {
    const RunningEnergy beforeA = systems[0].computeTotalEnergies();
    const RunningEnergy beforeB = systems[1].computeTotalEnergies();
    favorAllBinsExceptCurrent(systems[0].components[0]);
    favorAllBinsExceptCurrent(systems[1].components[0]);
    const auto delta =
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, true);
    if (!delta.has_value()) continue;
    systems[0].runningEnergies += delta->first;
    systems[1].runningEnergies += delta->second;
    EXPECT_NEAR(delta->first.potentialEnergy(), (systems[0].computeTotalEnergies() - beforeA).potentialEnergy(),
                1e-6);
    EXPECT_NEAR(delta->second.potentialEnergy(), (systems[1].computeTotalEnergies() - beforeB).potentialEnergy(),
                1e-6);
    transferred = systems[0].numberOfIntegerMoleculesPerComponent[0] != integersA;
  }
  ASSERT_TRUE(transferred);
  // one box gained the molecule the other lost
  EXPECT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0],
            integersA + integersB);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}

// The interchange of the serial Gibbs CFCMC swaps under a lambda bias that compensates the physical term: each of
// the two can be far beyond the range of an exponential while their sum decides. The physical acceptance was
// exponentiated (and clamped to exp(+-700)) first and the bias applied to the result: below exp(-700) it was zero
// whatever the bias (a transfer never accepted), above exp(700) the part beyond the clamp was lost. At 1 K the
// energy of an interchange is hundreds of kT either way; with the bias of the receiving box far above it every
// constructed interchange is accepted.
namespace
{
void runGibbsSwapInterchangeUnderCompensatingBias(Move::Types gibbsSwapMove)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(gibbsSwapMove, 1.0);
  auto makeBox = [&](std::size_t numberOfMolecules)
  {
    Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                      {Atom({0, 0, 0}, 0.0, 1.0, 0, type, 0, false, false)}, {}, {}, 5, 21, probabilities,
                      std::nullopt, false);
    return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 1.0, 1e4, 1.0, {}, {methane}, {},
                  {numberOfMolecules}, 5);
  };
  std::vector<System> systems{makeBox(60), makeBox(60)};
  setupSerialGibbsCFCMC(systems);

  auto interchangeCounts = [&]()
  {
    double3 constructed{}, accepted{};
    for (const System &s : systems)
    {
      const MoveStatistics<double3> &statistics =
          std::get<MoveStatistics<double3>>(s.components[0].mc_moves_statistics[gibbsSwapMove]);
      constructed += statistics.totalConstructed;
      accepted += statistics.totalAccepted;
    }
    return std::pair<double, double>(constructed.x, accepted.x);
  };

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem{0};
  std::size_t interchanges = 0;
  std::size_t beyondTheClamp = 0;
  for (std::size_t attempt = 0; attempt < 4000; ++attempt)
  {
    const std::size_t a = systems[0].containsTheFractionalMolecule(0) ? 0 : 1;
    const std::size_t b = 1 - a;
    // the bias of the receiving box far above that of the box that holds the fractional molecule
    std::ranges::fill(systems[a].components[0].lambdaGC.biasFactor, 0.0);
    std::ranges::fill(systems[b].components[0].lambdaGC.biasFactor, 1.0e12);

    const std::pair<double, double> before = interchangeCounts();
    const auto delta =
        (gibbsSwapMove == Move::Types::GibbsSwapCFCMC)
            ? MC_Moves::GibbsSwapMove_CFCMC(random, systems[a], systems[b], 0, fractionalMoleculeSystem)
            : MC_Moves::GibbsSwapMove_CBCFCMC(random, systems[a], systems[b], 0, fractionalMoleculeSystem);
    const std::pair<double, double> after = interchangeCounts();
    if (delta.has_value())
    {
      systems[a].runningEnergies += delta->first;
      systems[b].runningEnergies += delta->second;
    }
    if (after.first == before.first) continue;

    ++interchanges;
    ASSERT_EQ(after.second, before.second + 1.0) << "a constructed interchange was rejected at attempt " << attempt;
    ASSERT_TRUE(delta.has_value());
    // an interchange uphill by more than 700 kT: its physical acceptance alone is below exp(-700)
    if (systems[a].beta * (delta->first.potentialEnergy() + delta->second.potentialEnergy()) > 750.0)
    {
      ++beyondTheClamp;
    }
  }
  EXPECT_GT(interchanges, 0uz);
  EXPECT_GT(beyondTheClamp, 0uz);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}
}  // namespace

TEST(MC_GIBBS_DRIFT, gibbs_cfcmc_interchange_adds_the_lambda_bias_to_the_exponent)
{
  runGibbsSwapInterchangeUnderCompensatingBias(Move::Types::GibbsSwapCFCMC);
}

TEST(MC_GIBBS_DRIFT, gibbs_cbcfcmc_interchange_adds_the_lambda_bias_to_the_exponent)
{
  runGibbsSwapInterchangeUnderCompensatingBias(Move::Types::GibbsSwapCBCFCMC);
}

// The non-CBMC Gibbs CFCMC sub-moves place a molecule at a random position (the fractional shuffle into the other
// box) or raise the scaling of a molecule in place (promotion of the fractional molecule to an integer one, lambda
// change). Like the single-box SwapCFCMC move, they must refuse a trial state inside a blocking pocket: the pocket is
// not part of the energy, so nothing else keeps a randomly placed molecule out of it.
TEST(MC_GIBBS_DRIFT, gibbs_swap_cfcmc_respects_blocked_pockets)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::GibbsSwapCFCMC, 1.0);
  std::vector<System> systems = makePocketGibbsSystems(forceField, probabilities, false);
  setupSerialGibbsCFCMC(systems);
  ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[0]));
  ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[1]));

  RandomNumber random(42);
  std::size_t fractionalMoleculeSystem{0};
  for (std::size_t attempt = 0; attempt < 3000; ++attempt)
  {
    const std::size_t a = systems[0].containsTheFractionalMolecule(0) ? 0 : 1;
    const std::size_t b = 1 - a;
    const auto delta = MC_Moves::GibbsSwapMove_CFCMC(random, systems[a], systems[b], 0, fractionalMoleculeSystem);
    if (delta.has_value())
    {
      systems[a].runningEnergies += delta->first;
      systems[b].runningEnergies += delta->second;
    }
    translateRandomMolecules(random, systems[0], 2);
    translateRandomMolecules(random, systems[1], 2);
    ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[0])) << "after attempt " << attempt;
    ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[1])) << "after attempt " << attempt;
  }

  // the swap (x), shuffle (y) and lambda (z) sub-moves all got accepted (statistics live on the box holding the
  // fractional molecule at the time of the move)
  double3 accepted{};
  for (const System &s : systems)
  {
    accepted += std::get<MoveStatistics<double3>>(s.components[0].mc_moves_statistics[Move::Types::GibbsSwapCFCMC])
                    .totalAccepted;
  }
  EXPECT_GT(accepted.x, 0.0);
  EXPECT_GT(accepted.y, 0.0);
  EXPECT_GT(accepted.z, 0.0);
  EXPECT_NE(systems[0].containsTheFractionalMolecule(0), systems[1].containsTheFractionalMolecule(0));
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}

// Same for the conventional (non-CBMC) Gibbs CFCMC move: a boundary crossing inserts a molecule at a random position
// in one box and rescales the fractional molecule of the other in place.
TEST(MC_GIBBS_DRIFT, gibbs_conventional_cfcmc_respects_blocked_pockets)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  std::vector<System> systems =
      makePocketGibbsSystems(forceField, makeGibbsConventionalCFCMCProbabilities(), true);
  setupSerialGibbsCFCMC(systems);
  ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[0]));
  ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[1]));

  RandomNumber random(42);
  std::size_t minimumIntegerMolecules{systems[0].numberOfIntegerMoleculesPerComponent[0]};
  std::size_t maximumIntegerMolecules{minimumIntegerMolecules};
  for (std::size_t attempt = 0; attempt < 3000; ++attempt)
  {
    const std::size_t a = attempt % 2;
    const std::size_t b = 1 - a;
    const auto delta = MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[a], systems[b], 0, false);
    if (delta.has_value())
    {
      systems[a].runningEnergies += delta->first;
      systems[b].runningEnergies += delta->second;
    }
    translateRandomMolecules(random, systems[0], 2);
    translateRandomMolecules(random, systems[1], 2);
    minimumIntegerMolecules = std::min(minimumIntegerMolecules, systems[0].numberOfIntegerMoleculesPerComponent[0]);
    maximumIntegerMolecules = std::max(maximumIntegerMolecules, systems[0].numberOfIntegerMoleculesPerComponent[0]);
    ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[0])) << "after attempt " << attempt;
    ASSERT_FALSE(anyMoleculeInsideBlockedPockets(systems[1])) << "after attempt " << attempt;
  }

  // molecules were actually exchanged between the boxes
  EXPECT_LT(minimumIntegerMolecules, maximumIntegerMolecules);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_swaps_complete_configuration_only)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particle(forceField, "particle", 1.0, 1.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                           {}, {}, 5, 21);
  const SimulationBox boxA(20.0, 20.0, 20.0);
  const SimulationBox boxB(25.0, 25.0, 25.0);
  System systemA(forceField, boxA, false, 250.0, 1e4, 1.0, {}, {particle}, {}, {2}, 5);
  System systemB(forceField, boxB, false, 450.0, 1e4, 1.0, {}, {particle}, {}, {4}, 7);
  systemA.mc_moves_statistics.setMaxChange(Move::Types::ParallelTempering, 0.123);
  systemB.mc_moves_statistics.setMaxChange(Move::Types::ParallelTempering, 0.456);
  // the box travels with the configuration where it is a coordinate of the state: replicas that sample their
  // volume (two fixed boxes of different volume do not exchange)
  systemA.mc_moves_probabilities.setProbability(Move::Types::VolumeChange, 1.0);
  systemB.mc_moves_probabilities.setProbability(Move::Types::VolumeChange, 1.0);
  systemA.runningEnergies = systemA.computeTotalEnergies();
  systemA.trialEik = systemA.storedEik;
  systemB.runningEnergies = systemB.computeTotalEnergies();
  systemB.trialEik = systemB.storedEik;

  const double temperatureA = systemA.temperature;
  const double betaA = systemA.beta;
  const double temperatureB = systemB.temperature;
  const double betaB = systemB.beta;
  const MCMoveProbabilities probabilitiesA = systemA.mc_moves_probabilities;
  const MCMoveProbabilities probabilitiesB = systemB.mc_moves_probabilities;
  const std::size_t energyBlocksA = systemA.averageEnergies.numberOfBlocks;
  const std::size_t energyBlocksB = systemB.averageEnergies.numberOfBlocks;
  const std::vector<Atom> atomsA = systemA.atomData;
  const std::vector<Atom> atomsB = systemB.atomData;
  const std::vector<Molecule> moleculesA = systemA.moleculeData;
  const std::vector<Molecule> moleculesB = systemB.moleculeData;

  RandomNumber random(7);
  const auto energies = MC_Moves::ParallelTemperingSwap(random, systemA, systemB);
  ASSERT_TRUE(energies.has_value());

  EXPECT_EQ(systemA.temperature, temperatureA);
  EXPECT_EQ(systemA.beta, betaA);
  EXPECT_EQ(systemB.temperature, temperatureB);
  EXPECT_EQ(systemB.beta, betaB);
  EXPECT_EQ(systemA.mc_moves_probabilities, probabilitiesA);
  EXPECT_EQ(systemB.mc_moves_probabilities, probabilitiesB);
  EXPECT_DOUBLE_EQ(systemA.mc_moves_statistics.getMaxChange(Move::Types::ParallelTempering), 0.123);
  EXPECT_DOUBLE_EQ(systemB.mc_moves_statistics.getMaxChange(Move::Types::ParallelTempering), 0.456);
  EXPECT_EQ(systemA.averageEnergies.numberOfBlocks, energyBlocksA);
  EXPECT_EQ(systemB.averageEnergies.numberOfBlocks, energyBlocksB);
  ASSERT_EQ(systemA.atomData.size(), atomsB.size());
  ASSERT_EQ(systemB.atomData.size(), atomsA.size());
  EXPECT_EQ(systemA.atomData.front().position, atomsB.front().position);
  EXPECT_EQ(systemB.atomData.front().position, atomsA.front().position);
  ASSERT_EQ(systemA.moleculeData.size(), moleculesB.size());
  ASSERT_EQ(systemB.moleculeData.size(), moleculesA.size());
  EXPECT_EQ(systemA.moleculeData.front().centerOfMassPosition, moleculesB.front().centerOfMassPosition);
  EXPECT_EQ(systemB.moleculeData.front().centerOfMassPosition, moleculesA.front().centerOfMassPosition);
  EXPECT_EQ(systemA.moleculeData.front().numberOfAtoms, moleculesB.front().numberOfAtoms);
  EXPECT_EQ(systemB.moleculeData.front().numberOfAtoms, moleculesA.front().numberOfAtoms);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 4u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 2u);
  EXPECT_EQ(systemA.simulationBox, boxB);
  EXPECT_EQ(systemB.simulationBox, boxA);
  EXPECT_EQ(systemA.electricField.size(), systemA.atomData.size());
  EXPECT_EQ(systemB.electricField.size(), systemB.atomData.size());
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);

  // the reverse swap has an acceptance probability below one (the Yan & de Pablo fugacity factor
  // penalizes moving the four-molecule configuration back to the colder system); rejections leave
  // the configurations untouched (verified by 'parallel_tempering_rejection_preserves_configuration'),
  // so retry until the swap is accepted
  std::optional<std::pair<RunningEnergy, RunningEnergy>> reverseEnergies{};
  for (std::size_t attempt = 0; attempt < 1024uz && !reverseEnergies.has_value(); ++attempt)
  {
    reverseEnergies = MC_Moves::ParallelTemperingSwap(random, systemA, systemB);
  }
  ASSERT_TRUE(reverseEnergies.has_value());
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 2u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 4u);
  EXPECT_EQ(systemA.simulationBox, boxA);
  EXPECT_EQ(systemB.simulationBox, boxB);
  EXPECT_EQ(systemA.temperature, temperatureA);
  EXPECT_EQ(systemB.temperature, temperatureB);
  EXPECT_DOUBLE_EQ(systemA.mc_moves_statistics.getMaxChange(Move::Types::ParallelTempering), 0.123);
  EXPECT_DOUBLE_EQ(systemB.mc_moves_statistics.getMaxChange(Move::Types::ParallelTempering), 0.456);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

TEST(MC_GIBBS_DRIFT, charged_ewald_boundary_chains_and_rolls_back)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component co2 = Component::makeCO2(forceField, 0, true);
  co2.mc_moves_probabilities = makeGibbsConventionalCFCMCProbabilities();
  co2.lambdaGibbs.computeDUdlambda = true;

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {co2}, {}, {8}, 5),
      System(forceField, box, false, 300.0, 1e4, 1.0, {}, {co2}, {}, {8}, 5)};
  setupSerialGibbsCFCMC(systems);
  setGibbsLambda(systems[0], 0, 19);
  setGibbsLambda(systems[1], 0, 1);
  favorAllBinsExceptCurrent(systems[0].components[0]);
  favorAllBinsExceptCurrent(systems[1].components[0]);

  const RunningEnergy beforeA = systems[0].computeTotalEnergies();
  systems[0].trialEik = systems[0].storedEik;
  const RunningEnergy beforeB = systems[1].computeTotalEnergies();
  systems[1].trialEik = systems[1].storedEik;
  RandomNumber acceptedRandom(42);
  const auto delta =
      MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(acceptedRandom, systems[0], systems[1], 0, false);
  ASSERT_TRUE(delta.has_value());
  systems[0].runningEnergies += delta->first;
  systems[1].runningEnergies += delta->second;

  const RunningEnergy afterA = systems[0].computeTotalEnergies();
  const RunningEnergy afterB = systems[1].computeTotalEnergies();
  EXPECT_NEAR(delta->first.ewald_fourier, (afterA - beforeA).ewald_fourier, 1e-6);
  EXPECT_NEAR(delta->first.ewald_self, (afterA - beforeA).ewald_self, 1e-6);
  EXPECT_NEAR(delta->first.ewald_exclusion, (afterA - beforeA).ewald_exclusion, 1e-6);
  EXPECT_NEAR(delta->second.ewald_fourier, (afterB - beforeB).ewald_fourier, 1e-6);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);

  setGibbsLambda(systems[0], 0, 19);
  setGibbsLambda(systems[1], 0, 1);
  rejectAllBinsExceptCurrent(systems[0].components[0]);
  rejectAllBinsExceptCurrent(systems[1].components[0]);
  const auto storedA = systems[0].storedEik;
  const auto totalA = systems[0].trialEik;
  const auto storedB = systems[1].storedEik;
  const auto totalB = systems[1].trialEik;
  const std::size_t countA = systems[0].numberOfIntegerMoleculesPerComponent[0];
  const std::size_t countB = systems[1].numberOfIntegerMoleculesPerComponent[0];
  const double scalingA = systems[0].spanOfMolecule(
      0, systems[0].indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0))[0].scalingCoulomb;
  const double scalingB = systems[1].spanOfMolecule(
      0, systems[1].indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0))[0].scalingCoulomb;

  RandomNumber rejectedRandom(42);
  EXPECT_FALSE(MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(
                   rejectedRandom, systems[0], systems[1], 0, false)
                   .has_value());
  EXPECT_EQ(systems[0].storedEik, storedA);
  EXPECT_EQ(systems[0].trialEik, totalA);
  EXPECT_EQ(systems[1].storedEik, storedB);
  EXPECT_EQ(systems[1].trialEik, totalB);
  EXPECT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0], countA);
  EXPECT_EQ(systems[1].numberOfIntegerMoleculesPerComponent[0], countB);
  EXPECT_EQ(systems[0].spanOfMolecule(
                0, systems[0].indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0))[0]
                .scalingCoulomb,
            scalingA);
  EXPECT_EQ(systems[1].spanOfMolecule(
                0, systems[1].indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0))[0]
                .scalingCoulomb,
            scalingB);
  expectNoEnergyDrift(systems[0]);
  expectNoEnergyDrift(systems[1]);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_rejection_preserves_configuration)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particle(forceField, "particle", 1.0, 1.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System systemA(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e9, 1.0, {}, {particle}, {}, {2}, 5);
  System systemB(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1.0, 1.0, {}, {particle}, {}, {4}, 5);
  systemA.runningEnergies = systemA.computeTotalEnergies();
  systemA.trialEik = systemA.storedEik;
  systemB.runningEnergies = systemB.computeTotalEnergies();
  systemB.trialEik = systemB.storedEik;
  const auto atomsA = systemA.atomData;
  const auto atomsB = systemB.atomData;
  const SimulationBox boxA = systemA.simulationBox;
  const SimulationBox boxB = systemB.simulationBox;

  RandomNumber random(7);
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  ASSERT_EQ(systemA.atomData.size(), atomsA.size());
  ASSERT_EQ(systemB.atomData.size(), atomsB.size());
  EXPECT_EQ(systemA.atomData.front().position, atomsA.front().position);
  EXPECT_EQ(systemB.atomData.front().position, atomsB.front().position);
  EXPECT_EQ(systemA.simulationBox, boxA);
  EXPECT_EQ(systemB.simulationBox, boxB);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 2u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 4u);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_rejects_different_hamiltonians_before_random_draw)
{
  const ForceField forceFieldA({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                               ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const ForceField forceFieldB({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{10.0, 1.0}},
                               ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particleA(forceFieldA, "particle", 1.0, 1.0, 0.0,
                            {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  const Component particleB(forceFieldB, "particle", 1.0, 1.0, 0.0,
                            {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System systemA(forceFieldA, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particleA}, {}, {2}, 5);
  System systemB(forceFieldB, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particleB}, {}, {2}, 5);
  const std::size_t countA = systemA.numberOfIntegerMoleculesPerComponent[0];
  const std::size_t countB = systemB.numberOfIntegerMoleculesPerComponent[0];

  RandomNumber random(9);
  const std::size_t drawsBefore = random.count;
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  EXPECT_EQ(random.count, drawsBefore);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], countA);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], countB);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_keeps_framework_bundle_fixed)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  const Framework framework = Framework::makeFAU(forceField);
  Component methane = Component::makeMethane(forceField, 0);
  System systemA(forceField, std::nullopt, false, 300.0, 1e4, 1.0, framework, {methane}, {}, {2}, 5);
  System systemB(forceField, std::nullopt, false, 300.0, 1e4, 1.0, framework, {methane}, {}, {4}, 5);
  systemA.runningEnergies = systemA.computeTotalEnergies();
  systemA.trialEik = systemA.storedEik;
  systemB.runningEnergies = systemB.computeTotalEnergies();
  systemB.trialEik = systemB.storedEik;
  const std::vector<Atom> frameworkAtomsA(systemA.spanOfFrameworkAtoms().begin(), systemA.spanOfFrameworkAtoms().end());
  const std::vector<Atom> frameworkAtomsB(systemB.spanOfFrameworkAtoms().begin(), systemB.spanOfFrameworkAtoms().end());
  const double3 mobilePositionA = systemA.spanOfMolecule(0, 0)[0].position;
  const double3 mobilePositionB = systemB.spanOfMolecule(0, 0)[0].position;

  RandomNumber random(11);
  ASSERT_TRUE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  ASSERT_EQ(systemA.spanOfFrameworkAtoms().size(), frameworkAtomsA.size());
  ASSERT_EQ(systemB.spanOfFrameworkAtoms().size(), frameworkAtomsB.size());
  EXPECT_EQ(systemA.spanOfFrameworkAtoms()[0].position, frameworkAtomsA[0].position);
  EXPECT_EQ(systemB.spanOfFrameworkAtoms()[0].position, frameworkAtomsB[0].position);
  EXPECT_EQ(systemA.spanOfMolecule(0, 0)[0].position, mobilePositionB);
  EXPECT_EQ(systemB.spanOfMolecule(0, 0)[0].position, mobilePositionA);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 4u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 2u);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

// Flexible molecules travel with the configuration: their conformation is in the atom positions and
// their topology is in the component, the same in every replica. Equal temperatures and pressures
// make the log-acceptance zero (the activities cancel in the molecule-count term), so the swap is
// certain and can be verified outright.
TEST(MC_GIBBS_DRIFT, parallel_tempering_swaps_flexible_components)
{
  const ForceField forceField = makeAlkaneForceField();
  const Component propane = makeAlkaneFromExample(forceField, 0, "propane", MCMoveProbabilities{});
  ASSERT_FALSE(propane.rigid);
  System systemA(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {propane}, {}, {2}, 5);
  System systemB(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {propane}, {}, {3}, 5);
  systemA.runningEnergies = systemA.computeTotalEnergies();
  systemA.trialEik = systemA.storedEik;
  systemB.runningEnergies = systemB.computeTotalEnergies();
  systemB.trialEik = systemB.storedEik;

  const std::vector<Atom> atomsA = systemA.atomData;
  const std::vector<Atom> atomsB = systemB.atomData;
  ASSERT_EQ(atomsA.size(), 2uz * propane.atoms.size());
  ASSERT_EQ(atomsB.size(), 3uz * propane.atoms.size());

  RandomNumber random(15);
  const auto energies = MC_Moves::ParallelTemperingSwap(random, systemA, systemB);
  ASSERT_TRUE(energies.has_value());

  ASSERT_EQ(systemA.atomData.size(), atomsB.size());
  ASSERT_EQ(systemB.atomData.size(), atomsA.size());
  for (std::size_t i = 0; i < atomsB.size(); ++i)
  {
    EXPECT_EQ(systemA.atomData[i].position, atomsB[i].position);
  }
  for (std::size_t i = 0; i < atomsA.size(); ++i)
  {
    EXPECT_EQ(systemB.atomData[i].position, atomsA[i].position);
  }
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 3u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 2u);
  // the intramolecular terms are in the running energies and must follow the conformations
  EXPECT_NEAR(systemA.runningEnergies.potentialEnergy(), energies->first.potentialEnergy(), 1e-9);
  EXPECT_NEAR(systemB.runningEnergies.potentialEnergy(), energies->second.potentialEnergy(), 1e-9);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_rejects_fractional_state_before_random_draw)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = makeGibbsConventionalCFCMCProbabilities();
  System systemA(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {4}, 5);
  System systemB(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {4}, 5);
  ASSERT_GT(systemA.numberOfFractionalMoleculesPerComponent[0], 0u);
  ASSERT_GT(systemB.numberOfFractionalMoleculesPerComponent[0], 0u);

  RandomNumber random(16);
  const std::size_t drawsBefore = random.count;
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  EXPECT_EQ(random.count, drawsBefore);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_rejects_reaction_definitions_before_random_draw)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particle(forceField, "particle", 1.0, 1.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System systemA(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particle}, {}, {2}, 5);
  System systemB(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particle}, {}, {2}, 5);
  systemA.reactions.list.emplace_back(0, std::vector<std::size_t>{1}, std::vector<std::size_t>{1});
  systemB.reactions.list.emplace_back(0, std::vector<std::size_t>{1}, std::vector<std::size_t>{1});

  RandomNumber random(17);
  const std::size_t drawsBefore = random.count;
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  EXPECT_EQ(random.count, drawsBefore);
}

MCMoveProbabilities makeSwapCBCFCMCProbabilities()
{
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Rotation, 1.0);
  probabilities.setProbability(Move::Types::SwapCBCFCMC, 1.0);
  return probabilities;
}

System makeRigidCFCMCSystem(std::size_t integerMolecules, double temperature, double pressure)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Component methane = Component::makeMethane(forceField, 0);
  methane.mc_moves_probabilities = makeSwapCBCFCMCProbabilities();
  methane.fugacityCoefficient = 1.0;
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, temperature, pressure, 1.0, {}, {methane}, {},
                {integerMolecules}, 5);
  system.components[0].fugacityCoefficient = 1.0;
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;
  return system;
}

void setGCLambdaBin(System& system, std::size_t bin)
{
  Component& component = system.components[0];
  ASSERT_LT(bin, component.lambdaGC.numberOfSamplePoints);
  component.lambdaGC.setCurrentBin(bin);
  const double lambda = component.lambdaGC.lambdaValue();
  const std::size_t fractionalIndex = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, 0);
  for (Atom& atom : system.spanOfMolecule(0, fractionalIndex))
  {
    atom.setScalingToFractional(lambda, component.lambdaGC.dUdlambdaGroupId);
  }
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_cfcmc_log_ratio_is_antisymmetric)
{
  System systemA = makeRigidCFCMCSystem(3, 300.0, 1e4);
  System systemB = makeRigidCFCMCSystem(3, 300.0, 1e4);
  setGCLambdaBin(systemA, 3);
  setGCLambdaBin(systemB, 8);
  systemA.components[0].lambdaGC.biasFactor[3] = 0.25;
  systemA.components[0].lambdaGC.biasFactor[8] = 1.75;
  systemB.components[0].lambdaGC.biasFactor[3] = -0.40;
  systemB.components[0].lambdaGC.biasFactor[8] = 0.60;

  const std::optional<double> forward = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(forward.has_value());
  ASSERT_GT(*forward, 0.0);

  RandomNumber random(20);
  ASSERT_TRUE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());

  const std::optional<double> reverse = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(reverse.has_value());
  EXPECT_NEAR(*forward + *reverse, 0.0, 1.0e-10);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_cfcmc_uses_integer_count_and_cross_bias)
{
  System systemA = makeRigidCFCMCSystem(2, 300.0, 1e4);
  System systemB = makeRigidCFCMCSystem(4, 300.0, 5e4);
  setGCLambdaBin(systemA, 2);
  setGCLambdaBin(systemB, 6);
  systemA.components[0].lambdaGC.biasFactor[2] = 0.10;
  systemA.components[0].lambdaGC.biasFactor[6] = 0.80;
  systemB.components[0].lambdaGC.biasFactor[2] = -0.20;
  systemB.components[0].lambdaGC.biasFactor[6] = 0.30;

  const double energyTerm = (systemB.beta - systemA.beta) *
                            (systemB.runningEnergies.potentialEnergy() - systemA.runningEnergies.potentialEnergy());
  const double activityA = systemA.beta * systemA.pressure;
  const double activityB = systemB.beta * systemB.pressure;
  const double activityTerm = (4.0 - 2.0) * (std::log(activityA) - std::log(activityB));
  const double biasTerm = 0.80 - 0.10 + (-0.20) - 0.30;
  const double volumeTerm =
      (systemB.beta * systemB.pressure - systemA.beta * systemA.pressure) *
      (systemB.simulationBox.volume - systemA.simulationBox.volume);

  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 2u);
  EXPECT_GT(systemA.numberOfMoleculesPerComponent[0], systemA.numberOfIntegerMoleculesPerComponent[0]);
  const std::optional<double> logR = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(logR.has_value());
  EXPECT_NEAR(*logR, energyTerm + activityTerm + biasTerm + volumeTerm, 1.0e-10);
}

// A replica with the anisotropic volume move samples the constant-stress enthalpy
// p V + V_0 sum_a (p_aa - p) (L_a / L_a^0 - 1): the exchange of two boxes changes the deviatoric part as well. With
// p (V_B - V_A) alone the exchange broke the balance under a non-hydrostatic pressure tensor, also between two
// temperatures at one tensor.
TEST(MC_GIBBS_DRIFT, parallel_tempering_exchange_carries_the_deviatoric_work_of_the_anisotropic_volume_move)
{
  System systemA = makeRigidCFCMCSystem(3, 300.0, 1e7);
  System systemB = makeRigidCFCMCSystem(3, 350.0, 1e7);
  ASSERT_FALSE(systemA.framework.has_value());
  for (System* system : {&systemA, &systemB})
  {
    system->mc_moves_probabilities.setProbability(Move::Types::AnisotropicVolumeChange, 1.0);
    system->pressureTensorDiagonal = double3(1.6 * system->pressure, 1.0 * system->pressure, 0.4 * system->pressure);
  }
  // the box of B strained away from the (shared) reference cell, at nearly the same volume
  const SimulationBox reference = systemB.referenceSimulationBox;
  const SimulationBox strained(1.10 * reference.lengthA, 0.95 * reference.lengthB, 0.97 * reference.lengthC);
  const std::optional<RunningEnergy> energyB = MC_Moves::applyTrialVolume(systemB, strained);
  ASSERT_TRUE(energyB.has_value());
  systemB.runningEnergies = energyB.value();
  systemB.trialEik = systemB.storedEik;

  auto enthalpyPressureTerm = [](const System& system, const SimulationBox& box)
  {
    const double3& p = system.pressureTensorDiagonal;
    const double mean = (p.x + p.y + p.z) / 3.0;
    const SimulationBox& h0 = system.referenceSimulationBox;
    return mean * box.volume + h0.volume * ((p.x - mean) * (box.lengthA / h0.lengthA - 1.0) +
                                            (p.y - mean) * (box.lengthB / h0.lengthB - 1.0) +
                                            (p.z - mean) * (box.lengthC / h0.lengthC - 1.0));
  };
  const SimulationBox boxA = systemA.simulationBox;
  const SimulationBox boxB = systemB.simulationBox;
  const double energyTerm = (systemB.beta - systemA.beta) *
                            (systemB.runningEnergies.potentialEnergy() - systemA.runningEnergies.potentialEnergy());
  const double stressTerm = -systemA.beta * (enthalpyPressureTerm(systemA, boxB) - enthalpyPressureTerm(systemA, boxA)) -
                            systemB.beta * (enthalpyPressureTerm(systemB, boxA) - enthalpyPressureTerm(systemB, boxB));
  const double hydrostaticOnly = (systemB.beta * systemB.pressure - systemA.beta * systemA.pressure) *
                                 (boxB.volume - boxA.volume);
  // the deviatoric part is what the test is about
  ASSERT_GT(std::abs(stressTerm - hydrostaticOnly), 1.0e-3);

  const std::optional<double> logR = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(logR.has_value());
  EXPECT_NEAR(*logR, energyTerm + stressTerm, 1.0e-9 * std::max(1.0, std::abs(energyTerm + stressTerm)));

  // Without the anisotropic move the work is the same: the isotropic volume move weighs its boxes with the
  // tensor too once the tensor is not hydrostatic ('MC_Moves::volumeMove'), so that is what the replica samples
  // and what the exchange has to carry. (It was p V with the scalar pressure here, another distribution than
  // the volume move's.)
  for (System* system : {&systemA, &systemB})
  {
    system->mc_moves_probabilities.setProbability(Move::Types::AnisotropicVolumeChange, 0.0);
    system->mc_moves_probabilities.setProbability(Move::Types::VolumeChange, 1.0);
  }
  const std::optional<double> isotropic = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(isotropic.has_value());
  EXPECT_NEAR(*isotropic, energyTerm + stressTerm, 1.0e-9 * std::max(1.0, std::abs(energyTerm + stressTerm)));

  // and a hydrostatic tensor is the scalar pressure, whichever moves are on
  for (System* system : {&systemA, &systemB})
  {
    system->pressureTensorDiagonal = double3(system->pressure, system->pressure, system->pressure);
  }
  const std::optional<double> hydrostatic = MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB);
  ASSERT_TRUE(hydrostatic.has_value());
  EXPECT_NEAR(*hydrostatic, energyTerm + hydrostaticOnly,
              1.0e-9 * std::max(1.0, std::abs(energyTerm + hydrostaticOnly)));
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_cfcmc_swaps_lambda_and_preserves_bias)
{
  System systemA = makeRigidCFCMCSystem(2, 300.0, 1e4);
  System systemB = makeRigidCFCMCSystem(4, 300.0, 1e4);
  setGCLambdaBin(systemA, 4);
  setGCLambdaBin(systemB, 9);
  systemA.components[0].lambdaGC.biasFactor.assign(systemA.components[0].lambdaGC.biasFactor.size(), 0.0);
  systemB.components[0].lambdaGC.biasFactor.assign(systemB.components[0].lambdaGC.biasFactor.size(), 0.0);
  systemA.components[0].lambdaGC.biasFactor[4] = 2.0;
  systemB.components[0].lambdaGC.biasFactor[9] = 3.0;

  const std::vector<double> biasA = systemA.components[0].lambdaGC.biasFactor;
  const std::vector<double> biasB = systemB.components[0].lambdaGC.biasFactor;
  const std::size_t binA = systemA.components[0].lambdaGC.currentBin;
  const std::size_t binB = systemB.components[0].lambdaGC.currentBin;
  const double3 positionA = systemA.spanOfMolecule(0, 0)[0].position;
  const double3 positionB = systemB.spanOfMolecule(0, 0)[0].position;

  RandomNumber random(21);
  std::optional<std::pair<RunningEnergy, RunningEnergy>> accepted{};
  for (std::size_t attempt = 0; attempt < 256uz && !accepted.has_value(); ++attempt)
  {
    accepted = MC_Moves::ParallelTemperingSwap(random, systemA, systemB);
  }
  ASSERT_TRUE(accepted.has_value());
  EXPECT_EQ(systemA.components[0].lambdaGC.currentBin, binB);
  EXPECT_EQ(systemB.components[0].lambdaGC.currentBin, binA);
  EXPECT_EQ(systemA.components[0].lambdaGC.biasFactor, biasA);
  EXPECT_EQ(systemB.components[0].lambdaGC.biasFactor, biasB);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 4u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 2u);
  EXPECT_EQ(systemA.spanOfMolecule(0, 0)[0].position, positionB);
  EXPECT_EQ(systemB.spanOfMolecule(0, 0)[0].position, positionA);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_cfcmc_rejection_preserves_configuration)
{
  System systemA = makeRigidCFCMCSystem(6, 250.0, 1e9);
  System systemB = makeRigidCFCMCSystem(2, 250.0, 1.0);
  setGCLambdaBin(systemA, 1);
  setGCLambdaBin(systemB, 10);
  const auto atomsA = systemA.atomData;
  const auto atomsB = systemB.atomData;
  const std::size_t binA = systemA.components[0].lambdaGC.currentBin;
  const std::size_t binB = systemB.components[0].lambdaGC.currentBin;

  RandomNumber random(22);
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  EXPECT_EQ(systemA.components[0].lambdaGC.currentBin, binA);
  EXPECT_EQ(systemB.components[0].lambdaGC.currentBin, binB);
  EXPECT_EQ(systemA.numberOfIntegerMoleculesPerComponent[0], 6u);
  EXPECT_EQ(systemB.numberOfIntegerMoleculesPerComponent[0], 2u);
  ASSERT_EQ(systemA.atomData.size(), atomsA.size());
  EXPECT_EQ(systemA.atomData.front().position, atomsA.front().position);
  EXPECT_EQ(systemB.atomData.front().position, atomsB.front().position);
  expectNoEnergyDrift(systemA);
  expectNoEnergyDrift(systemB);
}

TEST(MC_GIBBS_DRIFT, parallel_tempering_rejects_mismatched_lambda_grids_before_random_draw)
{
  System systemA = makeRigidCFCMCSystem(2, 300.0, 1e4);
  System systemB = makeRigidCFCMCSystem(2, 300.0, 1e4);
  systemB.components[0].lambdaGC = PropertyLambdaProbabilityHistogram(5, 11);

  RandomNumber random(23);
  const std::size_t drawsBefore = random.count;
  EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, systemA, systemB).has_value());
  EXPECT_EQ(random.count, drawsBefore);
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(systemA, systemB).has_value());
}

// The conventional Gibbs CFCMC move keeps one fractional molecule in each box with lambda_A + lambda_B = 1 and moves
// both along the lambda grid of the histograms by the same step. The sum rule has to hold from the start (also for
// an even number of lambda points, where 0.5 is not a grid point) and after every accepted move, and the number of
// molecules in the two boxes together is a constant of the motion.
TEST(MC_GIBBS_DRIFT, gibbs_conventional_cfcmc_conserves_the_molecules_and_the_lambda_sum_on_an_even_grid)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsConventionalCFCMCProbabilities();
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  Component methane(forceField, "methane", 190.564, 4599200.0, 0.01142,
                    {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, 0, false)}, {}, {}, 5, 20, probabilities, std::nullopt,
                    true);
  methane.lambdaGibbs.computeDUdlambda = true;
  ASSERT_EQ(methane.lambdaGibbs.numberOfSamplePoints, 20uz);

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5),
                              System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5)};
  ASSERT_TRUE(systems[0].usesGibbsConventionalCFCMC());
  setupSerialGibbsCFCMC(systems);
  for (System& system : systems)
  {
    system.components[0].mc_moves_statistics.setMaxChange(Move::Types::GibbsConventionalCFCMC,
                                                          double3(0.25, 0.25, 0.25));
  }

  const auto lambdaSum = [&]()
  { return systems[0].components[0].lambdaGibbs.lambdaValue() + systems[1].components[0].lambdaGibbs.lambdaValue(); };
  const auto molecules = [&]()
  { return systems[0].numberOfMoleculesPerComponent[0] + systems[1].numberOfMoleculesPerComponent[0]; };
  const auto integerMolecules = [&]()
  { return systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0]; };
  EXPECT_NEAR(lambdaSum(), 1.0, 1e-12);
  const std::size_t initialMolecules = molecules();
  const std::size_t initialIntegerMolecules = integerMolecules();

  RandomNumber random(7);
  std::size_t accepted = 0;
  for (std::size_t attempt = 0; attempt < 3000; ++attempt)
  {
    const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false);
    if (!delta.has_value()) continue;
    ++accepted;
    systems[0].runningEnergies += delta->first;
    systems[1].runningEnergies += delta->second;
    ASSERT_NEAR(lambdaSum(), 1.0, 1e-12) << "attempt " << attempt;
    ASSERT_EQ(molecules(), initialMolecules) << "attempt " << attempt;
    ASSERT_EQ(integerMolecules(), initialIntegerMolecules) << "attempt " << attempt;
    // the stored scalings of both fractional molecules are those of the histogram bins
    for (System& system : systems)
    {
      const Component& component = system.components[0];
      const std::size_t fractionalIndex =
          system.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0);
      const Atom& atom = system.spanOfMolecule(0, fractionalIndex)[0];
      EXPECT_NEAR(atom.scalingVDW, Scaling::scalingVDW(component.lambdaGibbs.lambdaValue()), 1e-12)
          << "attempt " << attempt;
    }
  }
  EXPECT_GT(accepted, 100uz);
  for (System& system : systems) expectNoEnergyDrift(system);
}

// The lambda grid of the conventional Gibbs CFCMC move has 'points' live states per molecule count, the bins 0 and
// points - 1 both among them, so a crossing of lambda = 1 or lambda = 0 wraps the bin by 'points' (as the CFCMC swap
// moves do). Wrapped by the lambda period points - 1, a step +d out of the last bin landed in bin d >= 1 and the
// step -d from there ended in bin 0 of the same box without a transfer: the crossing had no reverse, the receiving
// box never arrived in bin 0 and the donating box never in the last bin.
TEST(MC_GIBBS_DRIFT, gibbs_conventional_cfcmc_boundary_crossings_reach_both_ends_of_the_lambda_grid)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsConventionalCFCMCProbabilities();
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  Component methane(forceField, "methane", 190.564, 4599200.0, 0.01142,
                    {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, 0, false)}, {}, {}, 5, 11, probabilities, std::nullopt,
                    true);
  const std::size_t points = methane.lambdaGibbs.numberOfSamplePoints;
  ASSERT_EQ(points, 11uz);

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5),
                              System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5)};
  setupSerialGibbsCFCMC(systems);
  for (System& system : systems)
  {
    system.components[0].mc_moves_statistics.setMaxChange(Move::Types::GibbsConventionalCFCMC,
                                                          double3(0.5, 0.5, 0.5));
  }

  const auto bin = [&](std::size_t box) { return systems[box].components[0].lambdaGibbs.currentBin; };
  const auto integers = [&](std::size_t box) { return systems[box].numberOfIntegerMoleculesPerComponent[0]; };

  RandomNumber random(31);
  std::size_t receiverInFirstBin = 0, donorInLastBin = 0, transfers = 0;
  for (std::size_t attempt = 0; attempt < 20000; ++attempt)
  {
    const std::array<std::size_t, 2> integersBefore{integers(0), integers(1)};
    const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false);
    if (!delta.has_value()) continue;
    systems[0].runningEnergies += delta->first;
    systems[1].runningEnergies += delta->second;
    ASSERT_EQ(bin(0) + bin(1), points - 1uz) << "attempt " << attempt;
    if (integers(0) == integersBefore[0]) continue;

    ++transfers;
    const std::size_t receiver = integers(0) > integersBefore[0] ? 0uz : 1uz;
    if (bin(receiver) == 0uz) ++receiverInFirstBin;
    if (bin(1uz - receiver) == points - 1uz) ++donorInLastBin;
  }
  EXPECT_GT(transfers, 50uz);
  EXPECT_GT(receiverInFirstBin, 0uz);
  // both boxes cross together, so the two counts are of the same transfers
  EXPECT_EQ(receiverInFirstBin, donorInLastBin);
  for (System& system : systems) expectNoEnergyDrift(system);
}

// A lambda grid of a single point: every step of the conventional Gibbs CFCMC move crosses an end of the lambda
// path (PropertyLambdaProbabilityHistogram::selectNewBin) and transfers a whole molecule. With the step clamped
// to the lambda period (zero for one point) the move was a permanent no-op.
TEST(MC_GIBBS_DRIFT, gibbs_conventional_cfcmc_on_a_single_lambda_point_transfers_molecules)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  MCMoveProbabilities probabilities = makeGibbsConventionalCFCMCProbabilities();
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  Component methane(forceField, "methane", 190.564, 4599200.0, 0.01142,
                    {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, 0, false)}, {}, {}, 5, 1, probabilities, std::nullopt,
                    true);
  ASSERT_EQ(methane.lambdaGibbs.numberOfSamplePoints, 1uz);

  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<System> systems{System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5),
                              System(forceField, box, false, 300.0, 1e4, 1.0, {}, {methane}, {}, {40}, 5)};
  setupSerialGibbsCFCMC(systems);

  const auto molecules = [&]()
  { return systems[0].numberOfMoleculesPerComponent[0] + systems[1].numberOfMoleculesPerComponent[0]; };
  const auto integerMolecules = [&]()
  { return systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0]; };
  const std::size_t initialMolecules = molecules();
  const std::size_t initialIntegerMolecules = integerMolecules();

  RandomNumber random(13);
  std::size_t accepted = 0;
  for (std::size_t attempt = 0; attempt < 3000; ++attempt)
  {
    const std::size_t integersBefore = systems[0].numberOfIntegerMoleculesPerComponent[0];
    const std::optional<std::pair<RunningEnergy, RunningEnergy>> delta =
        MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, systems[0], systems[1], 0, false);
    if (!delta.has_value()) continue;
    ++accepted;
    systems[0].runningEnergies += delta->first;
    systems[1].runningEnergies += delta->second;
    ASSERT_EQ(molecules(), initialMolecules) << "attempt " << attempt;
    ASSERT_EQ(integerMolecules(), initialIntegerMolecules) << "attempt " << attempt;
    // every accepted move is a transfer
    EXPECT_NE(systems[0].numberOfIntegerMoleculesPerComponent[0], integersBefore) << "attempt " << attempt;
  }
  EXPECT_GT(accepted, 100uz);
  for (System& system : systems) expectNoEnergyDrift(system);
}

// The tail-correction counts per dU/dlambda group follow the group ids of the atoms. The setup switches the
// placeholder of the inactive box off (group id zero): the counts were left as they were when the placeholder was
// created with the group of its lambda, so that box started with the counts of a fractional molecule it does not
// hold.
TEST(MC_GIBBS_DRIFT, the_inactive_box_of_a_serial_gibbs_swap_starts_without_tail_counts_of_the_fractional_group)
{
  const ForceField forceField = makeAlkaneForceField();
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::GibbsSwapCFCMC, 1.0);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", probabilities, true);
  SimulationBox box = SimulationBox(40.0, 40.0, 40.0);
  std::vector<System> systems{
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane}, {}, {20}, 5, MCMoveProbabilities()),
      System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane}, {}, {20}, 5, MCMoveProbabilities())};
  setupSerialGibbsCFCMC(systems);

  auto groupCount = [](const System &system)
  {
    double count = 0.0;
    for (const std::vector<double> &group : system.fractionalPseudoAtomCountsPerGroup)
      count += std::accumulate(group.begin(), group.end(), 0.0);
    return count;
  };
  ASSERT_TRUE(systems[0].containsTheFractionalMolecule(0));
  ASSERT_FALSE(systems[1].containsTheFractionalMolecule(0));
  // the three atoms of the active fractional molecule, and none in the box of the placeholder
  EXPECT_DOUBLE_EQ(groupCount(systems[0]), 3.0);
  EXPECT_DOUBLE_EQ(groupCount(systems[1]), 0.0);
}

// A system is not exchanged with itself. The drivers that advance each system on its own lane hand the swap the
// one system twice, and so did a run of a single system: the exchange was always accepted and the molecules of
// the system came out of it twice over.
TEST(MC_GIBBS_DRIFT, a_system_is_not_tempered_against_itself)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particle(forceField, "particle", 1.0, 1.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particle}, {}, {4}, 5);
  system.runningEnergies = system.computeTotalEnergies();
  system.trialEik = system.storedEik;
  const auto atoms = system.atomData;

  RandomNumber random(3);
  for (std::size_t attempt = 0; attempt < 4; ++attempt)
  {
    EXPECT_FALSE(MC_Moves::ParallelTemperingSwap(random, system, system).has_value());
  }
  ASSERT_EQ(system.atomData.size(), atoms.size());
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    EXPECT_EQ(system.atomData[i].position, atoms[i].position);
  }
}

// Conventional Gibbs CFCMC of an ideal gas in two boxes: whole molecules and a fractional molecule in each box,
// whose lambdas add up to one. At either end of the lambda the fractional molecule of one box is whole and that of
// the other decoupled, so the two boxes hold the whole molecules and one more between them, n in all. Both ends are
// states of the Gibbs ensemble of the n molecules, and both are sampled, with the weight that makes the two the
// same ensemble ('System::gibbsConventionalEndpointWeight'):
//
//  - at fixed volumes a molecule is in box A with the probability V_A / (V_A + V_B): the molecules of A are
//    binomially distributed, <M_A> = n V_A / (V_A + V_B);
//  - with volume exchange every number of molecules of A from 0 to n is as likely as every other, <M_A> = n / 2,
//    and <V_A> = V / 2.
//
// With the end at lambda = 0 alone and no weight, the chain visits a state in proportion to 1 / (N_A! N_B!) of its
// whole molecules, and a box reported (n - 1) / 2 molecules. With the weight 1 / (N' + 1) and still one end, the
// state in which the other box is empty was never sampled (its fractional molecule is whole at that end): seven
// molecules in two equal boxes gave 441 / 127 = 3.47 per box, a single molecule was never seen in either box, and
// with volume exchange the two volumes added up to (n + 1) / (n + 2) of the total.
namespace
{
struct ConventionalGibbsAverages
{
  std::array<double, 2> molecules{};       // <M> per box
  std::array<double, 2> volumeFraction{};  // <V> / (V_A + V_B) per box
  std::vector<double> distribution;        // P(M_A = k), k = 0..n
};

ConventionalGibbsAverages runIdealGasConventionalGibbs(std::array<std::size_t, 2> wholeMolecules,
                                                       std::array<double, 2> boxLengths, bool volumeExchange,
                                                       std::size_t steps, std::size_t seed)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}}, {{0.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 2.0, 2.0, 2.0, false, false, false);
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(Move::Types::GibbsConventionalCFCMC, 1.0);
  MCMoveProbabilities systemProbabilities{};
  if (volumeExchange) systemProbabilities.setProbability(Move::Types::GibbsVolume, 1.0);
  auto makeBox = [&](std::size_t box)
  {
    const Component component(forceField, "A", 64.0, 1.0e6, 0.02,
                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                              std::nullopt, false);
    return System(forceField, SimulationBox(boxLengths[box], boxLengths[box], boxLengths[box]), false, 300.0, 1e4,
                  1.0, {}, {component}, {}, {wholeMolecules[box]}, 5, systemProbabilities);
  };
  std::vector<System> boxes{makeBox(0), makeBox(1)};
  MonteCarlo mc({0, 0, 0, 0, 1000, 10000, 5000, 5000}, boxes, 42uz, 5, false);
  mc.setup();
  std::vector<System>& systems = mc.systems;
  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();
    system.mc_moves_statistics.setMaxChange(Move::Types::GibbsVolume, 1.0);
  }
  EXPECT_TRUE(systems[0].usesGibbsConventionalCFCMC());
  EXPECT_EQ(systems[0].volumeFluctuates(), volumeExchange);
  const std::size_t n = wholeMolecules[0] + wholeMolecules[1] + 1uz;

  RandomNumber random(seed);
  ConventionalGibbsAverages averages;
  averages.distribution.assign(n + 1uz, 0.0);
  std::array<double, 2> sumOfWeights{};
  for (std::size_t step = 0; step != steps; ++step)
  {
    if (volumeExchange && random.uniform() < 0.3)
    {
      if (const auto delta = MC_Moves::GibbsVolumeMove(random, systems[0], systems[1], 0))
      {
        systems[0].runningEnergies += delta->first;
        systems[1].runningEnergies += delta->second;
      }
    }
    else
    {
      const std::size_t i = random.uniform_integer(0, 1);
      System& a = systems[i];
      System& b = systems[1 - i];
      System::shareGibbsConventionalState(a, b);
      if (const auto delta = MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(random, a, b, 0, false))
      {
        a.runningEnergies += delta->first;
        b.runningEnergies += delta->second;
      }
    }
    System::shareGibbsConventionalState(systems[0], systems[1]);
    EXPECT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0],
              n - 1uz);
    const double totalVolume = systems[0].simulationBox.volume + systems[1].simulationBox.volume;
    const std::array<double, 2> weights{systems[0].weight(), systems[1].weight()};
    // the two boxes are sampled in the same states, and with the same weight (at fixed volumes up to the ratio of
    // the volumes, a constant of the run: the factor 1 / V of the box of the decoupled molecule is taken off where
    // the volume changes only)
    const double ratio = volumeExchange ? 1.0 : systems[0].simulationBox.volume / systems[1].simulationBox.volume;
    EXPECT_NEAR(weights[0], ratio * weights[1], 1.0e-9 * std::max(weights[0], ratio * weights[1]));
    if (!(weights[0] > 0.0)) continue;
    const std::array<std::size_t, 2> molecules{systems[0].numberOfSampledMoleculesPerComponent()[0],
                                               systems[1].numberOfSampledMoleculesPerComponent()[0]};
    // in a sampled state the two boxes hold all of the molecules
    EXPECT_EQ(molecules[0] + molecules[1], n);
    for (std::size_t box = 0; box != 2; ++box)
    {
      sumOfWeights[box] += weights[box];
      averages.molecules[box] += weights[box] * static_cast<double>(molecules[box]);
      averages.volumeFraction[box] += weights[box] * systems[box].simulationBox.volume / totalVolume;
    }
    averages.distribution[molecules[0]] += weights[0];
  }
  for (std::size_t box = 0; box != 2; ++box)
  {
    EXPECT_GT(sumOfWeights[box], 0.0);
    averages.molecules[box] /= sumOfWeights[box];
    averages.volumeFraction[box] /= sumOfWeights[box];
  }
  for (double& p : averages.distribution) p /= sumOfWeights[0];
  return averages;
}
}  // namespace

TEST(MC_GIBBS_DRIFT, ideal_gas_conventional_gibbs_cfcmc_counts_the_molecules_of_both_boxes)
{
  // seven molecules in two equal boxes: 7 / 2 each, binomially distributed
  const ConventionalGibbsAverages averages = runIdealGasConventionalGibbs({3, 3}, {30.0, 30.0}, false, 800000, 11);
  EXPECT_NEAR(averages.molecules[0], 3.5, 0.06);
  EXPECT_NEAR(averages.molecules[1], 3.5, 0.06);
  EXPECT_NEAR(averages.molecules[0] + averages.molecules[1], 7.0, 1.0e-9);
  const std::array<double, 8> binomial{1.0, 7.0, 21.0, 35.0, 35.0, 21.0, 7.0, 1.0};
  for (std::size_t k = 0; k != 8; ++k)
  {
    EXPECT_NEAR(averages.distribution[k], binomial[k] / 128.0, 0.012) << "M_A = " << k;
  }
  // the states that one end of the lambda does not reach are there
  EXPECT_GT(averages.distribution[0], 0.003);
  EXPECT_GT(averages.distribution[7], 0.003);
}

TEST(MC_GIBBS_DRIFT, a_single_molecule_of_conventional_gibbs_cfcmc_is_in_either_box)
{
  // no whole molecules: the one molecule is the fractional molecule of the box where it is whole
  const ConventionalGibbsAverages averages = runIdealGasConventionalGibbs({0, 0}, {30.0, 30.0}, false, 400000, 5);
  EXPECT_NEAR(averages.molecules[0], 0.5, 0.03);
  EXPECT_NEAR(averages.molecules[1], 0.5, 0.03);
  EXPECT_NEAR(averages.distribution[0], 0.5, 0.03);
  EXPECT_NEAR(averages.distribution[1], 0.5, 0.03);
}

TEST(MC_GIBBS_DRIFT, conventional_gibbs_cfcmc_in_boxes_of_unequal_volume_follows_the_volumes)
{
  // V_A = 8 V_B (the ratio of the two ends of the lambda, at fixed volumes too): three molecules, 8 / 9 of them
  // in A
  const ConventionalGibbsAverages averages = runIdealGasConventionalGibbs({1, 1}, {30.0, 15.0}, false, 800000, 23);
  EXPECT_NEAR(averages.molecules[0], 3.0 * 8.0 / 9.0, 0.04);
  EXPECT_NEAR(averages.molecules[1], 3.0 * 1.0 / 9.0, 0.04);
  for (std::size_t k = 0; k != 4; ++k)
  {
    const double expected = std::array<double, 4>{1.0, 24.0, 192.0, 512.0}[k] / 729.0;
    EXPECT_NEAR(averages.distribution[k], expected, 0.02) << "M_A = " << k;
  }
}

TEST(MC_GIBBS_DRIFT, conventional_gibbs_cfcmc_with_volume_exchange_keeps_the_molecules_and_the_volume)
{
  // two molecules and volume exchange: 0, 1 and 2 molecules in A are equally likely, and each box has half of
  // the volume
  const ConventionalGibbsAverages averages = runIdealGasConventionalGibbs({1, 0}, {30.0, 30.0}, true, 1200000, 17);
  EXPECT_NEAR(averages.molecules[0], 1.0, 0.04);
  EXPECT_NEAR(averages.molecules[1], 1.0, 0.04);
  for (std::size_t k = 0; k != 3; ++k) EXPECT_NEAR(averages.distribution[k], 1.0 / 3.0, 0.03) << "M_A = " << k;
  EXPECT_NEAR(averages.volumeFraction[0], 0.5, 0.02);
  EXPECT_NEAR(averages.volumeFraction[1], 0.5, 0.02);
  EXPECT_NEAR(averages.volumeFraction[0] + averages.volumeFraction[1], 1.0, 1.0e-9);
}

// What a box knows of the other box of the pair is brought up to date by the drivers, and is nothing where the
// boxes have no conventional Gibbs CFCMC move: the weight of a configuration is then as it was.
TEST(MC_GIBBS_DRIFT, a_box_without_conventional_gibbs_moves_has_no_partner_weight)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}}, {{0.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 2.0, 2.0, 2.0, false, false, false);
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(Move::Types::Translation, 1.0);
  const Component component(forceField, "A", 64.0, 1.0e6, 0.02,
                            {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                            std::nullopt, false);
  std::vector<System> systems{
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {component}, {}, {3}, 5),
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {component}, {}, {7}, 5)};
  const double before = systems[0].weight();
  System::shareGibbsConventionalState(systems[0], systems[1]);
  EXPECT_FALSE(systems[0].gibbsConventionalFractionalMoleculeIsWhole(0));
  EXPECT_EQ(systems[0].gibbsConventionalPartnerBias(0), nullptr);
  EXPECT_EQ(systems[0].weight(), before);
}
