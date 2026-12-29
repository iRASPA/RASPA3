#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import double3;
import double4;
import atom;
import int3;
import json;
import forcefield;
import framework;
import component;
import system;
import monte_carlo;
import simulationbox;
import running_energy;
import mc_moves_move_types;
import mc_moves_probabilities;
import reaction;
import reactions;
import mc_moves_reaction_common;
import mc_moves_reaction;
import mc_moves_reaction_cfcmc;
import mc_moves_reaction_cbcfcmc;
import mc_moves_reaction_conventional_cfcmc;
import mc_moves_reaction_conventional_cbcfcmc;
import randomnumbers;
import property_lambda_probability_histogram;

namespace
{

constexpr double kReactionDriftVDWCutoff = 50.0;
constexpr size_t kReactionDriftCycles = 20;
constexpr size_t kReactionDriftInitializationCycles = 5;
constexpr size_t kReactionDriftEquilibrationCycles = 5;
constexpr size_t kReactionDriftSingleMoveAttempts = 250;

ForceField makeAlkaneForceField()
{
  return ForceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false}, {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                    {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, kReactionDriftVDWCutoff,
                    kReactionDriftVDWCutoff, 12.0, true, true, false);
}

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
                    ForceField::MixingRule::Lorentz_Berthelot, kReactionDriftVDWCutoff, kReactionDriftVDWCutoff, 12.0,
                    true, false, true);
}

Move::Types reactionMoveFromProbabilities(const MCMoveProbabilities& probabilities)
{
  if (probabilities.getProbability(Move::Types::ReactionCFCMC) > 0.0) return Move::Types::ReactionCFCMC;
  if (probabilities.getProbability(Move::Types::ReactionCBCFCMC) > 0.0) return Move::Types::ReactionCBCFCMC;
  if (probabilities.getProbability(Move::Types::ReactionConventionalCFCMC) > 0.0)
    return Move::Types::ReactionConventionalCFCMC;
  if (probabilities.getProbability(Move::Types::ReactionConventionalCBCFCMC) > 0.0)
    return Move::Types::ReactionConventionalCBCFCMC;
  return Move::Types::ReactionCBMC;
}

// Prefer rigid geometries for long conventional CFCMC drift runs (higher lambda-change acceptance).
// Flexible conventional CFCMC is covered by the dedicated flexible_* tests and fractional-order tests.
bool usesConventionalReactionGrowth(const MCMoveProbabilities& probabilities)
{
  return probabilities.getProbability(Move::Types::ReactionCFCMC) > 0.0 ||
         probabilities.getProbability(Move::Types::ReactionConventionalCFCMC) > 0.0;
}

Component makeAlkaneFromExample(const ForceField& forceField, std::size_t componentId, std::string_view name,
                                const MCMoveProbabilities& probabilities, bool rigid)
{
  nlohmann::json definition = nlohmann::json::parse(molecule_fixtures::alkaneJson(name));
  if (rigid)
  {
    // The flexible growth templates have coincident coordinates. Supply the all-trans reference geometry
    // before the component reader constructs the rigid body frame and determines its inertia.
    constexpr double bondLength = 1.54;
    constexpr double halfBendAngle = 57.0 * std::numbers::pi / 180.0;
    const double stepX = bondLength * std::sin(halfBendAngle);
    const double stepY = bondLength * std::cos(halfBendAngle);
    auto& sites = definition.at("pseudoAtoms");
    std::vector<std::size_t> wholeMolecule(sites.size());
    std::iota(wholeMolecule.begin(), wholeMolecule.end(), 0uz);
    for (const std::size_t i : wholeMolecule)
    {
      sites[i][1] = {static_cast<double>(i) * stepX, static_cast<double>(i % 2) * stepY, 0.0};
    }
    definition["RigidBodies"] = {wholeMolecule};
  }
  TemporaryFile file(std::string(name) + ".json", definition.dump());
  return Component(Component::Type::Adsorbate, componentId, forceField, std::string(name), file.stemPath().string(), 5,
                   21, probabilities, std::nullopt, false);
}

void checkEnergyDrift(System& s)
{
  constexpr double tolerance = 1e-6;
  constexpr double derivativeTolerance = 2e-6;
  RunningEnergy recomputedEnergies = s.computeTotalEnergies();
  RunningEnergy drift = s.runningEnergies - recomputedEnergies;

  EXPECT_NEAR(drift.potentialEnergy(), 0.0, tolerance);
  EXPECT_NEAR(drift.externalFieldVDW, 0.0, tolerance);
  EXPECT_NEAR(drift.frameworkMoleculeVDW, 0.0, tolerance);
  EXPECT_NEAR(drift.moleculeMoleculeVDW, 0.0, tolerance);
  EXPECT_NEAR(drift.externalFieldCharge, 0.0, tolerance);
  EXPECT_NEAR(drift.frameworkMoleculeCharge, 0.0, tolerance);
  EXPECT_NEAR(drift.moleculeMoleculeCharge, 0.0, tolerance);
  EXPECT_NEAR(drift.ewald_fourier, 0.0, tolerance);
  EXPECT_NEAR(drift.ewald_self, 0.0, tolerance);
  EXPECT_NEAR(drift.ewald_exclusion, 0.0, tolerance);
  EXPECT_NEAR(drift.intraVDW, 0.0, tolerance);
  EXPECT_NEAR(drift.intraCoul, 0.0, tolerance);
  EXPECT_NEAR(drift.tail, 0.0, tolerance);
  EXPECT_NEAR(drift.polarization, 0.0, tolerance);
  EXPECT_NEAR(drift.totalDudlambdaVDW(), 0.0, derivativeTolerance);
  EXPECT_NEAR(drift.totalDudlambdaCharge(), 0.0, derivativeTolerance);
  EXPECT_NEAR(drift.totalDudlambdaEwald(), 0.0, derivativeTolerance);
}

System makeMultiComponentReactionSystem(const MCMoveProbabilities& systemProbabilities,
                                        std::vector<std::size_t> reactantStoichiometry,
                                        std::vector<std::size_t> productStoichiometry,
                                        std::vector<std::size_t> initialCounts)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  const bool rigid = usesConventionalReactionGrowth(systemProbabilities);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities, rigid);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities, rigid);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {}, std::move(initialCounts),
                         5, systemProbabilities);

  Reaction reaction(0, std::move(reactantStoichiometry), std::move(productStoichiometry));
  reaction.reactionMove = reactionMoveFromProbabilities(systemProbabilities);
  system.reactions.list.push_back(reaction);
  return system;
}

System makePropaneButaneReactionSystem(const MCMoveProbabilities& systemProbabilities)
{
  return makeMultiComponentReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {40, 20});
}

System makeCO2N2SerialReactionSystem(const MCMoveProbabilities& systemProbabilities,
                                     std::vector<std::size_t> reactantStoichiometry,
                                     std::vector<std::size_t> productStoichiometry,
                                     std::vector<std::size_t> initialCounts)
{
  TemporaryDirectory fixtureDir;
  fixtureDir.write("force_field.json", molecule_fixtures::kCo2N2ForceFieldJson);
  fixtureDir.write("CO2.json", molecule_fixtures::kCO2Json);
  fixtureDir.write("N2.json", molecule_fixtures::kN2Json);

  ForceField forceField = ForceField::readForceField(fixtureDir.path().string(), "force_field.json").value();
  forceField.chargeMethod = ForceField::ChargeMethod::Ewald;
  forceField.useCharge = true;
  forceField.cutOffFrameworkVDW = kReactionDriftVDWCutoff;
  forceField.cutOffMoleculeVDW = kReactionDriftVDWCutoff;
  forceField.cutOffCoulomb = 12.0;
  SimulationBox box = SimulationBox(40.0, 40.0, 40.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  Component co2(Component::Type::Adsorbate, 0, forceField, "CO2", (fixtureDir.path() / "CO2").string(), 5, 21,
                componentProbabilities, std::nullopt, false);
  Component n2(Component::Type::Adsorbate, 1, forceField, "N2", (fixtureDir.path() / "N2").string(), 5, 21,
               componentProbabilities, std::nullopt, false);
  co2.lnPartitionFunction = 55.0;
  n2.lnPartitionFunction = 53.0;

  System system = System(forceField, box, false, 300.0, 101300.0, 1.0, {}, {co2, n2}, {}, std::move(initialCounts), 5,
                         systemProbabilities);

  Reaction reaction(0, std::move(reactantStoichiometry), std::move(productStoichiometry));
  reaction.reactionMove = reactionMoveFromProbabilities(systemProbabilities);
  system.reactions.list.push_back(reaction);
  return system;
}

System makeCO2N2TwoSerialReactionSystem(const MCMoveProbabilities& systemProbabilities,
                                        std::vector<std::size_t> initialCounts,
                                        std::vector<std::size_t> secondReactants = {2, 0},
                                        std::vector<std::size_t> secondProducts = {0, 2})
{
  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, std::move(initialCounts));
  Reaction reaction2(1, std::move(secondReactants), std::move(secondProducts));
  reaction2.reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list.push_back(reaction2);
  return system;
}

System makeMixedParallelSerialReactionSystem(const MCMoveProbabilities& systemProbabilities)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  const bool rigid = usesConventionalReactionGrowth(systemProbabilities);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities, rigid);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities, rigid);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {},
                         std::vector<std::size_t>{40, 0}, 5, systemProbabilities);

  Reaction parallelReaction(0, {2, 0}, {0, 2});
  parallelReaction.reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list.push_back(parallelReaction);

  Reaction serialReaction(1, {2, 0}, {0, 2});
  serialReaction.reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list.push_back(serialReaction);
  return system;
}

System makeTwoParallelReactionSystem(const MCMoveProbabilities& systemProbabilities)
{
  System system = makePropaneButaneReactionSystem(systemProbabilities);

  Reaction reaction2(1, {2, 0}, {0, 2});
  reaction2.reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list.push_back(reaction2);
  return system;
}

System makeZeoliteMultiComponentReactionSystem(const MCMoveProbabilities& systemProbabilities,
                                               std::vector<std::size_t> reactantStoichiometry,
                                               std::vector<std::size_t> productStoichiometry,
                                               std::vector<std::size_t> initialCounts)
{
  const ForceField forceField = makeZeoliteAlkaneForceField();
  Framework f = Framework::makeFAU(forceField, int3(1, 1, 1));

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);

  const bool rigid = usesConventionalReactionGrowth(systemProbabilities);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities, rigid);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities, rigid);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  System system = System(forceField, std::nullopt, false, 500.0, 1e4, 1.0, {f}, {propane, butane}, {},
                         std::move(initialCounts), 5, systemProbabilities);

  Reaction reaction(0, std::move(reactantStoichiometry), std::move(productStoichiometry));
  reaction.reactionMove = reactionMoveFromProbabilities(systemProbabilities);
  system.reactions.list.push_back(reaction);
  return system;
}

System makeZeolitePropaneButaneReactionSystem(const MCMoveProbabilities& systemProbabilities)
{
  return makeZeoliteMultiComponentReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {12, 6});
}

void runReactionDriftTest(std::vector<System> systems)
{
  const size_t numberOfProductionCycles{kReactionDriftCycles};
  const size_t numberOfInitializationCycles{kReactionDriftInitializationCycles};
  const size_t numberOfEquilibrationCycles{kReactionDriftEquilibrationCycles};
  const size_t printEvery{1000};
  const size_t writeBinaryRestartEvery{10000};
  const size_t rescaleWangLandauEvery{5000};
  const size_t optimizeMCMovesEvery{5000};
  const size_t numberOfBlocks{5};
  const bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System& s : mc.systems)
  {
    checkEnergyDrift(s);
  }
}

void runReactionBoundaryDriftTest(std::vector<System> systems)
{
  const size_t numberOfProductionCycles{kReactionDriftCycles};
  const size_t numberOfInitializationCycles{kReactionDriftInitializationCycles};
  const size_t numberOfEquilibrationCycles{kReactionDriftEquilibrationCycles};
  const size_t printEvery{1000};
  const size_t writeBinaryRestartEvery{10000};
  const size_t rescaleWangLandauEvery{5000};
  const size_t optimizeMCMovesEvery{5000};
  const size_t numberOfBlocks{5};
  const bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System& s : mc.systems)
  {
    checkEnergyDrift(s);
  }
}

}  // namespace

TEST(MC_REACTION_DRIFT, reaction_cbmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 1.0);

  runReactionDriftTest({makePropaneButaneReactionSystem(systemProbabilities)});
}

TEST(MC_REACTION_DRIFT, reaction_flexible_group_growth_allows_conventional_ideal_gas_and_cbmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);
  System system = makePropaneButaneReactionSystem(systemProbabilities);
  ASSERT_FALSE(system.components[0].rigid);

  RandomNumber conventionalRandom(42);
  RandomNumber cbmcRandom(42);
  const std::vector<std::size_t> stoichiometry{1, 0};
  const std::vector<std::pair<std::size_t, std::size_t>> exclusions;
  const auto conventional = MC_Moves::ReactionCommon::growMoleculeGroupInsertion(
      conventionalRandom, system, stoichiometry, exclusions, 0.5, true, 1, false);
  const auto cbmc = MC_Moves::ReactionCommon::growMoleculeGroupInsertion(
      cbmcRandom, system, stoichiometry, exclusions, 0.5, true, 1, true);

  ASSERT_TRUE(conventional.has_value());
  EXPECT_EQ(conventional->logRosenbluthWeight, 0.0);
  EXPECT_EQ(conventional->rosenbluthWeight(), 1.0);
  ASSERT_TRUE(cbmc.has_value());
  EXPECT_NE(cbmc->logRosenbluthWeight, 0.0);
}

// The conventional (non-CBMC) group insertion places each molecule at a random position; like the CBMC growth it
// must refuse a position inside a blocking pocket of that molecule's component.
TEST(MC_REACTION_DRIFT, reaction_group_insertion_respects_blocked_pockets)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);
  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  ASSERT_TRUE(system.framework.has_value());
  // Attached after construction (the initial grow refuses pockets); a sphere of radius 40 A covers the whole FAU cell
  system.components[0].blockingPockets.push_back(double4(0.5, 0.5, 0.5, 40.0));

  const std::vector<std::pair<std::size_t, std::size_t>> exclusions;
  for (const bool useCBMC : {false, true})
  {
    RandomNumber random(42);
    // a component whose whole box is blocked can not be inserted
    EXPECT_FALSE(MC_Moves::ReactionCommon::growMoleculeGroupInsertion(random, system, std::vector<std::size_t>{1, 0},
                                                                      exclusions, 0.5, true, 1, useCBMC)
                     .has_value());
    EXPECT_FALSE(MC_Moves::ReactionCommon::growMoleculeGroupInsertion(random, system, std::vector<std::size_t>{1, 1},
                                                                      exclusions, 1.0, false, 0, useCBMC)
                     .has_value());
    // the pocket belongs to component 0 only: component 1 is inserted as before
    bool inserted = false;
    for (std::size_t attempt = 0; attempt < 50 && !inserted; ++attempt)
    {
      inserted = MC_Moves::ReactionCommon::growMoleculeGroupInsertion(random, system, std::vector<std::size_t>{0, 1},
                                                                       exclusions, 0.5, true, 1, useCBMC)
                     .has_value();
    }
    EXPECT_TRUE(inserted);
  }
}

TEST(MC_REACTION_DRIFT, reaction_flexible_creates_fractional_slots_for_serial_and_parallel)
{
  MCMoveProbabilities serialProbabilities = MCMoveProbabilities();
  serialProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);
  System serialSystem = makePropaneButaneReactionSystem(serialProbabilities);
  serialSystem.reactions.list[0].reactionMove = Move::Types::ReactionCFCMC;
  serialSystem.createReactionFractionalMolecules();
  ASSERT_FALSE(serialSystem.reactions.list[0].reactantFractionalMoleculeIds.empty());
  ASSERT_FALSE(serialSystem.reactions.list[0].reactantFractionalMoleculeIds[0].empty());
  serialSystem.runningEnergies = serialSystem.computeTotalEnergies();
  RandomNumber serialRandom(42);
  // Must not early-reject solely because participating components are flexible.
  (void)MC_Moves::ReactionCommon::serialReactionMove(
      serialRandom, serialSystem, serialSystem.reactions.list[0], Move::Types::ReactionCFCMC, false,
      MC_Moves::ReactionCommon::SerialMoveKind::LambdaChange);

  MCMoveProbabilities parallelProbabilities = MCMoveProbabilities();
  parallelProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 1.0);
  System parallelSystem = makePropaneButaneReactionSystem(parallelProbabilities);
  parallelSystem.reactions.list[0].reactionMove = Move::Types::ReactionConventionalCFCMC;
  parallelSystem.createReactionFractionalMolecules();
  ASSERT_FALSE(parallelSystem.reactions.list[0].reactantFractionalMoleculeIds.empty());
  ASSERT_FALSE(parallelSystem.reactions.list[0].reactantFractionalMoleculeIds[0].empty());
  parallelSystem.runningEnergies = parallelSystem.computeTotalEnergies();
  RandomNumber parallelRandom(42);
  (void)MC_Moves::reactionMove_ConventionalCFCMC(parallelRandom, parallelSystem);
}

TEST(MC_REACTION_DRIFT, reaction_serial_move_filters_exact_reaction_type)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 0.5);
  System system = makeCO2N2TwoSerialReactionSystem(systemProbabilities, {60, 20});
  system.reactions.list[0].reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list[1].reactionMove = Move::Types::ReactionCBCFCMC;
  system.createReactionFractionalMolecules();

  constexpr double initialLambda = 0.25;
  for (Reaction& reaction : system.reactions.list)
  {
    reaction.currentLambda = initialLambda;
    // the lambda steps run along the grid of the bias histogram: a maximum change of several grid spacings
    reaction.maximumLambdaChange = 0.2;
    reaction.lambdaSwitchPoint = 2.0;
    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  }
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(42);
  // The selected reaction can return to its starting bin. Check the whole walk for changes to either reaction.
  bool selectedMoved = false;
  for (int attempt = 0; attempt < 100; ++attempt)
  {
    if (const std::optional<RunningEnergy> delta = MC_Moves::reactionMove_CFCMC(random, system))
    {
      system.runningEnergies += delta.value();
    }
    if (system.reactions.list[0].currentLambda != initialLambda) selectedMoved = true;
    EXPECT_DOUBLE_EQ(system.reactions.list[1].currentLambda, initialLambda) << "attempt " << attempt;
  }

  EXPECT_TRUE(selectedMoved);
  checkEnergyDrift(system);
}

TEST(MC_REACTION_DRIFT, reaction_parallel_move_filters_exact_reaction_type)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 0.5);
  System system = makeTwoParallelReactionSystem(systemProbabilities);
  system.reactions.list[0].reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list[1].reactionMove = Move::Types::ReactionConventionalCBCFCMC;
  system.createReactionFractionalMolecules();

  // No fractional molecule stands on another molecule. The first of them is drawn from the same stream the first
  // molecule of the system was, onto the very same point: the energy of a pair at no separation was not a number,
  // which no overlap test sees, and the placement was accepted.
  {
    const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
    double closest = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < atoms.size(); ++i)
      for (std::size_t j = i + 1; j < atoms.size(); ++j)
        if (atoms[i].moleculeId != atoms[j].moleculeId)
          closest = std::min(closest, system.simulationBox.applyPeriodicBoundaryConditions(
                                          atoms[i].position - atoms[j].position).length());
    EXPECT_GT(closest, 0.5);
  }

  constexpr double initialLambda = 0.5;
  for (Reaction& reaction : system.reactions.list)
  {
    reaction.currentLambda = initialLambda;
    reaction.maximumLambdaChange = 0.05;
    MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, reaction.currentLambda);
  }
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(42);
  bool selectedMoved = false;
  for (int attempt = 0; attempt < 100; ++attempt)
  {
    if (const std::optional<RunningEnergy> delta = MC_Moves::reactionMove_ConventionalCFCMC(random, system))
    {
      system.runningEnergies += delta.value();
    }
    if (system.reactions.list[0].currentLambda != initialLambda) selectedMoved = true;
    EXPECT_DOUBLE_EQ(system.reactions.list[1].currentLambda, initialLambda) << "attempt " << attempt;
  }

  EXPECT_TRUE(selectedMoved);
  checkEnergyDrift(system);
}

// A CBMC reaction next to a parallel Rx/CFC reaction: the fractional molecules of the latter are part of the
// Hamiltonian (coupled with lambda / 1 - lambda) and the inserted and deleted whole molecules interact with them.
// Those interactions must be in the acceptance rule and in the running energies of the CBMC reaction move.
TEST(MC_REACTION_DRIFT, reaction_cbmc_sees_the_fractional_molecules_of_another_reaction)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 0.5);
  System system = makeTwoParallelReactionSystem(systemProbabilities);
  system.reactions.list[0].reactionMove = Move::Types::ReactionCBMC;
  system.reactions.list[1].reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.createReactionFractionalMolecules();

  Reaction& fractionalReaction = system.reactions.list[1];
  fractionalReaction.currentLambda = 0.5;
  MC_Moves::ReactionCommon::setReactionFractionalScaling(system, fractionalReaction, fractionalReaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();

  // the fractional molecules carry a non-zero interaction with the whole molecules
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  std::vector<Atom> fractionalAtoms{};
  for (const Atom& atom : atoms)
  {
    if (atom.isFractional) fractionalAtoms.push_back(atom);
  }
  ASSERT_FALSE(fractionalAtoms.empty());

  RandomNumber random(42);
  std::size_t accepted = 0;
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    if (const std::optional<RunningEnergy> delta = MC_Moves::reactionMove_CBMC(random, system))
    {
      system.runningEnergies += delta.value();
      ++accepted;
    }
  }
  EXPECT_GT(accepted, 0uz);
  checkEnergyDrift(system);
}

// the same, interleaved with the lambda moves of the fractional reaction and the component moves in a full run
TEST(MC_REACTION_DRIFT, reaction_cbmc_mixed_with_parallel_cfcmc_reaction)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 0.5);
  System system = makeTwoParallelReactionSystem(systemProbabilities);
  system.reactions.list[0].reactionMove = Move::Types::ReactionCBMC;
  system.reactions.list[1].reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.createReactionFractionalMolecules();
  system.reactions.list[1].currentLambda = 0.5;
  system.reactions.list[1].maximumLambdaChange = 0.05;
  MC_Moves::ReactionCommon::setReactionFractionalScaling(system, system.reactions.list[1], 0.5);
  system.runningEnergies = system.computeTotalEnergies();

  runReactionDriftTest({std::move(system)});
}

void setupLambdaOnlyReaction(System& system)
{
  for (Component& component : system.components)
  {
    component.mc_moves_probabilities = MCMoveProbabilities();
  }
  system.rescaleMoveProbabilities();

  Reaction& reaction = system.reactions.list[0];
  reaction.currentLambda = 0.5;
  reaction.maximumLambdaChange = 0.05;
  MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupLambdaOnlyReaction(system);
  runReactionDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_cbmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupLambdaOnlyReaction(system);
  runReactionDriftTest({std::move(system)});
}

void setupBoundaryCrossingReaction(System& system)
{
  for (Component& component : system.components)
  {
    component.mc_moves_probabilities = MCMoveProbabilities();
  }
  system.rescaleMoveProbabilities();

  Reaction& reaction = system.reactions.list[0];
  reaction.currentLambda = 0.85;
  reaction.maximumLambdaChange = 0.3;
  MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();
}

void setupCBMCStoichiometryBoundaryReaction(System& system) { system.runningEnergies = system.computeTotalEnergies(); }

TEST(MC_REACTION_DRIFT, reaction_cfcmc_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.reactions.list[0].currentLambda = 0.85;
  system.createReactionFractionalMolecules();
  setupBoundaryCrossingReaction(system);
  runReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_cbmc_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.reactions.list[0].currentLambda = 0.85;
  system.createReactionFractionalMolecules();
  setupBoundaryCrossingReaction(system);
  runReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cbmc_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 1.0);

  System system = makeMultiComponentReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {4, 2});
  setupCBMCStoichiometryBoundaryReaction(system);
  runReactionDriftTest({std::move(system)});
}

void setupSerialLambdaOnlyReaction(System& system)
{
  for (Component& component : system.components)
  {
    component.mc_moves_probabilities = MCMoveProbabilities();
  }
  system.rescaleMoveProbabilities();

  Reaction& reaction = system.reactions.list[0];
  reaction.currentLambda = 0.25;
  reaction.maximumLambdaChange = 0.05;
  reaction.lambdaSwitchPoint = 2.0;
  MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();
}

void setupSerialWholeMoleculeReaction(System& system)
{
  for (Component& component : system.components)
  {
    component.mc_moves_probabilities = MCMoveProbabilities();
  }
  system.rescaleMoveProbabilities();

  Reaction& reaction = system.reactions.list[0];
  reaction.currentLambda = 0.85;
  reaction.maximumLambdaChange = 0.05;
  reaction.lambdaSwitchPoint = 0.5;
  MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();
}

void setupSerialBoundaryCrossingReaction(System& system, bool fromAboveSwitchPoint = false)
{
  for (Component& component : system.components)
  {
    component.mc_moves_probabilities = MCMoveProbabilities();
  }
  system.rescaleMoveProbabilities();

  Reaction& reaction = system.reactions.list[0];
  reaction.currentLambda = fromAboveSwitchPoint ? 0.55 : 0.45;
  reaction.maximumLambdaChange = 0.3;
  reaction.lambdaSwitchPoint = 0.5;
  MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.runningEnergies = system.computeTotalEnergies();
}

void runSerialReactionBoundaryDriftTest(std::vector<System> systems)
{
  const size_t numberOfProductionCycles{kReactionDriftCycles};
  const size_t numberOfInitializationCycles{kReactionDriftInitializationCycles};
  const size_t numberOfEquilibrationCycles{kReactionDriftEquilibrationCycles};
  const size_t printEvery{1000};
  const size_t writeBinaryRestartEvery{10000};
  const size_t rescaleWangLandauEvery{5000};
  const size_t optimizeMCMovesEvery{5000};
  const size_t numberOfBlocks{5};
  const bool outputToFiles{false};

  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, printEvery,
                             writeBinaryRestartEvery, rescaleWangLandauEvery, optimizeMCMovesEvery}, systems, 42uz,
                             numberOfBlocks, outputToFiles);

  mc.run();

  for (System& s : mc.systems)
  {
    checkEnergyDrift(s);
  }
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_lambda)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_whole_molecule)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialWholeMoleculeReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_whole_molecule)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialWholeMoleculeReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_whole_molecule_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system, true);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_whole_molecule_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system, true);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_multi_stoichiometry_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_multi_stoichiometry)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_multi_stoichiometry_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_multi_stoichiometry)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_mixed_reactants)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_no_heal_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  RandomNumber random(42);
  for (int move = 0; move < 500; ++move)
  {
    std::optional<RunningEnergy> delta = MC_Moves::reactionMove_CFCMC(random, system);
    if (delta)
    {
      system.runningEnergies += delta.value();
    }
  }
  checkEnergyDrift(system);
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_multi)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {50, 25});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_mixed_reactants_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_multi_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {50, 25});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_mixed_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {40, 30});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_two_reactions_init)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  Reaction reaction2(1, {0, 0}, {0, 0});
  reaction2.reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list.push_back(reaction2);
  EXPECT_EQ(system.reactions.list.size(), 2uz);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();
  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_two_reactions_full)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2TwoSerialReactionSystem(systemProbabilities, {60, 20});
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();
  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));
}

// regression test: two serial reactions with different stoichiometries ({2,0}->{0,2} and {1,1}->{2,0}).
// when reaction 0 flips to the product side its CO2 fractional molecules disappear, and the fractional
// molecule indices of reaction 1 must shift down accordingly. stale static indices made reaction 1 point
// into the integer-molecule region, so the same molecule could be treated as fractional and integer at
// once (NaN in the Ewald exclusion difference).
TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_two_reactions_side_flip_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeCO2N2TwoSerialReactionSystem(systemProbabilities, {60, 20}, {1, 1}, {2, 0});
  for (Reaction& reaction : system.reactions.list)
  {
    reaction.reactionMove = Move::Types::ReactionCBCFCMC;
  }
  system.createReactionFractionalMolecules();

  for (Reaction& reaction : system.reactions.list)
  {
    reaction.currentLambda = 0.45;
    reaction.maximumLambdaChange = 0.3;
    reaction.lambdaSwitchPoint = 0.5;
    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  }
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(42);
  for (int move = 0; move < 1000; ++move)
  {
    std::optional<RunningEnergy> delta = MC_Moves::reactionMove_CBCFCMC(random, system);
    if (delta)
    {
      system.runningEnergies += delta.value();
    }
    ASSERT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));

    // the active fractional molecule ids of every serial reaction must lie inside the fractional region
    for (const Reaction& reaction : system.reactions.list)
    {
      const std::vector<std::vector<std::size_t>>& activeIds = reaction.fractionalSideIsReactants
                                                                   ? reaction.reactantFractionalMoleculeIds
                                                                   : reaction.productFractionalMoleculeIds;
      for (std::size_t componentId = 0; componentId < activeIds.size(); ++componentId)
      {
        for (const std::size_t moleculeId : activeIds[componentId])
        {
          ASSERT_LT(moleculeId, system.numberOfFractionalMoleculesPerComponent[componentId]);
        }
      }
    }
  }
  system.checkMoleculeIds();
  checkEnergyDrift(system);
}

// serial and parallel Rx/CFC reactions can coexist in one system; each reaction declares the move
// that drives it and gets slots in the corresponding fractional-molecule region
TEST(MC_REACTION_DRIFT, reaction_mixed_parallel_serial_fractionals_init)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 0.5);

  System system = makeMixedParallelSerialReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();

  const Reaction& parallelReaction = system.reactions.list[0];
  const Reaction& serialReaction = system.reactions.list[1];
  EXPECT_TRUE(parallelReaction.isParallelRxCFC());
  EXPECT_TRUE(serialReaction.isSerialRxCFC());
  EXPECT_EQ(parallelReaction.reactantFractionalMoleculeIds[0].size(), 2uz);
  EXPECT_EQ(parallelReaction.productFractionalMoleculeIds[1].size(), 2uz);
  EXPECT_EQ(serialReaction.reactantFractionalMoleculeIds[0].size(), 2uz);
  EXPECT_TRUE(serialReaction.productFractionalMoleculeIds[0].empty());
  EXPECT_TRUE(serialReaction.productFractionalMoleculeIds[1].empty());
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[0][0], 2uz);
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[0][1], 2uz);
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[1][0], 2uz);
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[1][1], 2uz);

  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));
}

// A parallel Rx/CFC reaction has fractional molecules of both sides and no lambda at which all are decoupled. The
// averages are taken at the two ends of its path, where the molecules of one side are whole (and are counted as
// molecules) and those of the other are not there, each end with the weight that makes the two together the
// ensemble of whole molecules: exp(-bias) prod_i (q_i V)^c_i N_i! / (N_i + c_i)! for c_i coupled molecules, over
// the number of ends that reach the composition. (The averages were taken at lambda = 0 alone, with the reactant
// fractional molecules interacting in full and not counted.)
TEST(MC_REACTION_DRIFT, parallel_reaction_ends_count_their_coupled_fractional_molecules)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  // 2 propane <-> 2 butane, 40 and 20 molecules, ln q = 1 for both
  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  Reaction& reaction = system.reactions.list[0];
  ASSERT_TRUE(reaction.isParallelRxCFC());
  const std::vector<std::size_t> whole = system.numberOfIntegerMoleculesPerComponent;
  ASSERT_EQ(whole, (std::vector<std::size_t>{40uz, 20uz}));
  const std::size_t last = reaction.lambda.numberOfSamplePoints - 1uz;
  const double volume = system.simulationBox.volume;

  reaction.lambda.currentBin = 0uz;
  EXPECT_EQ(system.numberOfSampledMoleculesPerComponent(), (std::vector<std::size_t>{42uz, 20uz}));
  const double reactantEnd = system.parallelReactionEndpointWeight(nullptr);
  EXPECT_GT(system.weight(), 0.0);

  reaction.lambda.currentBin = last;
  EXPECT_EQ(system.numberOfSampledMoleculesPerComponent(), (std::vector<std::size_t>{40uz, 22uz}));
  const double productEnd = system.parallelReactionEndpointWeight(nullptr);
  EXPECT_GT(system.weight(), 0.0);

  reaction.lambda.currentBin = last / 2uz;
  EXPECT_EQ(system.numberOfSampledMoleculesPerComponent(), whole);
  EXPECT_EQ(system.parallelReactionEndpointWeight(nullptr), 0.0);
  EXPECT_EQ(system.weight(), 0.0);
  // (its own histogram and dU/dlambda are sampled at every lambda of its own)
  EXPECT_EQ(system.parallelReactionEndpointWeight(&reaction.lambda), 1.0);

  // (q V)^2 / ((N + 1) (N + 2)), with the constant exp(-(2 ln q + 2 ln q) / 2) taken off, over the two ends that
  // reach each composition
  EXPECT_NEAR(reactantEnd / (0.5 * volume * volume / (41.0 * 42.0)), 1.0, 1.0e-12);
  EXPECT_NEAR(productEnd / (0.5 * volume * volume / (21.0 * 22.0)), 1.0, 1.0e-12);

  // a bias at an end is taken off there
  reaction.lambda.biasFactor[last] = 1.5;
  reaction.lambda.currentBin = last;
  EXPECT_NEAR(system.parallelReactionEndpointWeight(nullptr) / productEnd, std::exp(-1.5), 1.0e-12);
}

TEST(MC_REACTION_DRIFT, reaction_parallel_two_reactions_init)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makeTwoParallelReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();

  EXPECT_EQ(system.reactions.list.size(), 2uz);
  EXPECT_EQ(system.reactions.list[0].reactantFractionalMoleculeIds[0].size(), 2uz);
  EXPECT_EQ(system.reactions.list[1].reactantFractionalMoleculeIds[0].size(), 2uz);
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[0][0], 2uz);
  EXPECT_EQ(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC[1][0], 2uz);

  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_mixed)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {40, 30});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_four_stoichiometry_single_reaction)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {4, 0}, {0, 4}, {60, 20});
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();
  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));
}

TEST(MC_REACTION_DRIFT, reaction_cbmc_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 1.0);

  runReactionDriftTest({makeZeolitePropaneButaneReactionSystem(systemProbabilities)});
}

TEST(MC_REACTION_DRIFT, reaction_cbmc_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 1.0);

  System system = makeZeoliteMultiComponentReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {4, 2});
  setupCBMCStoichiometryBoundaryReaction(system);
  runReactionDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupLambdaOnlyReaction(system);
  runReactionDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_cbmc_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupLambdaOnlyReaction(system);
  runReactionDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupBoundaryCrossingReaction(system);
  runReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_cfcmc_cbmc_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupBoundaryCrossingReaction(system);
  runReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_mixed_reactants_zeolite_boundary)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialBoundaryCrossingReaction(system);
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_cbmc_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_mixed_reactants_zeolite)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeZeolitePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;
  runSerialReactionBoundaryDriftTest({std::move(system)});
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_whole_molecule_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialWholeMoleculeReaction(system);

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCBCFCMC, true,
        MC_Moves::ReactionCommon::SerialMoveKind::WholeMoleculeReaction);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->ewald_exclusion, actualDelta.ewald_exclusion, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial whole-molecule reaction move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_fractional_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCFCMC, false,
        MC_Moves::ReactionCommon::SerialMoveKind::FractionalReaction);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->ewald_exclusion, actualDelta.ewald_exclusion, 1e-6);
      EXPECT_NEAR(delta->ewald_fourier, actualDelta.ewald_fourier, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial fractional reaction move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_co2_n2_ewald_lambda_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {60, 20});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCFCMC, false,
        MC_Moves::ReactionCommon::SerialMoveKind::LambdaChange);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->ewald_exclusion, actualDelta.ewald_exclusion, 1e-6);
      EXPECT_NEAR(delta->ewald_fourier, actualDelta.ewald_fourier, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial lambda move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_multi_stoichiometry_lambda_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCFCMC, false,
        MC_Moves::ReactionCommon::SerialMoveKind::LambdaChange);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->tail, actualDelta.tail, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial lambda move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_multi_stoichiometry_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCBCFCMC, true,
        MC_Moves::ReactionCommon::SerialMoveKind::FractionalReaction);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->tail, actualDelta.tail, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial fractional reaction move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_fractional_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCBCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);
  system.reactions.list[0].lambdaSwitchPoint = 0.5;

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCBCFCMC, true,
        MC_Moves::ReactionCommon::SerialMoveKind::FractionalReaction);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      EXPECT_NEAR(delta->moleculeMoleculeVDW, actualDelta.moleculeMoleculeVDW, 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial fractional reaction move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

TEST(MC_REACTION_DRIFT, reaction_serial_cfcmc_lambda_single_move_drift)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  setupSerialLambdaOnlyReaction(system);

  checkEnergyDrift(system);

  RandomNumber random(42);
  for (std::size_t attempt = 0; attempt < kReactionDriftSingleMoveAttempts; ++attempt)
  {
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = MC_Moves::ReactionCommon::serialReactionMove(
        random, system, system.reactions.list[0], Move::Types::ReactionCFCMC, false,
        MC_Moves::ReactionCommon::SerialMoveKind::LambdaChange);
    if (delta)
    {
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      EXPECT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      checkEnergyDrift(system);
      return;
    }
  }
  FAIL() << "No accepted serial lambda move in " << kReactionDriftSingleMoveAttempts << " attempts";
}

namespace
{

// deterministic per-accept drift check for the conventional (parallel) reaction CFCMC moves,
// including the lambda boundary crossings (ForwardInsert / BackwardDelete)
void runConventionalBoundaryPerMoveDrift(bool useCBMC)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(
      useCBMC ? Move::Types::ReactionConventionalCBCFCMC : Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makePropaneButaneReactionSystem(systemProbabilities);
  // Set the target lambda before creating the fractional molecules: creation grows them at the
  // effective coupling, so the overlap check during growth is only meaningful at the actual lambda.
  // Creating ghosts at the default lambda 0 and rescaling to 0.85 afterwards can start the run from
  // an unresolvable hard overlap (at lambda >= 0.5 the staged schedule fully couples the VDW).
  system.reactions.list[0].currentLambda = 0.85;
  system.createReactionFractionalMolecules();
  setupBoundaryCrossingReaction(system);

  checkEnergyDrift(system);

  RandomNumber random(42);
  int accepted = 0;
  for (int attempt = 0; attempt < 600; ++attempt)
  {
    const double lambdaBefore = system.reactions.list[0].currentLambda;
    RunningEnergy beforeRecomputed = system.computeTotalEnergies();
    std::optional<RunningEnergy> delta = useCBMC ? MC_Moves::reactionMove_ConventionalCBCFCMC(random, system)
                                                 : MC_Moves::reactionMove_ConventionalCFCMC(random, system);
    if (delta)
    {
      ++accepted;
      SCOPED_TRACE(testing::Message() << "attempt " << attempt << " accept " << accepted << " lambda " << lambdaBefore
                                      << " -> " << system.reactions.list[0].currentLambda);
      system.runningEnergies += delta.value();
      RunningEnergy afterRecomputed = system.computeTotalEnergies();
      RunningEnergy actualDelta = afterRecomputed - beforeRecomputed;
      ASSERT_NEAR(delta->potentialEnergy(), actualDelta.potentialEnergy(), 1e-6);
      ASSERT_NEAR(delta->moleculeMoleculeVDW, actualDelta.moleculeMoleculeVDW, 1e-6);
      ASSERT_NEAR(delta->tail, actualDelta.tail, 1e-6);
      ASSERT_NEAR(delta->intraVDW, actualDelta.intraVDW, 1e-6);
    }
  }
  EXPECT_GT(accepted, 0);
  checkEnergyDrift(system);
}

}  // namespace

TEST(MC_REACTION_DRIFT, reaction_cfcmc_boundary_per_move_drift) { runConventionalBoundaryPerMoveDrift(false); }

TEST(MC_REACTION_DRIFT, reaction_cfcmc_cbmc_boundary_per_move_drift) { runConventionalBoundaryPerMoveDrift(true); }

// Thermodynamic integration for a parallel (conventional) Rx/CFC reaction: reactants are coupled at
// (1 - lambda) and products at lambda, tracked in two separate dU/dlambda groups. The combined
// derivative returned by System::reactionDUdlambda must match the finite difference of the total
// potential energy with respect to the reaction lambda.
TEST(MC_REACTION_DRIFT, reaction_parallel_dudlambda_finite_difference)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {30, 10});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();

  Reaction& reaction = system.reactions.list[0];
  ASSERT_NE(reaction.dUdlambdaGroup(true), 0);
  ASSERT_NE(reaction.dUdlambdaGroup(false), 0);
  ASSERT_NE(reaction.dUdlambdaGroup(true), reaction.dUdlambdaGroup(false));

  // one lambda in the VDW segment [0, 0.5] and one in the Coulomb segment [0.5, 1]
  for (const double lambda : {0.23, 0.77})
  {
    MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, lambda);
    reaction.currentLambda = lambda;
    system.runningEnergies = system.computeTotalEnergies();
    const double analytic = system.reactionDUdlambda(reaction);

    const double delta = 1e-6;
    MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, lambda + 0.5 * delta);
    const double forward = system.computeTotalEnergies().potentialEnergy();
    MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, lambda - 0.5 * delta);
    const double backward = system.computeTotalEnergies().potentialEnergy();
    const double finiteDifference = (forward - backward) / delta;

    EXPECT_NEAR(analytic, finiteDifference, 1e-3) << "lambda " << lambda;

    // restore the central state for the next iteration
    MC_Moves::ReactionCommon::setReactionFractionalScaling(system, reaction, lambda);
  }
}

// reactionLambdaNormalize shifts both serial Rx/CFC histograms, so the minimum must span both sides
// whichever one is active: otherwise the inactive side turns negative.
TEST(MC_REACTION_DRIFT, reaction_serial_lambda_min_bias_spans_both_sides)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  for (const bool fractionalSideIsReactants : {true, false})
  {
    System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {30, 10});
    Reaction& reaction = system.reactions.list[0];
    reaction.fractionalSideIsReactants = fractionalSideIsReactants;

    PropertyLambdaProbabilityHistogram& active =
        fractionalSideIsReactants ? reaction.lambda : reaction.lambdaProductSide;
    PropertyLambdaProbabilityHistogram& inactive =
        fractionalSideIsReactants ? reaction.lambdaProductSide : reaction.lambda;
    std::fill(active.biasFactor.begin(), active.biasFactor.end(), 5.0);
    std::fill(inactive.biasFactor.begin(), inactive.biasFactor.end(), 7.0);
    active.biasFactor[3] = 2.0;
    inactive.biasFactor[4] = 0.5;
    const double crossSideDifference = inactive.biasFactor[3] - active.biasFactor[3];

    const double minBias = system.reactionLambdaMinBias();
    EXPECT_DOUBLE_EQ(minBias, 0.5);

    system.reactionLambdaNormalize(minBias);
    EXPECT_DOUBLE_EQ(*std::ranges::min_element(inactive.biasFactor), 0.0);
    EXPECT_DOUBLE_EQ(*std::ranges::min_element(active.biasFactor), 1.5);
    // the serial side-switch acceptance depends on this difference
    EXPECT_DOUBLE_EQ(inactive.biasFactor[3] - active.biasFactor[3], crossSideDifference);
  }
}

// Each serial Rx/CFC side is written to its own file, with the same content whichever side is active.
TEST(MC_REACTION_DRIFT, reaction_serial_lambda_biasing_files_cover_both_sides)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  const std::filesystem::path originalPath = std::filesystem::current_path();
  const std::filesystem::path testPath =
      std::filesystem::temp_directory_path() / "raspa3_reaction_serial_lambda_biasing_files";
  std::filesystem::remove_all(testPath);
  std::filesystem::create_directories(testPath / "bias_factors");
  std::filesystem::current_path(testPath);

  for (const bool fractionalSideIsReactants : {true, false})
  {
    System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {30, 10});
    Reaction& reaction = system.reactions.list[0];
    reaction.fractionalSideIsReactants = fractionalSideIsReactants;
    std::fill(reaction.lambda.biasFactor.begin(), reaction.lambda.biasFactor.end(), 1.5);
    std::fill(reaction.lambdaProductSide.biasFactor.begin(), reaction.lambdaProductSide.biasFactor.end(), 2.5);

    system.reactionLambdaWriteBiasingFiles(0);

    PropertyLambdaProbabilityHistogram reactants = reaction.lambda;
    PropertyLambdaProbabilityHistogram products = reaction.lambdaProductSide;
    reactants.readBiasingFile(std::format("bias_factors/lambda_bias_reaction_{}_reactants.s0.json", reaction.id));
    products.readBiasingFile(std::format("bias_factors/lambda_bias_reaction_{}_products.s0.json", reaction.id));
    EXPECT_EQ(reactants.biasFactor, reaction.lambda.biasFactor);
    EXPECT_EQ(products.biasFactor, reaction.lambdaProductSide.biasFactor);
    EXPECT_FALSE(
        std::filesystem::exists(std::format("bias_factors/lambda_bias_reaction_{}.s0.json", reaction.id)));
  }

  std::filesystem::current_path(originalPath);
  std::filesystem::remove_all(testPath);
}

// Thermodynamic integration for a serial Rx/CFC reaction: the active fractional side is coupled
// directly at lambda and both side histograms share one dU/dlambda group.
TEST(MC_REACTION_DRIFT, reaction_serial_dudlambda_finite_difference)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {2, 0}, {0, 2}, {30, 10});
  ASSERT_TRUE(system.forceField.useCharge);
  system.createReactionFractionalMolecules();

  Reaction& reaction = system.reactions.list[0];
  ASSERT_NE(reaction.lambda.dUdlambdaGroupId, 0);
  ASSERT_EQ(reaction.lambda.dUdlambdaGroupId, reaction.lambdaProductSide.dUdlambdaGroupId);

  for (const double lambda : {0.23, 0.77})
  {
    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, lambda);
    reaction.currentLambda = lambda;
    system.runningEnergies = system.computeTotalEnergies();
    const double analytic = system.reactionDUdlambda(reaction);

    const double delta = 1e-6;
    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, lambda + 0.5 * delta);
    const double forward = system.computeTotalEnergies().potentialEnergy();
    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, lambda - 0.5 * delta);
    const double backward = system.computeTotalEnergies().potentialEnergy();
    const double finiteDifference = (forward - backward) / delta;

    EXPECT_NEAR(analytic, finiteDifference, 1e-3) << "lambda " << lambda;

    MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, lambda);
  }
}

// The molecules of a group change together, so the pairs inside the group are summed on their own, outside the
// difference kernel that refuses an overlap with the background. The conventional (non-CBMC) group insertion
// places each molecule of the group at random, so two of them can land on top of each other; such a group must
// be refused like an overlap with the background instead of being priced at the value of the pair.
TEST(MC_REACTION_DRIFT, group_swap_refuses_an_overlap_inside_the_new_group)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);
  System system = makePropaneButaneReactionSystem(systemProbabilities);

  // replacing a butane by itself is a valid, free swap: the fixture is not in overlap with the background
  std::span<const Atom> butane = system.spanOfMolecule(1, 0);
  std::vector<Atom> oldAtoms(butane.begin(), butane.end());
  const std::optional<RunningEnergy> unchanged =
      MC_Moves::ReactionCommon::computeGroupSwapEnergyDifference(system, oldAtoms, oldAtoms);
  ASSERT_TRUE(unchanged.has_value());
  EXPECT_NEAR(unchanged->potentialEnergy(), 0.0, 1e-8);

  // the new group: that butane and a second one, 0.1 Angstrom beside it, which does not exist in the system
  std::vector<Atom> newAtoms = oldAtoms;
  for (const Atom& atom : oldAtoms)
  {
    Atom copy = atom;
    copy.moleculeId = static_cast<std::uint32_t>(system.numberOfMolecules());
    copy.position += double3(0.1, 0.0, 0.0);
    newAtoms.push_back(copy);
  }
  EXPECT_FALSE(MC_Moves::ReactionCommon::computeGroupSwapEnergyDifference(system, newAtoms, oldAtoms).has_value());
}

// The reaction CFCMC moves step lambda along the grid of the bias histogram, so that the lambda of the fractional
// molecules is always the lambda of the histogram's current bin (the bias and the dU/dlambda samples then belong to
// the bin the molecules are at): parallel and serial Rx/CFC alike.
TEST(MC_REACTION_DRIFT, reaction_cfcmc_lambda_stays_on_the_histogram_grid)
{
  for (const bool serial : {false, true})
  {
    SCOPED_TRACE(serial ? "serial" : "parallel");
    MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
    systemProbabilities.setProbability(serial ? Move::Types::ReactionCFCMC : Move::Types::ReactionConventionalCFCMC,
                                       1.0);
    System system = makePropaneButaneReactionSystem(systemProbabilities);
    system.createReactionFractionalMolecules();
    if (serial)
    {
      setupSerialLambdaOnlyReaction(system);
      system.reactions.list[0].lambdaSwitchPoint = 0.5;
    }
    else
    {
      setupLambdaOnlyReaction(system);
    }

    MonteCarlo mc = MonteCarlo({200, 0, 5, 5, 1000, 10000, 5000, 5000}, {std::move(system)}, 42uz, 5, false);
    mc.run();

    for (const Reaction& reaction : mc.systems[0].reactions.list)
    {
      const PropertyLambdaProbabilityHistogram& histogram =
          reaction.isSerialRxCFC() && !reaction.fractionalSideIsReactants ? reaction.lambdaProductSide
                                                                          : reaction.lambda;
      EXPECT_NEAR(histogram.lambdaValue(), reaction.currentLambda, 1e-12);
    }
    checkEnergyDrift(mc.systems[0]);
  }
}

// A lambda of one bin has one state, in which the fractional molecules of the reactants are coupled: the side of
// the products is never a state of the box. Counted as a second end that reaches the composition, it halved the
// weight of every composition that holds the molecules of the products, and of those only.
TEST(MC_REACTION_DRIFT, a_parallel_reaction_of_one_lambda_bin_has_one_end)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  // 2 propane <-> 2 butane, 40 and 20 molecules, ln q = 1 for both
  System system = makePropaneButaneReactionSystem(systemProbabilities);
  system.createReactionFractionalMolecules();
  Reaction& reaction = system.reactions.list[0];
  ASSERT_TRUE(reaction.isParallelRxCFC());
  const double volume = system.simulationBox.volume;

  reaction.lambda.currentBin = 0uz;
  const double oneOfTwoEnds = system.parallelReactionEndpointWeight(nullptr);
  reaction.lambda.numberOfSamplePoints = 1uz;
  EXPECT_EQ(system.numberOfSampledMoleculesPerComponent(), (std::vector<std::size_t>{42uz, 20uz}));
  const double theOnlyEnd = system.parallelReactionEndpointWeight(nullptr);
  EXPECT_NEAR(theOnlyEnd / (volume * volume / (41.0 * 42.0)), 1.0, 1.0e-12);
  EXPECT_NEAR(theOnlyEnd / oneOfTwoEnds, 2.0, 1.0e-12);
}

// A finite-cutoff charge method gives every coupled molecule an energy of its own in the box, which the ideal-gas
// molecule of the partition function q_i does not have, and the moves sample the whole molecules with
// q_i exp(beta F_i). The fractional molecules that are whole at an end of the path carry that energy too: the
// weight of the end has q_i exp(beta F_i) for them. With q_i alone the two ends were weighed against each other
// with exp(-beta (F_products - F_reactants)).
TEST(MC_REACTION_DRIFT, parallel_reaction_ends_take_off_the_energy_of_the_isolated_charges)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  // CO2 <-> N2, 10 and 6 molecules, ln q = 55 and 53
  System system = makeCO2N2SerialReactionSystem(systemProbabilities, {1, 0}, {0, 1}, {10, 6});
  system.forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  system.createReactionFractionalMolecules();
  Reaction& reaction = system.reactions.list[0];
  ASSERT_TRUE(reaction.isParallelRxCFC());
  const double isolatedCO2 = system.isolatedChargeFreeEnergy(0);
  const double isolatedN2 = system.isolatedChargeFreeEnergy(1);
  ASSERT_NE(isolatedCO2, 0.0);
  ASSERT_NE(isolatedN2, 0.0);
  ASSERT_GT(std::abs(system.beta * (isolatedN2 - isolatedCO2)), 1.0e-3);

  const std::size_t last = reaction.lambda.numberOfSamplePoints - 1uz;
  reaction.lambda.currentBin = 0uz;
  const double reactantEnd = system.parallelReactionEndpointWeight(nullptr);
  reaction.lambda.currentBin = last;
  const double productEnd = system.parallelReactionEndpointWeight(nullptr);
  ASSERT_GT(reactantEnd, 0.0);
  ASSERT_GT(productEnd, 0.0);
  // q V exp(beta F) / (N + 1) at each end
  EXPECT_NEAR(std::log(productEnd / reactantEnd),
              std::log(11.0 / 7.0) + (53.0 - 55.0) + system.beta * (isolatedN2 - isolatedCO2), 1.0e-8);
}

// A reaction of the ReactionCBMC move has no fractional molecules and no lambda. Next to a reaction of a CFCMC
// move it was listed with the lambda statistics of a path it does not have.
TEST(MC_REACTION_DRIFT, a_reaction_without_a_lambda_has_no_lambda_statistics)
{
  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionCBMC, 0.5);

  System system = makeCO2N2TwoSerialReactionSystem(systemProbabilities, {20, 20});
  system.reactions.list[0].reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list[1].reactionMove = Move::Types::ReactionCBMC;
  system.createReactionFractionalMolecules();
  ASSERT_TRUE(system.usesReactionConventionalCFCMC());
  ASSERT_TRUE(system.reactions.list[0].isSerialRxCFC());
  ASSERT_FALSE(system.reactions.list[1].isSerialRxCFC() || system.reactions.list[1].isParallelRxCFC());

  const std::string text = system.writeMCMoveStatistics();
  EXPECT_NE(text.find("reaction 0 lambda statistics"), std::string::npos);
  EXPECT_EQ(text.find("reaction 1 lambda statistics"), std::string::npos);

  const nlohmann::json status = system.jsonMCMoveStatistics();
  ASSERT_TRUE(status.contains("reactions"));
  EXPECT_TRUE(status["reactions"].contains("0"));
  EXPECT_FALSE(status["reactions"].contains("1") && status["reactions"]["1"].contains("lambdaStatistics"));
}

// The boundary move of a parallel reaction writes the trial scalings of the promoted and the demoted molecules
// into the box before it grows the new fractional molecules, and writes the old ones back when it is rejected.
// The cell list holds copies of the atoms with their scalings: a list that was built during the trial kept the
// trial scalings after a rejection, and one that was current kept the old ones under the growth.
TEST(MC_REACTION_DRIFT, the_cell_list_follows_the_scalings_of_a_parallel_boundary_move)
{
  for (const bool useCBMC : {false, true})
  {
    MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
    systemProbabilities.setProbability(
        useCBMC ? Move::Types::ReactionConventionalCBCFCMC : Move::Types::ReactionConventionalCFCMC, 1.0);

    System system = makePropaneButaneReactionSystem(systemProbabilities);
    system.reactions.list[0].currentLambda = 0.85;
    system.createReactionFractionalMolecules();
    setupBoundaryCrossingReaction(system);

    RandomNumber random(42);
    std::size_t rejected = 0;
    for (std::size_t attempt = 0; attempt != 300uz; ++attempt)
    {
      // (every other move starts without a list: the trial then builds it, at the trial scalings)
      if (attempt % 2uz == 0uz) system.invalidateCellList();
      const std::optional<RunningEnergy> delta = useCBMC ? MC_Moves::reactionMove_ConventionalCBCFCMC(random, system)
                                                         : MC_Moves::reactionMove_ConventionalCFCMC(random, system);
      if (delta)
      {
        system.runningEnergies += delta.value();
      }
      else
      {
        ++rejected;
      }
      ASSERT_TRUE(system.verifyCellList()) << "attempt " << attempt << (useCBMC ? " (CBMC)" : "");
    }
    EXPECT_GT(rejected, 0uz);
    checkEnergyDrift(system);
  }
}
