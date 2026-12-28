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
import simulationbox;
import running_energy;
import reaction;
import mc_moves_move_types;
import mc_moves_probabilities;

namespace
{

ForceField makeAlkaneForceField()
{
  return ForceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false},
                     {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                    {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                     true, false);
}

Component makeAlkaneFromExample(const ForceField& forceField, std::size_t componentId, std::string_view name,
                                const MCMoveProbabilities& probabilities)
{
  TemporaryFile file(std::string(name) + ".json", molecule_fixtures::alkaneJson(name));
  return Component(Component::Type::Adsorbate, componentId, forceField, std::string(name), file.stemPath().string(), 5,
                   21, probabilities, std::nullopt, false);
}

void expectFractionalBeforeInteger(const System& system)
{
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    EXPECT_EQ(system.numberOfMoleculesPerComponent[componentId],
              system.numberOfFractionalMoleculesPerComponent[componentId] +
                  system.numberOfIntegerMoleculesPerComponent[componentId]);
    for (std::size_t moleculeId = 0; moleculeId < system.numberOfFractionalMoleculesPerComponent[componentId];
         ++moleculeId)
    {
      EXPECT_TRUE(system.spanOfMolecule(componentId, moleculeId).front().isFractional);
    }
    for (std::size_t moleculeId = system.numberOfFractionalMoleculesPerComponent[componentId];
         moleculeId < system.numberOfMoleculesPerComponent[componentId]; ++moleculeId)
    {
      EXPECT_FALSE(system.spanOfMolecule(componentId, moleculeId).front().isFractional);
    }
  }
}

TEST(MC_FRACTIONAL_MOLECULE_ORDER, swap_and_serial_reaction_layout)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {},
                         std::vector<std::size_t>{20, 10}, 5, systemProbabilities);

  Reaction reaction(0, {2, 0}, {0, 2});
  reaction.reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list.push_back(reaction);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();

  const std::size_t gcIndex = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, 0);
  const std::size_t serialIndex0 = system.serialReactionFractionalMoleculeIndex(0, 0, 0);
  const std::size_t serialIndex1 = system.serialReactionFractionalMoleculeIndex(0, 0, 1);

  EXPECT_EQ(gcIndex, 0uz);
  EXPECT_EQ(serialIndex0, 1uz);
  EXPECT_EQ(serialIndex1, 2uz);
  EXPECT_EQ(system.reactions.list[0].reactantFractionalMoleculeIds[0][0], 1uz);
  EXPECT_EQ(system.reactions.list[0].reactantFractionalMoleculeIds[0][1], 2uz);
  expectFractionalBeforeInteger(system);
}

TEST(MC_FRACTIONAL_MOLECULE_ORDER, parallel_reaction_and_swap_layout)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {},
                         std::vector<std::size_t>{20, 10}, 5, systemProbabilities);

  Reaction reaction(0, {2, 0}, {0, 2});
  reaction.reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list.push_back(reaction);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();

  EXPECT_EQ(system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, 0), 0uz);
  EXPECT_EQ(system.parallelReactionFractionalMoleculeIndex(0, 0, false, 0), 1uz);
  EXPECT_EQ(system.parallelReactionFractionalMoleculeIndex(0, 0, false, 1), 2uz);
  EXPECT_EQ(system.parallelReactionFractionalMoleculeIndex(0, 1, true, 0), 1uz);
  EXPECT_EQ(system.parallelReactionFractionalMoleculeIndex(0, 1, true, 1), 2uz);
  EXPECT_EQ(system.reactions.list[0].reactantFractionalMoleculeIds[0][0], 1uz);
  EXPECT_EQ(system.reactions.list[0].productFractionalMoleculeIds[1][0], 1uz);
  expectFractionalBeforeInteger(system);
}

TEST(MC_FRACTIONAL_MOLECULE_ORDER, combined_moves_short_drift)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(40.0, 40.0, 40.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 0.5);
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 0.5);

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {},
                         std::vector<std::size_t>{20, 10}, 5, systemProbabilities);

  Reaction serialReaction(0, {2, 0}, {0, 2});
  serialReaction.reactionMove = Move::Types::ReactionCFCMC;
  Reaction parallelReaction(1, {2, 0}, {0, 2});
  parallelReaction.reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list.push_back(serialReaction);
  system.reactions.list.push_back(parallelReaction);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();
  system.runningEnergies = system.computeTotalEnergies();
  ASSERT_TRUE(std::isfinite(system.runningEnergies.potentialEnergy()));

  const size_t numberOfProductionCycles = 20;
  const size_t numberOfInitializationCycles = 5;
  const size_t numberOfEquilibrationCycles = 5;
  MonteCarlo mc = MonteCarlo({numberOfProductionCycles, 0, numberOfInitializationCycles, numberOfEquilibrationCycles, 100, 10000,
                              5000, 5000}, {std::move(system)}, {}, 5, false);
  mc.run();

  for (System& s : mc.systems)
  {
    s.checkMoleculeIds();
    expectFractionalBeforeInteger(s);
    const RunningEnergy recomputed = s.computeTotalEnergies();
    EXPECT_TRUE(std::isfinite(s.runningEnergies.potentialEnergy()));
    EXPECT_TRUE(std::isfinite(recomputed.potentialEnergy()));
  }
}

TEST(MC_FRACTIONAL_MOLECULE_ORDER, swap_and_gibbs_swap_layout)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::Rotation, 1.0);
  componentProbabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  // The grand-canonical swap beside the conventional Gibbs CFCMC move, which has a lambda of its own. (Beside
  // the Gibbs CFCMC swap, which moves along the lambda of the grand-canonical swap, it is refused.)
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  componentProbabilities.setProbability(Move::Types::GibbsConventionalCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane}, {}, std::vector<std::size_t>{10},
                         5, MCMoveProbabilities());

  const std::size_t gcIndex = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, 0);
  const std::size_t gibbsSwapIndex = system.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0);

  EXPECT_EQ(system.numberOfGCFractionalMoleculesPerComponent_CFCMC[0], 1uz);
  EXPECT_EQ(system.numberOfGibbsFractionalMoleculesPerComponent_CFCMC[0], 1uz);
  EXPECT_EQ(gcIndex, 0uz);
  EXPECT_EQ(gibbsSwapIndex, 1uz);
  EXPECT_NE(gcIndex, gibbsSwapIndex);
  expectFractionalBeforeInteger(system);
}

// The velocities of every molecule enter the temperature, the fractional ones included: the degrees of freedom count
// each of them once, for any number of slots, and follow their insertion and deletion.
TEST(MC_FRACTIONAL_MOLECULE_ORDER, degrees_of_freedom_count_every_fractional_molecule)
{
  ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);
  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  componentProbabilities.setProbability(Move::Types::GibbsConventionalCFCMC, 1.0);
  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;

  const std::size_t integers = 3;
  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane}, {}, std::vector<std::size_t>{integers}, 5,
                         MCMoveProbabilities());
  ASSERT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 2uz);
  const std::size_t perMoleculeTranslation = system.components[0].translationalDegreesOfFreedom;
  const std::size_t perMoleculeRotation = system.components[0].rotationalDegreesOfFreedom;
  EXPECT_EQ(system.translationalDegreesOfFreedom, (integers + 2) * perMoleculeTranslation);
  EXPECT_EQ(system.rotationalDegreesOfFreedom, (integers + 2) * perMoleculeRotation);

  // a fractional molecule leaves and comes back (as in the serial reaction moves)
  const std::size_t slot = system.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, 0);
  const std::vector<Atom> atoms(system.spanOfMolecule(0, slot).begin(), system.spanOfMolecule(0, slot).end());
  const Molecule molecule = system.moleculeData[slot];
  system.deleteFractionalMolecule(0, slot, system.spanOfMolecule(0, slot));
  EXPECT_EQ(system.translationalDegreesOfFreedom, (integers + 1) * perMoleculeTranslation);
  system.insertFractionalMoleculeAtIndex(0, slot, molecule, atoms);
  EXPECT_EQ(system.translationalDegreesOfFreedom, (integers + 2) * perMoleculeTranslation);
  EXPECT_EQ(system.rotationalDegreesOfFreedom, (integers + 2) * perMoleculeRotation);
}

}  // namespace

// The fractional molecules of a parallel reaction are whole molecules at the end of the path at which the
// properties are sampled: the reactants at lambda = 0, the products at lambda = 1. The structural samplers leave
// out every atom marked fractional, and with it these molecules: a radial distribution function, a density grid
// and the histograms of the molecules were those of two molecules less than the loadings and the energies of the
// same configurations. The samplers are given the atoms with those molecules marked whole.
TEST(MC_FRACTIONAL_MOLECULE_ORDER, structural_samplers_see_the_whole_molecules_of_a_parallel_reaction)
{
  const ForceField forceField = makeAlkaneForceField();
  SimulationBox box = SimulationBox(30.0, 30.0, 30.0);

  MCMoveProbabilities componentProbabilities = MCMoveProbabilities();
  componentProbabilities.setProbability(Move::Types::Translation, 1.0);
  componentProbabilities.setProbability(Move::Types::SwapCFCMC, 1.0);

  Component propane = makeAlkaneFromExample(forceField, 0, "propane", componentProbabilities);
  Component butane = makeAlkaneFromExample(forceField, 1, "butane", componentProbabilities);
  propane.lnPartitionFunction = 1.0;
  butane.lnPartitionFunction = 1.0;

  MCMoveProbabilities systemProbabilities = MCMoveProbabilities();
  systemProbabilities.setProbability(Move::Types::ReactionConventionalCFCMC, 1.0);

  System system = System(forceField, box, false, 500.0, 1e4, 1.0, {}, {propane, butane}, {},
                         std::vector<std::size_t>{20, 10}, 5, systemProbabilities);

  Reaction reaction(0, {2, 0}, {0, 2});
  reaction.reactionMove = Move::Types::ReactionConventionalCFCMC;
  system.reactions.list.push_back(reaction);
  system.createReactionFractionalMolecules();
  system.checkMoleculeIds();

  const auto markedFractional = [&](std::span<const Atom> atoms, std::size_t component, std::size_t molecule)
  {
    const std::span<const Atom> live = system.spanOfMoleculeAtoms();
    const std::span<const Atom> span = system.spanOfMolecule(component, molecule);
    const std::size_t first = static_cast<std::size_t>(span.data() - live.data());
    return std::ranges::all_of(atoms.subspan(first, span.size()),
                               [](const Atom& atom) { return atom.isFractional != 0; });
  };
  const auto markedWhole = [&](std::span<const Atom> atoms, std::size_t component, std::size_t molecule)
  {
    const std::span<const Atom> live = system.spanOfMoleculeAtoms();
    const std::span<const Atom> span = system.spanOfMolecule(component, molecule);
    const std::size_t first = static_cast<std::size_t>(span.data() - live.data());
    return std::ranges::all_of(atoms.subspan(first, span.size()),
                               [](const Atom& atom) { return atom.isFractional == 0; });
  };
  Reaction& live = system.reactions.list[0];
  const std::size_t lastBin = live.lambda.numberOfSamplePoints - 1;
  const std::array<std::size_t, 2> reactants{live.reactantFractionalMoleculeIds[0][0],
                                             live.reactantFractionalMoleculeIds[0][1]};
  const std::array<std::size_t, 2> products{live.productFractionalMoleculeIds[1][0],
                                            live.productFractionalMoleculeIds[1][1]};
  const std::size_t swapPropane = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, 0);

  // in the stored atoms all of them are marked fractional
  for (const std::size_t molecule : reactants) ASSERT_TRUE(markedFractional(system.spanOfMoleculeAtoms(), 0, molecule));
  for (const std::size_t molecule : products) ASSERT_TRUE(markedFractional(system.spanOfMoleculeAtoms(), 1, molecule));

  {
    // lambda = 0: the reactants are whole, the products are not there
    live.lambda.setCurrentBin(0);
    std::vector<Atom> storage;
    const std::span<const Atom> atoms = system.sampledMoleculeAtoms(storage);
    ASSERT_EQ(atoms.size(), system.spanOfMoleculeAtoms().size());
    for (const std::size_t molecule : reactants) EXPECT_TRUE(markedWhole(atoms, 0, molecule));
    for (const std::size_t molecule : products) EXPECT_TRUE(markedFractional(atoms, 1, molecule));
    // the fractional molecule of the swap move is one at every lambda of the reaction
    EXPECT_TRUE(markedFractional(atoms, 0, swapPropane));
    // and the atoms of the system are as they were
    for (const std::size_t molecule : reactants)
      EXPECT_TRUE(markedFractional(system.spanOfMoleculeAtoms(), 0, molecule));
  }
  {
    // lambda = 1: the products are whole
    live.lambda.setCurrentBin(lastBin);
    std::vector<Atom> storage;
    const std::span<const Atom> atoms = system.sampledMoleculeAtoms(storage);
    for (const std::size_t molecule : reactants) EXPECT_TRUE(markedFractional(atoms, 0, molecule));
    for (const std::size_t molecule : products) EXPECT_TRUE(markedWhole(atoms, 1, molecule));
  }
  {
    // in between nothing is whole, and nothing is copied
    live.lambda.setCurrentBin(lastBin / 2);
    std::vector<Atom> storage;
    const std::span<const Atom> atoms = system.sampledMoleculeAtoms(storage);
    EXPECT_TRUE(storage.empty());
    EXPECT_EQ(atoms.data(), system.spanOfMoleculeAtoms().data());
  }
}
