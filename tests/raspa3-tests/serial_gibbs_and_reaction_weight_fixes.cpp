#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import double3;
import atom;
import forcefield;
import component;
import system;
import monte_carlo;
import simulationbox;
import running_energy;
import mc_moves_move_types;
import mc_moves_probabilities;
import randomnumbers;
import mc_moves_gibbs_volume;
import mc_moves_gibbs_swap_cfcmc;
import property_lambda_probability_histogram;

// Serial Gibbs CFCMC of an ideal gas in two boxes with volume exchange: n whole molecules and one fractional
// molecule, which is in one of the boxes at a time. The Gibbs ensemble of the n whole molecules is sampled where
// the fractional molecule is decoupled, whichever box holds it, with a factor 1 / V of that box, and that is the
// weight of both boxes ('System::gibbsPair'). Every number of molecules of a box from 0 to n is then as likely as
// every other, <M_A> = n / 2, and <V_A> = V / 2.
//
// The box without the fractional molecule had a weight of one at every lambda of the other box: the two boxes
// were averaged over different states, the volumes of the two did not add up to the total (a third of it each for
// the ideal gas) and neither did the molecules.
namespace
{
std::vector<System> makeIdealGasGibbsBoxes(Move::Types move, std::vector<std::size_t> wholeMolecules,
                                           std::vector<bool> volumeExchange, std::size_t lambdaBins = 21uz)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}}, {{0.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 2.0, 2.0, 2.0, false, false, false);
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(move, 1.0);
  auto makeBox = [&](std::size_t box)
  {
    MCMoveProbabilities systemProbabilities{};
    if (volumeExchange[box]) systemProbabilities.setProbability(Move::Types::GibbsVolume, 1.0);
    const Component component(forceField, "A", 64.0, 1.0e6, 0.02,
                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, lambdaBins,
                              probabilities, std::nullopt, false);
    return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {component}, {},
                  {wholeMolecules[box]}, 5, systemProbabilities);
  };
  std::vector<System> boxes;
  for (std::size_t box = 0; box != wholeMolecules.size(); ++box) boxes.push_back(makeBox(box));
  MonteCarlo mc({0, 0, 0, 0, 1000, 10000, 5000, 5000}, boxes, 42uz, 5, false);
  mc.setup();
  std::vector<System> systems = mc.systems;
  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();
    system.mc_moves_statistics.setMaxChange(Move::Types::GibbsVolume, 1.0);
  }
  return systems;
}
}  // namespace

TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, the_two_boxes_of_serial_gibbs_cfcmc_are_sampled_in_the_same_states)
{
  // (the volume exchange is enabled in the first box only: the move scales both)
  std::vector<System> systems = makeIdealGasGibbsBoxes(Move::Types::GibbsSwapCFCMC, {2, 1}, {true, false});
  const std::size_t n = 3uz;
  System::shareGibbsState(systems[0], systems[1]);
  EXPECT_TRUE(systems[0].volumeFluctuates());
  EXPECT_TRUE(systems[1].volumeFluctuates());

  RandomNumber random(7);
  std::size_t fractionalMoleculeSystem{0};
  std::array<double, 2> sumOfWeights{};
  std::array<double, 2> molecules{};
  std::array<double, 2> volumes{};
  std::vector<double> distribution(n + 1uz, 0.0);
  std::size_t sampled = 0;
  std::array<std::size_t, 2> sampledWithTheMoleculeIn{};
  const double totalVolume = systems[0].simulationBox.volume + systems[1].simulationBox.volume;
  for (std::size_t step = 0; step != 600000uz; ++step)
  {
    if (random.uniform() < 0.3)
    {
      if (const auto delta = MC_Moves::GibbsVolumeMove(random, systems[0], systems[1], 0))
      {
        systems[0].runningEnergies += delta->first;
        systems[1].runningEnergies += delta->second;
      }
    }
    else
    {
      const std::size_t a = systems[0].containsTheFractionalMolecule(0) ? 0uz : 1uz;
      if (const auto delta =
              MC_Moves::GibbsSwapMove_CFCMC(random, systems[a], systems[1uz - a], 0, fractionalMoleculeSystem))
      {
        systems[a].runningEnergies += delta->first;
        systems[1uz - a].runningEnergies += delta->second;
      }
    }
    System::shareGibbsState(systems[0], systems[1]);
    ASSERT_EQ(systems[0].numberOfIntegerMoleculesPerComponent[0] + systems[1].numberOfIntegerMoleculesPerComponent[0],
              n);
    ASSERT_NEAR(systems[0].simulationBox.volume + systems[1].simulationBox.volume, totalVolume, 1.0e-6 * totalVolume);
    const std::array<double, 2> weights{systems[0].weight(), systems[1].weight()};
    // one weight for the state of the pair
    ASSERT_DOUBLE_EQ(weights[0], weights[1]);
    const std::size_t active = systems[0].containsTheFractionalMolecule(0) ? 0uz : 1uz;
    const bool decoupled = systems[active].components[0].lambdaGC.currentBin == 0uz;
    ASSERT_EQ(weights[0] > 0.0, decoupled);
    if (!decoupled) continue;
    ASSERT_DOUBLE_EQ(weights[0], 1.0 / systems[active].simulationBox.volume);
    ++sampled;
    ++sampledWithTheMoleculeIn[active];
    for (std::size_t box = 0; box != 2uz; ++box)
    {
      sumOfWeights[box] += weights[box];
      molecules[box] += weights[box] * static_cast<double>(systems[box].numberOfSampledMoleculesPerComponent()[0]);
      volumes[box] += weights[box] * systems[box].simulationBox.volume;
    }
    distribution[systems[0].numberOfIntegerMoleculesPerComponent[0]] += weights[0];
  }
  ASSERT_GT(sampled, 5000uz);
  // (the decoupled molecule was seen in both boxes)
  EXPECT_GT(sampledWithTheMoleculeIn[0], sampled / 10uz);
  EXPECT_GT(sampledWithTheMoleculeIn[1], sampled / 10uz);
  for (std::size_t box = 0; box != 2uz; ++box)
  {
    molecules[box] /= sumOfWeights[box];
    volumes[box] /= sumOfWeights[box];
  }
  // the averages of the two boxes are those of one ensemble: they add up
  EXPECT_NEAR(molecules[0] + molecules[1], static_cast<double>(n), 1.0e-9);
  EXPECT_NEAR(volumes[0] + volumes[1], totalVolume, 1.0e-9 * totalVolume);
  EXPECT_NEAR(volumes[0] / totalVolume, 0.5, 0.03);
  EXPECT_NEAR(molecules[0], 0.5 * static_cast<double>(n), 0.12);
  for (std::size_t k = 0; k <= n; ++k)
  {
    EXPECT_NEAR(distribution[k] / sumOfWeights[0], 1.0 / static_cast<double>(n + 1uz), 0.05) << "M_A = " << k;
  }
}

// The driver shares the state of the boxes once it has said which of them holds the fractional molecule: taken
// before, every box still held one, and the first box had the factor 1 / V of the second on top of its own.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, the_setup_shares_the_state_after_the_fractional_molecule_has_its_box)
{
  const std::vector<System> systems = makeIdealGasGibbsBoxes(Move::Types::GibbsSwapCFCMC, {2, 1}, {true, false});
  ASSERT_TRUE(systems[0].containsTheFractionalMolecule(0));
  ASSERT_FALSE(systems[1].containsTheFractionalMolecule(0));
  ASSERT_EQ(systems[0].components[0].lambdaGC.currentBin, 0uz);
  EXPECT_EQ(systems[0].gibbsPair.partnerSlotVolumeWeight, 1.0);
  EXPECT_DOUBLE_EQ(systems[1].gibbsPair.partnerSlotVolumeWeight, 1.0 / systems[0].simulationBox.volume);
  EXPECT_DOUBLE_EQ(systems[0].weight(), 1.0 / systems[0].simulationBox.volume);
  EXPECT_DOUBLE_EQ(systems[1].weight(), 1.0 / systems[0].simulationBox.volume);
}

// The serial swaps run among three boxes as well, with the one fractional molecule in any of them. Shared pair by
// pair, as the moves draw the boxes, a box forgot the molecule that the third one held: its averages took the
// states with that molecule coupled, and lost the factor 1 / V of its box. The volume move reaches a box from its
// neighbours in the list only.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, three_boxes_take_the_fractional_molecule_of_whichever_box_holds_it)
{
  std::vector<System> systems = makeIdealGasGibbsBoxes(Move::Types::GibbsSwapCFCMC, {1, 1, 1}, {true, false, false});
  ASSERT_EQ(systems.size(), 3uz);
  ASSERT_TRUE(systems[0].containsTheFractionalMolecule(0));
  ASSERT_FALSE(systems[1].containsTheFractionalMolecule(0));
  ASSERT_FALSE(systems[2].containsTheFractionalMolecule(0));
  // (as the driver left it)
  EXPECT_TRUE(systems[0].volumeFluctuates());
  EXPECT_TRUE(systems[1].volumeFluctuates());
  EXPECT_FALSE(systems[2].volumeFluctuates());

  // the molecule in the first box, whose volume changes
  const double slot = 1.0 / systems[0].simulationBox.volume;
  systems[0].components[0].lambdaGC.setCurrentBin(0uz);
  System::shareGibbsState(systems);
  for (const System& system : systems) EXPECT_DOUBLE_EQ(system.weight(), slot);
  systems[0].components[0].lambdaGC.setCurrentBin(7uz);
  System::shareGibbsState(systems);
  for (const System& system : systems) EXPECT_EQ(system.weight(), 0.0);
  // (the second and the third box on their own know nothing of the first)
  System::shareGibbsState(systems[1], systems[2]);
  EXPECT_EQ(systems[2].weight(), 1.0);

  // the molecule in the last box, whose volume is fixed
  systems[0].setContainsTheFractionalMolecules(false);
  systems[2].setContainsTheFractionalMolecules(true);
  systems[2].components[0].lambdaGC.setCurrentBin(0uz);
  System::shareGibbsState(systems);
  for (const System& system : systems) EXPECT_EQ(system.weight(), 1.0);
  systems[2].components[0].lambdaGC.setCurrentBin(3uz);
  System::shareGibbsState(systems);
  for (const System& system : systems) EXPECT_EQ(system.weight(), 0.0);

  // without a neighbour that exchanges volume a box keeps its own
  System::shareGibbsVolumeExchange(systems);
  EXPECT_TRUE(systems[1].gibbsPair.volumeExchange);
  EXPECT_FALSE(systems[2].gibbsPair.volumeExchange);
}

// The density of the fugacity identity is a sample of the box that holds the fractional molecule, as the lambda
// histogram it is divided by. The box of a serial swap that does not hold it took one all the same, with the
// weight 1 / V of the other box where the volumes change next to a weight of one of its own turns.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, the_density_of_a_lambda_is_sampled_in_the_box_that_holds_its_molecule)
{
  PropertyLambdaProbabilityHistogram lambda(3uz, 5uz);
  lambda.setCurrentBin(0uz);
  lambda.sampleHistogram(0uz, 2.0, 0.0, true, 1.0, 1.0);
  lambda.sampleHistogram(0uz, 2.0, 0.0, true, 1.0, 1.0);
  // (in the other box: a density of 500 with the weight of the volume of the first)
  lambda.sampleHistogram(0uz, 500.0, 0.0, false, 1.0e-4, 1.0e-4);
  EXPECT_DOUBLE_EQ(lambda.averagedDensity(0uz), 2.0);
  EXPECT_DOUBLE_EQ(lambda.averagedDensity(), 2.0);
}

// At fixed volumes nothing is taken off for the volume, and the weight of the pair is one where the fractional
// molecule is decoupled and zero elsewhere, in the box that holds it and in the box that does not.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, the_box_without_the_fractional_molecule_waits_for_it_to_be_decoupled)
{
  std::vector<System> systems = makeIdealGasGibbsBoxes(Move::Types::GibbsSwapCFCMC, {2, 1}, {false, false});
  const std::size_t active = systems[0].containsTheFractionalMolecule(0) ? 0uz : 1uz;
  ASSERT_NE(systems[0].containsTheFractionalMolecule(0), systems[1].containsTheFractionalMolecule(0));
  PropertyLambdaProbabilityHistogram& lambda = systems[active].components[0].lambdaGC;

  lambda.setCurrentBin(0uz);
  System::shareGibbsState(systems[0], systems[1]);
  EXPECT_FALSE(systems[0].volumeFluctuates());
  EXPECT_EQ(systems[0].weight(), 1.0);
  EXPECT_EQ(systems[1].weight(), 1.0);

  lambda.setCurrentBin(7uz);
  System::shareGibbsState(systems[0], systems[1]);
  EXPECT_EQ(systems[active].weight(), 0.0);
  EXPECT_EQ(systems[1uz - active].weight(), 0.0);
  // (its own lambda histogram is sampled at every lambda of its own)
  EXPECT_EQ(systems[active].decoupledWeight(&lambda), 1.0);
}

// A lambda of one bin of the conventional Gibbs CFCMC moves has one state, in which the fractional molecules of
// both boxes are decoupled. Its bin is the first and the last one at once: it was read as an end at which the
// molecule of the other box is whole, and weighed with 1 / (N' + 1) and a half for a molecule that is not there.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, conventional_gibbs_cfcmc_of_one_lambda_bin_has_no_end_weights)
{
  {
    std::vector<System> systems =
        makeIdealGasGibbsBoxes(Move::Types::GibbsConventionalCFCMC, {2, 3}, {false, false}, 1uz);
    ASSERT_TRUE(systems[0].usesGibbsConventionalCFCMC());
    System::shareGibbsState(systems[0], systems[1]);
    EXPECT_EQ(systems[0].weight(), 1.0);
    EXPECT_EQ(systems[1].weight(), 1.0);
    EXPECT_FALSE(systems[0].gibbsConventionalFractionalMoleculeIsWhole(0));
    EXPECT_EQ(systems[0].numberOfSampledMoleculesPerComponent()[0], 2uz);
  }
  {
    std::vector<System> systems = makeIdealGasGibbsBoxes(Move::Types::GibbsConventionalCFCMC, {2, 3}, {true, true}, 1uz);
    System::shareGibbsState(systems[0], systems[1]);
    const double expected = 1.0 / (systems[0].simulationBox.volume * systems[1].simulationBox.volume);
    EXPECT_NEAR(systems[0].weight() / expected, 1.0, 1.0e-12);
    EXPECT_NEAR(systems[1].weight() / expected, 1.0, 1.0e-12);
  }
}

// The fractional molecules of a serial reaction are on the lambda of one side at a time and walk the bins of both
// sides, as the fractional molecule of the serial Gibbs swaps walks the lambda of both boxes: the Wang-Landau
// visits are flat where those of all bins of the two histograms are.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, the_wang_landau_visits_of_two_histograms_of_one_walk_are_flat_together)
{
  PropertyLambdaProbabilityHistogram first(5, 4);
  PropertyLambdaProbabilityHistogram second(5, 4);
  first.histogram = {100.0, 100.0, 100.0, 100.0};
  second.histogram = {10.0, 10.0, 10.0, 10.0};
  // each is flat within itself, and the walk spent a tenth of its time on the second
  EXPECT_TRUE(first.wangLandauHistogramIsFlat());
  EXPECT_TRUE(second.wangLandauHistogramIsFlat());
  EXPECT_FALSE(PropertyLambdaProbabilityHistogram::wangLandauHistogramsAreFlat(first, second));
  second.histogram = {95.0, 90.0, 100.0, 105.0};
  EXPECT_TRUE(PropertyLambdaProbabilityHistogram::wangLandauHistogramsAreFlat(first, second));
  second.histogram = {95.0, 0.0, 100.0, 105.0};
  EXPECT_FALSE(PropertyLambdaProbabilityHistogram::wangLandauHistogramsAreFlat(first, second));
}

// The average of dU/dlambda at an end of the path is that of the samples outside the blocking pockets. A block
// whose samples at an end all lay inside a pocket has no such average: what the histogram holds for it is the
// average inside the pockets, which was taken into the error of the bin as the estimate of that block.
TEST(SERIAL_GIBBS_AND_REACTION_WEIGHT_FIXES, a_block_without_a_sample_outside_the_pockets_has_no_average_at_that_end)
{
  const std::size_t blocks = 4uz;
  const std::size_t bins = 5uz;
  PropertyLambdaProbabilityHistogram lambda(blocks, bins);
  const double inAPocket = 1.0e6;
  for (std::size_t block = 0; block != blocks; ++block)
  {
    for (std::size_t bin = 0; bin != bins; ++bin)
    {
      lambda.setCurrentBin(bin);
      if (bin != 0uz)
      {
        lambda.sampleHistogram(block, 1.0, 1.0, true, 1.0, 1.0);
        continue;
      }
      // at lambda = 0: the first three blocks have a sample outside the pockets (1, 2 and 3) next to one inside,
      // the last block has samples inside a pocket only
      if (block + 1uz != blocks) lambda.sampleHistogram(block, 1.0, static_cast<double>(block + 1uz), true, 1.0, 1.0, true);
      lambda.sampleHistogram(block, 1.0, inAPocket, true, 1.0, 1.0, false);
    }
  }
  for (std::size_t block = 0; block != blocks; ++block)
  {
    EXPECT_EQ(lambda.blockHasDUdlambdaEstimate(block, 0uz), block + 1uz != blocks) << "block " << block;
    EXPECT_TRUE(lambda.blockHasDUdlambdaEstimate(block, 1uz));
    EXPECT_TRUE(lambda.blockHasDUdlambdaEstimate(block, bins - 1uz));
  }
  const std::pair<std::vector<double>, std::vector<double>> average = lambda.averageDuDlambda();
  EXPECT_NEAR(average.first[0], 2.0, 1.0e-12);
  // the error of three blocks of 1, 2 and 3, and none of the block inside the pocket
  EXPECT_GT(average.second[0], 0.0);
  EXPECT_LT(average.second[0], 10.0);
  EXPECT_NEAR(average.second[1], 0.0, 1.0e-12);
}
