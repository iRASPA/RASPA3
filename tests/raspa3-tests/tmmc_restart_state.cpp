#include <gtest/gtest.h>

import std;

import archive;
import equation_of_states;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import parallel_tmmc;
import double3;
import transition_matrix;
import json;
import reweighted_histogram;
import isotherm_bet;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_swap_cfcmc;
import mc_moves_swap_cfcmc_cbmc;
import randomnumbers;
import running_energy;
import property_lambda_probability_histogram;

// The BET auto-setup state of the transition-matrix and reweighted-histogram drivers (the auto flags, the
// scouted pressure plan and the filling ceiling) is produced by scouts that are not rerun on a binary restart,
// so it has to come back from the restart file.

namespace
{

System makeSystem(Move::Types swap = Move::Types::Swap, std::size_t population = 5)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(swap, 1.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                          std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {population}, 5);
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = 20;
  return system;
}

NitrogenBETPressurePlan makePlan()
{
  NitrogenBETPressurePlan plan;
  plan.henryCoefficientPerCell = 2.5e-3;
  plan.packingCapacity = 48.0;
  plan.lowestPressure = 0.75;
  plan.highestPressure = 101325.0;
  plan.samplingPressures = {0.75, 10.0, 1000.0, 101325.0};
  plan.whamReweightingNumberOfPressures = 321;
  plan.tmmcReweightingNumberOfPressures = 123;
  plan.probe = {16.2, 57.7, 101325.0};
  return plan;
}

NitrogenBETFillingCeiling makeCeiling()
{
  NitrogenBETFillingCeiling ceiling;
  ceiling.maxMacrostate = 44;
  ceiling.meanOccupancy = 39.5;
  ceiling.standardDeviation = 1.25;
  ceiling.peakOccupancy = 43;
  ceiling.cycles = 777;
  ceiling.converged = true;
  ceiling.gurvichCap = 48;
  ceiling.saturationPressure = 101325.0;
  return ceiling;
}

template <typename Driver>
void roundTrip(const Driver& original, Driver& restored, std::string_view name)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / std::format("raspa3_{}.bin", name);
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
}

void expectPlan(const std::optional<NitrogenBETPressurePlan>& plan)
{
  ASSERT_TRUE(plan.has_value());
  const NitrogenBETPressurePlan expected = makePlan();
  EXPECT_DOUBLE_EQ(plan->henryCoefficientPerCell, expected.henryCoefficientPerCell);
  EXPECT_DOUBLE_EQ(plan->packingCapacity, expected.packingCapacity);
  EXPECT_DOUBLE_EQ(plan->lowestPressure, expected.lowestPressure);
  EXPECT_DOUBLE_EQ(plan->highestPressure, expected.highestPressure);
  EXPECT_EQ(plan->samplingPressures, expected.samplingPressures);
  EXPECT_EQ(plan->whamReweightingNumberOfPressures, expected.whamReweightingNumberOfPressures);
  EXPECT_EQ(plan->tmmcReweightingNumberOfPressures, expected.tmmcReweightingNumberOfPressures);
  EXPECT_DOUBLE_EQ(plan->probe.crossSection, expected.probe.crossSection);
  EXPECT_DOUBLE_EQ(plan->probe.liquidVolume, expected.probe.liquidVolume);
  EXPECT_DOUBLE_EQ(plan->probe.saturationPressure, expected.probe.saturationPressure);
}

void expectCeiling(const std::optional<NitrogenBETFillingCeiling>& ceiling)
{
  ASSERT_TRUE(ceiling.has_value());
  const NitrogenBETFillingCeiling expected = makeCeiling();
  EXPECT_EQ(ceiling->maxMacrostate, expected.maxMacrostate);
  EXPECT_DOUBLE_EQ(ceiling->meanOccupancy, expected.meanOccupancy);
  EXPECT_DOUBLE_EQ(ceiling->standardDeviation, expected.standardDeviation);
  EXPECT_EQ(ceiling->peakOccupancy, expected.peakOccupancy);
  EXPECT_EQ(ceiling->cycles, expected.cycles);
  EXPECT_EQ(ceiling->converged, expected.converged);
  EXPECT_EQ(ceiling->gurvichCap, expected.gurvichCap);
  EXPECT_DOUBLE_EQ(ceiling->saturationPressure, expected.saturationPressure);
}

}  // namespace

TEST(TMMC_RESTART_STATE, parallel_tmmc_restores_the_bet_auto_setup_state)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 2;
  parameters.randomSeed = 3;

  ParallelTMMC original(makeSystem(), {300.0}, parameters);
  original.computeBET = true;
  original.autoReweightingPressureRange = true;
  original.autoMacroStateMaximum = true;
  original.nitrogenBETPressurePlan = makePlan();
  original.nitrogenBETFillingCeiling = makeCeiling();

  ParallelTMMC restored(makeSystem(), {300.0}, parameters);
  ASSERT_FALSE(restored.computeBET);
  ASSERT_FALSE(restored.nitrogenBETPressurePlan.has_value());
  roundTrip(original, restored, "parallel_tmmc_restart_state");

  EXPECT_TRUE(restored.computeBET);
  EXPECT_TRUE(restored.autoReweightingPressureRange);
  EXPECT_TRUE(restored.autoMacroStateMaximum);
  expectPlan(restored.nitrogenBETPressurePlan);
  expectCeiling(restored.nitrogenBETFillingCeiling);
  EXPECT_EQ(restored.systems.size(), original.systems.size());
}

TEST(TMMC_RESTART_STATE, reweighted_histogram_restores_the_bet_auto_setup_state)
{
  ReweightedHistogramParameters parameters;
  parameters.randomSeed = 5;

  ReweightedHistogram original(makeSystem(), {300.0}, {1e4, 1e5}, parameters);
  original.computeBET = true;
  original.autoExternalPressures = true;
  original.autoReweightingPressureRange = true;
  original.autoMacroStateMaximum = true;
  original.nitrogenBETPressurePlan = makePlan();
  original.nitrogenBETFillingCeiling = makeCeiling();

  ReweightedHistogram restored(makeSystem(), {300.0}, {1e4, 1e5}, parameters);
  ASSERT_FALSE(restored.autoExternalPressures);
  ASSERT_FALSE(restored.nitrogenBETFillingCeiling.has_value());
  roundTrip(original, restored, "reweighted_histogram_restart_state");

  EXPECT_TRUE(restored.computeBET);
  EXPECT_TRUE(restored.autoExternalPressures);
  EXPECT_TRUE(restored.autoReweightingPressureRange);
  EXPECT_TRUE(restored.autoMacroStateMaximum);
  expectPlan(restored.nitrogenBETPressurePlan);
  expectCeiling(restored.nitrogenBETFillingCeiling);
  EXPECT_EQ(restored.systems.size(), original.systems.size());
}

TEST(TMMC_SHARED_BIAS, only_a_confirmed_sharp_plateau_tightens_the_initial_windows)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfWindows = 16;
  for (const double highMean : {143.5, 139.0, 120.0})
  {
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 161;
    ParallelTMMC driver(std::move(system), {300.0}, p);
    auto& scout = driver.nitrogenBETFillingCeiling.emplace();
    scout.converged = true;
    scout.meanOccupancy = 144.0;
    scout.standardDeviation = 0.6;
    scout.peakOccupancy = 145;
    scout.maxMacrostate = 161;
    scout.gurvichCap = 250;
    NitrogenBETScoutPoint middle, high;
    middle.meanOccupancy = 72.0;
    high.meanOccupancy = highMean;
    high.standardDeviation = 0.7;
    high.converged = true;
    driver.applyCeilingScouts(middle, high);
    const auto expected = highMean == 143.5 ? 150uz : 161uz;
    EXPECT_EQ(driver.maxMacrostate, expected);
    EXPECT_EQ(driver.numberOfStepsPerCycle, expected);
    EXPECT_EQ(driver.windowBoundaries.back(), expected);
    EXPECT_EQ(driver.systems.back().tmmc.maxMacrostate, expected);
    // (the loadings that the scouts reached, also where they disagree: that only keeps the start where it was)
    EXPECT_EQ(driver.ceilingFloor, 148uz);
    EXPECT_EQ(driver.ceilingLimit, 250uz);
  }
}

// The range of a scout that did not settle has half as much again as it saw. A range that can grow starts at the
// loadings that were seen, whether the other scouts agree or not.
TEST(TMMC_SHARED_BIAS, an_unconverged_scout_starts_the_adaptive_range_at_the_loadings_that_it_saw)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 16;
  p.automaticWindows = p.automaticEquilibration = true;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.tmmc.maxMacrostate = 158;
  ParallelTMMC driver(system, {300.0}, p);
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 85.32;
  scout.standardDeviation = 0.89;
  scout.peakOccupancy = 87;
  scout.maxMacrostate = 158;
  scout.gurvichCap = 200;
  NitrogenBETScoutPoint middle, high;
  middle.meanOccupancy = 44.0;
  high.meanOccupancy = 85.1;
  driver.applyCeilingScouts(middle, high);
  EXPECT_TRUE(driver.adaptiveCeiling);
  EXPECT_EQ(driver.ceilingFloor, 90uz);
  EXPECT_EQ(driver.maxMacrostate, 100uz);
  EXPECT_EQ(driver.numberOfStepsPerCycle, 100uz);
  EXPECT_EQ(driver.windowBoundaries.back(), 100uz);
  EXPECT_EQ(driver.systems.back().tmmc.maxMacrostate, 100uz);
  EXPECT_EQ(driver.ceilingLimit, 200uz);
  high.meanOccupancy = 65.0;
  driver.applyCeilingScouts(middle, high);
  EXPECT_EQ(driver.ceilingFloor, 90uz);

  // The scouts of CBMC of argon in LAU, where the range stayed at 152 molecules.
  system.tmmc.maxMacrostate = 152;
  ParallelTMMC lau(system, {300.0}, p);
  lau.nitrogenBETFillingCeiling = NitrogenBETFillingCeiling{
      .maxMacrostate = 152, .meanOccupancy = 82.77, .standardDeviation = 1.4, .peakOccupancy = 96, .cycles = 50000,
      .converged = false, .gurvichCap = 450, .saturationPressure = 101325.0};
  high.meanOccupancy = 90.0;
  high.standardDeviation = 1.0;
  high.peakOccupancy = 92;
  high.converged = true;
  lau.applyCeilingScouts(middle, high);
  EXPECT_EQ(lau.ceilingFloor, 99uz);
  EXPECT_EQ(lau.maxMacrostate, 109uz);
  EXPECT_EQ(lau.ceilingLimit, 450uz);
}

TEST(TMMC_SHARED_BIAS, auto_walkers_respect_the_tightened_floor_and_thread_budget)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = p.numberOfThreads = 4;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.tmmc.maxMacrostate = 1500;
  ParallelTMMC driver(system, {300.0}, p);
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.peakOccupancy = 20;
  scout.meanOccupancy = 19.0;
  scout.gurvichCap = 1500;
  NitrogenBETScoutPoint middle, high;
  middle.meanOccupancy = 10.0;
  high.meanOccupancy = 19.0;
  high.converged = true;
  driver.applyCeilingScouts(middle, high);
  driver.scaleWalkerCount();
  EXPECT_EQ(driver.maxMacrostate, 25uz);
  EXPECT_EQ(driver.numberOfWindows, 13uz);
  EXPECT_LE(driver.numberOfWindows + 2uz, driver.ceilingFloor);
  EXPECT_EQ(driver.workerCount(), 4uz);
  ParallelTMMC large(system, {300.0}, p);
  large.scaleWalkerCount();
  EXPECT_EQ(large.numberOfWalkers, 64uz);
  EXPECT_EQ(large.workerCount(), 4uz);
}

TEST(TMMC_SHARED_BIAS, contraction_balances_the_last_two_unqualified_windows_once)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  auto system = makeSystem(Move::Types::SwapCBMC, 16);
  system.tmmc.maxMacrostate = 29;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.adaptiveCeiling = true;
  driver.ceilingLimit = 29;
  driver.ceilingFloor = 18;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 16;
  driver.systems[1].tmmc.minMacrostate = 14;
  for (auto& s : driver.systems)
  {
    s.tmmc.initialize();
    std::iota(s.tmmc.bias.begin(), s.tmmc.bias.end(), 100.0 * static_cast<double>(s.tmmc.minMacrostate));
    s.tmmc.localCMatrix = s.tmmc.cmatrix;
  }
  driver.resizeCeiling(19, 50000);
  EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 10uz);
  EXPECT_EQ(driver.systems[1].tmmc.minMacrostate, 8uz);
  EXPECT_EQ(driver.systems[1].tmmc.maxMacrostate, 19uz);
  EXPECT_EQ(driver.systems[0].numberOfIntegerMoleculesPerComponent.front(), 10uz);
  for (const auto& s : driver.systems)
  {
    EXPECT_TRUE(s.tmmc.localCMatrix.empty());
    for (std::size_t j = 1; j < s.tmmc.bias.size(); ++j)
      EXPECT_DOUBLE_EQ(s.tmmc.bias[j] - s.tmmc.bias[j - 1], 1.0);
  }
}

TEST(TMMC_SHARED_BIAS, rebalance_compares_samples_per_crossing_after_timeout)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 1000000;
  p.requiredWindowCrossings = 4;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 11;
  driver.systems[1].tmmc.minMacrostate = 9;
  for (auto& s : driver.systems) s.tmmc.initialize();

  // SAF timings on two equal-cost windows. The passing test ran longer
  // overall but needed only 892,500 samples per crossing.
  auto& slow = driver.windowTravelTests[0];
  auto& fast = driver.windowTravelTests[1];
  fast.passed = fast.biasHeld = slow.refining = true;
  fast.crossings = p.requiredWindowCrossings;
  fast.heldSamples = 3570000;
  slow.heldSamples = 2370000;
  slow.failedTests = slow.stableIntervals = 2;
  // A partial crossing record leaves too little predicted improvement.
  slow.crossings = 1;
  EXPECT_FALSE(driver.rebalanceWindows(0, 50000));
  slow.crossings = 0;
  EXPECT_FALSE(driver.rebalanceWindows(0, 875000));  // Predicted time ratio exceeds 0.60.
  EXPECT_FALSE(driver.rebalanceWindows(0, 950000));  // Fewer than three retry budgets left.
  ASSERT_TRUE(driver.rebalanceWindows(0, 50000));
  EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 8uz);
  EXPECT_EQ(driver.systems[1].tmmc.minMacrostate, 6uz);
  const auto& event = driver.outputJson["output"]["tmmc"]["windowRebalances"].at(0);
  EXPECT_NEAR(event.at("predictedWorkRatio").get<double>(), 14.0 / 11.0 * std::sqrt(892500.0 / 2370000.0), 1.e-12);
}

// One helper that crosses often enough does not pass the test while the other walkers are trapped. Its count alone used
// to look like a pass to the rebalancing, which then left the window as it was after every failure.
TEST(TMMC_SHARED_BIAS, crossings_of_a_single_helper_do_not_block_rebalancing)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 1000000;
  p.requiredWindowCrossings = 4;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 11;
  driver.systems[1].tmmc.minMacrostate = 9;
  for (auto& s : driver.systems) s.tmmc.initialize();
  auto& slow = driver.windowTravelTests[0];
  auto& fast = driver.windowTravelTests[1];
  fast.passed = fast.biasHeld = slow.refining = true;
  fast.crossings = p.requiredWindowCrossings;
  fast.heldSamples = 3570000;  // 892,500 per crossing
  slow.failedTests = 2;
  slow.crossings = slow.helperCrossings = p.requiredWindowCrossings;
  slow.heldSamples = 11850000;  // 2,370,000 per crossing, with the unfinished one
  slow.helperWalkers = 2;
  ASSERT_TRUE(slow.travelled(p.requiredWindowCrossings));
  EXPECT_FALSE(driver.rebalanceWindows(0, 50000));
  slow.helperWalkers = 1;
  ASSERT_FALSE(slow.travelled(p.requiredWindowCrossings));
  ASSERT_TRUE(driver.rebalanceWindows(0, 50000));
  EXPECT_LT(driver.systems[0].tmmc.maxMacrostate, 11uz);
}

// New bounds discard the counts behind the bias. On a link with a rare transition these take far longer to collect than
// the slow crossings take, and the window is worse off than before.
TEST(TMMC_SHARED_BIAS, rebalancing_must_save_more_than_a_new_qualification_costs)
{
  // (the second one would save time, but less than half of it)
  for (const double weight : {1.0, 3.0e-5, 1.0e-5})
  {
    SCOPED_TRACE(weight);
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = 2;
    p.numberOfEquilibrationCycles = 1000000;
    p.requiredWindowCrossings = 4;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.systems[0].tmmc.maxMacrostate = 11;
    driver.systems[1].tmmc.minMacrostate = 9;
    for (std::size_t id = 0; id < 2uz; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      auto& test = driver.windowTravelTests[id];
      m.initialize();
      test.refining = true;
      // A million swap trials in each direction. Those of the rare link have a small probability of acceptance, of
      // which each accounts for the full weight.
      std::ranges::fill(m.cmatrix, double3(1.0e5, 1.8e6, 1.0e5));
      test.maxUp.assign(m.cmatrix.size(), 1.0);
      test.maxDown.assign(m.cmatrix.size(), 1.0);
      test.squares.assign(m.cmatrix.size(), double3(1.0e5, 0.0, 1.0e5));
      if (id == 0uz)
      {
        m.cmatrix[4].z = test.squares[4].z = 2.0e6 * weight;
        m.cmatrix[4].y = 1.9e6 - m.cmatrix[4].z;
      }
    }
    auto& slow = driver.windowTravelTests[0];
    auto& fast = driver.windowTravelTests[1];
    fast.passed = fast.biasHeld = true;
    fast.crossings = p.requiredWindowCrossings;
    fast.heldSamples = 400000;
    slow.heldSamples = 2000000;
    slow.failedTests = 2;
    const bool common = weight == 1.0;
    EXPECT_EQ(driver.rebalanceWindows(0, 50000), common);
    const auto& tmmc = driver.outputJson["output"]["tmmc"];
    const auto& event = common ? tmmc.at("windowRebalances").at(0) : tmmc.at("declinedRebalances").at(0);
    const auto& expected = event.at("expectedCycles");
    // Two walkers share the work of four crossings, at 20 steps per cycle.
    EXPECT_NEAR(expected.at("unchanged").get<double>(), 4.0 * 2000000.0 / 2.0 / 20.0, 1.0e-6);
    if (common)
    {
      EXPECT_LT(expected.at("rebalanced").get<double>(), 100000.0);
      EXPECT_LT(driver.systems[0].tmmc.maxMacrostate, 11uz);
      EXPECT_FALSE(fast.passed);
      // The new windows keep a part of the counts.
      ASSERT_FALSE(driver.retainedLinks.empty());
      EXPECT_NEAR(driver.retainedLinks[0][4].counts.support(), 8.0, 1.0e-9);
      continue;
    }
    // The rare link has 20 or 60 units of support from 24 million trials. Eight of the sixteen remain after a move.
    const double rebalanced = expected.at("rebalanced");
    EXPECT_GT(rebalanced, 8.0 / (2.0e6 * weight) * 2.4e7 / 2.0 / 20.0);
    EXPECT_GT(rebalanced, 100000.0);
    EXPECT_EQ(rebalanced < 200000.0, weight == 3.0e-5);
    EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 11uz);
    EXPECT_TRUE(fast.passed);
    EXPECT_EQ(slow.failedTests, 2uz);
    EXPECT_TRUE(driver.retainedLinks.empty());

    // New counts alone do not reopen the decision, also not after a restart. Another failed test does.
    driver.systems[0].tmmc.cmatrix[4] = double3(1.0e5, 1.8e6, 1.0e5);
    slow.squares[4].z = 1.0e5;
    ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
    roundTrip(driver, restored, "tmmc_declined_rebalance");
    for (ParallelTMMC* d : {&driver, &restored})
    {
      EXPECT_FALSE(d->rebalanceWindows(0, 60000));
      EXPECT_EQ(d->outputJson["output"]["tmmc"]["declinedRebalances"].size(), 1uz);
      d->windowTravelTests[0].failedTests = 3;
      d->windowTravelTests[0].heldSamples = 2100000;
      EXPECT_TRUE(d->rebalanceWindows(0, 70000));
    }
  }
}

// Moving a cut back to where it was before a timeout repeats that failure, and resets both windows once more.
TEST(TMMC_SHARED_BIAS, a_timeout_never_moves_a_cut_back)
{
  std::size_t cut = 0;
  for (const auto* reason : {"none", "ceilingGrowth", "crossingTimeout"})
  {
    SCOPED_TRACE(reason);
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = 2;
    p.numberOfEquilibrationCycles = 1000000;
    p.requiredWindowCrossings = 4;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.systems[0].tmmc.maxMacrostate = 11;
    driver.systems[1].tmmc.minMacrostate = 9;
    for (auto& s : driver.systems) s.tmmc.initialize();
    auto& slow = driver.windowTravelTests[0];
    auto& fast = driver.windowTravelTests[1];
    fast.passed = fast.biasHeld = slow.refining = true;
    fast.crossings = p.requiredWindowCrossings;
    fast.heldSamples = 400000;
    slow.heldSamples = 2000000;
    slow.failedTests = 2;
    auto& tmmc = driver.outputJson["output"]["tmmc"];
    if (cut)
      tmmc["windowRebalances"].push_back({{"cycle", 1}, {"slowWalker", 1}, {"rightWalker", 1}, {"oldCut", cut},
                                          {"newCut", 11}, {"reason", reason}});
    const bool returns = std::string_view(reason) == "crossingTimeout";
    EXPECT_EQ(driver.rebalanceWindows(0, 50000), !returns);
    if (!cut) cut = driver.systems[0].tmmc.maxMacrostate;
    ASSERT_LT(cut, 11uz);
    EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, returns ? 11uz : cut);
    EXPECT_EQ(fast.passed, returns);
    EXPECT_EQ(tmmc.contains("declinedRebalances"), returns);
    if (!returns) continue;
    EXPECT_EQ(tmmc["declinedRebalances"].back().at("reason"), "earlierBounds");
    // It is judged once.
    EXPECT_FALSE(driver.rebalanceWindows(0, 60000));
    EXPECT_EQ(tmmc["declinedRebalances"].size(), 1uz);
  }
}

// The windows of a move are known to be slow to cross. A first test of a single unit failed before any walker could
// cross, and sent the window back to exploration.
TEST(TMMC_SHARED_BIAS, windows_moved_after_a_timeout_start_with_the_budget_of_a_retry)
{
  for (const auto swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    SCOPED_TRACE(swap == Move::Types::SwapCBMC ? "integer" : "fractional");
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = 2;
    p.numberOfEquilibrationCycles = 1000000;
    p.requiredWindowCrossings = 4;
    auto system = makeSystem(swap, 3);
    system.tmmc.maxMacrostate = 7;
    ParallelTMMC driver(system, {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    driver.numberOfStepsPerCycle = 0;
    driver.systems[0].tmmc.maxMacrostate = 4;
    driver.systems[1].tmmc.minMacrostate = 2;
    for (auto& s : driver.systems) s.tmmc.initialize();

    // The length of a first test that ends without a crossing.
    auto firstTest = [](ParallelTMMC& d, std::size_t id)
    {
      auto& test = d.windowTravelTests[id];
      test = {};
      test.refining = true;
      test.startTest(d.windowTestCycles);
      for (std::size_t cycle = 1; test.biasHeld && cycle <= 20uz * d.windowTestCycles; ++cycle)
        d.performWalkerCycle(id, d.simulationStage, 0, 60000uz + cycle);
      EXPECT_FALSE(test.biasHeld);
      return d.walkerJsons[id]["failedCrossingTests"].back()["testCycles"].get<std::size_t>() / d.windowTestCycles;
    };
    const auto before = firstTest(driver, 0);
    EXPECT_LT(before, 4uz);
    // A window that only grew with the ceiling keeps the ordinary first test.
    auto& history = driver.outputJson["output"]["tmmc"]["windowRebalances"];
    history.push_back({{"cycle", 1}, {"slowWalker", 1}, {"rightWalker", 1}, {"reason", "ceilingGrowth"}});
    EXPECT_EQ(firstTest(driver, 0), before);
    history.clear();

    auto& slow = driver.windowTravelTests[0];
    auto& fast = driver.windowTravelTests[1];
    slow = fast = {};
    fast.passed = fast.biasHeld = slow.refining = true;
    fast.crossings = p.requiredWindowCrossings;
    fast.heldSamples = 400000;
    slow.heldSamples = 2000000;
    slow.failedTests = 2;
    ASSERT_TRUE(driver.rebalanceWindows(0, 50000));
    ParallelTMMC restored(system, {300.0}, p);
    roundTrip(driver, restored, "tmmc_moved_window_budget");
    restored.numberOfStepsPerCycle = 0;
    for (ParallelTMMC* d : {&driver, &restored})
      for (std::size_t id : {0uz, 1uz}) EXPECT_EQ(firstTest(*d, id), 4uz);
  }
}

// A retry that was cut short without a crossing says that a crossing takes longer than the retry. Judged by it alone
// the window looked faster than a neighbour that had passed a long test, and kept its width.
TEST(TMMC_SHARED_BIAS, a_short_retry_does_not_make_a_slow_window_look_fast)
{
  WindowTravelTest record;
  for (const auto& [samples, crossings] : {std::pair{800uz, 0uz}, std::pair{400uz, 1uz}})
  {
    record.cycles = record.testCycles;
    record.startTest(1);
    ASSERT_TRUE(record.biasHeld);
    EXPECT_EQ(record.heldSamples, 0uz);
    record.heldSamples = samples;
    record.crossings = crossings;
    record.cycles = record.testCycles;
    record.endCycle(false, 4, 1);
    ASSERT_FALSE(record.biasHeld);
  }
  EXPECT_EQ(record.failedTests, 2uz);
  EXPECT_EQ(record.failedSamples, 1200uz);
  EXPECT_EQ(record.failedCrossings, 1uz);

  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 1000000;
  p.requiredWindowCrossings = 4;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 11;
  driver.systems[1].tmmc.minMacrostate = 9;
  for (auto& s : driver.systems) s.tmmc.initialize();
  auto& slow = driver.windowTravelTests[0];
  auto& fast = driver.windowTravelTests[1];
  fast.passed = fast.biasHeld = slow.refining = true;
  fast.crossings = p.requiredWindowCrossings;
  fast.heldSamples = 3570000;  // 892,500 per crossing
  slow.failedTests = 2;
  slow.heldSamples = slow.failedSamples = 500000;
  EXPECT_FALSE(driver.rebalanceWindows(0, 50000));
  slow.failedSamples = 2370000;
  slow.failedCrossings = 1;
  EXPECT_FALSE(driver.rebalanceWindows(0, 50000));
  slow.failedCrossings = 0;
  ASSERT_TRUE(driver.rebalanceWindows(0, 50000));
  const auto& event = driver.outputJson["output"]["tmmc"]["windowRebalances"].at(0);
  EXPECT_NEAR(event.at("predictedWorkRatio").get<double>(), 14.0 / 11.0 * std::sqrt(892500.0 / 2370000.0), 1.e-12);
  EXPECT_EQ(event.at("samplesPerCrossing"), 2370000.0);
  // The new bounds start without a record.
  EXPECT_EQ(slow.failedSamples, 0uz);
}

TEST(TMMC_SHARED_BIAS, repeated_timeouts_shift_either_wall_and_discard_old_helper_state)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 1000000;
  for (const bool upper : {false, true})
  {
    auto system = makeSystem(Move::Types::SwapCBCFCMC, upper ? 3uz : 16uz);
    ParallelTMMC driver(system, {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    const auto slow = upper ? 1uz : 0uz;
    auto& test = driver.windowTravelTests[slow];
    auto& fast = driver.windowTravelTests[1uz - slow];
    fast.passed = fast.biasHeld = test.refining = true;
    fast.heldSamples = 10000;
    test.heldSamples = 160000;
    test.failedTests = 2;
    driver.systems[0].tmmc.maxMacrostate = upper ? 5uz : 16uz;
    driver.systems[1].tmmc.minMacrostate = upper ? 3uz : 14uz;
    for (auto& s : driver.systems)
    {
      auto& m = s.tmmc;
      m.initialize();
      m.lambdaAttempts.resize(m.cmatrix.size());
      m.localCMatrix = m.cmatrix;
      m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
      std::iota(m.bias.begin(), m.bias.end(), 1000.0 * static_cast<double>(m.minMacrostate));
    }
    driver.scheduleEquilibrationHelpers(50000);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 1uz);
    // As many failures as the slow window: the donor that passed is judged by its speed.
    fast.failedTests = 2;
    fast.heldSamples = 640000;
    EXPECT_FALSE(driver.rebalanceWindows(slow, 50000));
    fast.heldSamples = 10000;
    test.refining = false;
    ASSERT_EQ(test.stableIntervals, 0uz);
    driver.updateSharedBias(50000);
    ASSERT_EQ(driver.outputJson["output"]["tmmc"]["windowRebalances"].size(), 1uz);
    driver.scheduleEquilibrationHelpers(50000);
    EXPECT_TRUE(driver.equilibrationHelpers.empty());
    EXPECT_FALSE(fast.passed);
    EXPECT_EQ(test.failedTests, 0uz);
    EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, driver.systems[1].tmmc.minMacrostate + 2uz);
    EXPECT_LT(driver.systems[slow].tmmc.maxMacrostate - driver.systems[slow].tmmc.minMacrostate, 16uz);
    for (const auto& s : driver.systems)
    {
      const auto& m = s.tmmc;
      EXPECT_TRUE(m.localCMatrix.empty());
      EXPECT_EQ(m.lambdaAttempts.size(), m.cmatrix.size());
      EXPECT_GE(s.numberOfIntegerMoleculesPerComponent.front(), m.minMacrostate);
      EXPECT_LE(s.numberOfIntegerMoleculesPerComponent.front(), m.maxMacrostate);
      for (std::size_t j = 1; j < m.bias.size(); ++j) EXPECT_DOUBLE_EQ(m.bias[j] - m.bias[j - 1], 1.0);
    }
    ParallelTMMC restored(system, {300.0}, p);
    roundTrip(driver, restored, "tmmc_rebalanced");
    EXPECT_EQ(restored.outputJson["output"]["tmmc"]["windowRebalances"].size(), 1uz);
  }
}

TEST(TMMC_SHARED_BIAS, pooled_contraction_requires_a_connected_declining_tail_and_time_to_requalify)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 100000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 10;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  double scale = 1.0;
  auto sample = [&](std::size_t cycle, double up, std::size_t exception, double exceptionalUp)
  {
    scale *= 12.0;  // Each check gets more bidirectional weight at the wall.
    for (auto& s : driver.systems)
    {
      auto& rows = s.tmmc.cmatrix;
      std::ranges::fill(rows, double3(100, 200 - up, up) * scale);
      rows[exception] = double3(100, 200 - exceptionalUp, exceptionalUp) * scale;
    }
    driver.refineCeiling(cycle);
    EXPECT_EQ(driver.maxMacrostate, 20uz);
  };
  sample(50000, 45, 0, 45);   // Edge between 1e-8 and 1e-6.
  EXPECT_EQ(driver.previousCeilingProposal, 20uz);
  sample(55000, 10, 0, 10);
  EXPECT_EQ(driver.previousCeilingProposal, 10uz);
  sample(60000, 10, 16, 0);   // Missing link invalidates the first proposal.
  EXPECT_EQ(driver.previousCeilingProposal, 0uz);
  sample(65000, 10, 19, 110);  // Edge is tiny but the final slope rises.
  EXPECT_EQ(driver.previousCeilingProposal, 20uz);
  sample(85000, 10, 0, 10);
  sample(90000, 10, 0, 10);   // Too late to restart a crossing test.
  EXPECT_EQ(driver.previousCeilingProposal, 20uz);
}

TEST(TMMC_RESTART_STATE, released_ceiling_repartitions_overpacked_windows_after_two_fresh_pooled_checks)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfWindows = 4;
  p.numberOfEquilibrationCycles = 1000000;
  for (const auto swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    ParallelTMMC driver(makeSystem(swap), {300.0}, p);
    driver.nitrogenBETPressurePlan = makePlan();
    auto& scout = driver.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.saturationPressure = driver.referencePressure;
    driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
    driver.ceilingFloor = 10;
    driver.ceilingLimit = 20;
    driver.windowTravelTests.resize(4);
    driver.walkerJsons.resize(4);
    constexpr std::array low{0uz, 4uz, 10uz, 15uz};
    constexpr std::array high{6uz, 12uz, 17uz, 20uz};
    for (std::size_t id = 0; id < 4; ++id)
    {
      auto& system = driver.systems[id];
      auto configuration = makeSystem(swap, high[id] - 1uz);
      configuration.tmmc = std::move(system.tmmc);
      system = std::move(configuration);
      auto& m = system.tmmc;
      m.minMacrostate = low[id];
      m.maxMacrostate = high[id];
      m.initialize();
      if (m.lambdaChain())
      {
        system.components.front().lambdaGC.currentBin = m.currentLambdaBin = 1;
        m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
      }
      std::ranges::fill(m.cmatrix, double3(100, 100, 10));
      std::iota(m.bias.begin(), m.bias.end(), 1000.0 * static_cast<double>(id));
      driver.windowTravelTests[id].passed = id == 0;
    }
    driver.refineCeiling(200000);
    ASSERT_EQ(driver.previousCeilingProposal, 10uz);
    driver.refineCeiling(205000);
    EXPECT_EQ(driver.maxMacrostate, 20uz);
    ParallelTMMC restored(makeSystem(swap), {300.0}, p);
    roundTrip(driver, restored, "parallel_tmmc_split_pending");
    restored.walkerJsons.resize(4);
    for (auto& s : restored.systems)
    {
      for (auto& row : s.tmmc.cmatrix) row += double3(100, 100, 10);
      for (auto& row : s.tmmc.lambdaAttempts) row += double3(100, 0, 100);
    }
    restored.refineCeiling(210000);
    ASSERT_EQ(restored.maxMacrostate, 10uz);
    EXPECT_EQ(restored.numberOfStepsPerCycle, 10uz);
    EXPECT_TRUE(restored.windowTravelTests.front().passed);
    EXPECT_EQ(restored.systems.front().tmmc.cmatrix.front().z, 20.0);
    roundTrip(restored, driver, "parallel_tmmc_split_resized");
    for (std::size_t id = 1; id < 4; ++id)
    {
      const auto& s = driver.systems[id];
      const auto& m = s.tmmc;
      const auto& left = driver.systems[id - 1uz].tmmc;
      EXPECT_EQ(left.maxMacrostate, m.minMacrostate + 2uz);
      EXPECT_LT(left.maxMacrostate, m.maxMacrostate);
      EXPECT_LE(m.maxMacrostate, 10uz);
      EXPECT_EQ(s.numberOfIntegerMoleculesPerComponent.front(), m.maxMacrostate - (m.lambdaChain() ? 1uz : 0uz));
      EXPECT_EQ(m.currentLambdaBin, m.lambdaChain() ? 1uz : 0uz);
      EXPECT_EQ(m.cmatrix.size(), m.numberOfChainStates());
      EXPECT_EQ(m.cmatrix.front().z, 0.0);
      EXPECT_FALSE(driver.windowTravelTests[id].passed);
      for (std::size_t k = 1; k < m.bias.size(); ++k) EXPECT_DOUBLE_EQ(m.bias[k] - m.bias[k - 1], 1.0);
    }
  }
}

TEST(TMMC_SHARED_BIAS, dense_scout_can_defer_growth_but_cannot_certify_an_unsafe_wall)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  // The scout follows the seed of the run. Its block means of 0.1 molecules have noise of the size of the plateau
  // tolerance, and one seed in seven finds no plateau within the default of 15000 cycles.
  p.randomSeed = 123;
  p.betScoutMaximumCycles = 100000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBMC, 5), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.adaptiveCeiling = d.ceilingFinalized = true;
  d.ceilingFloor = 20;
  d.ceilingLimit = 28;
  auto& scout = d.nitrogenBETFillingCeiling.emplace();
  scout.saturationPressure = d.referencePressure;
  auto& system = d.systems.front();
  auto& component = system.components.front();
  component.crossSection = 16.2;
  component.liquidVolume = 57.7;
  component.saturationPressure = d.referencePressure;
  d.windowTravelTests.resize(1);
  auto& test = d.windowTravelTests.front();
  test.passed = test.biasHeld = test.pooledBias = true;
  // Artificially flat counts predict a high edge. An independent gas
  // scout in the empty box at 10 kPa relaxes far below N=20.
  for (auto cycle : {5000uz, 10000uz, 15000uz})
  {
    std::ranges::fill(system.tmmc.cmatrix, double3(100, 100, 100) * static_cast<double>(cycle / 5000uz));
    d.refineCeiling(cycle);
  }
  EXPECT_TRUE(d.denseScoutDone);
  EXPECT_EQ(d.maxMacrostate, 20uz);
  EXPECT_GT(d.lastCeilingProbability, 1.e-4);
  EXPECT_EQ(d.unsafeCeilingChecks, 0uz);
  EXPECT_FALSE(d.equilibrationHasConverged());
  EXPECT_EQ(d.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].back().at("growthDeferredByScout"), true);
}

TEST(TMMC_SHARED_BIAS, hybrid_ceiling_requires_reliable_tail_and_can_reverse_an_extension)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 20;
  driver.ceilingLimit = 28;
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.saturationPressure = driver.referencePressure;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto sample = [&](std::size_t cycle, double up)
  {
    auto& rows = driver.systems.front().tmmc.cmatrix;
    const auto weight = static_cast<double>(cycle / 1000uz);
    std::ranges::fill(rows, double3(100, 200 - up, up) * weight);
    if (cycle <= 15000uz) rows[18] = double3(100, 195, 5);
    driver.refineCeiling(cycle);
  };
  test.refining = true;
  for (auto cycle = 5000uz; cycle <= 15000uz; cycle += 5000uz) sample(cycle, 100);
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  test.passed = test.biasHeld = test.pooledBias = true;
  EXPECT_FALSE(driver.equilibrationHasConverged());
  test.passed = test.biasHeld = test.pooledBias = false;
  test.refining = false;
  sample(20000, 100);
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  test.refining = true;
  sample(22000, 100);
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  test.stableIntervals = 1;
  // An interior tail hop has high Kish support but little total mass.
  test.maxUp.assign(21, 0.01);
  test.maxDown.assign(21, 1.0);
  auto& rows = driver.systems.front().tmmc.cmatrix;
  for (auto cycle : {23000uz, 24000uz})
  {
    std::ranges::fill(rows, double3(100, 100, 100) * static_cast<double>(cycle / 1000uz));
    rows[18].z = 8.0;
    rows[18].y += rows[18].x - 8.0;
    driver.refineCeiling(cycle);
    const auto& check = driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].back();
    EXPECT_GE(check.at("tailSupport").get<double>(), 16.0);
    EXPECT_EQ(check.at("minimumTailMass"), 8.0);
    EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  }
  test.maxUp.clear();
  test.maxDown.clear();
  sample(25000, 100);
  sample(30000, 100);
  EXPECT_EQ(driver.unsafeCeilingChecks, 2uz);
  sample(35000, 100);
  // (a flat tail takes the longest first step, the square root of the range)
  ASSERT_EQ(driver.maxMacrostate, 25uz);
  EXPECT_EQ(driver.ceilingFloor, 20uz);
  test.refining = true;
  // An edge around 1e-7 was too large for the old 1e-8 gate, even
  // though the previous wall and its extrapolated tail are both safe.
  test.stableIntervals = 1;  // Only a stable bias overrules the checks that led to the growth.
  sample(40000, 53);
  EXPECT_GT(driver.lastCeilingProbability, 1.e-8);
  EXPECT_LT(driver.lastCeilingProbability, 1.e-6);
  sample(45000, 53);
  EXPECT_EQ(driver.maxMacrostate, 20uz);
  // The same extension once more locks the range.
  driver.resizeCeiling(25, 50000);
  EXPECT_EQ(driver.ceilingFloor, 25uz);

  test.refining = true;
  test.stableIntervals = 1;
  for (auto cycle : {880000uz, 885000uz, 890000uz}) sample(cycle, 100);
  EXPECT_EQ(driver.maxMacrostate, 25uz);
  EXPECT_FALSE(driver.equilibrationHasConverged());
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  // A direct call past the budget must not wrap the remaining cycle count.
  test.refining = true;
  test.stableIntervals = 1;
  sample(p.numberOfEquilibrationCycles + 1uz, 100);
  const auto& check = driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].back();
  EXPECT_EQ(check.at("cycle"), p.numberOfEquilibrationCycles + 1uz);
  EXPECT_EQ(check.at("timeForGrowth"), false);
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
}

// A full pore ends steeply. Its last loading can have a probability of a few thousandths and still add next to nothing
// to the mean loading, which is all that the isotherm uses. A settled ceiling grew for such an edge, argon in FAU from
// 132 to 136 atoms, which restarted its top windows without a measurable effect on the loading.
TEST(TMMC_SHARED_BIAS, a_settled_ceiling_ignores_a_last_loading_that_adds_nothing_to_the_mean)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 20;
  driver.ceilingLimit = 28;
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.saturationPressure = driver.referencePressure;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.passed = test.biasHeld = test.pooledBias = true;
  // The probability rises up to 17 molecules and falls by exp(-decline) for each of the last three.
  auto sample = [&](std::size_t cycle, double decline)
  {
    auto& rows = driver.systems.front().tmmc.cmatrix;
    for (std::size_t n = 0; n < rows.size(); ++n)
    {
      const double up = 100.0 * std::exp(n < 17 ? 2.0 : -decline);
      rows[n] = double3(100.0, 900.0 - up, up) * static_cast<double>(cycle / 1000uz);
    }
    driver.refineCeiling(cycle);
  };
  const auto& checks = driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"];
  for (auto cycle = 5000uz; cycle <= 25000uz; cycle += 5000uz)
  {
    sample(cycle, 2.0);
    // The last loading has a probability of 0.19 %, and the loadings beyond it would add 0.007 % to the mean of 17.
    EXPECT_GT(driver.lastCeilingProbability, 1.e-3);
    EXPECT_LT(driver.lastCeilingProbability, 3.e-3);
    EXPECT_EQ(checks.back().at("missingLoadingLimit"), 1.e-4);
    EXPECT_NEAR(checks.back().at("missingLoading").get<double>(), 7.2e-5, 2.e-6);
    EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
    EXPECT_EQ(driver.maxMacrostate, 20uz);
    // The same edge must not hold back the start of production either.
    EXPECT_TRUE(driver.equilibrationHasConverged());
  }

  // A tail that misses 0.4 % of the loading still blocks production, and extends the range after three checks.
  // (the first of them only registers the jump of the estimate)
  std::size_t cycle = 30000uz;
  for (; cycle <= 50000uz && driver.maxMacrostate == 20uz; cycle += 5000uz)
  {
    sample(cycle, 1.0);
    EXPECT_GT(checks.back().at("missingLoading").get<double>(), 3.e-3);
    EXPECT_FALSE(driver.equilibrationHasConverged());
  }
  EXPECT_EQ(driver.maxMacrostate, 24uz);
  EXPECT_GE(cycle, 45000uz);
}

// A boundary move discards the counts at the wall. The first new ones can put the dense states far too low, and used to
// cut off states that a settled bias had given a clear probability.
TEST(TMMC_SHARED_BIAS, first_counts_never_overrule_a_settled_ceiling)
{
  struct Case
  {
    double edge;
    double missing;  // the part of the loading that the earlier check found missing: more than 1e-4 is too much
    bool stable;
    double support;
    std::size_t stableNow;
    std::size_t expected;
  };
  for (const auto& c :
       {Case{7.0e-5, 1.0e-5, true, 1000.0, 0uz, 22uz}, Case{2.0e-3, 5.0e-4, true, 1000.0, 0uz, 23uz},
        Case{7.0e-5, 1.0e-5, false, 1000.0, 0uz, 18uz}, Case{7.0e-5, 1.0e-5, true, 3.0, 0uz, 18uz},
        Case{1.0e-7, 1.0e-8, true, 1000.0, 0uz, 18uz}, Case{7.0e-5, 1.0e-5, true, 1000.0, 1uz, 18uz}})
  {
    SCOPED_TRACE(std::format("edge {} stable {} support {} now {}", c.edge, c.stable, c.support, c.stableNow));
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = true;
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
    driver.ceilingFloor = 18;
    driver.ceilingLimit = 28;
    auto& scout = driver.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.saturationPressure = driver.referencePressure;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    driver.resizeCeiling(24, 5000);
    ASSERT_EQ(driver.maxMacrostate, 24uz);
    driver.ceilingFloor = 18;
    driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].push_back(
        {{"cycle", 5000}, {"maximum", 22}, {"pooledEdge", c.edge}, {"missingLoading", c.missing},
         {"tailSupport", c.support}, {"wallReady", true}, {"wallStable", c.stable}});
    driver.windowTravelTests.front().refining = true;
    driver.windowTravelTests.front().stableIntervals = c.stableNow;
    for (auto cycle : {10000uz, 15000uz})
    {
      EXPECT_EQ(driver.maxMacrostate, 24uz);
      std::ranges::fill(driver.systems.front().tmmc.cmatrix,
                        double3(1000, 1000, 100) * static_cast<double>(cycle / 5000uz));
      driver.refineCeiling(cycle);
    }
    EXPECT_EQ(driver.maxMacrostate, c.expected);
  }
}

// The check that extended a range tells how far it has to go. The first counts at the new top, before its bias is
// stable, may not take the extension back but for one loading: for CFCMC of argon in MWF a range went from 623 to 627
// atoms and back to 624 within 10,000 cycles, and had to grow to 628 when its bias was stable, 45,000 cycles later.
TEST(TMMC_SHARED_BIAS, first_counts_do_not_take_an_extension_back)
{
  for (const bool stable : {false, true})
  {
    SCOPED_TRACE(stable);
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = true;
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
    driver.ceilingFloor = 18;
    driver.ceilingLimit = 28;
    auto& scout = driver.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.saturationPressure = driver.referencePressure;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].push_back(
        {{"cycle", 5000}, {"maximum", 20}, {"pooledEdge", 0.0141}, {"missingLoading", 9.7e-4}, {"tailSupport", 1000.0},
         {"tailProposal", 24}, {"wallReady", true}, {"wallStable", true}});
    driver.resizeCeiling(24, 5000);
    driver.windowTravelTests.front().refining = true;
    driver.windowTravelTests.front().stableIntervals = stable;
    for (auto cycle : {10000uz, 15000uz})
    {
      std::ranges::fill(driver.systems.front().tmmc.cmatrix,
                        double3(1000, 1000, 10) * static_cast<double>(cycle / 5000uz));
      driver.refineCeiling(cycle);
    }
    // (a stable bias may shorten the range again)
    EXPECT_EQ(driver.maxMacrostate, stable ? 20uz : 24uz);
  }
}

// A range that starts far too low used to grow by at most four loadings at a time, and each extension has to wait for a
// stable bias. After one that proved too short the next can be twice as long. A range that was shortened, or never
// extended, starts with the square root of its size.
TEST(TMMC_SHARED_BIAS, an_extension_that_was_too_short_is_followed_by_a_longer_one)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 20;
  driver.ceilingLimit = 100;
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.saturationPressure = driver.referencePressure;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  std::size_t cycle = 0;
  auto grow = [&]
  {
    const auto before = driver.maxMacrostate;
    for (std::size_t check = 1; check <= 3 && driver.maxMacrostate == before; ++check)
    {
      driver.windowTravelTests.front().refining = true;
      driver.windowTravelTests.front().stableIntervals = 1;
      // Every loading is more probable than the one before.
      std::ranges::fill(driver.systems.front().tmmc.cmatrix, double3(100, 700, 200) * static_cast<double>(check));
      driver.refineCeiling(cycle += 5000);
    }
    return driver.maxMacrostate;
  };
  ASSERT_EQ(driver.maxMacrostate, 20uz);
  EXPECT_EQ(grow(), 25uz);
  EXPECT_EQ(grow(), 35uz);
  EXPECT_EQ(grow(), 55uz);
  driver.ceilingFloor = 40;
  driver.resizeCeiling(49, cycle);
  ASSERT_EQ(driver.maxMacrostate, 49uz);
  EXPECT_EQ(grow(), 56uz);
}

// Late growth resets windows that may not qualify again in time. Once all of them have passed, though, an excess at the
// edge is all that holds back production. The driver used to wait for the end of the equilibration, and then stopped.
TEST(TMMC_SHARED_BIAS, a_late_excess_extends_the_range_once_every_window_has_passed)
{
  for (const bool passed : {true, false})
    for (const std::size_t start : {800000uz, 950000uz})
    {
      SCOPED_TRACE(std::format("passed {} start {}", passed, start));
      ParallelTMMCParameters p;
      p.automaticWindows = p.automaticEquilibration = true;
      p.numberOfWindows = 1;
      p.numberOfEquilibrationCycles = 1000000;
      ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
      driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
      driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
      driver.ceilingFloor = 20;
      driver.ceilingLimit = 28;
      auto& scout = driver.nitrogenBETFillingCeiling.emplace();
      scout.meanOccupancy = 5.0;
      scout.saturationPressure = driver.referencePressure;
      driver.windowTravelTests.resize(1);
      driver.walkerJsons.resize(1);
      auto& test = driver.windowTravelTests.front();
      test.refining = true;
      test.stableIntervals = 1;
      test.passed = test.biasHeld = test.pooledBias = passed;
      for (auto cycle = start; cycle < start + 15000uz; cycle += 5000uz)
      {
        EXPECT_EQ(driver.maxMacrostate, 20uz);
        std::ranges::fill(driver.systems.front().tmmc.cmatrix,
                          double3(100, 100, 100) * static_cast<double>(cycle / 1000uz));
        driver.refineCeiling(cycle);
        EXPECT_FALSE(driver.equilibrationHasConverged());
      }
      // The last tenth of the cycles is too short to qualify the new range.
      EXPECT_EQ(driver.maxMacrostate, passed && start == 800000uz ? 25uz : 20uz);
    }
}

// Full pores have a one-sided distribution: argon in CHA stops at 6 atoms per cage, and the next atom costs 20 kT. The
// scouts put the floor of the ceiling at five standard deviations above the mean loading, which keeps loadings with a
// probability of 1e-50. Only such a wall closes the range below that floor. A soft tail does not: its first steps can
// be far too steep. CFCMC of argon in FAU went to 131 atoms that way, which has a relative probability of 0.07.
TEST(TMMC_SHARED_BIAS, only_a_wall_takes_the_ceiling_below_the_floor_of_the_scouts)
{
  const std::vector<double> slopes{5, 5, 5, 5, 4, -20, -15, -15, -15, -15};
  const auto estimate = tmmcEstimateCeiling(0uz, 6uz, 20uz, slopes, slopes);
  ASSERT_TRUE(estimate);
  EXPECT_EQ(estimate->proposal, 6uz);
  EXPECT_EQ(estimate->contractionStop, "floor");
  // The most probable loading itself can never be the ceiling.
  EXPECT_EQ(tmmcEstimateCeiling(0uz, 2uz, 20uz, slopes, slopes)->proposal, 6uz);

  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The cost in kT of the step from 10 to 11 molecules and of the steps after it, and the resulting ceiling. A step
  // of 19 kT closes the range at the last loading before it. One of 12 kT is not negligible itself, and the range
  // keeps the state behind it. With steps of 8 kT the tail ends at the floor.
  struct Case
  {
    double first, next;
    std::size_t maximum;
  };
  for (const auto& [first, next, maximum] : {Case{19.0, 19.0, 10uz}, Case{12.0, 19.0, 11uz}, Case{8.0, 8.0, 18uz}})
  {
    SCOPED_TRACE(first);
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 9.5;
    scout.peakOccupancy = 10;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 18;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    for (std::size_t n = 0; n < rows.size(); ++n)
      rows[n] = n < 10 ? double3(1000, 98000, 1000 * std::exp(4.0))
                       : double3(1000, 99000, 1000 * std::exp(n == 10 ? -first : -next));
    for (auto& row : rows) row = row * 1e9;
    d.refineCeiling(200000);
    EXPECT_EQ(d.ceilingFloor, 18uz);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    for (auto& row : d.systems.front().tmmc.cmatrix) row = row * 2.0;
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    ASSERT_EQ(stats.contains("closedCeiling"), maximum < 18uz);
    if (maximum < 18uz) EXPECT_EQ(stats["closedCeiling"]["maximum"], maximum);
  }
}

// The steps between overfilled loadings start much too small and grow while their windows are sampled. CFCMC of argon
// in CHA closed its range at 329 atoms, five above the last loading that fits, because only that step was steep enough
// by itself. A closed range never changed again, and the windows between 324 and 329 did not pass.
TEST(TMMC_SHARED_BIAS, a_closed_range_closes_again_at_a_lower_loading_once_the_steps_have_relaxed)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // A window that has passed would have to pass again on its new bounds, for nothing. An earlier check with a settled
  // bias that found a clear probability at 12 molecules shows that these steps are wrong, as for FAU.
  enum class Case { Waiting, Passed, Contradicted };
  for (const auto type : {Case::Waiting, Case::Passed, Case::Contradicted})
  {
    SCOPED_TRACE(static_cast<int>(type));
    const bool passed = type == Case::Passed;
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 9.5;
    scout.peakOccupancy = 10;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 11;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}, {"mean", 9.6}};
    if (type == Case::Contradicted)
      stats["ceilingSafetyChecks"].push_back({{"cycle", 150000}, {"maximum", 12}, {"pooledEdge", 0.01},
                                              {"missingLoading", 1e-3}, {"wallReady", true}, {"wallStable", true},
                                              {"tailSupport", 1e4}});
    // The steps above 10 molecules cost this much, up to a wall above 13 molecules.
    auto check = [&](double cost, double wall, double attempts, std::size_t cycle)
    {
      auto& rows = d.systems.front().tmmc.cmatrix;
      for (std::size_t n = 0; n < rows.size(); ++n)
        rows[n] = (n < 10 ? double3(1000, 98000, 1000 * std::exp(4.0))
                          : double3(1000, 99000, 1000 * std::exp(n < 13 ? -cost : -wall))) * attempts;
      d.refineCeiling(cycle);
    };
    // Without a steep step the pores are not full, and the ordinary limits of the tail decide.
    check(10.0, 10.0, 1e9, 200000);
    EXPECT_FALSE(stats.contains("closedCeilingChecks"));
    // The wall shows that the pores are full. The probability is negligible after two steps already.
    check(10.0, 19.0, 2e9, 205000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    check(10.0, 19.0, 3e9, 210000);
    if (type == Case::Contradicted)
    {
      EXPECT_FALSE(stats.contains("closedCeiling"));
      EXPECT_GE(d.maxMacrostate, 13uz);
      continue;
    }
    EXPECT_EQ(d.maxMacrostate, 11uz);
    ASSERT_TRUE(stats.contains("closedCeiling"));
    EXPECT_EQ(stats["closedCeiling"]["maximum"], 11uz);
    d.windowTravelTests.front().refining = true;
    d.windowTravelTests.front().passed = passed;
    // Still above the limit of 1e-6.
    check(12.0, 19.0, 4e9, 215000);
    check(12.0, 19.0, 5e9, 220000);
    EXPECT_EQ(d.maxMacrostate, 11uz);
    check(18.0, 19.0, 6e9, 225000);
    EXPECT_EQ(d.maxMacrostate, 11uz);
    check(18.0, 19.0, 7e9, 230000);
    EXPECT_EQ(d.maxMacrostate, passed ? 11uz : 10uz);
    EXPECT_EQ(stats["closedCeiling"]["maximum"], d.maxMacrostate);
  }
}

// CBMC of argon in CHA never places a seventh atom in a cage. The loading above 324 then has no reverse moves, and
// every ceiling decision was suspended for the rest of the run.
TEST(TMMC_SHARED_BIAS, a_loading_that_cbmc_cannot_reach_closes_the_range)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  enum class Case { Closes, Disagreement, FewAttempts, Possible, BelowPeak };
  for (const auto type : {Case::Closes, Case::Disagreement, Case::FewAttempts, Case::Possible, Case::BelowPeak})
  {
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 9.5;
    scout.peakOccupancy = type == Case::BelowPeak ? 11 : 10;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 18;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", type != Case::Disagreement}, {"mean", 9.6}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n < 10; ++n) rows[n] = double3(20, 1e6, 1000);
    rows[10] = double3(20, type == Case::FewAttempts ? 1e3 : 1e6, type == Case::Possible ? 1e-3 : 1e-9);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    for (auto& row : rows) row = row * 2.0;
    d.refineCeiling(205000);
    if (type != Case::Closes)
    {
      EXPECT_EQ(d.maxMacrostate, 20uz);
      EXPECT_FALSE(stats.contains("closedCeiling"));
      continue;
    }
    EXPECT_EQ(d.maxMacrostate, 10uz);
    ASSERT_TRUE(stats.contains("closedCeiling"));
    EXPECT_EQ(stats["closedCeiling"]["maximum"], 10);

    // The last loading is the most probable one, but that is no reason to extend the range again.
    auto fill = [&](double up)
    {
      auto& present = d.systems.front().tmmc.cmatrix;
      ASSERT_EQ(present.size(), 11uz);
      for (auto& row : present) row = double3(20, 1e6, 1000);
      present.back().z = up;
    };
    for (const auto cycle : {210000uz, 215000uz, 220000uz, 225000uz})
    {
      fill(1e-9);
      d.refineCeiling(cycle);
      EXPECT_EQ(d.maxMacrostate, 10uz);
      EXPECT_EQ(d.unsafeCeilingChecks, 0uz);
    }
    // Insertions that do become possible open it again.
    fill(500.0);
    d.refineCeiling(230000);
    EXPECT_FALSE(stats.contains("closedCeiling"));
  }
}

// A scout fills the pores from empty and can visit a loading that full pores do not reach again: 325 atoms of argon in
// CHA, where 324 fill the cell, for one run in seven. The range of that run could not close at 324 atoms, where its
// walkers had tried the insertion 62 million times without one acceptance, and its last window was never crossed. The
// scout from full pores did not run either: it asked for a walker with as many molecules as the first scout had seen.
TEST(TMMC_SHARED_BIAS, a_loading_that_only_the_scout_reached_does_not_keep_the_range_open)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  p.randomSeed = 42;
  p.betScoutMaximumCycles = 100000;
  // The scout of 11 molecules had 20 steps in a cycle. The walkers try the step from 10 molecules a million times
  // before the first check and two million times before the second: 16 times the steps of a scout of 1,000 cycles, and
  // not those of one of 10,000 cycles. A scout without a number of cycles tells nothing about its steps.
  for (const std::size_t cycles : {1000uz, 10000uz, 0uz})
  {
    SCOPED_TRACE(std::format("cycles of the first scout {}", cycles));
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    // (the gas in this box has 0.07 molecules at the pressure of the scout, which the scout from full pores finds)
    scout.meanOccupancy = 0.1;
    scout.peakOccupancy = 11;
    scout.cycles = cycles;
    scout.saturationPressure = d.referencePressure;
    auto& component = d.systems.front().components.front();
    component.crossSection = 16.2;
    component.liquidVolume = 57.7;
    component.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = true;
    ASSERT_FALSE(d.denseScoutDone);
    d.ceilingFloor = 18;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n < 10; ++n) rows[n] = double3(20, 1e6, 1000);
    rows[10] = double3(20, 1e6, 1e-9);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    // The walker with 10 molecules is the densest that there is, and the scout from full pores starts from it.
    EXPECT_EQ(d.denseScoutDone, cycles == 1000uz);
    for (auto& row : rows) row = row * 2.0;
    d.refineCeiling(205000);
    if (cycles != 1000uz)
    {
      EXPECT_EQ(d.maxMacrostate, 20uz);
      EXPECT_FALSE(d.denseScoutDone);
      EXPECT_FALSE(stats.contains("closedCeilingChecks"));
      continue;
    }
    ASSERT_TRUE(stats.contains("denseCeilingScout"));
    EXPECT_EQ(stats["denseCeilingScout"].at("start"), 10);
    EXPECT_TRUE(stats["denseCeilingScout"].at("agreement"));
    EXPECT_EQ(d.maxMacrostate, 10uz);
    ASSERT_TRUE(stats.contains("closedCeiling"));
    EXPECT_EQ(stats["closedCeiling"]["maximum"], 10);
    EXPECT_EQ(stats["closedCeiling"]["scoutPeak"], 11);
  }
}

// The loading where the tail becomes negligible can be a measured one, with the step that integer CBMC cannot make
// after it. The attempts and the expected counts that were asked for were those of the measured step: a handful of
// attempts at the loading above it, none of them accepted, then closed the range, and the confirmation needed no
// new attempt there.
TEST(TMMC_SHARED_BIAS, an_unreachable_step_after_a_measured_one_needs_attempts_of_its_own)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  enum class Case { Closes, FewAttempts, NoNewAttempts };
  for (const auto type : {Case::Closes, Case::FewAttempts, Case::NoNewAttempts})
  {
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 7.5;
    scout.peakOccupancy = 8;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 18;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}, {"mean", 7.6}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n < 8; ++n) rows[n] = double3(20, 1e6, 1000);
    // two measured steps of 1e-4 and 5e-4, after which the tail is negligible, and a loading that was hardly visited
    rows[8] = double3(20, 1e6, 20);
    rows[9] = double3(200000, 1e6, 16);
    rows[10] = double3(32000, type == Case::FewAttempts ? 0.0 : 4e6, 1e-9);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    for (auto& row : rows) row = row * 2.0;
    // (the attempts at the measured loading are new, those at the loading above it are not)
    if (type == Case::NoNewAttempts) rows[10] = double3(32000, 4e6, 1e-9);
    d.refineCeiling(205000);
    if (type == Case::Closes)
    {
      EXPECT_EQ(d.maxMacrostate, 9uz);
      EXPECT_TRUE(stats.contains("closedCeiling"));
    }
    else
    {
      EXPECT_EQ(d.maxMacrostate, 20uz) << static_cast<int>(type);
      EXPECT_FALSE(stats.contains("closedCeiling")) << static_cast<int>(type);
    }
  }
}

// A range that starts too wide keeps loadings that no walker reaches. One unmeasured step at its top left the tail
// without an estimate: CFCMC of argon in FAU, started at 146 atoms, came down to 135 only after 600,000 cycles. The
// measured part shortens the range once its own last loading is negligible. A measured part that ends at a loading
// with a clear probability says nothing about the loadings above it, and the range stays.
TEST(TMMC_SHARED_BIAS, the_measured_part_of_a_too_wide_range_shortens_it)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability falls by exp(-decline) per molecule above 5 molecules, and is measured up to 15.
  struct Case
  {
    double decline;
    std::size_t maximum, checks, tailProposal;
  };
  for (const auto& [decline, maximum, checks, tailProposal] :
       {Case{3.0, 10uz, 2uz, 10uz}, Case{1.7, 20uz, 2uz, 13uz}, Case{1.0, 20uz, 0uz, 0uz}})
  {
    SCOPED_TRACE(decline);
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n < 15; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -decline);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
    }
    // The last loading that was reached: one expected insertion in 10,000 attempts is no measured step, and the
    // loadings above it have no attempts at all.
    rows[15] = double3(1000, 8999, 1);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    for (auto& row : rows) row = row * 1.5;
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    EXPECT_FALSE(stats.contains("closedCeiling"));
    ASSERT_EQ(stats.contains("measuredCeilingChecks") ? stats["measuredCeilingChecks"].size() : 0uz, checks);
    if (!checks) continue;
    const auto& check = stats["measuredCeilingChecks"].back();
    EXPECT_EQ(check.at("measured"), 15uz);
    EXPECT_EQ(check.at("tailProposal"), tailProposal);
    EXPECT_EQ(check.at("proposal"), maximum);
    EXPECT_EQ(check.at("edge").get<double>() < 1.e-8, maximum < 20uz);
  }
}

// The last loadings of a range can be too hard to sample: CBMC of argon in FAU passed its tests in 400,000 cycles with
// a range of 132 atoms, and not in a million cycles with 134 or 136, although the atoms above 132 change the loading by
// less than a millionth. Their probability of 1e-7 was above the 1e-8 that allowed a shorter range, and the floor of
// the scouts held the range as well. The reliable steps below such a top decide: the range ends at the lowest loading
// that keeps the loading, also below the floor, but never below a loading that a scout reached from the empty pores.
// A top with reliable steps is left alone while its window is on its way to a test, here in a refinement that began
// 10,000 cycles ago, and so is a range whose lower steps are not reliable themselves.
TEST(TMMC_SHARED_BIAS, a_top_without_reliable_steps_ends_at_the_loading_that_is_needed)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability falls by exp(-3) per molecule above 5 molecules: 3e-7 at the 10 molecules of the range. The rows
  // from 'weak' on have 600 attempts instead of a million, which gives their steps 3 expected insertions.
  struct Case
  {
    std::size_t weak, visited, maximum;
    bool record;
  };
  for (const auto& [weak, visited, maximum, record] :
       {Case{9uz, 6uz, 8uz, true}, Case{9uz, 9uz, 9uz, true}, Case{11uz, 6uz, 10uz, true},
        Case{6uz, 6uz, 10uz, true}, Case{9uz, 6uz, 10uz, false}})
  {
    SCOPED_TRACE(std::format("weak rows from {}, scouts reached {}, record {}", weak, visited, record));
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = visited;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    d.windowTravelTests.front().refinementStart = d.windowTravelTests.front().batchCycle = 190000;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    if (record) d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", visited}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up) * (n < weak ? 1.0 : 6.0e-4);
    }
    ASSERT_EQ(d.maxMacrostate, 10uz);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    for (auto& row : rows) row = row * 1.5;
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    EXPECT_EQ(d.ceilingFloor, std::min(maximum, 9uz));
    // (a range that was shortened to what the loading needs is final)
    EXPECT_EQ(d.ceilingLimit, maximum < 10uz ? maximum : 25uz);
    EXPECT_EQ(stats.contains("neededCeilingChecks") ? stats["neededCeilingChecks"].size() : 0uz,
              maximum < 10uz ? 2uz : 0uz);
    if (!record)
    {
      EXPECT_FALSE(stats.contains("neededCeiling"));
      continue;
    }
    if (maximum < 10uz)
    {
      // The first counts at the new end make it as probable as the loading below it. That made a range of argon in
      // FAU grow to where no window passes. They do not move a range that the loading set.
      EXPECT_EQ(stats.at("neededCeiling").at("final"), maximum);
      auto& test = d.windowTravelTests.front();
      test.refining = true;
      test.stableIntervals = 1;
      auto& fresh = d.systems.front().tmmc.cmatrix;
      ASSERT_EQ(fresh.size(), maximum + 1uz);
      for (std::size_t n = 0; n <= maximum; ++n) fresh[n] = double3(1.0e5, 8.0e5, 1.0e5);
      for (std::size_t cycle = 210000; cycle <= 240000; cycle += 5000)
      {
        for (auto& row : fresh) row = row * 1.2;
        d.refineCeiling(cycle);
      }
      EXPECT_EQ(d.maxMacrostate, maximum);
      EXPECT_FALSE(stats.contains("ceilingUpdates") && stats["ceilingUpdates"].size() > 1uz);
    }
    // The end that the loading needs is found in each case. Whether the range is cut there depends on the statistics.
    const auto& last = stats.at("neededCeiling");
    EXPECT_EQ(last.at("needed"), std::max(visited, 8uz));
    EXPECT_EQ(last.at("retainedReliable"), weak > 6uz);
    EXPECT_EQ(last.at("aboveReliable"), weak > 10uz);
  }
}

// The steps below the end that the loading needs have to be reliable before the range is cut there, and they only
// become so while walkers visit them. For CBMC of argon in FAU two ranges of 140 and 141 atoms, of which 132 were
// needed, had a window at the top that could not reach its last loadings: it was never tested, and its walker and
// helpers stayed at 134 to 136 atoms, with 60 million trials there in 60,000 cycles and not one at 133 atoms or below.
// The step from 131 to 132 atoms kept 4.5 and 14.1 expected insertions, where 16 make it reliable, and the runs were
// still waiting for it at cycle 600,000, on their way to the limit of the equilibration. Steps that are measured and
// that, at their rate over the longest batch of a refinement, would not be reliable after as long again are stalled:
// the range ends at the loading that they give, which is what brings the walkers back to them.
TEST(TMMC_SHARED_BIAS, steps_below_the_needed_end_that_no_walker_visits_any_more_shorten_the_range)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // As in the test above: the probability falls by exp(-3) per molecule above 5 molecules, and the rows from 6
  // molecules on have 600 attempts, which gives their steps 3 expected insertions. The loading needs 8 molecules.
  // 'growth' is the factor by which all counts grow from one check to the next.
  struct Case
  {
    double growth;
    bool stalled;
  };
  for (const auto& [growth, stalled] :
       {Case{1.0, true},    // no walker comes there any more
        Case{1.01, true},   // a visit now and then: 3.2 expected insertions after 40,000 cycles
        Case{1.2, false}})  // on their way: 12.9 expected insertions after 40,000 cycles
  {
    SCOPED_TRACE(std::format("counts grow by a factor {} per check", growth));
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    scout.gurvichCap = 25;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    // (what the refinements of this range keep: a record for each of its 10 steps)
    d.retainedLinks.assign(1, std::vector<RetainedLink>(10));
    // (the window at the top has not had a test, and is not refining)
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up) * (n < 6uz ? 1.0 : 6.0e-4);
    }
    ASSERT_EQ(d.maxMacrostate, 10uz);
    // Checks every 5,000 cycles. As long as the steps are not reliable, the checks ask for 8 molecules and leave the
    // range as it is: for 40,000 cycles in each case, whatever the counts do.
    std::size_t cycle = 200000;
    for (; cycle < 240000; cycle += 5000)
    {
      d.refineCeiling(cycle);
      EXPECT_EQ(d.maxMacrostate, 10uz) << cycle;
      EXPECT_EQ(stats.at("neededCeiling").at("needed"), 8uz);
      EXPECT_FALSE(stats.at("neededCeiling").at("retainedReliable"));
      EXPECT_FALSE(stats.at("neededCeiling").contains("stalledBelow"));
      for (auto& row : d.systems.front().tmmc.cmatrix) row = row * growth;
    }
    // The first check that has one of a longest batch ago judges the gain since then, and a second one has to agree.
    d.refineCeiling(240000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    EXPECT_FALSE(stats.at("neededCeiling").at("retainedReliable"));
    EXPECT_EQ(stats.at("neededCeiling").contains("stalledBelow"), stalled);
    EXPECT_EQ(stats.at("neededCeiling").at("proposal"), stalled ? 8uz : 10uz);
    for (auto& row : d.systems.front().tmmc.cmatrix) row = row * growth;
    d.refineCeiling(245000);
    EXPECT_EQ(d.maxMacrostate, stalled ? 8uz : 10uz);
    if (!stalled)
    {
      // Steps on their way are waited for: 15.4 expected insertions here, and reliable ones at the next check. The
      // loadings above them are then reliable as well, and such a top is left to its window.
      EXPECT_FALSE(stats.contains("neededCeilingChecks"));
      EXPECT_EQ(d.ceilingLimit, 25uz);
      continue;
    }
    // The range that was cut is final, as every range that the loading set.
    EXPECT_EQ(d.ceilingLimit, 8uz);
    EXPECT_EQ(d.ceilingFloor, 8uz);
    EXPECT_EQ(stats.at("neededCeiling").at("final"), 8uz);
    const auto& cuts = stats.at("neededCeilingChecks");
    ASSERT_EQ(cuts.size(), 2uz);
    for (const auto& cut : cuts)
    {
      EXPECT_EQ(cut.at("proposal"), 8uz);
      EXPECT_FALSE(cut.at("retainedReliable"));
      // (the support of the weakest step below the end, when it was cut)
      EXPECT_LT(cut.at("stalledBelow").get<double>(), 4.0);
      EXPECT_GT(cut.at("stalledBelow").get<double>(), 2.0);
    }
    // The records of the two steps above the end stay with the run, and a state that it saves from here on is read
    // back with them. Their number was held against the limit of the range, which for a final range is the range
    // itself: no run could be continued from a state that it had saved between such a cut and the end of its
    // equilibration ("invalid retained link count"). The range that the pore volume allows is the bound.
    ASSERT_EQ(d.retainedLinks.front().size(), 10uz);
    d.retainedLinks.front()[9].counts.up = 2.5;
    d.retainedLinks.front()[9].counts.forwardTotal = 600.0;
    auto empty = makeSystem(Move::Types::SwapCBMC);
    empty.tmmc.maxMacrostate = 10;
    ParallelTMMC restored(std::move(empty), {300.0}, p);
    roundTrip(d, restored, "tmmc_final_range");
    EXPECT_EQ(restored.maxMacrostate, 8uz);
    EXPECT_EQ(restored.ceilingLimit, 8uz);
    EXPECT_EQ(restored.retainedLinks, d.retainedLinks);
    // More records than the pore volume has loadings for are still refused.
    d.retainedLinks.front().resize(26);
    ParallelTMMC refused(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    EXPECT_THROW(roundTrip(d, refused, "tmmc_final_range_refused"), std::runtime_error);
  }
}

// A top with reliable steps was left alone for as long as its steps stayed reliable, because its window can pass. The
// counts do not tell whether it does. For CBMC of argon in FAU a range of 134 atoms, of which 132 were needed, had
// reliable steps at every check from cycle 235,000 on, while its last window refined without a test until cycle
// 294,000 and failed the test that followed: the range was shortened at cycle 365,000 and the run passed at 442,575,
// where runs that were shortened before cycle 200,000 passed before 280,000. Such a top is left alone only while its
// window is on its way to a test: during the test, and during a refinement that is not longer than its longest batch.
TEST(TMMC_SHARED_BIAS, a_top_with_reliable_steps_is_left_alone_only_on_its_way_to_a_test)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability falls by exp(-3) per molecule above 5 molecules, and every step has reliable counts: 8 molecules
  // are enough. The refinement of the window began at cycle 'start', and the checks are at cycles 200,000 and 205,000.
  // The longest batch of a refinement takes 40,000 cycles.
  struct Case
  {
    std::size_t start;
    bool held, passed;
    std::size_t failedTests, maximum;
  };
  for (const auto& [start, held, passed, failedTests, maximum] :
       {Case{190000uz, false, false, 0uz, 10uz}, Case{165000uz, false, false, 0uz, 10uz},
        Case{159999uz, false, false, 0uz, 8uz}, Case{0uz, false, false, 0uz, 8uz}, Case{0uz, true, false, 0uz, 10uz},
        Case{0uz, true, true, 0uz, 10uz}, Case{190000uz, false, false, 1uz, 8uz},
        Case{190000uz, true, false, 1uz, 10uz}})
  {
    SCOPED_TRACE(std::format("refinement from cycle {}, held {}, passed {}, {} failed tests", start, held, passed,
                             failedTests));
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    auto& test = d.windowTravelTests.front();
    test.refining = true;
    test.refinementStart = test.batchCycle = start;
    test.biasHeld = held;
    test.passed = passed;
    test.failedTests = failedTests;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
    }
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    for (auto& row : rows) row = row * 1.5;
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    // (a range that was shortened to what the loading needs is final)
    EXPECT_EQ(d.ceilingLimit, maximum < 10uz ? maximum : 25uz);
    ASSERT_TRUE(stats.contains("neededCeiling"));
    const auto& last = stats.at("neededCeiling");
    EXPECT_EQ(last.at("needed"), 8uz);
    EXPECT_EQ(last.at("retainedReliable"), true);
    EXPECT_EQ(last.at("aboveReliable"), true);
    EXPECT_EQ(last.contains("overdue"), maximum < 10uz);
    EXPECT_EQ(last.at("proposal"), maximum);
    EXPECT_EQ(stats.contains("neededCeilingChecks") ? stats["neededCeilingChecks"].size() : 0uz,
              maximum < 10uz ? 2uz : 0uz);
  }
}

// The scout from full pores runs at the second of two checks that agree. It used to run after the floor of the scouts
// had been applied. The range then stopped at that floor and was made final there: at 80 molecules where 77 were needed
// for CBMC of argon in SAF, with a top window that was first crossed after 340,000 cycles of production.
TEST(TMMC_SHARED_BIAS, the_scout_from_full_pores_runs_before_a_needed_range_is_made_final)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // (the scout follows the seed of the run, see 'dense_scout_can_defer_growth_but_cannot_certify_an_unsafe_wall')
  p.randomSeed = 42;
  p.betScoutMaximumCycles = 100000;
  // The gas in this box has 0.07 molecules at the pressure of the scout. A first scout with that plateau agrees with
  // the one from full pores, a first scout at 5 molecules does not.
  for (const double plateau : {0.1, 5.0})
  {
    SCOPED_TRACE(std::format("plateau of the first scout {}", plateau));
    auto system = makeSystem(Move::Types::SwapCBMC, 6);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = plateau;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    auto& component = d.systems.front().components.front();
    component.crossSection = 16.2;
    component.liquidVolume = 57.7;
    component.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = true;
    ASSERT_FALSE(d.denseScoutDone);
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    auto& stats = d.outputJson["output"]["tmmc"];
    d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6}};
    // The counts of 'a_top_without_reliable_steps_ends_at_the_loading_that_is_needed': 8 molecules are needed.
    const auto grow = [&]
    {
      for (auto& row : d.systems.front().tmmc.cmatrix) row = row * 1.5;
    };
    auto& rows = d.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up) * (n < 9 ? 1.0 : 6.0e-4);
    }
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    EXPECT_FALSE(d.denseScoutDone);
    grow();
    d.refineCeiling(205000);
    ASSERT_TRUE(d.denseScoutDone);
    ASSERT_TRUE(stats.contains("denseCeilingScout"));
    const bool agreement = plateau < 1.0;
    EXPECT_EQ(stats["denseCeilingScout"].at("agreement"), agreement);
    // After a scout that agrees the range ends where the loading needs it, below the floor of the scouts.
    EXPECT_EQ(d.maxMacrostate, agreement ? 8uz : 10uz);
    // A scout that disagrees asks for two new checks.
    if (!agreement)
      for (auto cycle : {210000uz, 215000uz})
      {
        grow();
        d.refineCeiling(cycle);
        EXPECT_EQ(d.maxMacrostate, cycle == 215000uz ? 8uz : 10uz);
      }
    EXPECT_EQ(d.ceilingFloor, 8uz);
    EXPECT_EQ(d.ceilingLimit, 8uz);
    ASSERT_TRUE(stats.contains("neededCeiling"));
    EXPECT_EQ(stats["neededCeiling"].value("final", 0uz), 8uz);
  }
}

// The counts of the whole run can call a step reliable for which the refinement of its window still waits. For CBMC
// of argon in FAU a correction of the bias sent the walkers once through the last step of a range of 133 atoms. From
// then on the counts of the run gave that step enough acceptance probability, and an increment that was far too high,
// while the refinement collected 9 of the 16 units that it needs in 377,000 cycles, and the run ended at the limit of
// its equilibration. Such a step counts as one without reliable statistics, and the steps below it decide alone.
TEST(TMMC_SHARED_BIAS, a_top_that_its_refinement_waits_for_ends_at_the_loading_that_is_needed)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability falls by exp(-3) per molecule above 5 molecules, and every row has a million attempts. With
  // 'burst' the last step of the run makes 10 molecules 50 times as probable as 9. The counts of the refinement are
  // those of the run up to the row 'waited', and 600 attempts per row from there on: 3 expected insertions per step
  // above 5 molecules. The refinement began at cycle 'start': 10,000 cycles before the first check, or 200,000 cycles
  // before it, which is five of its longest batches. Without 'fresh' the second check has the counts of the first.
  struct Case
  {
    std::size_t waited;
    bool burst;
    std::size_t maximum, measured;
    std::size_t start = 190000;
    bool fresh = true;
  };
  for (const auto& [waited, burst, maximum, measured, start, fresh] :
       {Case{9uz, true, 8uz, 9uz}, Case{11uz, true, 10uz, 0uz}, Case{7uz, true, 10uz, 0uz},
        Case{9uz, false, 8uz, 10uz}, Case{11uz, false, 10uz, 10uz}, Case{0uz, false, 10uz, 10uz},
        Case{0uz, false, 8uz, 10uz, 0uz}, Case{11uz, false, 8uz, 10uz, 0uz}, Case{7uz, true, 10uz, 0uz, 0uz},
        Case{9uz, false, 8uz, 10uz, 190000uz, false}, Case{0uz, false, 8uz, 10uz, 0uz, false},
        Case{0uz, false, 10uz, 10uz, 190000uz, false}})
  {
    SCOPED_TRACE(std::format("the refinement has few counts from row {}, burst {}, start {}, fresh {}", waited, burst,
                             start, fresh));
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    d.windowTravelTests.front().refinementStart = d.windowTravelTests.front().batchCycle = start;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
    auto& m = d.systems.front().tmmc;
    auto& rows = m.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
    }
    if (burst)
    {
      rows[9] = double3(1.0e5, 8.5e5, 5.0e4);
      rows[10] = double3(1.0e3, 9.99e5, 0.0);
    }
    m.localCMatrix = rows;
    m.localFugacityRatio.assign(rows.size() + 1uz, 1.0);
    for (std::size_t n = waited; n < rows.size(); ++n) m.localCMatrix[n] = rows[n] * 6.0e-4;
    ASSERT_EQ(d.maxMacrostate, 10uz);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    // A top that cannot be sampled has no new counts at the end of its range. The rule does not wait for them.
    if (fresh)
      for (auto& row : rows) row = row * 1.5;
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    EXPECT_EQ(d.ceilingFloor, std::min(maximum, 9uz));
    EXPECT_EQ(d.ceilingLimit, maximum < 10uz ? maximum : 25uz);
    EXPECT_EQ(stats.contains("neededCeilingChecks") ? stats["neededCeilingChecks"].size() : 0uz,
              maximum < 10uz ? 2uz : 0uz);
    // With the burst, the 10 molecules count for the run and nothing can go. Without that step, or without the
    // burst, 8 molecules are enough.
    ASSERT_EQ(stats.contains("neededCeiling"), measured != 0uz);
    if (!measured) continue;
    const auto& last = stats.at("neededCeiling");
    EXPECT_EQ(last.at("measured"), measured);
    EXPECT_EQ(last.at("needed"), 8uz);
    EXPECT_EQ(last.at("retainedReliable"), true);
    // The range is cut for a step that is waited for alone. A refinement that waits for every step has just begun,
    // unless it began five of its longest batches ago: the steps above 8 molecules are then stalled, with a support of
    // 3 where 16 are needed, and the steps below them are measured well enough in the counts of the run.
    // A refinement of that length that waits for no step at all has reliable counts and a bias that does not settle:
    // its range is cut as well (see 'a_top_with_reliable_steps_is_left_alone_only_on_its_way_to_a_test').
    const bool overdue = waited > 10uz && start == 0uz;
    EXPECT_EQ(last.at("aboveReliable"), maximum == 10uz || overdue);
    EXPECT_EQ(last.contains("overdue"), overdue);
    EXPECT_EQ(last.contains("awaited"), waited < 10uz);
    EXPECT_EQ(last.contains("stalled"), start == 0uz && waited < 10uz);
    if (waited == 9uz) EXPECT_EQ(last.at("awaited"), 9uz);
    if (waited == 0uz) EXPECT_EQ(last.at("awaited"), 5uz);
  }
}

// The extrapolation that decides whether an end is enough takes the flatter of the two steps below that end. Below a
// kink in the distribution it overrules what was counted above the end. For CBMC of argon in FAU the range of 133 atoms
// stayed until cycle 950,000 of a million for that reason, with a last step that was stalled and whose counts said from
// cycle 520,000 on that 132 atoms are enough. When a step of the top is stalled, the loadings above an end count as
// they were measured, as far as the counts of the run are reliable for them.
TEST(TMMC_SHARED_BIAS, a_stalled_top_ends_where_its_own_counts_say_that_nothing_is_missing)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = p.hybridTM = true;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability falls by exp(-1) per molecule from 5 to 9 molecules and by exp(-decline) for the tenth. Every row
  // has a million attempts, so that a decline of 8 leaves 34 expected insertions for the last step and a decline of 10
  // less than 5: too few for the counts of the run to be reliable. The refinement has a fraction 'share' of the counts
  // of the rows 9 and 10, and began at cycle 'start': 200,000 cycles before the first check, or 10,000 cycles.
  struct Case
  {
    double decline;
    std::size_t start;
    double share;
    std::size_t maximum;
  };
  for (const auto& [decline, start, share, maximum] :
       {Case{8.0, 0uz, 0.1, 9uz}, Case{8.0, 190000uz, 0.1, 10uz}, Case{10.0, 0uz, 0.1, 10uz},
        Case{8.0, 0uz, 1.0, 10uz}})
  {
    SCOPED_TRACE(std::format("decline {}, start {}, share {}", decline, start, share));
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = 10;
    ParallelTMMC d(std::move(system), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.nitrogenBETPressurePlan = makePlan();
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.peakOccupancy = 6;
    scout.saturationPressure = d.referencePressure;
    d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
    d.ceilingFloor = 9;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.windowTravelTests.front().refining = true;
    d.windowTravelTests.front().refinementStart = d.windowTravelTests.front().batchCycle = start;
    auto& stats = d.outputJson["output"]["tmmc"];
    stats["denseCeilingScout"] = {{"agreement", true}};
    d.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
    auto& m = d.systems.front().tmmc;
    auto& rows = m.cmatrix;
    std::ranges::fill(rows, double3{});
    for (std::size_t n = 0; n <= 10; ++n)
    {
      const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : n < 9 ? -1.0 : -decline);
      rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
    }
    m.localCMatrix = rows;
    m.localFugacityRatio.assign(rows.size() + 1uz, 1.0);
    for (std::size_t n = 9; n < rows.size(); ++n) m.localCMatrix[n] = rows[n] * share;
    ASSERT_EQ(d.maxMacrostate, 10uz);
    d.refineCeiling(200000);
    EXPECT_EQ(d.maxMacrostate, 10uz);
    d.refineCeiling(205000);
    EXPECT_EQ(d.maxMacrostate, maximum);
    EXPECT_EQ(d.ceilingLimit, maximum < 10uz ? maximum : 25uz);
    // The extrapolation from 9 molecules asks for more than 10 of them in every case. Only the counts of the last step
    // let the range end at 9, and they count only when that step is stalled and its counts are reliable.
    ASSERT_EQ(stats.contains("neededCeiling"), maximum < 10uz);
    if (maximum == 10uz) continue;
    const auto& last = stats.at("neededCeiling");
    EXPECT_EQ(last.at("needed"), 9uz);
    EXPECT_EQ(last.at("final"), 9uz);
    EXPECT_EQ(last.at("stalled"), true);
    // (every step of this range is reliable in the counts of the run)
    EXPECT_EQ(last.at("countedSteps"), 10uz);
    EXPECT_EQ(stats.at("neededCeilingChecks").size(), 2uz);
  }
}

// A range whose last loading is too probable grew by four loadings, whatever its tail. In a full pore each loading
// costs a factor of ten or more, and argon in FAU went from 132 to 136 atoms and back to 134. The measured tail tells
// whether the range misses anything of the loading, and how many loadings are needed if it does.
TEST(TMMC_SHARED_BIAS, a_steep_tail_extends_the_range_by_what_it_needs)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  // The probability rises up to 18 molecules and falls by exp(-decline) for each of the last two.
  struct Case
  {
    double decline;
    std::size_t maximum;
  };
  // (with a decline of 3 the last loading has a probability of 0.15 %, and the range misses 0.0016 % of the loading)
  for (const auto& [decline, maximum] : {Case{3.0, 20uz}, Case{2.0, 21uz}, Case{1.7, 22uz}, Case{0.5, 25uz}})
  {
    SCOPED_TRACE(decline);
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
    driver.ceilingFloor = 20;
    driver.ceilingLimit = 28;
    auto& scout = driver.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 5.0;
    scout.saturationPressure = driver.referencePressure;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& test = driver.windowTravelTests.front();
    test.refining = true;
    test.stableIntervals = 1;
    for (auto cycle : {5000uz, 10000uz, 15000uz})
    {
      auto& rows = driver.systems.front().tmmc.cmatrix;
      for (std::size_t n = 0; n < rows.size(); ++n)
      {
        const double up = 100.0 * std::exp(n < 18 ? 1.0 : -decline);
        rows[n] = double3(100.0, 900.0 - up, up) * static_cast<double>(cycle / 1000uz);
      }
      EXPECT_EQ(driver.maxMacrostate, 20uz);
      driver.refineCeiling(cycle);
    }
    const auto& check = driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"].back();
    EXPECT_GT(check.at("pooledEdge").get<double>(), 1.e-3);
    EXPECT_EQ(check.at("tailProposal"), maximum);
    EXPECT_EQ(driver.maxMacrostate, maximum);
  }
}

// A dense start can end in a packing a few molecules above the equilibrium loading. Any disagreement used to lock the
// current maximum, far above both plateaus, for the rest of the run.
TEST(TMMC_SHARED_BIAS, a_disagreeing_dense_plateau_sets_the_floor_with_its_own_margin)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  NitrogenBETScoutPoint dense;
  dense.converged = true;
  dense.meanOccupancy = 12.4;
  for (auto [deviation, converged, floor] :
       {std::tuple{0.1, true, 16uz}, std::tuple{1.0, true, 18uz}, std::tuple{3.0, true, 20uz},
        std::tuple{0.1, false, 20uz}})
  {
    ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.adaptiveCeiling = true;
    d.ceilingFloor = 13;
    d.ceilingLimit = 25;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    auto& scout = d.nitrogenBETFillingCeiling.emplace();
    scout.meanOccupancy = 10.0;
    scout.saturationPressure = d.referencePressure;
    d.previousCeilingProposal = 13;
    dense.standardDeviation = deviation;
    dense.converged = converged;
    d.applyDenseCeilingScout(dense, 19, 20000);
    EXPECT_TRUE(d.denseScoutDone);
    EXPECT_EQ(d.ceilingFloor, floor);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    EXPECT_EQ(d.previousCeilingProposal, 0uz);
    const auto& report = d.outputJson["output"]["tmmc"]["denseCeilingScout"];
    EXPECT_EQ(report.at("agreement"), false);
    EXPECT_EQ(report.at("floor"), floor);

    // The measured tail lowers the range to that floor after two new checks, not below it.
    d.confirmCeilingProposal(13, 25000);
    EXPECT_EQ(d.maxMacrostate, 20uz);
    d.confirmCeilingProposal(13, 30000);
    EXPECT_EQ(d.maxMacrostate, floor);
  }
}

TEST(TMMC_SHARED_BIAS, higher_dense_plateau_keeps_half_an_extension_and_requires_new_checks)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.adaptiveCeiling = d.ceilingFinalized = true;
  d.ceilingFloor = 16;
  d.ceilingLimit = 25;
  auto& scout = d.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 10.0;
  scout.saturationPressure = d.referencePressure;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& stats = d.outputJson["output"]["tmmc"];
  stats["ceilingUpdates"].push_back({{"previous", 16}, {"maximum", 20}, {"cycle", 10000}});
  d.previousCeilingProposal = 16;
  NitrogenBETScoutPoint dense;
  dense.converged = true;
  dense.meanOccupancy = 13.94;
  dense.standardDeviation = 0.6;
  d.applyDenseCeilingScout(dense, 19, 20000);
  ASSERT_TRUE(d.denseScoutDone);
  EXPECT_EQ(stats.at("denseCeilingScout").at("partialRollback"), true);
  EXPECT_EQ(d.ceilingFloor, 18uz);
  EXPECT_EQ(d.previousCeilingProposal, 0uz);
  d.windowTravelTests.front().refining = true;
  for (auto cycle : {25000uz, 30000uz})
  {
    std::ranges::fill(d.systems.front().tmmc.cmatrix, double3(1000, 1000, 100) * static_cast<double>(cycle / 5000uz));
    d.refineCeiling(cycle);
    EXPECT_EQ(d.maxMacrostate, cycle == 25000uz ? 20uz : 18uz);
  }
}

TEST(TMMC_SHARED_BIAS, blocked_fractional_extension_needs_fresh_supported_retained_tail)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
  d.ceilingFloor = 18;
  d.ceilingLimit = 25;
  auto& scout = d.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 12.0;
  scout.saturationPressure = d.referencePressure;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& stats = d.outputJson["output"]["tmmc"];
  stats["ceilingUpdates"].push_back({{"previous", 16}, {"maximum", 20}, {"cycle", 10000}});
  auto& m = d.systems.front().tmmc;
  const auto bins = m.lambdaBinCount();
  const auto gap = 18uz * bins + bins - 2uz;
  auto sample = [&](std::size_t cycle, double ratio, double scale)
  {
    m.lambdaAttempts.assign(m.cmatrix.size(), double3{});
    std::ranges::fill(m.cmatrix, double3{});
    for (auto j = 0uz; j <= gap; ++j)
    {
      m.lambdaAttempts[j] = double3(10000, 0, 10000) * scale;
      m.cmatrix[j] = double3(100, 0, 100 * ratio) * scale;
    }
    m.cmatrix[gap].z = 0.0;
    d.refineCeiling(cycle);
  };
  sample(20000, 0.999, 2.0);  // A hard rejection alone is not tail evidence.
  EXPECT_FALSE(stats.contains("blockedCeilingChecks"));
  stats["ceilingSafetyChecks"].push_back({{"cycle", 15000}, {"maximum", 20}, {"tailSupport", 100.0}, {"wallReady", true},
                                          {"pooledEdge", 1.e-10}, {"estimatedTail", 1.e-11}});
  sample(25000, 1.0, 3.0);  // A flat retained distribution vetoes the old estimate.
  EXPECT_FALSE(stats.contains("blockedCeilingChecks"));
  sample(30000, 0.9, 4.0);
  ASSERT_EQ(stats.at("blockedCeilingChecks").size(), 1uz);
  sample(35000, 0.9, 4.0);
  ASSERT_EQ(d.maxMacrostate, 20uz);
  sample(40000, 0.9, 5.0);
  EXPECT_EQ(d.maxMacrostate, 18uz);
  EXPECT_EQ(d.ceilingFloor, 18uz);
  EXPECT_EQ(d.systems.front().tmmc.maxMacrostate, 18uz);
  EXPECT_FALSE(d.windowTravelTests.front().passed);
}

TEST(TMMC_SHARED_BIAS, initial_blocked_hop_with_reverse_trials_and_nonempty_wall_can_shrink)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.adaptiveCeiling = d.ceilingFinalized = true;
  d.ceilingFloor = 10;
  d.ceilingLimit = 25;
  auto& scout = d.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 8.0;
  scout.saturationPressure = d.referencePressure;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& m = d.systems.front().tmmc;
  const auto gap = 15uz * m.lambdaBinCount() + 2uz;
  auto sample = [&](std::size_t cycle, double trials, double scale)
  {
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(10000, 0, 10000) * scale);
    std::ranges::fill(m.cmatrix, double3(100, 0, 50) * scale);
    m.cmatrix[gap].z = 0.0;
    m.lambdaAttempts[gap].z = trials;
    m.cmatrix[m.cmatrix.size() - 2uz].z = 0.01;
    d.refineCeiling(cycle);
  };
  auto& stats = d.outputJson["output"]["tmmc"];
  sample(15000, 9999, 1.0);
  EXPECT_FALSE(stats.contains("blockedCeilingChecks"));
  sample(20000, 10000, 2.0);
  ASSERT_EQ(stats.at("blockedCeilingChecks").size(), 1uz);
  EXPECT_EQ(d.maxMacrostate, 20uz);
  sample(25000, 68614, 2.0);  // Qualified walkers at the retained endpoint may already be parked.
  EXPECT_EQ(d.maxMacrostate, 10uz);
  EXPECT_EQ(stats.at("blockedCeilingChecks").back().at("link"), gap);
  EXPECT_FALSE(d.denseScoutDone);
}

TEST(TMMC_SHARED_BIAS, contraction_needs_support_at_the_retained_endpoint_only)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.adaptiveCeiling = d.ceilingFinalized = d.denseScoutDone = true;
  d.ceilingFloor = 10;
  d.ceilingLimit = 25;
  auto& scout = d.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 8.0;
  scout.saturationPressure = d.referencePressure;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& m = d.systems.front().tmmc;
  auto sample = [&](std::size_t cycle, double retained)
  {
    const double scale = static_cast<double>(cycle / 5000uz);
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(10000, 0, 10000) * scale);
    std::ranges::fill(m.cmatrix, double3(100, 0, 50) * scale);
    m.cmatrix[m.cmatrix.size() - 2uz].z = 5.89;
    m.cmatrix[10uz * m.lambdaBinCount() - 1uz].z = retained;
    d.refineCeiling(cycle);
  };
  sample(5000, 5);
  EXPECT_EQ(d.previousCeilingProposal, 20uz);
  sample(10000, 50);
  EXPECT_EQ(d.previousCeilingProposal, 10uz);
  sample(15000, 100);
  EXPECT_EQ(d.maxMacrostate, 10uz);
}

TEST(TMMC_RESTART_STATE, adaptive_ceiling_rechecks_the_lambda_chain_across_a_checkpoint)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 2;
  parameters.automaticWindows = true;
  parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.randomSeed = 123;
  ParallelTMMC driver(makeSystem(), {300.0}, parameters);
  driver.nitrogenBETPressurePlan = makePlan();
  driver.nitrogenBETFillingCeiling = makeCeiling();
  driver.nitrogenBETFillingCeiling->meanOccupancy = 5.0;
  driver.nitrogenBETFillingCeiling->saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = true;
  driver.denseScoutDone = true;
  driver.ceilingFloor = 10;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  ASSERT_EQ(driver.systems.size(), 2uz);
  for (auto& s : driver.systems)
  {
    auto& m = s.tmmc;
    m.numberOfLambdaBins = 2;
    m.initialize();
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 200));
    for (auto& row : m.cmatrix) row = double3(100, 0, 20);
    m.bias[5] = 3.25;
  }
  driver.windowTravelTests.front().passed = true;
  driver.systems.front().tmmc.lambdaAttempts[3].z = 0;
  driver.refineCeiling(25000);
  EXPECT_EQ(driver.previousCeilingProposal, 0uz);
  driver.systems.front().tmmc.lambdaAttempts[3].z = 200;
  driver.refineCeiling(30000);
  ASSERT_EQ(driver.maxMacrostate, 20uz);
  ASSERT_EQ(driver.previousCeilingProposal, 10uz);
  ParallelTMMC restored(makeSystem(), {300.0}, parameters);
  roundTrip(driver, restored, "parallel_tmmc_adaptive_ceiling");
  ASSERT_TRUE(restored.adaptiveCeiling);
  ASSERT_TRUE(restored.denseScoutDone);
  ASSERT_EQ(restored.previousCeilingProposal, 10uz);
  restored.refineCeiling(35000);
  EXPECT_EQ(restored.maxMacrostate, 10uz);
  EXPECT_EQ(restored.numberOfStepsPerCycle, 10uz);
  EXPECT_FALSE(restored.windowTravelTests.front().passed);
  for (const auto& s : restored.systems)
  {
    EXPECT_EQ(s.tmmc.maxMacrostate, 10uz);
    EXPECT_EQ(s.tmmc.cmatrix.size(), 21uz);
    EXPECT_EQ(s.tmmc.lambdaAttempts.size(), 21uz);
    EXPECT_EQ(s.tmmc.lambdaAttempts[3].z, 0.0);
    EXPECT_DOUBLE_EQ(s.tmmc.bias[5], 3.25);
  }
  for (auto& s : restored.systems)
  {
    for (auto& row : s.tmmc.cmatrix) row = double3(100, 0, 100);
    for (auto& a : s.tmmc.lambdaAttempts) a = double3(100, 0, 100);
  }
  restored.refineCeiling(40000);
  restored.refineCeiling(45000);
  EXPECT_EQ(restored.maxMacrostate, 14uz);
  EXPECT_EQ(restored.ceilingFloor, 14uz);
  EXPECT_EQ(restored.systems.front().tmmc.lambdaAttempts.size(), 29uz);
}

TEST(TMMC_RESTART_STATE, cbmc_ceiling_normalizes_rows_inside_each_window_and_survives_resize)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 2;
  parameters.minimumWalkersPerWindow = 2;
  parameters.automaticWindows = true;
  parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.randomSeed = 123;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, parameters);
  driver.nitrogenBETPressurePlan = makePlan();
  driver.nitrogenBETFillingCeiling = makeCeiling();
  driver.nitrogenBETFillingCeiling->meanOccupancy = 5.0;
  driver.nitrogenBETFillingCeiling->saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = true;
  driver.denseScoutDone = true;
  driver.ceilingFloor = 10;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(4);
  driver.walkerJsons.resize(4);
  ASSERT_EQ(driver.systems.size(), 4uz);
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
  {
    auto& m = driver.systems[id].tmmc;
    ASSERT_FALSE(m.lambdaChain());
    m.minMacrostate = id < 2uz ? 0uz : 4uz;
    m.maxMacrostate = id < 2uz ? 6uz : 20uz;
    m.initialize();
    // Unequal row totals and rejected outward proposals at overlapping walls.
    // Every internal link has P(up)/P(down) = 0.1.
    for (std::size_t k = 0; k < m.cmatrix.size(); ++k)
    {
      const double total = k % 2uz ? 1000.0 : 100.0;
      const double down = k == 0uz ? 0.0 : 0.4 * total;
      const double up = k + 1uz == m.cmatrix.size() ? 0.0 : 0.04 * total;
      m.cmatrix[k] = double3(down, total - down - up, up);
    }
  }
  auto& row = driver.systems.back().tmmc.cmatrix[12];
  const auto saved = row;
  for (const auto& unsupported : {double3(40, 60, 0), double3(40, 59, 1), double3(20, 28, 2)})
  {
    row = unsupported;
    driver.refineCeiling(20000);
    EXPECT_EQ(driver.previousCeilingProposal, 0uz);
  }
  row = saved;
  driver.refineCeiling(25000);
  ASSERT_EQ(driver.previousCeilingProposal, 10uz);
  const auto& ratios = driver.outputJson.at("output").at("tmmc").at("inverseIsotherm").at("logFugacityRatio");
  ASSERT_EQ(ratios.size(), 20uz);
  for (const auto& ratio : ratios) EXPECT_NEAR(ratio.get<double>(), std::log(10.0), 1.e-12);
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, parameters);
  roundTrip(driver, restored, "parallel_tmmc_cbmc_pending");
  restored.refineCeiling(30000);
  ASSERT_EQ(restored.maxMacrostate, 10uz);
  roundTrip(restored, driver, "parallel_tmmc_cbmc_resized");
  for (const auto& s : driver.systems)
  {
    EXPECT_TRUE(s.tmmc.lambdaAttempts.empty());
    EXPECT_EQ(s.tmmc.cmatrix.size(), 7uz);
  }
  EXPECT_EQ(driver.systems.front().tmmc.maxMacrostate, 6uz);
  EXPECT_EQ(driver.systems.back().tmmc.maxMacrostate, 10uz);
  EXPECT_DOUBLE_EQ(driver.systems.back().tmmc.cmatrix[1].z, 0.0);
}

static void checkDenseScoutVeto(Move::Types swap)
{
  auto system = makeSystem(swap);
  auto& probe = system.components.front();
  probe.crossSection = 16.2;
  probe.liquidVolume = 57.7;
  probe.saturationPressure = 1.e4;
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 2;
  parameters.automaticWindows = true;
  parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.randomSeed = 123;
  parameters.betScoutMaximumCycles = 1000;  // One block cannot establish a plateau.
  ParallelTMMC driver(std::move(system), {300.0}, parameters);
  driver.nitrogenBETPressurePlan = makePlan();
  driver.nitrogenBETFillingCeiling = makeCeiling();
  driver.nitrogenBETFillingCeiling->meanOccupancy = 4;
  driver.nitrogenBETFillingCeiling->peakOccupancy = 5;
  driver.nitrogenBETFillingCeiling->saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = true;
  driver.ceilingFloor = 10;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  for (auto& s : driver.systems)
  {
    auto& m = s.tmmc;
    ASSERT_EQ(m.lambdaChain(), swap == Move::Types::SwapCBCFCMC);
    if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
    for (auto& row : m.cmatrix) row = double3(100, 0, 10);
  }
  driver.refineCeiling(25000);
  ASSERT_EQ(driver.previousCeilingProposal, 10uz);
  driver.refineCeiling(30000);
  EXPECT_TRUE(driver.denseScoutDone);
  EXPECT_EQ(driver.ceilingFloor, 20uz);
  EXPECT_EQ(driver.maxMacrostate, 20uz);
  for (const auto& s : driver.systems)
  {
    EXPECT_EQ(s.numberOfIntegerMoleculesPerComponent.front(), 5uz);
    if (s.tmmc.lambdaChain()) EXPECT_EQ(s.tmmc.lambdaAttempts.front().z, 100.0);
    EXPECT_EQ(s.tmmc.maxMacrostate, 20uz);
  }
}

TEST(TMMC_RESTART_STATE, unconverged_dense_scout_preserves_the_window_and_live_configuration)
{
  checkDenseScoutVeto(Move::Types::SwapCBCFCMC);
}

TEST(TMMC_RESTART_STATE, cbmc_dense_scout_preserves_integer_configuration)
{
  checkDenseScoutVeto(Move::Types::SwapCBMC);
}

TEST(TMMC_SHARED_BIAS, complete_fresh_stable_chain_qualifies_but_still_requires_crossings)
{
  for (auto move : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = true;
    p.sharedBias = true;
    p.hybridTM = false;
    ParallelTMMC driver(makeSystem(move), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    auto& m = driver.systems.front().tmmc;
    m.wangLandauFactor = 0.01;
    auto sample = [&](std::size_t cycle, double weight, double slope = 0.0)
    {
      if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(weight * 4, 0, weight * 4));
      std::ranges::fill(m.cmatrix, double3(weight, 10 * weight, weight * std::exp(slope)));
      driver.updateSharedBias(cycle);
    };
    auto& test = driver.windowTravelTests.front();
    sample(5000, 10);
    sample(10000, 12);
    EXPECT_FALSE(test.biasHeld);  // Supported, but with too little mass.
    sample(15000, 100);
    sample(20000, 100);
    EXPECT_FALSE(test.biasHeld);  // No new samples.
    sample(25000, 200, 0.05);
    EXPECT_FALSE(test.biasHeld);  // Small per-link drift accumulates over the window.
    m.cmatrix[3].z = 0.0;
    driver.updateSharedBias(30000);
    sample(35000, 300, 0.05);
    EXPECT_FALSE(test.biasHeld);  // A gap at the preceding update.
    ParallelTMMC restored(makeSystem(move), {300.0}, p);
    roundTrip(driver, restored, "parallel_tmmc_before_pooled_test");
    EXPECT_EQ(restored.previousSharedMass, driver.previousSharedMass);
    sample(40000, 400, 0.05);
    ASSERT_TRUE(test.biasHeld);
    ASSERT_TRUE(test.pooledBias);
    EXPECT_GT(m.wangLandauFactor, driver.wangLandauTarget);
    EXPECT_FALSE(driver.equilibrationHasConverged());
    const auto frozen = m.bias;
    sample(45000, 500, -0.5);
    EXPECT_EQ(frozen, m.bias);
    roundTrip(driver, restored, "parallel_tmmc_during_pooled_test");
    auto& held = restored.windowTravelTests.front();
    ASSERT_TRUE(held.pooledBias);
    held.visit(0, 0, 20);
    for (std::size_t i = 0; i < restored.requiredWindowCrossings; ++i)
      held.visit(i % 2uz ? 0 : 20, 0, 20);
    held.endCycle(false, restored.requiredWindowCrossings, restored.windowTestCycles);
    EXPECT_TRUE(restored.equilibrationHasConverged());
    restored.equilibrationWangLandauSteps = {0.01};
    EXPECT_TRUE(restored.unconvergedWalkers().empty());
    held.pooledBias = false;
    EXPECT_FALSE(restored.equilibrationHasConverged());
    test.cycles = test.testCycles - 1uz;
    test.endCycle(false, driver.requiredWindowCrossings, driver.windowTestCycles);
    EXPECT_FALSE(test.biasHeld);
    EXPECT_FALSE(driver.equilibrationHasConverged());
  }
}

TEST(TMMC_SHARED_BIAS, ceiling_requires_two_supported_safe_lanes_across_restart)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.nitrogenBETPressurePlan = makePlan();
  driver.nitrogenBETFillingCeiling = makeCeiling();
  driver.nitrogenBETFillingCeiling->meanOccupancy = 5.0;
  driver.nitrogenBETFillingCeiling->saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = true;
  driver.ceilingFloor = 20;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(2);
  for (auto& s : driver.systems) std::ranges::fill(s.tmmc.cmatrix, double3(100, 100, 10));
  driver.refineCeiling(180000);
  EXPECT_EQ(driver.stableCeilingChecks, 1uz);
  auto& rows = driver.systems.back().tmmc.cmatrix;
  rows[5].z = 0;
  driver.refineCeiling(185000);
  EXPECT_EQ(driver.stableCeilingChecks, 0uz);
  std::ranges::fill(rows, double3(100, 0, 100));
  driver.refineCeiling(190000);
  EXPECT_EQ(driver.previousCeilingProposal, 20uz);
  EXPECT_EQ(driver.stableCeilingChecks, 0uz);
  std::ranges::fill(rows, double3(100, 100, 10));
  auto sample = [](ParallelTMMC& d, std::size_t cycle)
  {
    for (auto& s : d.systems)
      for (auto& row : s.tmmc.cmatrix) row += double3(1000, 1000, 100);
    d.refineCeiling(cycle);
  };
  for (std::size_t i = 210000; i <= 250000; i += 5000) sample(driver, i);
  ASSERT_FALSE(driver.ceilingFinalized);
  ParallelTMMC restored(makeSystem(), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_ceiling_streak");
  EXPECT_EQ(restored.stableCeilingSince, 210000uz);
  EXPECT_EQ(restored.stableCeilingChecks, 9uz);
  sample(restored, 255000);
  EXPECT_FALSE(restored.ceilingFinalized);
  sample(restored, 260000);
  ASSERT_TRUE(restored.ceilingFinalized);
  roundTrip(restored, driver, "parallel_tmmc_ceiling_finalized");
  ASSERT_TRUE(driver.ceilingFinalized);
  for (auto& s : driver.systems) std::ranges::fill(s.tmmc.cmatrix, double3(100, 0, 100));
  driver.refineCeiling(265000);
  driver.refineCeiling(270000);
  EXPECT_EQ(driver.maxMacrostate, 20uz);
  EXPECT_EQ(driver.outputJson["output"]["tmmc"]["stableCeiling"]["cycle"], 260000);
  for (auto& test : driver.windowTravelTests) test.passed = test.pooledBias = test.biasHeld = true;
  driver.walkerJsons.resize(2);
  for (std::size_t cycle = 275000; cycle <= 285000; cycle += 5000)
  {
    for (auto& s : driver.systems)
      for (auto& row : s.tmmc.cmatrix) row += double3(100, 0, 100);
    driver.refineCeiling(cycle);
    if (cycle < 285000) EXPECT_FALSE(driver.equilibrationHasConverged());
  }
  EXPECT_EQ(driver.maxMacrostate, 25uz);
  EXPECT_EQ(driver.unsafeCeilingChecks, 0uz);
  EXPECT_FALSE(driver.windowTravelTests.back().passed);
}

TEST(TMMC_SHARED_BIAS, pools_counts_before_logs_per_temperature_without_overwriting_local_statistics)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.minimumWalkersPerWindow = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  auto system = makeSystem(Move::Types::SwapCBMC);
  system.tmmc.minMacrostate = 3;
  ParallelTMMC driver(std::move(system), {300.0, 320.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(4);
  ASSERT_EQ(driver.systems.size(), 4uz);
  for (std::size_t id = 0; id < 4; ++id)
  {
    auto& m = driver.systems[id].tmmc;
    const double total = id % 2uz ? 300.0 : 100.0;
    const double up = id % 2uz ? 90.0 : 10.0;
    const double down = id < 2uz ? 0.5 * total : 0.125 * total;
    m.cmatrix[0] = double3(0, total - up, up);
    m.cmatrix[1] = double3(down, total - down, 0);
    m.bias[2] = 0.75;
  }
  driver.windowTravelTests[1].biasHeld = true;
  const auto held = driver.systems[1].tmmc.bias;
  const auto original = driver.systems[0].tmmc.cmatrix;
  driver.updateSharedBias(5000);
  const auto& m = driver.systems[0].tmmc;
  EXPECT_EQ(m.cmatrix, original);
  EXPECT_TRUE(m.lambdaAttempts.empty());
  EXPECT_EQ(held, driver.systems[1].tmmc.bias);
  EXPECT_NEAR(m.bias[1] - m.bias[0], 0.5 * 100.0 / 116.0 * std::log(2.0), 1.e-12);
  EXPECT_NEAR(m.bias[2] - m.bias[1], 0.75, 1.e-12);  // Missing link keeps the local slope.
  EXPECT_NEAR(driver.previousSharedIncrements[1][0], std::log(2.0), 1.e-12);
  const auto& hot = driver.systems[2].tmmc;
  EXPECT_LT(hot.bias[1] - hot.bias[0], 0.0);

  ParallelTMMC restored(makeSystem(), {300.0}, {});
  roundTrip(driver, restored, "parallel_tmmc_shared_bias");
  ASSERT_TRUE(restored.sharedBias);
  EXPECT_EQ(restored.previousSharedIncrements, driver.previousSharedIncrements);
  restored.updateSharedBias(10000);
  driver.updateSharedBias(10000);
  EXPECT_EQ(restored.systems[0].tmmc.bias, m.bias);
  EXPECT_EQ(restored.systems[1].tmmc.bias, held);
  const auto before = m.bias;
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.updateSharedBias(15000);
  EXPECT_EQ(m.bias, before);
}

TEST(TMMC_SHARED_BIAS, missing_measurements_cannot_qualify_a_window_for_testing)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  ParallelTMMC driver(makeSystem(), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  m.wangLandauFactor = 0.0;
  driver.updateSharedBias(5000);
  driver.updateSharedBias(10000);
  EXPECT_FALSE(driver.windowTravelTests.front().biasHeld);
  m.cmatrix[0] = m.cmatrix[1] = double3(50, 0, 50);
  driver.updateSharedBias(15000);
  EXPECT_FALSE(driver.windowTravelTests.front().biasHeld);
  driver.updateSharedBias(20000);
  EXPECT_TRUE(driver.windowTravelTests.front().biasHeld);
}

TEST(TMMC_SHARED_BIAS, fractional_links_use_directional_trials_and_ignore_outward_wall_proposals)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& lower = driver.systems[0].tmmc;
  auto& upper = driver.systems[1].tmmc;
  lower.maxMacrostate = 6;
  upper.minMacrostate = 4;
  for (auto& s : driver.systems)
  {
    auto& m = s.tmmc;
    m.initialize();
    ASSERT_TRUE(m.lambdaChain());
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
    for (auto& row : m.cmatrix) row = double3(50, 0, 50);
    m.wangLandauFactor = 0.0;
  }
  const auto index = 6uz * lower.lambdaBinCount();
  const auto k = 2uz * upper.lambdaBinCount();
  lower.cmatrix.back().z = 1.e5;  // Outward proposal from the other window.
  upper.lambdaAttempts[k].z = 200;
  upper.lambdaAttempts[k + 1uz].z = 1;
  driver.updateSharedBias(5000);
  EXPECT_NEAR(driver.previousSharedIncrements.front()[index], -std::log(2.0), 1.e-12);
  EXPECT_GT(upper.bias[k + 1uz] - upper.bias[k], 0.0);
  EXPECT_DOUBLE_EQ(upper.bias[k + 2uz] - upper.bias[k + 1uz], 0.0);
  EXPECT_FALSE(driver.windowTravelTests[1].biasHeld);
  upper.lambdaAttempts[k].z = 50;
  driver.updateSharedBias(10000);
  EXPECT_FALSE(driver.windowTravelTests[1].biasHeld);
  driver.updateSharedBias(15000);
  EXPECT_TRUE(driver.windowTravelTests[1].biasHeld);
}

TEST(TMMC_HYBRID, pooled_slopes_then_fresh_refinement_and_frozen_restart)
{
  for (auto move : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = p.vaporRoot = true;
    ParallelTMMC driver(makeSystem(move), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& test = driver.windowTravelTests.front();
    auto& m = driver.systems.front().tmmc;
    auto sample = [&](std::size_t cycle, double weight)
    {
      if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(4 * weight, 0, 4 * weight));
      std::ranges::fill(m.cmatrix, double3(weight, 10 * weight, 2 * weight));
      driver.updateSharedBias(cycle);
    };
    sample(5000, 100);
    EXPECT_TRUE(test.refining);
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(m.cmatrix.front().z, 0.0);
    EXPECT_NEAR(m.bias[1] - m.bias[0], -std::log(2.0), 1.e-11);
    sample(10000, 50);
    EXPECT_FALSE(test.biasHeld);
    sample(15000, 100);
    ASSERT_TRUE(test.biasHeld);
    EXPECT_TRUE(test.pooledBias);
    EXPECT_FALSE(driver.equilibrationHasConverged());
    const auto frozen = m.bias;
    sample(20000, 200);
    EXPECT_EQ(m.bias, frozen);
    test.heldSamples = 47;
    test.explorationAttempts = 983;
    ParallelTMMC restored(makeSystem(), {300.0}, p);
    roundTrip(driver, restored, "parallel_tmmc_hybrid");
    EXPECT_TRUE(restored.hybridTM);
    EXPECT_TRUE(restored.vaporRoot);
    EXPECT_EQ(restored.windowTravelTests, driver.windowTravelTests);
    EXPECT_EQ(restored.systems.front().tmmc.bias, frozen);
  }
}

TEST(TMMC_HYBRID, neutral_probe_uses_vdw_grid_with_electrostatics_enabled)
{
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.forceField.useCharge = true;
  system.forceField.computePolarization = false;
  ParallelTMMCParameters p;
  p.optimizeLambda = true;
  ParallelTMMC driver(std::move(system), {300.0}, p);
  const auto& grid = driver.systems.front().tmmc.lambdaGrid;
  ASSERT_GT(grid.size(), 2uz);
  EXPECT_LT(grid[grid.size() - 2uz], 0.5);
  EXPECT_DOUBLE_EQ(grid.back(), 1.0);
}

TEST(TMMC_HYBRID, argon_saturation_endpoint_and_reservoir_branch)
{
  using EOS = EquationOfState;
  const std::vector<EOS::FluidInput> ar{{150.86, 4898000.0, -0.002, 1.0, true}};
  auto state = [&](bool vapor)
  {
    return EOS::computeFluidProperties(87.0, 101325.0, ar, EOS::Type::PengRobinson,
                                       EOS::MixingRules::VanDerWaals, vapor).front();
  };
  EXPECT_EQ(state(false).fluidState, EOS::FluidState::Liquid);
  EXPECT_EQ(state(true).fluidState, EOS::FluidState::Vapor);
  EXPECT_LT(state(false).fugacityCoefficient.value(), state(true).fugacityCoefficient.value());
  const BETProbeProperties probe{14.2, 47.0, 101325.0};
  std::vector<SimulatedIsothermPoint> points;
  for (int i = 1; i <= 10; ++i) points.push_back({probe.saturationPressure * 0.1 * i, static_cast<double>(i)});
  const auto fit = fitNitrogenBET(points, 1000.0, 1000.0, probe);
  EXPECT_DOUBLE_EQ(fit.saturationLoading, 10.0);
  EXPECT_EQ(fit.isotherm.size(), 9uz);
  EXPECT_EQ(fit.tPlotNumberOfPoints, 0uz);
  EXPECT_TRUE(nitrogenBETJson(fit, probe)["tPlotExternalArea"].is_null());
}

TEST(BET_POST_WINDOW, sustained_excess_warns_without_changing_the_fit_or_fixed_window)
{
  const BETProbeProperties probe{14.2, 47.0, 100000.0};
  for (const double scale : {1.0, 8.0})
  {
    std::vector<SimulatedIsothermPoint> points;
    // The true in-window line has C = 81 and n_m = 10. Above 0.14 its slope halves.
    for (double x : {0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24})
    {
      const double y = (1.0 + 80.0 * x - 40.0 * std::max(0.0, x - 0.14)) / (810.0 * scale);
      points.push_back({x * probe.saturationPressure, x / ((1.0 - x) * y)});
    }
    // A later sharp jump must not enter the post-window regression.
    points.push_back({26000.0, 40.0 * scale});
    std::ranges::reverse(points);
    const auto fit = fitNitrogenBET(points, 1000.0 * scale, 1000.0 * scale, probe);
    ASSERT_EQ(fit.betStatus(), "Valid");
    EXPECT_NEAR(fit.windowHigh, 0.14, 1.e-12);
    EXPECT_NEAR(fit.monolayerCapacity, 10.0 * scale, 1.e-9);
    EXPECT_NEAR(fit.cConstant, 81.0, 1.e-9);
    const auto json = nitrogenBETJson(fit, probe);
    EXPECT_FALSE(json.at("diagnosticOnly").get<bool>());
    ASSERT_EQ(json.at("postWindowPoints"), 6);
    EXPECT_NEAR(json.at("postWindowEnd").get<double>(), 0.24, 1.e-12);
    EXPECT_NEAR(json.at("postWindowBETExcess").get<double>(), 20.2 / 16.2, 1.e-12);
    EXPECT_NEAR(json.at("postWindowRouquerolOverhang").get<double>(), (0.24 / 0.14) * (12.2 / 16.2), 1.e-12);
    EXPECT_NEAR(json.at("postWindowSlopeRatio").get<double>(), 0.5, 1.e-12);
    EXPECT_TRUE(json.at("partialSurfaceWarning").get<bool>());
    std::ostringstream text, table;
    writeNitrogenBETSummary(text, fit, probe);
    writeNitrogenBETTable(table, fit, probe);
    EXPECT_NE(text.str().find("exceeds the infinite-layer BET extrapolation"), std::string::npos);
    EXPECT_NE(table.str().find("#    Warning"), std::string::npos);
    const auto fixed = fitNitrogenBETFixedWindow(points, 1000.0 * scale, 1000.0 * scale, fit.windowLow,
                                                fit.windowHigh, probe);
    EXPECT_NEAR(fixed.gravimetricArea, fit.gravimetricArea, 1.e-9);
    EXPECT_FALSE(fixed.postWindow);
  }
}

TEST(BET_VALID_WINDOWS, the_report_and_the_checks_give_the_mean_with_its_error_and_the_range)
{
  const BETProbeProperties probe{14.2, 47.0, 100000.0};
  std::vector<SimulatedIsothermPoint> points;
  const auto add = [&](double low, double high, int count, double capacity, double c)
  {
    for (int i = 0; i < count; ++i)
    {
      const double x = low * std::pow(high / low, static_cast<double>(i) / (count - 1));
      points.push_back({x * probe.saturationPressure, capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x))});
    }
  };
  add(5.e-5, 5.e-3, 40, 8.0, 125000.0);
  add(0.0235, 0.05, 12, 8.4, 1650.0);
  auto fit = fitNitrogenBET(points, 1000.0, 1000.0, probe);
  ASSERT_EQ(fit.betStatus(), "Valid");
  ASSERT_TRUE(fit.validWindows);

  const auto json = nitrogenBETJson(fit, probe).at("validWindows");
  EXPECT_FALSE(json.contains("meanAreaError"));
  const double low = json.at("lowestArea"), high = json.at("highestArea"), mean = json.at("meanArea");
  EXPECT_EQ(json.at("count"), fit.validWindows->count);
  EXPECT_LE(low, fit.gravimetricArea * (1.0 + 1.e-9));
  EXPECT_GE(high, fit.gravimetricArea * (1.0 - 1.e-9));
  EXPECT_NEAR(high / low, 8.4 / 8.0, 2.e-3);
  EXPECT_GT(mean, low);
  EXPECT_LT(mean, high);

  // The production checks record the same numbers, and an isotherm without a valid window gives none.
  nlohmann::json check;
  std::vector<double> errors;
  recordBETWindow(check, fit, errors);
  EXPECT_EQ(check.at("betValidWindows"), json);
  recordBETWindow(check, BETSurfaceArea{}, errors);
  EXPECT_TRUE(check.at("betValidWindows").is_null());

  // Leave-one-out isotherms that differ by a factor only have the same windows, and the mean follows the factor. The
  // jackknife error is then known: t sqrt((n - 1) / n sum d_i^2) with t = 2.776 for four degrees of freedom.
  constexpr std::array factors{0.998, 0.999, 1.0, 1.001, 1.002};
  std::vector<std::vector<SimulatedIsothermPoint>> replicates;
  double squares = 0.0;
  for (const double factor : factors)
  {
    auto& replicate = replicates.emplace_back(points);
    for (auto& point : replicate) point.moleculesPerCell *= factor;
    squares += (factor - 1.0) * (factor - 1.0);
  }
  const auto error = validWindowsMeanError(fit, replicates, 1000.0, 1000.0, probe, 5uz);
  ASSERT_TRUE(error);
  const double expected = 2.7764 * std::sqrt(0.8 * squares) * fit.validWindows->meanCapacity;
  EXPECT_NEAR(*error, expected, 1.e-3 * expected);
  // The error says how well the mean is known. The range by the choice of the window is another matter.
  EXPECT_LT(2.0 * *error, 0.5 * (fit.validWindows->highestCapacity - fit.validWindows->lowestCapacity));

  std::ostringstream without, with;
  writeNitrogenBETSummary(without, fit, probe);
  fit.validWindows->meanCapacityError = error;
  writeNitrogenBETSummary(with, fit, probe);
  const double meanError = nitrogenBETJson(fit, probe).at("validWindows").at("meanAreaError");
  EXPECT_NEAR(meanError / mean, expected / fit.validWindows->meanCapacity, 1.e-5);
  EXPECT_NE(with.str().find(std::format("{:.4f} ± {:.4f} [m²/g]", mean, meanError)), std::string::npos) << with.str();
  EXPECT_NE(without.str().find(std::format("{:.4f} [m²/g] (", mean)), std::string::npos) << without.str();
  EXPECT_NE(with.str().find(std::format("{:.4f} -- {:.4f} [m²/g]", low, high)), std::string::npos) << with.str();

  // Too few isotherms, or one without a valid window, give no error.
  EXPECT_FALSE(validWindowsMeanError(fit, std::span(replicates).first(2), 1000.0, 1000.0, probe, 5uz));
  replicates.back().resize(3);
  EXPECT_FALSE(validWindowsMeanError(fit, replicates, 1000.0, 1000.0, probe, 5uz));
}

TEST(BET_POST_WINDOW, requires_distinct_pressures_and_a_sufficient_span)
{
  const BETProbeProperties probe{14.2, 47.0, 100000.0};
  std::vector<SimulatedIsothermPoint> points;
  auto add = [&](double x, double ratio)
  {
    points.push_back({x * probe.saturationPressure, ratio * 810.0 * x / ((1.0 - x) * (1.0 + 80.0 * x))});
  };
  auto inspect = [&]()
  {
    const auto fit = fitNitrogenBET(points, 1000.0, 1000.0, probe);
    EXPECT_EQ(fit.betStatus(), "Valid");
    return nitrogenBETJson(fit, probe);
  };
  for (double x : {0.06, 0.08, 0.10, 0.12, 0.14}) add(x, 1.0);
  EXPECT_TRUE(inspect().at("postWindowSlopeRatio").is_null());
  add(0.16, 1.025);
  add(0.18, 1.06);
  add(0.18, 1.06);
  add(0.20, 1.15);
  add(0.20, 1.15);
  const auto sparse = inspect();
  ASSERT_EQ(sparse.at("postWindowPoints"), 4);
  EXPECT_TRUE(sparse.at("postWindowSlopeRatio").is_null());
  EXPECT_GT(sparse.at("postWindowRouquerolOverhang").get<double>(), 1.10);
  EXPECT_FALSE(sparse.at("partialSurfaceWarning").get<bool>());

  points.resize(5);
  for (double x : {0.145, 0.15, 0.155, 0.16}) add(x, 1.0 + 2.0 * (x - 0.14));
  // A 3% fall in y stops the extrapolation even though the window search
  // would tolerate it. No points beyond the drop can restore the span.
  add(0.17, (1.0 + 80.0 * 0.17) * 1.04 / ((1.0 + 80.0 * 0.16) * 0.97));
  add(0.22, 1.20);
  const auto narrow = inspect();
  EXPECT_EQ(narrow.at("postWindowPoints"), 5);
  EXPECT_NEAR(narrow.at("postWindowEnd").get<double>(), 0.16, 1.e-12);
  EXPECT_TRUE(narrow.at("postWindowSlopeRatio").is_null());
  EXPECT_FALSE(narrow.at("partialSurfaceWarning").get<bool>());

  points.resize(5);
  add(0.16, 1.025);
  add(0.18, 0.99);  // g falls more than 1% before the later rise.
  add(0.20, 1.08);
  add(0.22, 1.16);
  const auto turn = inspect();
  EXPECT_EQ(turn.at("postWindowPoints"), 2);
  EXPECT_NEAR(turn.at("postWindowEnd").get<double>(), 0.16, 1.e-12);
  EXPECT_FALSE(turn.at("partialSurfaceWarning").get<bool>());
}

TEST(TMMC_HYBRID, small_probabilities_need_many_contributions_in_both_directions)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(0.001, 100.0, 20.0));
  test.maxUp.assign(m.cmatrix.size(), 1.0);
  test.maxDown.assign(m.cmatrix.size(), 0.001);
  driver.updateSharedBias(1000);
  EXPECT_FALSE(test.refining);
  EXPECT_EQ(m.bias[1] - m.bias[0], 0.0);
  test.maxDown.assign(m.cmatrix.size(), 0.00005);
  driver.updateSharedBias(2000);
  EXPECT_TRUE(test.refining);
  EXPECT_TRUE(test.maxDown.empty());
  EXPECT_NEAR(m.bias[1] - m.bias[0], -std::log(20000.0), 1.e-11);
}

TEST(TMMC_HYBRID, independent_refinement_batches_survive_restart_and_larger_observations)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto sample = [](ParallelTMMC& d, std::size_t cycle, double weight, double largest)
  {
    auto& rows = d.systems.front().tmmc.cmatrix;
    auto& test = d.windowTravelTests.front();
    test.maxUp.assign(rows.size(), largest);
    test.maxDown.assign(rows.size(), largest);
    std::ranges::fill(rows, double3(weight, 100 * weight, weight));
    d.updateSharedBias(cycle);
  };
  sample(driver, 100, 25, 1);
  sample(driver, 200, 20, 0.1);
  EXPECT_TRUE(driver.windowTravelTests.front().batchTotals.empty());
  sample(driver, 5100, 20, 0.1);
  ASSERT_FALSE(driver.windowTravelTests.front().batchTotals.empty());
  ParallelTMMC restored(makeSystem(), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_batch_snapshot");
  EXPECT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  sample(restored, 5200, 25, 0.5);
  EXPECT_FALSE(restored.windowTravelTests.front().biasHeld);
  sample(restored, 10100, 40, 1);
  EXPECT_TRUE(restored.windowTravelTests.front().biasHeld);
}

TEST(TMMC_HYBRID, compares_disjoint_batches_and_waits_for_both_directions)
{
  ParallelTMMCParameters p;
  p.refinementTolerances.linkDrift = 0.1;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& rows = driver.systems.front().tmmc.cmatrix;
  std::ranges::fill(rows, double3(100, 200, 100));
  driver.walkerJsons.resize(1);
  driver.updateSharedBias(100);
  std::ranges::fill(rows, double3(10000, 20000, 10000));
  driver.updateSharedBias(5100);
  for (auto& row : rows) row += double3(100, 200, 100);
  rows[2].x -= 100;
  driver.updateSharedBias(10100);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.batchCycle, 5100uz);
  const auto& report = driver.walkerJsons.front()["refinement"];
  EXPECT_EQ(report["lastCheck"]["result"], "insufficientFreshSamples");
  EXPECT_EQ(report["lastCheck"]["link"], 1);
  rows[2].x += 200;  // A large change in this batch, small in the cumulative estimate.
  driver.updateSharedBias(15100);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.batchCycle, 15100uz);
  EXPECT_EQ(report["lastCheck"]["result"], "incrementDrift");
  EXPECT_EQ(report["lastComparison"]["link"], 1);
  EXPECT_GT(report["lastComparison"]["maxIncrementChange"].get<double>(), 0.1);
  EXPECT_TRUE(test.batchDisagreed);
  EXPECT_EQ(test.batchDuration, 5000uz);
  for (auto& row : rows) row += double3(100, 200, 100);
  rows[2].x += 100;
  driver.updateSharedBias(20100);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_FALSE(test.batchDisagreed);
  EXPECT_EQ(test.batchDuration, 0uz);
}

TEST(TMMC_HYBRID, refinement_excludes_exploratory_overlap)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& a = driver.systems.front().tmmc;
  auto& b = driver.systems.back().tmmc;
  a.maxMacrostate = 11;
  b.minMacrostate = 9;
  a.initialize();
  b.initialize();
  driver.windowTravelTests[0].refining = true;
  std::ranges::fill(a.cmatrix, double3(100, 100, 100));
  std::ranges::fill(b.cmatrix, double3(100, 100, 900));
  b.cmatrix.back().x = 0;
  driver.updateSharedBias(5000);
  EXPECT_NEAR(a.bias[10] - a.bias[9], 0.0, 1.e-12);
  EXPECT_LT(b.bias[1] - b.bias[0], -0.5);
  EXPECT_FALSE(driver.windowTravelTests[1].refining);
}

TEST(TMMC_LOCAL_FUGACITY, rescales_unclipped_ratios_and_outward_wall_proposals)
{
  TransitionMatrix m;
  m.doTMMC = true;
  m.minMacrostate = 3;
  m.maxMacrostate = 4;
  m.initialize();
  m.localFugacityRatio = {8.0, 0.125, 4.0};
  m.localCMatrix.resize(2);
  m.updateMatrix({0.0, -3.0, 4.0}, 3);
  m.updateMatrix({0.25, 0.75, 0.0}, 4);
  m.updateMatrix({2.0, -1.0, 0.0}, 3);
  m.updateMatrix({0.0, 0.875, 0.125}, 4);
  m.updateMatrix({0.0, 1.0, 0.0}, 3);
  EXPECT_DOUBLE_EQ(m.cmatrix[0].z, 1.0);
  EXPECT_DOUBLE_EQ(m.cmatrix[1].x, 0.25);
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].z, 0.5);
  EXPECT_DOUBLE_EQ(m.localCMatrix[1].x, 1.0);
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].x, 0.25);
  EXPECT_DOUBLE_EQ(m.localCMatrix[1].z, 0.5);
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].y, 2.25);
  EXPECT_DOUBLE_EQ(m.localCMatrix[1].y, 0.5);
  m.clearStatisticsKeepBias();
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].z, 0.0);
  EXPECT_DOUBLE_EQ(m.localFugacityRatio[1], 0.125);
}

TEST(TMMC_LOCAL_FUGACITY, restores_reference_link_by_link_and_preserves_partial_counts)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.localFugacity = true;
  auto s = makeSystem(Move::Types::SwapCBMC);
  s.tmmc.minMacrostate = 4;
  s.tmmc.maxMacrostate = 6;
  ParallelTMMC driver(s, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  m.localFugacityRatio = {1.0, 0.25, 8.0, 1.0};
  m.localCMatrix = {{0, 50, 50}, {50, 0, 50}, {50, 50, 0}};
  m.cmatrix = {{0, 50, 50}, {12.5, 81.25, 6.25}, {50, 50, 0}};
  ParallelTMMC restored(s, {300.0}, {});
  roundTrip(driver, restored, "tmmc_local_fugacity");
  ASSERT_TRUE(restored.localFugacity);
  EXPECT_EQ(restored.systems.front().tmmc.localFugacityRatio, m.localFugacityRatio);
  const std::array<double, 2> shifts{std::log(0.25), std::log(8.0)};
  const auto local = restored.pooledLogPi(0, std::nullopt, false, false, nullptr, shifts);
  const auto global = restored.pooledLogPi(0, std::nullopt, false);
  ASSERT_EQ(local.size(), 3uz);
  EXPECT_NEAR(local[1], std::log(4.0), 1.e-12);
  EXPECT_NEAR(local[2], std::log(0.5), 1.e-12);
  EXPECT_NEAR(local[2], global[2], 1.e-12);
}

TEST(TMMC_LOCAL_FUGACITY, accepts_mixed_single_trial_cbmc_but_rejects_conventional_and_multi_trial_mixtures)
{
  ParallelTMMCParameters p;
  p.localFugacity = true;
  EXPECT_THROW(ParallelTMMC(makeSystem(), {300.0}, p), std::runtime_error);
  for (auto move : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
  {
    auto system = makeSystem(move);
    EXPECT_NO_THROW(ParallelTMMC(system, {300.0}, p));
    auto& moves = system.components.front().mc_moves_probabilities;
    moves.setProbability(Move::Types::SwapCBMC, 1.0);
    EXPECT_NO_THROW(ParallelTMMC(system, {300.0}, p));
    moves.setProbability(Move::Types::SwapCBMC, 0.0);
    moves.setProbability(Move::Types::SwapMultiTrialCBMC, 1.0);
    EXPECT_THROW(ParallelTMMC(system, {300.0}, p), std::runtime_error);
    moves.setProbability(Move::Types::SwapMultiTrialCBMC, 0.0);
    moves.setProbability(Move::Types::Swap, 1.0);
    EXPECT_THROW(ParallelTMMC(system, {300.0}, p), std::runtime_error);
  }
}

TEST(TMMC_MIXED, requires_two_paths_and_preserves_equilibration_moments)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.combinePathways = true;
  EXPECT_THROW(ParallelTMMC(makeSystem(Move::Types::SwapCBMC), {300.0}, p), std::runtime_error);
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  EXPECT_THROW(ParallelTMMC(system, {300.0}, p), std::runtime_error);
  system.components.front().mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  auto& m = driver.systems.front().tmmc;
  m.chainSquares.resize(m.cmatrix.size());
  m.directSquares.resize(m.directCBMC.size());
  m.lambdaAttempts.resize(m.cmatrix.size());
  m.recordDirectCBMC({0, -3, 4}, m.minMacrostate);
  m.recordDirectCBMC({0, 0.75, 0.25}, m.minMacrostate);
  m.updateMatrix({0, 0.5, 0.5}, m.minMacrostate, 0);
  EXPECT_DOUBLE_EQ(m.directSquares.front().z, 1.0625);
  EXPECT_DOUBLE_EQ(m.chainSquares.front().z, 0.25);
  ParallelTMMC restored(system, {300.0}, p);
  roundTrip(driver, restored, "tmmc_mixed_moments");
  const auto& saved = restored.systems.front().tmmc;
  EXPECT_EQ(m.chainSquares, saved.chainSquares);
  EXPECT_EQ(m.directSquares, saved.directSquares);
  EXPECT_TRUE(restored.directWeights.empty());
  m.clearStatisticsKeepBias();
  EXPECT_EQ(m.chainSquares.front(), double3{});
  EXPECT_EQ(m.directSquares.front(), double3{});
}

TEST(TMMC_LOCAL_FUGACITY, mixed_direct_counts_use_raw_ratios_at_both_walls)
{
  TransitionMatrix m;
  m.doTMMC = true;
  m.minMacrostate = 3;
  m.maxMacrostate = 4;
  m.numberOfLambdaBins = 4;
  m.directCBMC.resize(1);
  m.initialize();
  m.directLocalFugacityRatio = {8.0, 0.125, 4.0};
  m.localDirectCBMC.resize(2);
  m.recordDirectCBMC({0, -3, 4}, 3);
  m.recordDirectCBMC({0.25, 0.75, 0}, 4);
  m.recordDirectCBMC({2, -1, 0}, 3);
  m.recordDirectCBMC({0, 0.875, 0.125}, 4);
  m.recordDirectCBMC({0, 1, 0}, 3);
  m.currentLambdaBin = 1;
  m.recordDirectCBMC({0, 0, 1}, 3);
  EXPECT_EQ(m.directCBMC[0], double3(1, 1, 1));
  EXPECT_EQ(m.directCBMC[1], double3(0.25, 1.625, 0.125));
  EXPECT_EQ(m.localDirectCBMC[0], double3(0.25, 2.25, 0.5));
  EXPECT_EQ(m.localDirectCBMC[1], double3(1, 0.5, 0.5));
  m.clearStatisticsKeepBias();
  EXPECT_EQ(m.localDirectCBMC.front(), double3{});
  EXPECT_EQ(m.directLocalFugacityRatio[1], 0.125);
}

TEST(TMMC_LOCAL_FUGACITY, mixed_restart_keeps_chain_primary_and_corrects_direct_fallback)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.localFugacity = true;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.components.front().mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  system.tmmc.minMacrostate = 4;
  system.tmmc.maxMacrostate = 6;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  const auto bins = m.lambdaBinCount();
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
  m.localCMatrix.assign(m.cmatrix.size(), double3(50, 100, 50));
  m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
  m.localFugacityRatio[1] = 0.25;
  m.localFugacityRatio[bins + 1uz] = 8.0;
  m.localCMatrix[bins].z = 0.0;
  m.directLocalFugacityRatio = {1, 0.25, 8, 1};
  m.localDirectCBMC.assign(3, double3(25, 125, 50));
  m.directCBMC.assign(3, double3(25, 100, 75));
  ParallelTMMC restored(system, {300.0}, p);
  roundTrip(driver, restored, "tmmc_local_mixed");
  std::vector<double> shifts(2 * bins);
  shifts[0] = std::log(0.25);
  shifts[bins] = std::log(8.0);
  const std::array<double, 2> direct{shifts[0], shifts[bins]};
  const auto pi = restored.pooledLogPi(0, std::nullopt, false, true, nullptr, shifts, nullptr, direct);
  EXPECT_NEAR(pi[1], std::log(4.0), 1.e-12);
  EXPECT_NEAR(pi[2], 0.0, 1.e-12);
  const auto& links = restored.outputJson["output"]["tmmc"]["pathways"][0]["increments"];
  EXPECT_NEAR(links[0]["direct"].get<double>(), std::log(8.0), 1.e-12);
  EXPECT_NEAR(links[0]["fractional"].get<double>(), std::log(4.0), 1.e-12);
  EXPECT_TRUE(links[1]["fractional"].is_null());
  EXPECT_NEAR(links[1]["direct"].get<double>(), -std::log(4.0), 1.e-12);
  const auto global = restored.pooledLogPi(0, std::nullopt, false);
  EXPECT_NEAR(global[2], std::log(9.0), 1.e-12);

  driver.combinePathways = true;
  driver.directWeights = {{0.25, 0.6}};
  roundTrip(driver, restored, "tmmc_combined_mixed");
  ASSERT_TRUE(restored.combinePathways);
  ASSERT_EQ(restored.directWeights, driver.directWeights);
  std::vector<double> weights;
  const auto combined = restored.pooledLogPi(0, std::nullopt, false, true, nullptr, shifts, nullptr, direct, &weights);
  EXPECT_NEAR(combined[1], std::log(4.0) + 0.25 * std::log(2.0), 1.e-12);
  EXPECT_NEAR(combined[2], 0.25 * std::log(2.0), 1.e-12);
  EXPECT_EQ(weights, (std::vector<double>{0.25, 1.0}));
  const auto& result = restored.outputJson["output"]["tmmc"]["pathways"][0]["increments"];
  EXPECT_EQ(result[1]["frozenDirectWeight"], 0.6);
  EXPECT_EQ(result[1]["directWeight"], 1.0);
  EXPECT_NEAR(result[0]["combined"].get<double>(), combined[1], 1.e-12);
  auto& saved = restored.systems.front().tmmc;
  saved.localDirectCBMC[0].z = 0.0;
  auto one = restored.pooledLogPi(0, std::nullopt, false, false, nullptr, shifts, nullptr, direct);
  EXPECT_NEAR(one[1], std::log(4.0), 1.e-12);
  saved.localDirectCBMC[1].z = 0.0;
  auto gap = restored.pooledLogPi(0, std::nullopt, false, false, nullptr, shifts, nullptr, direct);
  EXPECT_LT(gap[2], -1.e299);
}

TEST(TMMC_LOCAL_FUGACITY, restores_each_fractional_link_with_directional_trials_and_a_missing_hop)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.localFugacity = true;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.tmmc.minMacrostate = 4;
  system.tmmc.maxMacrostate = 6;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  const auto bins = m.lambdaBinCount();
  ASSERT_GT(bins, 2uz);
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 200));
  m.localCMatrix.assign(m.cmatrix.size(), double3(50, 150, 100));
  m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
  m.localFugacityRatio[1] = 0.125;
  m.localFugacityRatio[bins] = 2.0;
  m.localFugacityRatio[bins + 2uz] = 8.0;
  std::vector<double> shifts;
  for (std::size_t k = 1; k < m.cmatrix.size(); ++k) shifts.push_back(std::log(m.localFugacityRatio[k]));
  ParallelTMMC restored(system, {300.0}, {});
  roundTrip(driver, restored, "tmmc_local_lambda");
  std::vector<double> hops;
  const auto pi = restored.pooledLogPi(0, std::nullopt, false, false, nullptr, shifts, &hops);
  ASSERT_EQ(hops.size(), 2uz * bins);
  EXPECT_NEAR(hops.front(), std::log(8.0), 1.e-12);
  EXPECT_NEAR(hops[bins - 1uz], -std::log(2.0), 1.e-12);
  EXPECT_NEAR(pi[1], std::log(4.0), 1.e-12);
  EXPECT_NEAR(pi[2], std::log(0.5), 1.e-12);
  restored.systems.front().tmmc.localCMatrix[bins + 1uz].z = 0.0;
  const auto gap = restored.pooledLogPi(0, std::nullopt, false, false, nullptr, shifts, &hops);
  EXPECT_LT(hops[bins + 1uz], -1.e299);
  EXPECT_LT(gap[2], -1.e299);
  EXPECT_NEAR(gap[1], std::log(4.0), 1.e-12);
}

TEST(TMMC_LOCAL_FUGACITY, a_favourable_interior_hop_is_rescaled_before_clipping)
{
  for (auto move : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
  {
    auto system = makeSystem(move);
    auto& m = system.tmmc;
    auto& lambda = system.components.front().lambdaGC;
    m.doTMMC = true;
    m.numberOfLambdaBins = lambda.numberOfSamplePoints;
    m.initialize();
    const auto n = system.numberOfIntegerMoleculesPerComponent.front();
    // One methane in the attractive well, the others beyond the cutoff.
    ASSERT_EQ(system.indexOfFractionalMoleculeForMove(move, 0), 0uz);
    auto& probe = system.spanOfMolecule(0, 0).front();
    probe.position = {1, 1, 1};
    probe.setScalingToFractional(lambda.delta, lambda.dUdlambdaGroupId);
    lambda.setCurrentBin(1);
    system.spanOfMolecule(0, 1).front().position = {5.2, 1, 1};
    for (std::size_t j = 2; j <= n; ++j)
      system.spanOfMolecule(0, j).front().position = {16, 5.0 * static_cast<double>(j), 1};
    system.rebuildConfigurationDerivedState();
    m.localCMatrix.resize(m.cmatrix.size());
    m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
    const auto i = m.chainIndex(n, 1);
    m.localFugacityRatio[i + 1uz] = 0.125;
    RandomNumber random(91);
    bool tested = false;
    for (std::size_t attempt = 0; attempt < 32 && !tested; ++attempt)
    {
      auto trial = system;
      const auto [energy, ratio] = move == Move::Types::SwapCFCMC
                                       ? MC_Moves::swapMove_CFCMC(random, trial, 0)
                                       : MC_Moves::swapMove_CFCMC_CBMC(random, trial, 0);
      if (ratio.z == 0.0) continue;
      ASSERT_TRUE(energy.has_value());
      const double raw = std::exp(-system.beta * energy->potentialEnergy());
      ASSERT_GT(raw, 1.0);
      ASSERT_LT(raw, 8.0);
      m.updateMatrix(ratio, n, 1);
      EXPECT_DOUBLE_EQ(m.cmatrix[i].z, 1.0);
      EXPECT_NEAR(m.localCMatrix[i].z, 0.125 * raw, 1.e-12);
      tested = true;
    }
    EXPECT_TRUE(tested);
  }
}

TEST(TMMC_HYBRID, fractional_recalibration_preserves_global_trials_and_restarts_local_denominators)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.tmmc.maxMacrostate = 6;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
  std::ranges::fill(m.cmatrix, double3(50, 100, 50));
  driver.updateSharedBias(100);
  ASSERT_TRUE(driver.windowTravelTests.front().refining);
  std::ranges::fill(m.lambdaAttempts, double3(100, 0, 200));
  std::ranges::fill(m.localCMatrix, double3(50, 225, 25));
  m.cmatrix = m.localCMatrix;
  driver.updateSharedBias(200);
  ASSERT_TRUE(driver.windowTravelTests.front().localReferencesAdjusted);
  EXPECT_NEAR(m.localFugacityRatio[2], 4.0, 1.e-12);
  EXPECT_EQ(m.lambdaAttempts.front().z, 200.0);
  EXPECT_EQ(m.localCMatrix.front().z, 0.0);
  ParallelTMMC restored(system, {300.0}, p);
  roundTrip(driver, restored, "tmmc_local_lambda_adjusted");
  auto& matrix = restored.systems.front().tmmc;
  for (auto& count : matrix.lambdaAttempts) count += double3(200, 0, 100);
  std::ranges::fill(matrix.localCMatrix, double3(100, 150, 50));
  restored.updateSharedBias(300);
  EXPECT_NEAR(matrix.bias[2] - matrix.bias[1], std::log(4.0), 1.e-12);
}

TEST(TMMC_LOCAL_FUGACITY, extreme_ratios_saturate_in_both_directions)
{
  TransitionMatrix m;
  m.doTMMC = true;
  m.maxMacrostate = 2;
  m.initialize();
  m.localFugacityRatio = {1.0, std::exp(60.0), std::exp(-60.0), 1.0};
  m.localCMatrix.resize(3);
  const double raw = std::exp(700.0);
  m.updateMatrix({0.0, 1.0 - raw, raw}, 0);
  m.updateMatrix({raw, 1.0 - raw, 0.0}, 2);
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].z, 1.0);
  EXPECT_DOUBLE_EQ(m.localCMatrix[0].y, 0.0);
  EXPECT_DOUBLE_EQ(m.localCMatrix[2].x, 1.0);
  EXPECT_DOUBLE_EQ(m.localCMatrix[2].y, 0.0);
}

TEST(TMMC_HYBRID, disjoint_batches_use_independent_drift_and_bias_limits)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  auto compare = [&](std::size_t changedLinks, double up, const char* expected)
  {
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& rows = driver.systems.front().tmmc.cmatrix;
    std::ranges::fill(rows, double3(100, 100, 100));
    driver.updateSharedBias(100);
    std::ranges::fill(rows, double3(100, 100, 100));
    driver.updateSharedBias(5100);
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
      const auto weight = i < changedLinks ? up : 100.0;
      rows[i] += double3(100, 200 - weight, weight);
    }
    driver.updateSharedBias(10100);
    const auto& test = driver.windowTravelTests.front();
    const auto& report = driver.walkerJsons.front()["refinement"];
    EXPECT_EQ(report["lastCheck"]["result"], expected);
    const double drift = static_cast<double>(changedLinks) * std::log(up / 100.0);
    EXPECT_NEAR(report["lastComparison"]["windowDrift"].get<double>(), drift, 1.e-12);
    EXPECT_EQ(test.biasHeld, std::string_view(expected) == "stable");
    EXPECT_FALSE(test.passed);
    if (std::string_view(expected) == "biasChange") EXPECT_FALSE(test.batchDisagreed);
  };
  compare(1, 115, "stable");
  compare(6, 109, "stable");  // Drift 0.517 across the window, 0.086 on each link.
  compare(12, 109, "windowDrift");
  p.refinementTolerances.linkDrift = 0.1;
  compare(1, 115, "incrementDrift");
  p.refinementTolerances.windowDrift = 0.5;
  compare(6, 109, "windowDrift");
  p.refinementTolerances.biasChange = 0.03;
  compare(1, 109, "biasChange");
  p.refinementTolerances.biasChange = -0.5;
  EXPECT_THROW(ParallelTMMC(makeSystem(Move::Types::SwapCBMC), {300.0}, p), std::runtime_error);
  // Load the bit pattern at runtime even when compiling with finite-math-only.
  volatile std::uint64_t infinity = 0x7ff0000000000000ULL;
  p.refinementTolerances.biasChange = std::bit_cast<double>(std::uint64_t{infinity});
  EXPECT_THROW(ParallelTMMC(makeSystem(Move::Types::SwapCBMC), {300.0}, p), std::runtime_error);
}

TEST(TMMC_HYBRID, sliding_batches_drop_a_transient_across_restart)
{
  ParallelTMMCParameters p;
  p.refinementTolerances = {0.11, 0.75, 0.6};
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto sample = [](ParallelTMMC& d, std::size_t cycle, double up)
  {
    for (auto& row : d.systems.front().tmmc.cmatrix) row += double3(100, 200 - up, up);
    d.updateSharedBias(cycle);
  };
  sample(driver, 100, 100);
  sample(driver, 5100, 100);
  sample(driver, 10100, 115);
  EXPECT_TRUE(driver.windowTravelTests[0].batchDisagreed);
  EXPECT_FALSE(driver.windowTravelTests[0].biasHeld);
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, {});
  roundTrip(driver, restored, "parallel_tmmc_sliding_batches");
  EXPECT_DOUBLE_EQ(restored.refinementTolerances.linkDrift, 0.11);
  EXPECT_DOUBLE_EQ(restored.refinementTolerances.windowDrift, 0.75);
  EXPECT_DOUBLE_EQ(restored.refinementTolerances.biasChange, 0.6);
  EXPECT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  sample(restored, 15100, 115);
  EXPECT_TRUE(restored.windowTravelTests[0].biasHeld);
}

TEST(TMMC_HYBRID, late_integer_repair_preserves_the_matrix_and_weak_links_use_only_reliable_global_bias)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& m = d.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  d.updateSharedBias(100);
  auto& test = d.windowTravelTests.front();
  ASSERT_TRUE(test.refining);
  test.localReferencesAdjusted = true;
  std::ranges::fill(m.cmatrix, double3(100, 150, 50));
  std::ranges::fill(m.localCMatrix, double3(10000, 10000, 10000));
  // An extreme but well sampled slope would trigger an emergency reset.
  m.localFugacityRatio[4] = std::exp(12.0);
  m.localCMatrix[3].z = 10000.0 * std::exp(-10.0);
  m.localCMatrix[3].y = 20000.0 - m.localCMatrix[3].z;
  test.localMaxUp[3] = std::exp(-10.0);
  // One rare local insertion must not tilt the bias or certify a window.
  m.localCMatrix[8] = double3(10000, 19998.71, 1.29);
  test.localMaxUp[8] = 1.0;
  m.bias[9] = 7.42;
  const auto local = m.localCMatrix;
  d.updateSharedBias(755288);
  EXPECT_EQ(m.localCMatrix, local);
  EXPECT_FALSE(d.walkerJsons[0]["refinement"].contains("emergencyReferenceCycle"));
  EXPECT_NEAR(m.bias[9] - m.bias[8], std::log(2.0), 1.e-10);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_TRUE(test.batchCounts.empty());
}

TEST(TMMC_HYBRID, local_refinement_uses_local_support_and_restores_global_slopes)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(25, 75, 100));
  driver.updateSharedBias(100);
  ASSERT_TRUE(driver.windowTravelTests[0].refining);
  ASSERT_EQ(m.localFugacityRatio.size(), m.cmatrix.size() + 1uz);
  EXPECT_NEAR(m.localFugacityRatio[1], 0.25, 1.e-12);
  auto sample = [](ParallelTMMC& d, std::size_t cycle)
  {
    auto& matrix = d.systems.front().tmmc;
    auto& test = d.windowTravelTests.front();
    for (auto& row : matrix.cmatrix) row += double3(1, 198, 1);
    for (auto& row : matrix.localCMatrix) row += double3(0.5, 199, 0.5);
    std::ranges::fill(test.localMaxUp, 0.01);
    std::ranges::fill(test.localMaxDown, 0.01);
    d.updateSharedBias(cycle);
  };
  sample(driver, 5100);
  ASSERT_FALSE(driver.windowTravelTests[0].batchCounts.empty());
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, {});
  roundTrip(driver, restored, "parallel_tmmc_local_refinement");
  ASSERT_TRUE(restored.localFugacityRefinement);
  EXPECT_FALSE(restored.localFugacity);
  EXPECT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  sample(restored, 10100);
  EXPECT_TRUE(restored.windowTravelTests[0].biasHeld);
  const auto& bias = restored.systems.front().tmmc.bias;
  EXPECT_NEAR(bias[1] - bias[0], -std::log(4.0), 1.e-12);
}

TEST(TMMC_HYBRID, local_refinement_inherits_an_earlier_neighbours_reference)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& a = driver.systems[0].tmmc;
  auto& b = driver.systems[1].tmmc;
  a.maxMacrostate = 11;
  b.minMacrostate = 9;
  a.initialize();
  b.initialize();
  std::ranges::fill(a.cmatrix, double3(25, 75, 100));
  driver.updateSharedBias(100);
  ASSERT_TRUE(driver.windowTravelTests[0].refining);
  ASSERT_FALSE(driver.windowTravelTests[1].refining);
  std::ranges::fill(b.cmatrix, double3(100, 75, 25));
  driver.updateSharedBias(200);
  ASSERT_TRUE(driver.windowTravelTests[1].refining);
  EXPECT_DOUBLE_EQ(a.localFugacityRatio[10], b.localFugacityRatio[1]);
  EXPECT_DOUBLE_EQ(a.localFugacityRatio[11], b.localFugacityRatio[2]);
  EXPECT_NEAR(b.localFugacityRatio[1], 0.25, 1.e-12);
  EXPECT_NEAR(b.localFugacityRatio[3], 4.0, 1.e-12);
}

TEST(TMMC_HYBRID, cumulative_bias_requires_two_fresh_intervals_across_restart)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto sample = [](ParallelTMMC& d, std::size_t cycle, double up)
  {
    for (auto& row : d.systems.front().tmmc.cmatrix) row += double3(100, 200 - up, up);
    d.updateSharedBias(cycle);
  };
  sample(driver, 100, 100);
  auto& test = driver.windowTravelTests[0];
  ASSERT_TRUE(test.refining);
  std::ranges::fill(driver.systems[0].tmmc.cmatrix, double3(100000, 100000, 100000));
  driver.updateSharedBias(5100);
  ASSERT_FALSE(test.savedBias.empty());
  for (auto& b : test.savedBias) b += 13.0;
  sample(driver, 10100, 150);
  ASSERT_EQ(test.stableIntervals, 1uz);
  EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["result"], "windowDrift");
  ASSERT_FALSE(test.biasHeld);
  driver.seedProbes.push_back({2.0, 7.0});
  ParallelTMMC restored(makeSystem(), {300.0}, p);
  roundTrip(driver, restored, "tmmc_stationarity");
  EXPECT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  ASSERT_EQ(restored.seedProbes.size(), 1uz);
  EXPECT_DOUBLE_EQ(restored.seedProbes[0].moleculesPerCell, 7.0);
  // The checkpoint has one version after RASPA 3.1.0, with all of the state of the tests: the progress counts, the
  // totals of the failed tests, the wait before a test, the share of the helpers and the recorded overlap states.
  // (They were versions 3 and 4 during the development, numbers that were never in a release.)
  EXPECT_EQ(driver.versionNumber, 2uz);
  {
    const auto saved = test;
    test.coverageTrials.assign(2uz * (driver.systems[0].tmmc.bias.size() - 1uz), 3.0);
    test.failedSamples = 100;
    test.failedCrossings = 1;
    test.travelWait = 5000;
    test.testHelpers = 3;
    test.helperCrossings = 2;
    test.helperWalkers = 1;
    driver.overlapStates.resize(1);
    driver.overlapStates[0][1] = driver.systems[0];
    ParallelTMMC complete(makeSystem(), {300.0}, p);
    roundTrip(driver, complete, "tmmc_stationarity_complete");
    EXPECT_EQ(driver.windowTravelTests, complete.windowTravelTests);
    EXPECT_EQ(complete.versionNumber, 2uz);
    ASSERT_EQ(complete.overlapStates.size(), 1uz);
    EXPECT_FALSE(complete.overlapStates[0][0].has_value());
    ASSERT_TRUE(complete.overlapStates[0][1].has_value());
    EXPECT_EQ(complete.overlapStates[0][1]->numberOfIntegerMoleculesPerComponent,
              driver.systems[0].numberOfIntegerMoleculesPerComponent);
    driver.overlapStates.clear();
    test = saved;
  }
  // No new trials can advance the sequence. Keep the last complete interval.
  driver.updateSharedBias(15100);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.stableIntervals, 1uz);
  const auto totals = test.stabilityTotals;
  auto& rows = driver.systems.front().tmmc.cmatrix;
  for (std::size_t i = 1; i < rows.size(); ++i) rows[i] += double3(100, 150, 50);
  driver.updateSharedBias(20100);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.stabilityTotals, totals);
  EXPECT_EQ(test.stableIntervals, 1uz);
  rows.front() += double3(100, 150, 50);
  driver.updateSharedBias(25100);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["result"], "stationaryBias");
  sample(restored, 15100, 50);
  auto& held = restored.windowTravelTests[0];
  EXPECT_TRUE(held.biasHeld);
  EXPECT_FALSE(held.passed);
  EXPECT_TRUE(held.savedBias.empty());
  EXPECT_EQ(held.stableIntervals, 0uz);
  EXPECT_EQ(restored.walkerJsons[0]["refinement"]["lastCheck"]["result"], "stationaryBias");
}

// The counts of helpers and neighbours can make the pooled bias ready while the walker that is tested has not seen an
// end of its window. The test waits for it, but no longer than the test itself would take.
TEST(TMMC_HYBRID, a_test_waits_until_the_walker_has_been_at_both_ends)
{
  for (const bool arrives : {true, false})
  {
    SCOPED_TRACE(arrives);
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& test = driver.windowTravelTests[0];
    auto& m = driver.systems[0].tmmc;
    ASSERT_EQ(driver.windowTestCycles, 10000uz);
    auto sample = [&](std::size_t cycle)
    {
      for (auto& row : m.cmatrix) row += double3(10000, 10000, 10000);
      driver.updateSharedBias(cycle);
    };
    sample(100);
    ASSERT_TRUE(test.refining);
    m.histogram[0] = 500;
    std::size_t ready = 0;
    for (std::size_t cycle = 5100; cycle <= 40100 && !ready; cycle += 5000)
    {
      sample(cycle);
      ASSERT_FALSE(test.biasHeld) << cycle;
      if (test.travelWait) ready = cycle;
    }
    ASSERT_NE(ready, 0uz);
    const auto& report = driver.walkerJsons[0]["refinement"]["travelWait"];
    EXPECT_EQ(report["startCycle"], ready);
    EXPECT_EQ(report["lowerEndVisits"], 500uz);
    EXPECT_EQ(report["upperEndVisits"], 0uz);
    EXPECT_EQ(report["waiting"], true);
    // The wait is in the checkpoint.
    ParallelTMMC restored(makeSystem(), {300.0}, p);
    roundTrip(driver, restored, "tmmc_travel_wait");
    EXPECT_EQ(driver.windowTravelTests, restored.windowTravelTests);
    if (arrives) m.histogram.back() = 1;
    sample(ready + 5000);
    EXPECT_EQ(test.biasHeld, arrives);
    if (!arrives) sample(ready + 10000);
    EXPECT_TRUE(test.biasHeld);
    EXPECT_EQ(report["waiting"], false);
    EXPECT_EQ(test.travelWait, 0uz);
  }
}

// Two windows in different packings measure different slopes on the increments that they share, and the pool follows
// the one with the most counts. The other does not cross under that bias.
TEST(TMMC_HYBRID, a_test_waits_while_the_walker_contradicts_the_pool)
{
  for (const bool consistent : {true, false})
  {
    SCOPED_TRACE(consistent);
    ParallelTMMCParameters p;
    p.numberOfWindows = 2;
    p.automaticWindows = p.automaticEquilibration = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    driver.systems[0].tmmc.maxMacrostate = 11;
    driver.systems[1].tmmc.minMacrostate = 9;
    for (auto& s : driver.systems) s.tmmc.initialize();
    std::array<std::size_t, 2> held{};
    bool waited = false;
    for (std::size_t cycle = 100; cycle <= 60100 && !held[0]; cycle += 5000)
    {
      for (auto& row : driver.systems[0].tmmc.cmatrix)
        row += consistent ? double3(1000, 0, 1000) : double3(1000, 800, 200);
      for (auto& row : driver.systems[1].tmmc.cmatrix) row += double3(200000, 0, 200000);
      driver.updateSharedBias(cycle);
      for (std::size_t id = 0; id < 2uz; ++id)
      {
        auto& visits = driver.systems[id].tmmc.histogram;
        visits.front() = visits.back() = 100;
        if (driver.windowTravelTests[id].biasHeld && !held[id]) held[id] = cycle;
      }
      waited |= driver.windowTravelTests[0].travelWait != 0uz;
    }
    ASSERT_NE(held[0], 0uz);
    ASSERT_NE(held[1], 0uz);
    EXPECT_EQ(waited, !consistent);
    EXPECT_FALSE(driver.walkerJsons[1]["refinement"].contains("travelWait"));
    if (consistent)
    {
      EXPECT_EQ(held[0], held[1]);
      continue;
    }
    EXPECT_EQ(held[0], held[1] + driver.windowTestCycles);
    const auto& report = driver.walkerJsons[0]["refinement"]["travelWait"];
    EXPECT_NEAR(report["ownSlopeDifference"].get<double>(), 2.0 * std::log(5.0), 0.05);
    EXPECT_EQ(report["waiting"], false);
  }
}

// The walker of a window can fail its test between two barriers. The helpers of the test still hold their local counts,
// which used to be added to the emptied matrix of the walker, past its end.
TEST(TMMC_HYBRID, local_counts_of_helpers_survive_a_test_that_fails_between_barriers)
{
  ParallelTMMCParameters p;
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = p.localFugacityRefinement = true;
  p.numberOfWindows = p.numberOfThreads = 3;
  p.numberOfEquilibrationCycles = 1000000;
  p.windowTestCycles = 20000;
  p.requiredWindowCrossings = 4;
  // (seven molecules are inside each of the three windows)
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 7), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(3);
  driver.walkerJsons.resize(3);
  auto start = [&](std::size_t id)
  {
    auto& m = driver.systems[id].tmmc;
    auto& test = driver.windowTravelTests[id];
    test.refining = true;
    m.localCMatrix.assign(m.cmatrix.size(), double3{});
    m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 2.0);
    test.localMaxUp.assign(m.cmatrix.size(), 0.0);
    test.localMaxDown.assign(m.cmatrix.size(), 0.0);
  };
  const std::array low{0uz, 6uz, 7uz}, high{8uz, 15uz, 20uz};
  for (std::size_t id = 0; id < 3uz; ++id)
  {
    driver.systems[id].tmmc.minMacrostate = low[id];
    driver.systems[id].tmmc.maxMacrostate = high[id];
    driver.systems[id].tmmc.initialize();
    start(id);
    if (id) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
  }
  auto& test = driver.windowTravelTests[0];
  auto& m = driver.systems[0].tmmc;
  test.startTest(20000);
  driver.scheduleEquilibrationHelpers(100);
  ASSERT_FALSE(driver.equilibrationHelpers.empty());
  auto count = [](TransitionMatrix& matrix, WindowTravelTest& moments, double scale)
  {
    matrix.localCMatrix.assign(matrix.cmatrix.size(), double3(scale, 98.0 * scale, scale));
    moments.localSquares.assign(matrix.cmatrix.size(), double3(0.5 * scale, 0.0, 0.5 * scale));
    moments.localMaxUp.assign(matrix.cmatrix.size(), 0.5);
    moments.localMaxDown.assign(matrix.cmatrix.size(), 0.5);
  };
  count(m, test, 2.0);
  for (auto& helper : driver.equilibrationHelpers) count(helper.system.tmmc, helper.travel, 2.0);
  const auto walkers = static_cast<double>(1uz + driver.equilibrationHelpers.size());

  driver.numberOfStepsPerCycle = 0;
  test.testCycles = 80000;
  test.cycles = test.testCycles - 1uz;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 90000);
  ASSERT_FALSE(test.biasHeld);
  ASSERT_FALSE(test.refining);
  EXPECT_EQ(m.localCMatrix.size(), m.cmatrix.size());
  driver.collectEquilibrationHelpers();
  EXPECT_TRUE(m.localCMatrix.empty());
  EXPECT_TRUE(m.localFugacityRatio.empty());
  EXPECT_TRUE(test.localSquares.empty());

  // All walkers together have 2 * walkers / 0.5 effective samples per direction, or 8 after the reduction.
  ASSERT_EQ(driver.retainedLinks.size(), 1uz);
  ASSERT_EQ(driver.retainedLinks[0].size(), 8uz);
  const auto [counts, rate] = driver.retainedLinks[0][3];
  const double support = 4.0 * walkers;
  ASSERT_GT(support, 8.0);
  EXPECT_NEAR(counts.support(), 8.0, 1.0e-12);
  EXPECT_NEAR(counts.up, 2.0 * walkers * 8.0 / support, 1.0e-12);
  EXPECT_NEAR(counts.forwardTotal, 200.0 * walkers * 8.0 / support, 1.0e-9);
  EXPECT_NEAR(counts.upSquares, walkers * 8.0 / support, 1.0e-12);
  EXPECT_EQ(counts.maxUp, 0.5);
  EXPECT_EQ(counts.fugacityRatio, 2.0);
  EXPECT_NEAR(counts.increment(), -std::log(2.0), 1.0e-12);
  EXPECT_NEAR(rate, support / (200.0 * walkers * static_cast<double>(m.cmatrix.size())), 1.0e-12);

  // This barrier assigned no helpers anew: those of the window have no local counts either. The next interval of a
  // helper that still counted was added to the empty arrays of the window, and a restart file of this barrier refused.
  for (const auto& helper : driver.equilibrationHelpers)
  {
    if (helper.target != 0uz) continue;
    EXPECT_TRUE(helper.system.tmmc.localCMatrix.empty());
    EXPECT_TRUE(helper.system.tmmc.localFugacityRatio.empty());
    EXPECT_TRUE(helper.travel.localSquares.empty());
    EXPECT_TRUE(helper.travel.localMaxUp.empty());
    EXPECT_TRUE(helper.travel.localMaxDown.empty());
  }
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC, 7), {300.0}, p);
  ASSERT_NO_THROW(roundTrip(driver, restored, "tmmc_helpers_after_a_failed_test"));
  EXPECT_EQ(restored.equilibrationHelpers.size(), driver.equilibrationHelpers.size());
}

// A window that returns to the refinement after a failed test needs new counts on every link, but not all of them.
TEST(TMMC_HYBRID, retained_counts_shorten_a_new_refinement_but_never_complete_it)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  for (const bool retained : {false, true})
  {
    SCOPED_TRACE(retained);
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& test = driver.windowTravelTests[0];
    auto& m = driver.systems.front().tmmc;
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_TRUE(test.refining);
    std::ranges::fill(m.localCMatrix, double3(1000, 1000, 1000));
    test.refining = false;
    driver.collectEquilibrationHelpers();
    ASSERT_TRUE(m.localCMatrix.empty());
    ASSERT_EQ(driver.retainedLinks[0].size(), 20uz);
    if (!retained) driver.retainedLinks.clear();

    // The new refinement continues at the reference of the retained counts.
    if (retained)
      for (auto& link : driver.retainedLinks[0]) link.counts.fugacityRatio = 1.25;
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    test.cycles = 100000;
    driver.updateSharedBias(200000);
    ASSERT_TRUE(test.refining);
    EXPECT_NEAR(m.localFugacityRatio[1], retained ? 1.25 : 1.0, 1.0e-12);
    if (retained)
    {
      ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
      roundTrip(driver, restored, "tmmc_retained_links");
      EXPECT_EQ(restored.retainedLinks, driver.retainedLinks);
      for (auto& link : driver.retainedLinks[0]) link.counts.fugacityRatio = 1.0;
      m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
    }
    auto sample = [&](std::size_t cycle, double weight)
    {
      for (auto& row : m.localCMatrix) row += double3(weight, 100, weight);
      driver.updateSharedBias(cycle);
      return driver.walkerJsons[0]["refinement"]["lastCheck"].value("result", "");
    };
    EXPECT_EQ(sample(205000, 6.0), "insufficientSupport");
    EXPECT_EQ(sample(210000, 6.0), retained ? "firstBatch" : "insufficientSupport");
    EXPECT_EQ(sample(215000, 6.0), retained ? "stationaryBias" : "firstBatch");
    EXPECT_EQ(test.biasHeld, retained);
  }
}

// Acceptance probabilities at different references do not add up, and neither do counts that contradict each other.
TEST(TMMC_HYBRID, retained_counts_need_the_same_reference_and_agreement)
{
  for (const auto& [ratio, trials, fresh] :
       {std::tuple{1.0, 1000.0, 10.0}, std::tuple{4.0, 1000.0, 10.0}, std::tuple{4.0, 8000.0, 20.0},
        std::tuple{1.0, 8000.0, 10.0}, std::tuple{1.0, 8000.0, 20.0}})
    {
      SCOPED_TRACE(std::format("reference {}, forward trials {}, new counts {}", ratio, trials, fresh));
      ParallelTMMCParameters p;
      p.numberOfWindows = 1;
      p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
      p.numberOfEquilibrationCycles = 1000000;
      ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
      driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
      driver.windowTravelTests.resize(1);
      driver.walkerJsons.resize(1);
      auto& m = driver.systems.front().tmmc;
      std::ranges::fill(m.cmatrix, double3(100, 100, 100));
      driver.updateSharedBias(100);
      ASSERT_TRUE(driver.windowTravelTests[0].refining);
      driver.retainedLinks.assign(1, std::vector<RetainedLink>(20));
      auto& counts = driver.retainedLinks[0][5].counts;
      counts = {8.0, 8.0, trials, 800.0};
      counts.fugacityRatio = ratio;
      const auto original = counts;
      std::ranges::fill(m.localCMatrix, double3(fresh, 1000.0 - 2.0 * fresh, fresh));
      driver.updateSharedBias(5100);
      // The new counts give equal probabilities. A factor of ten or more is beyond the noise, but ten new samples in
      // each direction are not enough to discard the retained ones.
      const bool contradicted = ratio == 1.0 && trials == 8000.0 && fresh == 20.0;
      const bool used = ratio == 1.0 && !contradicted;
      EXPECT_EQ(driver.walkerJsons[0]["refinement"].value("retainedLinks", 99), used ? 1 : 0);
      EXPECT_EQ(counts, contradicted ? PooledLink{} : original);
      EXPECT_NEAR(m.bias[5] - m.bias[6], used ? std::log(1800.0 / (1000.0 + trials)) : 0.0, 1.0e-12);
    }
}

// The record of an exploration can have acceptances in one direction only. It measures nothing, and its trials are not
// added to the new counts: they went into them in full, and stayed there.
TEST(TMMC_HYBRID, retained_counts_of_one_direction_are_not_used)
{
  for (const auto& [up, down] : {std::pair{8.0, 0.0}, std::pair{0.0, 8.0}, std::pair{8.0, 8.0}})
  {
    SCOPED_TRACE(std::format("up {}, down {}", up, down));
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& m = driver.systems.front().tmmc;
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_TRUE(driver.windowTravelTests[0].refining);
    driver.retainedLinks.assign(1, std::vector<RetainedLink>(20));
    auto& counts = driver.retainedLinks[0][5].counts;
    counts = {up, down, 1000.0, 800.0};
    counts.fugacityRatio = 1.0;
    std::ranges::fill(m.localCMatrix, double3(10, 980, 10));
    driver.updateSharedBias(5100);
    const bool used = up > 0.0 && down > 0.0;
    EXPECT_EQ(driver.walkerJsons[0]["refinement"].value("retainedLinks", 99), used ? 1 : 0);
    // (the new counts alone give equal probabilities)
    EXPECT_NEAR(m.bias[5] - m.bias[6], used ? std::log(1800.0 / 2000.0) : 0.0, 1.0e-12);
  }
}

// The first few counts after a failed test can miss a reference by many log units. Replacing it on such evidence made
// the retained counts useless, and discarded the new ones too.
TEST(TMMC_HYBRID, retained_counts_protect_their_reference_from_weak_evidence)
{
  for (const double support : {0.0, 2.0, 8.0})
  {
    SCOPED_TRACE(support);
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& m = driver.systems.front().tmmc;
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_TRUE(driver.windowTravelTests[0].refining);
    driver.retainedLinks.assign(1, std::vector<RetainedLink>(20));
    auto& counts = driver.retainedLinks[0][5].counts;
    counts = {support, support, 1000.0, 1000.0};
    counts.fugacityRatio = 1.0;
    std::ranges::fill(m.localCMatrix, double3(20, 1960, 20));
    // (five contributions: a single one does not move a reference, with or without retained counts)
    m.localCMatrix[5].z = 1.0e-4;
    driver.windowTravelTests[0].localMaxUp[5] = 2.0e-5;
    driver.updateSharedBias(200);
    const bool kept = support == 8.0;
    if (kept)
      EXPECT_EQ(m.localFugacityRatio[6], 1.0);
    else
      EXPECT_GT(m.localFugacityRatio[6], std::exp(8.0));
    EXPECT_EQ(m.localCMatrix[8].x, kept ? 20.0 : 0.0);
    EXPECT_EQ(driver.walkerJsons[0]["refinement"].contains("emergencyReferenceCycle"), !kept);
  }
}

// A slow rearrangement of the molecules keeps successive batches apart forever. Once the bias itself no longer changes,
// the refinement ends after the longest batch. A bias that still changes keeps the window waiting.
TEST(TMMC_HYBRID, a_settled_bias_is_tested_although_the_batches_disagree)
{
  for (const bool settled : {true, false})
    for (const std::size_t start : {0uz, 20000uz})
    {
      SCOPED_TRACE(std::format("settled {} start {}", settled, start));
      ParallelTMMCParameters p;
      p.numberOfWindows = 1;
      p.automaticWindows = p.automaticEquilibration = true;
      p.numberOfEquilibrationCycles = 1000000;
      ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 18), {300.0}, p);
      driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
      driver.windowTravelTests.resize(1);
      driver.walkerJsons.resize(1);
      auto& test = driver.windowTravelTests.front();
      test.refining = true;
      test.refinementStart = test.batchCycle = start;
      auto& m = driver.systems.front().tmmc;
      m.minMacrostate = 16;
      m.initialize();
      std::size_t tested = 0;
      for (std::size_t cycle = start + 5000uz; cycle <= start + 70000uz && !tested; cycle += 5000uz)
      {
        // One slope is different in every interval. Few of all counts are new, or half of them.
        const auto turn = (cycle - start) / 5000uz;
        const double weight = turn == 1uz ? (settled ? 1.0e6 : 100.0) : (settled ? 100.0 : 100.0 * std::pow(2.0, turn));
        const double rare = weight * std::exp(-2.5 * static_cast<double>(turn - 1uz));
        for (auto& row : m.cmatrix) row += double3(weight, 2.0 * weight, weight);
        m.cmatrix[1].z += rare - weight;
        m.cmatrix[1].y -= rare - weight;
        driver.updateSharedBias(cycle);
        if (test.biasHeld) tested = cycle;
      }
      EXPECT_EQ(tested, settled ? start + 40000uz : 0uz);
      if (settled) EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["result"], "settledBias");
    }
}

// The walkers of a window no longer reach one link. The bias was compared with the snapshot from before that, so that an
// early change of another link kept the window waiting for good, also when the bias had not changed for a long time.
TEST(TMMC_HYBRID, a_link_without_new_counts_does_not_keep_an_outdated_bias_for_comparison)
{
  for (const bool settles : {true, false})
    for (const std::size_t start : {0uz, 20000uz})
    {
      SCOPED_TRACE(std::format("settles {} start {}", settles, start));
      ParallelTMMCParameters p;
      p.numberOfWindows = 1;
      p.automaticWindows = p.automaticEquilibration = true;
      p.numberOfEquilibrationCycles = 1000000;
      ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 18), {300.0}, p);
      driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
      driver.windowTravelTests.resize(1);
      driver.walkerJsons.resize(1);
      auto& test = driver.windowTravelTests.front();
      test.refining = true;
      test.refinementStart = test.batchCycle = start;
      auto& m = driver.systems.front().tmmc;
      m.minMacrostate = 16;
      m.initialize();
      for (auto& row : m.cmatrix) row = double3(1.0e5, 2.0e5, 1.0e5);
      std::size_t tested = 0;
      for (std::size_t cycle = start + 5000uz; cycle <= start + 150000uz && !tested; cycle += 5000uz)
      {
        // From the second interval on, only the upper link has new counts. It changes in the third interval, or slowly
        // all the time: too little to notice from one interval to the next.
        const auto turn = (cycle - start) / 5000uz;
        if (turn == 3uz && settles) m.cmatrix[1].z += 1.0e5;
        const double weight = turn > 1uz && !settles ? 0.05 * m.cmatrix[1].z : 10.0;
        m.cmatrix[1].z += weight;
        m.cmatrix[2] += double3(10.0, 10.0, 0.0);
        driver.updateSharedBias(cycle);
        if (test.biasHeld) tested = cycle;
        const auto& check = driver.walkerJsons[0]["refinement"]["cumulativeBias"];
        if (turn == 8uz)
        {
          EXPECT_EQ(check["snapshotRenewed"], true);
          EXPECT_GT(check["drift"], check["limit"]);
        }
        if (turn == 9uz)
        {
          EXPECT_LT(check["drift"], check["limit"]);
        }
      }
      EXPECT_EQ(tested, settles ? start + 80000uz : 0uz);
      if (settles) EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["result"], "settledBias");
    }
}

TEST(TMMC_HYBRID, stationary_cumulative_bias_cannot_hide_a_noisy_fractional_hop)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.refining = true;
  auto& m = driver.systems.front().tmmc;
  m.minMacrostate = 16;
  m.initialize();
  m.lambdaAttempts.resize(m.cmatrix.size());
  auto sample = [&](std::size_t cycle, double weight, double hop)
  {
    const double up = cycle == 5000uz ? weight : 1.5 * weight;
    for (auto& row : m.cmatrix) row += double3(weight, 3 * weight - up, up);
    for (auto& row : m.lambdaAttempts) row += double3(2 * weight, 0, 2 * weight);
    m.cmatrix[3].z += hop - up;
    m.cmatrix[3].y -= hop - up;
    driver.updateSharedBias(cycle);
  };
  sample(5000, 100000, 100000);
  sample(10000, 100, 150);  // Small changes across many links fail the window comparison.
  ASSERT_EQ(test.stableIntervals, 1uz);
  ASSERT_TRUE(test.batchDisagreed);
  sample(15000, 100, 1);  // The cumulative bias barely moves, but this link changes by log(150).
  const auto& report = driver.walkerJsons[0]["refinement"];
  EXPECT_LT(report["cumulativeBias"]["drift"].get<double>(), 0.25);
  EXPECT_NEAR(report["cumulativeBias"]["maxBatchLinkChange"].get<double>(), std::log(150.0), 1.e-10);
  ASSERT_FALSE(test.biasHeld);
  EXPECT_EQ(test.stableIntervals, 0uz);
  EXPECT_EQ(test.batchDuration, 10000uz);
  sample(20000, 100, 1);  // Only half of the longer batch is in.
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.stableIntervals, 0uz);
  sample(25000, 100, 1);
  EXPECT_FALSE(test.biasHeld);
  sample(35000, 200, 2);
  EXPECT_TRUE(test.biasHeld);
}

TEST(TMMC_HYBRID, kish_support_uses_directional_moments_and_protects_against_dominant_events)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSystem(), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  // 1 + 100 * 0.05 gives sum/max = 6 and ESS = 36/1.25.
  std::ranges::fill(m.cmatrix, double3(6, 200, 6));
  test.maxUp.assign(m.cmatrix.size(), 1.0);
  test.maxDown.assign(m.cmatrix.size(), 1.0);
  test.squares.assign(m.cmatrix.size(), double3(1.25, 0, 1.25));
  test.squares[1].x = 3.0;
  driver.updateSharedBias(100);
  EXPECT_FALSE(test.refining);
  EXPECT_NEAR(driver.previousSharedMass[0][0], 12.0, 1.e-10);
  EXPECT_NEAR(driver.previousSharedMass[0][1], 24.0, 1.e-10);
  ParallelTMMC restored(makeSystem(), {300.0}, p);
  roundTrip(driver, restored, "tmmc_moments");
  ASSERT_EQ(restored.windowTravelTests[0].squares, test.squares);
  test.squares[1].x = 1.25;
  driver.updateSharedBias(200);
  EXPECT_TRUE(test.refining);
  EXPECT_TRUE(test.squares.empty());
}

TEST(TMMC_HYBRID, overlapping_moments_add_and_batch_snapshots_subtract)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 11;
  driver.systems[1].tmmc.minMacrostate = 9;
  for (std::size_t i = 0; i < 2; ++i)
  {
    auto& m = driver.systems[i].tmmc;
    auto& test = driver.windowTravelTests[i];
    m.initialize();
    test.refining = true;
    test.squares.assign(m.cmatrix.size(), double3(1.0, 0.0, 0.5));
    test.maxUp.assign(m.cmatrix.size(), 0.25);
    test.maxDown.assign(m.cmatrix.size(), 0.5);
    std::ranges::fill(m.cmatrix, double3(10, 180, 10));
  }
  driver.updateSharedBias(5000);
  auto& test = driver.windowTravelTests[1];
  ASSERT_GE(test.batchCounts.size(), 6uz);
  EXPECT_EQ(test.batchCounts[4], 1.0);
  EXPECT_EQ(test.batchCounts[5], 2.0);
  for (std::size_t i = 0; i < 2; ++i)
  {
    for (auto& row : driver.systems[i].tmmc.cmatrix) row += double3(10, 170, 20);
    for (auto& row : driver.windowTravelTests[i].squares) row += double3(2.0, 0.0, 3.0);
  }
  driver.updateSharedBias(10000);
  ASSERT_GE(test.batchCounts.size(), 6uz);
  EXPECT_EQ(test.batchCounts[4], 6.0);
  EXPECT_EQ(test.batchCounts[5], 4.0);
  EXPECT_EQ(test.batchTotals[4], 7.0);
  EXPECT_EQ(test.batchTotals[5], 6.0);
}

TEST(TMMC_HYBRID, frontier_extrapolation_keeps_lambda_phases_distinct)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  const auto bins = m.lambdaBinCount();
  ASSERT_GT(bins, 2uz);
  m.lambdaAttempts.assign(m.cmatrix.size(), double3{});
  for (std::size_t j = 0; j < 3uz * bins; ++j)
  {
    m.lambdaAttempts[j].z = m.lambdaAttempts[j + 1uz].x = 250.0;
    m.cmatrix[j].z = (j % bins == 0uz) ? 50 : 200;
    m.cmatrix[j + 1uz].x = 100;
  }
  driver.updateSharedBias(100);
  const auto start = 3uz * bins;
  EXPECT_GT(m.bias[start + 1uz] - m.bias[start], 0.0);
  EXPECT_LT(m.bias[start + 2uz] - m.bias[start + 1uz], 0.0);
  EXPECT_NEAR(m.bias[1] - m.bias[0], std::log(2.0), 1.e-10);
  EXPECT_NEAR(m.bias.back() - m.bias[m.bias.size() - 2uz], 0.0, 1.e-10);
  EXPECT_FALSE(driver.windowTravelTests[0].refining);
}

TEST(TMMC_HYBRID, repeated_disagreement_combines_only_the_last_two_batches)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests[0];
  auto sample = [&](std::size_t cycle, double down, double up)
  {
    for (auto& row : driver.systems.front().tmmc.cmatrix) row += double3(down, 100, up);
    driver.updateSharedBias(cycle);
  };
  sample(100, 100, 100);
  sample(5100, 100, 100);
  sample(10100, 50, 100);
  sample(15100, 150, 100);
  ASSERT_FALSE(test.biasHeld);
  ASSERT_EQ(test.batchDuration, 10000uz);
  ASSERT_GE(test.batchCounts.size(), 4uz);
  EXPECT_DOUBLE_EQ(test.batchCounts[0], 200.0);
  EXPECT_DOUBLE_EQ(test.batchCounts[1], 200.0);
  EXPECT_DOUBLE_EQ(test.batchCounts[2], 600.0);
  sample(20100, 100, 100);
  EXPECT_FALSE(test.biasHeld);
  sample(25100, 100, 100);
  EXPECT_TRUE(test.biasHeld);
}

TEST(TMMC_HYBRID, persistent_drift_slides_at_the_batch_cap)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  const auto& test = driver.windowTravelTests.front();
  std::size_t cycle = 0;
  auto sample = [&](std::size_t duration, double up)
  {
    auto& rows = driver.systems.front().tmmc.cmatrix;
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
      // Sustain drift above 0.25 in the cumulative bias as well as in
      // the disjoint batches, so only the cap can stop batch growth.
      const double weight = i < 16 ? up : 100.0;
      rows[i] += double3(100, 200 - weight, weight);
    }
    cycle += duration;
    driver.updateSharedBias(cycle);
  };
  sample(100, 100);
  sample(5100, 100);
  for (auto [duration, expected] :
       {std::pair{5100uz, 10100uz}, {10100uz, 20200uz}, {20200uz, 40000uz}, {40000uz, 40000uz}})
  {
    sample(duration, 150);
    sample(duration, 100);
    ASSERT_FALSE(test.biasHeld);
    EXPECT_EQ(test.batchDuration, expected);
  }
  EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["extensionSkippedAtBatchCap"], true);
  sample(40000, 100);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_FALSE(test.passed);
}

TEST(TMMC_HYBRID, recovery_requires_both_directions_before_seeding_local_refinement)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.windowTestCycles = 10000;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  auto& test = driver.windowTravelTests[0];
  test.recoveryLink = 0uz;
  test.cycles = p.windowTestCycles;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.bias[0] = 8.6;
  m.cmatrix[0] = double3(100, 200, 0);
  driver.updateSharedBias(10000);
  ASSERT_FALSE(test.refining);
  ASSERT_TRUE(test.recoveryLink);
  EXPECT_NEAR(m.bias[1] - m.bias[0], -8.6, 1.e-12);

  // Local refinement can start on sparse global support. The measured
  // slope replaces the split, but still needs fresh local certification.
  m.cmatrix[0] = double3(100, 199, 1);
  driver.updateSharedBias(10100);
  ASSERT_TRUE(test.refining);
  EXPECT_FALSE(test.recoveryLink);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_NEAR(m.bias[1] - m.bias[0], std::log(100.0), 1.e-12);
  EXPECT_NEAR(m.localFugacityRatio[1], 100.0, 1.e-10);
  EXPECT_EQ(m.cmatrix[0].z, 0.0);
}

TEST(TMMC_HYBRID, sparse_global_support_can_start_but_never_certify_local_refinement)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  auto& test = driver.windowTravelTests[0];
  test.cycles = 5000;
  m.bias[0] = 4;
  std::ranges::fill(m.cmatrix, double3(1, 200, 100));
  m.cmatrix[1].x = 0;
  driver.updateSharedBias(5000);
  ASSERT_FALSE(test.refining);
  m.cmatrix[1].x = 1;
  driver.updateSharedBias(10000);
  ASSERT_TRUE(test.refining);
  EXPECT_NEAR(m.localFugacityRatio[1], std::exp(-4.0), 1.e-12);
  for (std::size_t cycle : {15000uz, 20000uz, 25000uz})
  {
    for (auto& row : m.localCMatrix) row += double3(1, 200, 100);
    driver.updateSharedBias(cycle);
    EXPECT_FALSE(test.biasHeld);
  }
  EXPECT_TRUE(test.batchCounts.empty());
}

TEST(TMMC_HYBRID, a_late_direction_extends_only_its_own_batch)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& rows = driver.systems.front().tmmc.cmatrix;
  auto sample = [&](std::size_t cycle, double weight)
  {
    for (auto& row : rows) row += double3(weight, weight, weight);
    driver.updateSharedBias(cycle);
  };
  sample(100, 100);
  sample(5100, 100);
  sample(10100, 21);  // Only 63 trials per row.
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.batchCycle, 5100uz);
  sample(10200, 1);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_TRUE(test.batchCounts.empty());
  EXPECT_EQ(test.batchDuration, 0uz);
  EXPECT_FALSE(test.batchDisagreed);
}

TEST(TMMC_HYBRID, pool_changes_reset_the_baseline_before_the_next_batch_is_due)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& a = driver.systems.front().tmmc;
  auto& b = driver.systems.back().tmmc;
  a.maxMacrostate = 11;
  b.minMacrostate = 9;
  a.initialize();
  b.initialize();
  auto& first = driver.windowTravelTests.front();
  auto& second = driver.windowTravelTests.back();
  std::ranges::fill(a.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(100);
  std::ranges::fill(a.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(5100);
  ASSERT_FALSE(first.batchCounts.empty());
  std::ranges::fill(b.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(5200);
  ASSERT_TRUE(second.refining);
  EXPECT_EQ(first.batchCycle, 5100uz);  // This pool predates the new entrant.
  driver.updateSharedBias(5300);
  EXPECT_EQ(first.batchCycle, 5300uz);
  EXPECT_EQ(second.batchCycle, 5300uz);  // Its own fresh rows are still empty.
  EXPECT_TRUE(first.batchCounts.empty());
  EXPECT_EQ(first.batchDuration, 0uz);
  ASSERT_FALSE(second.batchTotals.empty());
  EXPECT_DOUBLE_EQ(second.batchTotals.front(), 100.0);
  second.refining = false;
  driver.updateSharedBias(5400);
  EXPECT_EQ(first.batchCycle, 5400uz);
  EXPECT_EQ(first.batchMembers.size(), 2uz);
}

TEST(TMMC_HYBRID, weak_link_recovery_preserves_reliable_recalibration_across_restart)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  driver.systems[0].tmmc.maxMacrostate = 7;
  driver.systems[1].tmmc.minMacrostate = 5;
  for (auto& walker : driver.systems)
  {
    walker.tmmc.initialize();
    std::ranges::fill(walker.tmmc.cmatrix, double3(100, 100, 100));
  }
  driver.updateSharedBias(100);
  auto measure = [](ParallelTMMC& d, double weight)
  {
    for (std::size_t i = 0; i < d.systems.size(); ++i)
    {
      auto& m = d.systems[i].tmmc;
      auto& test = d.windowTravelTests[i];
      std::ranges::fill(m.cmatrix, double3(25, 50, 25));
      std::ranges::fill(m.localCMatrix, double3(weight, 2 * weight, weight));
      // Weak forward probability on a shared link, weak reverse on an interior link: four contributions in each
      // window, since a single one does not move a reference.
      m.localCMatrix[5 - m.minMacrostate] = double3(weight, 3 * weight - 1, 1);
      test.localMaxUp[5 - m.minMacrostate] = 0.25;
      if (m.minMacrostate) continue;
      m.localCMatrix[2] = double3(1, 3 * weight - 1, weight);
      test.localMaxDown[2] = 0.25;
    }
  };
  const double initial = driver.systems[0].tmmc.localFugacityRatio[6];
  measure(driver, 100);  // Only 800 trials per direction on the shared link.
  driver.updateSharedBias(5100);
  EXPECT_EQ(driver.systems[0].tmmc.localFugacityRatio[6], initial);
  measure(driver, 512);
  driver.updateSharedBias(10100);
  for (std::size_t i = 0; i < 2; ++i)
  {
    const auto& m = driver.systems[i].tmmc;
    const auto& test = driver.windowTravelTests[i];
    EXPECT_NEAR(m.localFugacityRatio[6 - m.minMacrostate], 512.0, 1.e-10);
    EXPECT_EQ(m.cmatrix.front().z, 25.0);
    EXPECT_EQ(m.localCMatrix.front().z, 0.0);
    EXPECT_FALSE(test.localReferencesAdjusted);
    EXPECT_FALSE(test.biasHeld);
    EXPECT_TRUE(test.batchCounts.empty());
    EXPECT_EQ(driver.walkerJsons[i]["refinement"]["weakLinkAdjustmentCycle"], 10100);
  }
  EXPECT_NEAR(driver.systems[0].tmmc.localFugacityRatio[2], 1.0 / 512.0, 1.e-12);
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_weak_reference");
  ASSERT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  measure(restored, 512);
  restored.updateSharedBias(15100);
  auto& a = restored.systems[0].tmmc;
  EXPECT_EQ(a.localCMatrix[5].z, 1.0);  // The same weak observation cannot reset the window twice.
  EXPECT_FALSE(restored.windowTravelTests[0].biasHeld);
  for (auto& walker : restored.systems)
    std::ranges::fill(walker.tmmc.localCMatrix, double3(512, 1536, 2048));
  restored.updateSharedBias(20100);
  EXPECT_TRUE(restored.windowTravelTests[0].localReferencesAdjusted);
  EXPECT_TRUE(restored.windowTravelTests[1].localReferencesAdjusted);
  EXPECT_NEAR(a.localFugacityRatio[6], 128.0, 1.e-10);
  EXPECT_EQ(a.localFugacityRatio[6], restored.systems[1].tmmc.localFugacityRatio[1]);
  EXPECT_FALSE(restored.windowTravelTests[0].biasHeld);
}

TEST(TMMC_HYBRID, provisional_lambda_references_require_complete_coverage_and_fresh_trials)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  auto system = makeSystem(Move::Types::SwapCBCFCMC);
  system.tmmc.maxMacrostate = 6;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  auto& test = driver.windowTravelTests.front();
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
  std::ranges::fill(m.cmatrix, double3(50, 100, 50));
  driver.updateSharedBias(100);
  std::ranges::fill(m.lambdaAttempts, double3(1024, 0, 2048));
  std::ranges::fill(m.localCMatrix, double3(512, 1536, 1024));
  m.localCMatrix[1] = double3(512, 2559, 1);
  m.localCMatrix[3].z = 0;
  driver.updateSharedBias(200);
  EXPECT_TRUE(test.recenteredWeakLinks.empty());
  m.localCMatrix[3].z = 1024;
  driver.updateSharedBias(300);
  ASSERT_FALSE(test.recenteredWeakLinks.empty());
  EXPECT_NEAR(m.localFugacityRatio[2], 1024.0, 1.e-9);
  EXPECT_FALSE(test.localReferencesAdjusted);
  EXPECT_EQ(test.localAttemptStart, m.lambdaAttempts);
  for (auto& count : m.lambdaAttempts) count += double3(100, 0, 100);
  std::ranges::fill(m.localCMatrix, double3(50, 100, 50));
  m.localCMatrix[3] = double3(50, 149, 1);
  driver.updateSharedBias(400);
  EXPECT_FALSE(test.recenteredWeakLinks[3]);
  EXPECT_EQ(m.localCMatrix[3].z, 1.0);
  EXPECT_FALSE(test.biasHeld);
}

TEST(TMMC_HYBRID, recentres_shared_local_references_once_and_restarts_with_fresh_counts)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.walkerJsons.resize(2);
  auto& a = driver.systems.front().tmmc;
  auto& b = driver.systems.back().tmmc;
  a.maxMacrostate = 7;
  b.minMacrostate = 5;
  for (auto& walker : driver.systems)
  {
    auto& m = walker.tmmc;
    m.initialize();
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  }
  driver.updateSharedBias(100);
  auto measure = [](ParallelTMMC& d)
  {
    for (std::size_t i = 0; i < d.systems.size(); ++i)
    {
      auto& m = d.systems[i].tmmc;
      auto& test = d.windowTravelTests[i];
      std::ranges::fill(m.cmatrix, double3(1, 198, 1));
      std::ranges::fill(m.localCMatrix, double3(25, 75, 100));
      std::ranges::fill(test.localMaxUp, 1.0);
      std::ranges::fill(test.localMaxDown, 1.0);
    }
  };
  measure(driver);
  for (std::size_t i = 0; i < driver.systems.size(); ++i)
  {
    auto& test = driver.windowTravelTests[i];
    test.savedBias = driver.systems[i].tmmc.bias;
    test.stabilityTotals.assign(6uz * (test.savedBias.size() - 1uz), 1.0);
    test.stableIntervals = 1uz;
  }
  driver.updateSharedBias(5100);
  for (std::size_t i = 0; i < driver.systems.size(); ++i)
  {
    const auto& m = driver.systems[i].tmmc;
    const auto& test = driver.windowTravelTests[i];
    EXPECT_TRUE(test.localReferencesAdjusted);
    EXPECT_TRUE(test.savedBias.empty());
    EXPECT_TRUE(test.stabilityTotals.empty());
    EXPECT_EQ(test.stableIntervals, 0uz);
    EXPECT_EQ(test.batchCycle, 5100uz);
    EXPECT_TRUE(test.batchCounts.empty());
    EXPECT_TRUE(test.batchTotals.empty());
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(m.cmatrix.front().z, 1.0);
    EXPECT_EQ(m.localCMatrix.front().z, 0.0);
    EXPECT_EQ(test.localMaxDown.front(), 0.0);
    EXPECT_NEAR(m.bias[1] - m.bias[0], -std::log(4.0), 1.e-12);
    EXPECT_EQ(driver.walkerJsons[i]["refinement"]["localReferenceAdjustmentCycle"], 5100);
  }
  EXPECT_NEAR(a.localFugacityRatio[6], 0.25, 1.e-12);
  EXPECT_EQ(a.localFugacityRatio[6], b.localFugacityRatio[1]);
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_recentered");
  ASSERT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  measure(restored);
  restored.updateSharedBias(10100);
  EXPECT_EQ(restored.systems.front().tmmc.localFugacityRatio[6], a.localFugacityRatio[6]);
  EXPECT_FALSE(restored.windowTravelTests.front().batchCounts.empty());
  EXPECT_FALSE(restored.windowTravelTests.front().biasHeld);
}

// A recentring discards the counts of the whole window. When they took longer to collect than the longest batch of a
// refinement, the window keeps its references and goes on to its tests: for CBMC of argon in FAU the last step of the
// range had its support after 236,000 cycles, lost it to a reference that moved by one log unit, and collected 2 of
// the 16 units in the 327,000 cycles that were left.
TEST(TMMC_HYBRID, a_window_that_needed_long_for_its_support_keeps_its_references)
{
  for (const std::size_t cycle : {5100uz, 45100uz})
  {
    SCOPED_TRACE(cycle);
    ParallelTMMCParameters p;
    p.numberOfWindows = 2;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    driver.systems.front().tmmc.maxMacrostate = 7;
    driver.systems.back().tmmc.minMacrostate = 5;
    for (auto& walker : driver.systems)
    {
      walker.tmmc.initialize();
      std::ranges::fill(walker.tmmc.cmatrix, double3(100, 100, 100));
    }
    // The refinement starts at cycle 100. Every link then collects the same counts, a factor of four from balance.
    driver.updateSharedBias(100);
    const auto before = driver.systems.front().tmmc.localFugacityRatio;
    for (std::size_t i = 0; i < driver.systems.size(); ++i)
    {
      auto& m = driver.systems[i].tmmc;
      auto& test = driver.windowTravelTests[i];
      std::ranges::fill(m.cmatrix, double3(1, 198, 1));
      std::ranges::fill(m.localCMatrix, double3(25, 75, 100));
      std::ranges::fill(test.localMaxUp, 1.0);
      std::ranges::fill(test.localMaxDown, 1.0);
    }
    driver.updateSharedBias(cycle);
    const bool slow = cycle >= 100uz + 40000uz;
    for (std::size_t i = 0; i < driver.systems.size(); ++i)
    {
      const auto& m = driver.systems[i].tmmc;
      const auto& report = driver.walkerJsons[i]["refinement"];
      EXPECT_EQ(driver.windowTravelTests[i].localReferencesAdjusted, !slow);
      EXPECT_EQ(m.localCMatrix.front().z, slow ? 100.0 : 0.0);
      EXPECT_EQ(report.contains("referencesKeptCycle"), slow);
      EXPECT_EQ(report.contains("localReferenceAdjustmentCycle"), !slow);
      EXPECT_EQ(driver.walkerJsons[i].contains("referenceChanges"), !slow);
    }
    EXPECT_EQ(driver.systems.front().tmmc.localFugacityRatio == before, slow);
  }
}

// A thousand trials on a link of a dense window hold one accepted insertion or none. Its estimate is many log units
// off, and counted as an emergency it moved references that were near their balance: for CBMC of argon in FAU from
// 2.8, 2.7 and 1.0 log units to 11, 16 and 16 within 1,400 cycles of a refinement. A reference of an integer window
// moves on a support of at least 4, as that of a stalled link does.
TEST(TMMC_HYBRID, an_integer_reference_moves_on_a_measurement_and_not_on_one_event)
{
  for (const double events : {1.0, 5.0})
  {
    SCOPED_TRACE(events);
    ParallelTMMCParameters p;
    p.numberOfWindows = 2;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    auto& a = driver.systems.front().tmmc;
    a.maxMacrostate = 7;
    driver.systems.back().tmmc.minMacrostate = 5;
    for (auto& walker : driver.systems)
    {
      walker.tmmc.initialize();
      std::ranges::fill(walker.tmmc.cmatrix, double3(100, 100, 100));
    }
    driver.updateSharedBias(100);
    ASSERT_EQ(a.localFugacityRatio[4], 1.0);
    // Every link has 50 accepted moves in 2,000 trials in each direction, at a balanced reference. The link from 3 to
    // 4 molecules has insertions of 0.004 each, which puts its estimate more than seven log units from its reference.
    for (std::size_t i = 0; i < driver.systems.size(); ++i)
    {
      auto& m = driver.systems[i].tmmc;
      auto& test = driver.windowTravelTests[i];
      std::ranges::fill(m.cmatrix, double3(1, 198, 1));
      std::ranges::fill(m.localCMatrix, double3(50, 1900, 50));
      std::ranges::fill(test.localMaxUp, 1.0);
      std::ranges::fill(test.localMaxDown, 1.0);
    }
    a.localCMatrix[3].z = 0.004 * events;
    driver.windowTravelTests.front().localMaxUp[3] = 0.004;
    driver.updateSharedBias(5100);
    const bool moved = events >= 4.0;
    EXPECT_EQ(a.localFugacityRatio[4] != 1.0, moved);
    const double insertions = 0.004 * events;
    if (moved)
      EXPECT_NEAR(std::log(a.localFugacityRatio[4]), std::log(50.0 / 2000.0 * (1950.0 + insertions) / insertions),
                  1.e-9);
    EXPECT_EQ(a.localCMatrix[0].z, moved ? 0.0 : 50.0);
    EXPECT_EQ(driver.walkerJsons.front().contains("referenceChanges"), moved);
  }
}

TEST(TMMC_HYBRID, held_overlap_vetoes_recalibration_but_allows_other_links_to_change)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& a = driver.systems.front().tmmc;
  auto& b = driver.systems.back().tmmc;
  a.maxMacrostate = 7;
  b.minMacrostate = 5;
  for (auto& walker : driver.systems)
  {
    walker.tmmc.initialize();
    std::ranges::fill(walker.tmmc.cmatrix, double3(100, 100, 100));
  }
  driver.updateSharedBias(100);
  const double sharedRatio = b.localFugacityRatio[1];
  driver.windowTravelTests[1].startTest(10000);
  for (auto& walker : driver.systems)
    std::ranges::fill(walker.tmmc.localCMatrix, double3(100, 75, 25));
  driver.updateSharedBias(5100);
  EXPECT_NEAR(a.localFugacityRatio[1], 4.0, 1.e-12);
  EXPECT_EQ(a.localFugacityRatio[6], sharedRatio);
  EXPECT_EQ(b.localFugacityRatio[1], sharedRatio);
  EXPECT_EQ(b.localCMatrix[0].z, 25.0);
  EXPECT_TRUE(driver.windowTravelTests[1].biasHeld);
  EXPECT_FALSE(driver.windowTravelTests[1].localReferencesAdjusted);
}

namespace
{
// Two windows share the links 5->6 and 6->7. The first one has passed, the second one has saved a comparison batch.
// Both lock the reference of 5->6, which is ten log units from balance.
std::unique_ptr<ParallelTMMC> makeStalledReference(Move::Types swap)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  auto driver = std::make_unique<ParallelTMMC>(makeSystem(swap), std::vector<double>{300.0}, p);
  driver->simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver->windowTravelTests.resize(2);
  driver->walkerJsons.resize(2);
  driver->systems[0].tmmc.maxMacrostate = 7;
  driver->systems[1].tmmc.minMacrostate = 5;
  for (auto& walker : driver->systems)
  {
    auto& m = walker.tmmc;
    m.initialize();
    std::ranges::fill(m.cmatrix, double3(1000, 1000, 1000));
    if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(1500, 0, 1500));
  }
  driver->updateSharedBias(100);
  for (std::size_t i = 0; i < 2; ++i)
  {
    auto& m = driver->systems[i].tmmc;
    auto& test = driver->windowTravelTests[i];
    const auto link = 5uz * m.lambdaBinCount() - m.minMacrostate * m.lambdaBinCount();
    // (the start of the refinement has cleared the global counts)
    std::ranges::fill(m.cmatrix, double3(1000, 1000, 1000));
    std::ranges::fill(m.localCMatrix, double3(1000, 1000, 1000));
    if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(3000, 0, 3000));
    test.maxUp.assign(m.cmatrix.size(), 1.0);
    test.maxDown.assign(m.cmatrix.size(), 1.0);
    test.squares.clear();
    m.localFugacityRatio[link + 1uz] = std::exp(10.0);
    // Two large contributions carry the reverse direction.
    m.localCMatrix[link + 1uz] = double3(2, 1998, 1000);
    test.localMaxUp.assign(m.cmatrix.size(), 1.0);
    test.localMaxDown.assign(m.cmatrix.size(), 1.0);
    test.localSquares.clear();
    test.localReferencesAdjusted = true;
    test.batchCycle = 5100;
  }
  driver->windowTravelTests[0].biasHeld = driver->windowTravelTests[0].passed = true;
  auto& waiting = driver->windowTravelTests[1];
  const auto links = driver->systems[1].tmmc.bias.size() - 1uz;
  waiting.batchCounts.assign(6uz * links, 100.0);
  waiting.batchTotals.assign(6uz * links, 0.0);
  waiting.batchDuration = 5000;
  waiting.batchMembers = {0, 100, 1, 100};
  return driver;
}
}  // namespace

// The support of a link can fall below its limit after the first batch, when a few large contributions arrive. A window
// that had passed and the saved batch locked the reference, and the refinement waited until the end of the run.
TEST(TMMC_HYBRID, a_stalled_link_gets_a_balanced_reference_although_its_windows_lock_it)
{
  for (const auto swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    SCOPED_TRACE(swap == Move::Types::SwapCBMC ? "integer" : "fractional");
    auto d = makeStalledReference(swap);
    auto& a = d->systems[0].tmmc;
    auto& b = d->systems[1].tmmc;
    const auto bins = a.lambdaBinCount();
    const bool integer = !a.lambdaChain();
    const auto bias = a.bias;
    d->updateSharedBias(45000);  // The batch is open for less than 40,000 cycles.
    ASSERT_NEAR(std::log(a.localFugacityRatio[5uz * bins + 1uz]), 10.0, 1.e-12);
    ASSERT_EQ(a.localCMatrix[1].x, 1000.0);

    d->updateSharedBias(45100);
    // The global counts of this link are balanced at a reference of one.
    EXPECT_NEAR(std::log(a.localFugacityRatio[5uz * bins + 1uz]), 0.0, 1.e-12);
    EXPECT_EQ(b.localFugacityRatio[1], a.localFugacityRatio[5uz * bins + 1uz]);
    EXPECT_EQ(a.localCMatrix[5uz * bins].z, 0.0);
    EXPECT_EQ(b.localCMatrix[1].x, 0.0);
    // The directions of an integer row share their trials, those of a fractional row do not.
    EXPECT_EQ(a.localCMatrix[1].x, integer ? 0.0 : 1000.0);
    EXPECT_EQ(b.localCMatrix[5].z, integer ? 0.0 : 1000.0);
    // The global counts, and the result of the window that has passed, remain.
    EXPECT_EQ(a.cmatrix[1].x, 1000.0);
    EXPECT_TRUE(d->windowTravelTests[0].passed && d->windowTravelTests[0].biasHeld);
    EXPECT_EQ(a.bias, bias);
    const auto& waiting = d->windowTravelTests[1];
    EXPECT_TRUE(waiting.refining && !waiting.biasHeld);
    EXPECT_TRUE(waiting.batchCounts.empty() && waiting.batchTotals.empty());
    EXPECT_EQ(waiting.refinementStart, 45100uz);
    for (const auto& json : d->walkerJsons) EXPECT_EQ(json["refinement"]["stalledReferenceCycle"], 45100);
    // Integer links that lost their counts with the stalled one keep a record. The stalled one does not.
    const auto& retained = d->retainedLinks.front();
    EXPECT_EQ(retained[5uz * bins].counts, PooledLink{});
    EXPECT_NEAR(retained[8uz * bins].counts.support(), integer ? 8.0 : 0.0, 1.e-10);

    ParallelTMMC restored(makeSystem(swap), {300.0}, {});
    roundTrip(*d, restored, "parallel_tmmc_stalled_reference");
    EXPECT_EQ(d->windowTravelTests, restored.windowTravelTests);
    // New counts at the new reference qualify the window.
    for (std::size_t cycle = 50100; cycle <= 60100 && !restored.windowTravelTests[1].biasHeld; cycle += 5000)
    {
      for (auto& walker : restored.systems)
      {
        auto& m = walker.tmmc;
        for (auto& row : m.cmatrix) row += double3(100, 100, 100);
        for (auto& row : m.localCMatrix) row += double3(100, 100, 100);
        for (auto& row : m.lambdaAttempts) row += double3(150, 0, 150);
      }
      restored.updateSharedBias(cycle);
    }
    EXPECT_TRUE(restored.windowTravelTests[1].biasHeld);
  }
}

TEST(TMMC_HYBRID, a_reference_stays_if_its_link_progresses_or_is_balanced_or_tested)
{
  enum class Case { Progress, Balanced, Tested, Few };
  for (const auto c : {Case::Progress, Case::Balanced, Case::Tested, Case::Few})
  {
    SCOPED_TRACE(static_cast<int>(c));
    auto d = makeStalledReference(Move::Types::SwapCBMC);
    for (auto& walker : d->systems)
    {
      auto& m = walker.tmmc;
      const auto j = 5uz - m.minMacrostate;
      // Twelve units of support in 45,000 cycles: another 40,000 cycles are enough.
      if (c == Case::Progress) m.localCMatrix[j + 1uz] = double3(6, 1994, 1000);
      if (c == Case::Balanced) m.localFugacityRatio[j + 1uz] = std::exp(1.5);
      if (c == Case::Few)
      {
        std::ranges::fill(m.localCMatrix, double3(100, 100, 100));
        m.localCMatrix[j + 1uz] = double3(1, 299, 100);
      }
    }
    if (c == Case::Tested) d->windowTravelTests[0].passed = false;
    const auto before = d->systems[1].tmmc.localFugacityRatio;
    const auto counts = d->systems[0].tmmc.localCMatrix;
    d->updateSharedBias(45100);
    EXPECT_EQ(d->systems[1].tmmc.localFugacityRatio, before);
    EXPECT_EQ(d->systems[0].tmmc.localCMatrix, counts);
    EXPECT_FALSE(d->walkerJsons[1]["refinement"].contains("stalledReferenceCycle"));
    if (c != Case::Tested) continue;
    d->windowTravelTests[0].passed = true;  // It ends, and then the reference moves.
    d->updateSharedBias(45200);
    EXPECT_NEAR(std::log(d->systems[1].tmmc.localFugacityRatio[1]), 0.0, 1.e-12);
  }
}

TEST(TMMC_HYBRID, uncovered_endpoints_receive_bounded_corrections_before_the_first_batch)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  p.numberOfEquilibrationCycles = 1000000;
  p.windowTestCycles = 10000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(100);
  std::ranges::fill(m.localCMatrix, double3(100, 100, 100));
  m.localCMatrix.front() = double3{};
  m.localCMatrix.back() = double3(1, 1, 0);
  driver.updateSharedBias(10000);
  EXPECT_EQ(driver.windowTravelTests[0].lastCoverageCorrection, 0uz);
  driver.updateSharedBias(10100);
  EXPECT_FALSE(driver.windowTravelTests[0].localReferencesAdjusted);
  EXPECT_NEAR(m.bias.front() - m.bias[1], 1.0, 1.e-12);
  EXPECT_NEAR(m.bias.back() - m.bias[m.bias.size() - 2uz], 1.0, 1.e-12);
  EXPECT_NEAR(m.bias[1] - m.bias[2], 0.0, 1.e-12);
  EXPECT_FALSE(driver.windowTravelTests[0].biasHeld);
  EXPECT_EQ(driver.walkerJsons.front()["refinement"]["lastCheck"]["result"], "insufficientSupport");
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_coverage_clock");
  EXPECT_EQ(restored.windowTravelTests[0].lastCoverageCorrection, 10100uz);
  auto& resumed = restored.systems.front().tmmc;
  restored.updateSharedBias(10200);
  EXPECT_NEAR(resumed.bias.front() - resumed.bias[1], 1.0, 1.e-12);
  restored.updateSharedBias(15100);
  EXPECT_NEAR(resumed.bias.front() - resumed.bias[1], 2.0, 1.e-12);
  std::ranges::fill(resumed.localCMatrix, double3(100, 100, 100));
  restored.updateSharedBias(20100);
  EXPECT_EQ(restored.windowTravelTests[0].lastCoverageCorrection, 15100uz);
  EXPECT_NEAR(resumed.bias.front() - resumed.bias[1], 0.0, 1.e-12);
  EXPECT_FALSE(restored.windowTravelTests[0].biasHeld);
  EXPECT_FALSE(restored.windowTravelTests[0].batchCounts.empty());
}

// A step with trials on both sides whose counts no longer move its slope keeps its walkers on one side: for CBMC of
// argon in FAU a slope of 13.9 log units stood on the step from 127 to 128 atoms, where the counts gave 2.3 with 1.5
// units of support, and a refinement waited 315,000 cycles for walkers that stayed above the step. Once the refinement
// has waited for longer than its longest batch, the side without a trial since the last snapshot is lifted, as for a
// step that was never covered.
TEST(TMMC_HYBRID, a_step_that_keeps_its_walkers_on_one_side_is_pushed_once_the_refinement_has_stalled)
{
  for (const double side : {1.0, -1.0})
  {
    SCOPED_TRACE(side);
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    p.windowTestCycles = 10000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.walkerJsons.resize(1);
    auto& m = driver.systems.front().tmmc;
    auto& test = driver.windowTravelTests.front();
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_TRUE(test.refining);
    // One unit of support on the step from 3 to 4 molecules, and a slope of ten log units that holds the walker
    // above the step (side 1) or below it (side -1).
    const auto j = 3uz;
    const auto kept = side > 0.0 ? j + 1uz : j;
    std::ranges::fill(m.localCMatrix, double3(100, 100, 100));
    m.localCMatrix[j].z = 1.0;
    for (std::size_t i = j + 1uz; i < m.bias.size(); ++i) m.bias[i] += side * 10.0;
    const auto slope = [&] { return m.bias[j + 1uz] - m.bias[j]; };
    const auto pushes = [&] { return test.lastCoverageCorrection; };
    driver.updateSharedBias(30100);
    EXPECT_NEAR(slope(), side * 10.0, 1.e-12);
    EXPECT_EQ(pushes(), 0uz);

    // The refinement has not yet waited for longer than its longest batch.
    m.localCMatrix[kept] += double3(0, 3000, 0);
    driver.updateSharedBias(39000);
    EXPECT_NEAR(slope(), side * 10.0, 1.e-12);
    EXPECT_EQ(pushes(), 0uz);

    // It has now: the side without a trial is lifted by the largest step against a slope that is adverse.
    m.localCMatrix[kept] += double3(0, 3000, 0);
    driver.updateSharedBias(44000);
    EXPECT_NEAR(slope(), side * 6.0, 1.e-12);
    EXPECT_EQ(pushes(), 44000uz);
    const auto& record = driver.walkerJsons.front()["refinement"]["lastCoverageCorrection"];
    EXPECT_EQ(record["link"], j);
    EXPECT_NEAR(record["logBiasShift"].get<double>(), -side * 4.0, 1.e-12);
    EXPECT_FALSE(test.biasHeld);

    // Trials on both sides: the walkers cross the step again, and it is left alone.
    m.localCMatrix[j] += double3(0, 3000, 0);
    m.localCMatrix[j + 1uz] += double3(0, 3000, 0);
    driver.updateSharedBias(49000);
    EXPECT_NEAR(slope(), side * 6.0, 1.e-12);
    EXPECT_EQ(pushes(), 44000uz);

    // With two units of support the counts move the slope themselves.
    m.localCMatrix[j].z = 3.0;
    m.localCMatrix[kept] += double3(0, 3000, 0);
    driver.updateSharedBias(54000);
    EXPECT_EQ(pushes(), 44000uz);
    EXPECT_FALSE(test.biasHeld);
  }
}

TEST(TMMC_HYBRID, global_refinement_recovers_when_an_overlap_stops_contributing)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 2;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  p.windowTestCycles = 10000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& a = driver.systems.front().tmmc;
  auto& b = driver.systems.back().tmmc;
  a.maxMacrostate = 7;
  b.minMacrostate = 5;
  for (auto& walker : driver.systems)
  {
    walker.tmmc.initialize();
    std::ranges::fill(walker.tmmc.cmatrix, double3(100, 100, 100));
  }
  driver.updateSharedBias(100);
  std::ranges::fill(a.cmatrix, double3(100, 100, 100));
  std::ranges::fill(b.cmatrix, double3(100, 100, 100));
  a.cmatrix.back() = double3{};
  driver.updateSharedBias(5100);
  auto& test = driver.windowTravelTests.front();
  ASSERT_FALSE(test.batchCounts.empty());
  driver.windowTravelTests.back().refining = false;
  b.cmatrix.back() = double3{};  // Keep the neighbour in exploration.
  driver.updateSharedBias(10100);
  EXPECT_TRUE(test.batchCounts.empty());
  EXPECT_EQ(test.lastCoverageCorrection, 0uz);
  driver.updateSharedBias(10200);
  EXPECT_EQ(test.lastCoverageCorrection, 10200uz);
  EXPECT_NEAR(a.bias[7] - a.bias[6], 1.0, 1.e-12);
  EXPECT_FALSE(test.biasHeld);
}

TEST(TMMC_HYBRID, inherited_overlap_preserves_later_interior_adjustment)
{
  for (bool joinAtAdjustment : {false, true})
  {
    SCOPED_TRACE(joinAtAdjustment);
    ParallelTMMCParameters p;
    p.numberOfWindows = 2;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    p.numberOfEquilibrationCycles = 1000000;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.walkerJsons.resize(2);
    auto& a = driver.systems.front().tmmc;
    auto& b = driver.systems.back().tmmc;
    a.maxMacrostate = 7;
    b.minMacrostate = 5;
    a.initialize();
    b.initialize();
    std::ranges::fill(a.cmatrix, double3(100, 100, 100));
    if (!joinAtAdjustment) std::ranges::fill(b.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_EQ(driver.windowTravelTests[1].refining, !joinAtAdjustment);
    std::ranges::fill(a.localCMatrix, double3(25, 75, 100));
    std::ranges::fill(b.cmatrix, double3(100, 100, 100));
    if (!joinAtAdjustment) b.localCMatrix.back() = double3(1, 1, 0);
    driver.updateSharedBias(5100);
    ASSERT_TRUE(driver.windowTravelTests[0].localReferencesAdjusted);
    ASSERT_TRUE(driver.windowTravelTests[1].refining);
    EXPECT_FALSE(driver.windowTravelTests[1].localReferencesAdjusted);
    EXPECT_EQ(driver.walkerJsons[1]["refinement"]["inheritedReferenceCycle"], 5100);
    EXPECT_EQ(b.localCMatrix.back().x, 0.0);
    const double shared = a.localFugacityRatio[6];
    EXPECT_NEAR(shared, 0.25, 1.e-12);
    EXPECT_EQ(b.localFugacityRatio[1], shared);

    ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    roundTrip(driver, restored, "parallel_tmmc_inherited_reference");
    auto& left = restored.systems.front().tmmc;
    auto& right = restored.systems.back().tmmc;
    std::ranges::fill(right.localCMatrix, double3(100, 75, 25));
    restored.updateSharedBias(10100);
    EXPECT_TRUE(restored.windowTravelTests[1].localReferencesAdjusted);
    EXPECT_EQ(restored.walkerJsons[1]["refinement"]["localReferenceAdjustmentCycle"], 10100);
    EXPECT_EQ(left.localFugacityRatio[6], shared);
    EXPECT_EQ(right.localFugacityRatio[1], shared);
    EXPECT_NEAR(right.localFugacityRatio[3], 4.0, 1.e-12);
    EXPECT_EQ(right.localCMatrix.back().x, 0.0);
    EXPECT_FALSE(restored.windowTravelTests[1].biasHeld);
  }
}

TEST(TMMC_HYBRID, coverage_progress_survives_restart_and_ignores_support_oscillations)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  p.windowTestCycles = 10000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(100);
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.cmatrix.back() = double3{};
  m.cmatrix[1].z = 4;
  driver.updateSharedBias(1100);
  m.cmatrix.back() = double3(1, 1, 0);
  driver.updateSharedBias(10100);
  const auto& test = driver.windowTravelTests.front();
  EXPECT_EQ(test.lastCoverageProgress, 10100uz);
  EXPECT_EQ(test.lastCoverageCorrection, 0uz);
  ParallelTMMC restored(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  roundTrip(driver, restored, "parallel_tmmc_coverage_progress");
  ASSERT_EQ(driver.windowTravelTests, restored.windowTravelTests);
  auto& rows = restored.systems.front().tmmc.cmatrix;
  auto& resumed = restored.windowTravelTests.front();
  // Trial totals here already exceed 64. Support is still improving.
  resumed.maxUp.assign(rows.size(), 1.0);
  resumed.maxDown.assign(rows.size(), 1.0);
  resumed.maxUp[1] = 0.5;
  restored.updateSharedBias(15100);
  EXPECT_EQ(resumed.lastCoverageProgress, 15100uz);
  // A larger observation drops support from eight to five. Recovering
  // to eight must not buy another wait, even with many more trials.
  rows[1].z = 5;
  resumed.maxUp[1] = 1.0;
  restored.updateSharedBias(20100);
  rows[1].z = 8;
  rows[2] += double3(100, 100, 100);
  restored.updateSharedBias(25000);
  EXPECT_EQ(resumed.lastCoverageProgress, 15100uz);
  EXPECT_EQ(resumed.lastCoverageCorrection, 0uz);
  restored.updateSharedBias(25100);
  EXPECT_EQ(resumed.lastCoverageCorrection, 25100uz);
  EXPECT_FALSE(restored.windowTravelTests.front().biasHeld);
}

TEST(TMMC_HYBRID, late_disagreement_keeps_another_full_comparison_within_budget)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 100000;
  p.windowTestCycles = 1000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto sample = [&](std::size_t cycle, double up)
  {
    for (auto& row : driver.systems.front().tmmc.cmatrix) row += double3(100, 200 - up, up);
    driver.updateSharedBias(cycle);
  };
  sample(75000, 100);
  sample(80000, 100);
  sample(85000, 120);
  sample(90000, 100);
  EXPECT_EQ(test.batchDuration, 5000uz);
  EXPECT_TRUE(driver.walkerJsons[0]["refinement"]["lastCheck"]["extensionSkippedAtLimit"].get<bool>());
  EXPECT_FALSE(test.biasHeld);
  sample(94999, 100);
  EXPECT_FALSE(test.biasHeld);
  sample(95000, 100);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_FALSE(test.passed);
}

TEST(TMMC_HYBRID, sparse_extreme_estimate_cannot_seed_a_bias_cliff)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.cmatrix[3] = double3(100, 197, 3);
  m.cmatrix[4] = double3(3.e-40, 200, 100);
  test.maxUp.assign(m.cmatrix.size(), 1.0);
  test.maxDown.assign(m.cmatrix.size(), 1.0);
  test.maxDown[4] = 1.e-40;
  driver.updateSharedBias(100);
  EXPECT_NEAR(m.bias[4] - m.bias[3], -1.0, 1.e-10);
  for (auto cycle = 200uz; cycle <= 5000uz; cycle += 100uz)
  {
    test.cycles = cycle;
    driver.updateSharedBias(cycle);
  }
  ASSERT_TRUE(test.refining);
  EXPECT_GE(m.bias[4] - m.bias[3], -16.0);
  EXPECT_GE(std::log(m.localFugacityRatio[4]), -16.0);
}

TEST(TMMC_HYBRID, blocked_lambda_link_recovers_independently_of_other_links_across_restart)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
  driver.updateSharedBias(100);
  ASSERT_TRUE(driver.windowTravelTests.front().refining);
  constexpr auto j = 12uz;
  std::fill(m.bias.begin() + j + 1uz, m.bias.end(), -88.75);
  m.localFugacityRatio[j + 1uz] = std::exp(-60.0);
  m.lambdaAttempts[j].z = 2000;
  m.localCMatrix[j].z = 1.e-22;
  driver.updateSharedBias(5100);
  EXPECT_NEAR(m.bias[j + 1uz] - m.bias[j], -84.75, 1.e-10);
  ParallelTMMC resumed(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  roundTrip(driver, resumed, "tmmc_one_sided_lambda");
  auto& r = resumed.systems.front().tmmc;
  auto& test = resumed.windowTravelTests.front();
  resumed.updateSharedBias(10100);
  EXPECT_NEAR(r.bias[j + 1uz] - r.bias[j], -84.75, 1.e-10);
  ASSERT_FALSE(test.coverageTrials.empty());
  ParallelTMMC waiting(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  roundTrip(resumed, waiting, "tmmc_partial_coverage");
  EXPECT_EQ(waiting.windowTravelTests, resumed.windowTravelTests);
  waiting.updateSharedBias(15100);
  const auto& bias = waiting.systems.front().tmmc.bias;
  EXPECT_NEAR(bias[j + 1uz] - bias[j], -84.75, 1.e-10);
  r.lambdaAttempts[j].z += 2000;
  r.lambdaAttempts[3].z = 10;  // Progress elsewhere must not restart this link's wait.
  resumed.updateSharedBias(15100);
  EXPECT_NEAR(r.bias[j + 1uz] - r.bias[j], -80.75, 1.e-10);
  r.lambdaAttempts[j + 1uz].x = 4000;
  r.localCMatrix[j].z = 1000 * std::exp(-60.0);
  test.localMaxUp[j] = std::exp(-60.0);
  r.localCMatrix[j + 1uz].x = 1000;
  r.localCMatrix[j].x = 50;
  r.localCMatrix[j + 1uz].z = 70;
  r.lambdaAttempts[j].x = r.lambdaAttempts[j + 1uz].z = 100;
  resumed.updateSharedBias(15200);
  EXPECT_NEAR(r.localFugacityRatio[j + 1uz], 1.0, 1.e-10);
  EXPECT_EQ(r.localCMatrix[j].z, 0.0);
  EXPECT_EQ(r.localCMatrix[j + 1uz].x, 0.0);
  EXPECT_EQ(r.localCMatrix[j].x, 50.0);
  EXPECT_EQ(r.localCMatrix[j + 1uz].z, 70.0);
  ASSERT_EQ(test.localAttemptStart.size(), r.lambdaAttempts.size());
  EXPECT_EQ(test.localAttemptStart[j].z, 4000);
  EXPECT_EQ(test.localAttemptStart[j].x, 0);
  EXPECT_EQ(test.localAttemptStart[j + 1uz].x, 4000);
  EXPECT_FALSE(test.localReferencesAdjusted);
  EXPECT_FALSE(test.biasHeld);
  roundTrip(resumed, driver, "tmmc_repaired_lambda");
  EXPECT_EQ(driver.windowTravelTests.front(), test);
}

TEST(TMMC_HYBRID, zero_crossing_extension_requires_consistent_supported_local_slopes)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC d(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.windowTravelTests.resize(1);
  d.walkerJsons.resize(1);
  auto& test = d.windowTravelTests.front();
  auto& m = d.systems.front().tmmc;
  m.minMacrostate = 16;
  m.initialize();
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(500, 0, 500));
  m.localCMatrix.assign(m.cmatrix.size(), double3(100, 200, 200));
  m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 2.0);
  test.refining = test.pooledBias = test.biasHeld = true;
  test.heldSamples = 10000;
  test.testCycles = 20000;
  test.cycles = test.testCycles - 1uz;
  // A small residual on every link accumulates into a real barrier.
  for (auto j = 0uz; j < m.bias.size(); ++j) m.bias[j] = 0.05 * static_cast<double>(j);
  d.updateSharedBias(100000);
  EXPECT_EQ(test.testCycles, 20000uz);
  std::ranges::fill(m.bias, -3.0);
  m.localCMatrix[3].z = 0;
  d.updateSharedBias(100001);
  EXPECT_EQ(test.testCycles, 20000uz);
  m.localCMatrix[3].z = 200;
  d.updateSharedBias(100002);
  EXPECT_EQ(test.testCycles, 80000uz);
  EXPECT_TRUE(test.biasHeld);
  EXPECT_EQ(test.heldSamples, 10000uz);
  EXPECT_EQ(m.bias.back(), -3.0);
  EXPECT_EQ(m.localCMatrix[3].z, 200);
  EXPECT_EQ(m.localFugacityRatio[4], 2.0);
  test.cycles = 79999;
  d.updateSharedBias(160002);
  EXPECT_EQ(test.testCycles, 80000uz);
  test.endCycle(false, d.requiredWindowCrossings, d.windowTestCycles);
  ASSERT_EQ(test.failedTests, 1uz);
  // Even with perfectly consistent slopes, the next test needs a crossing to earn more time.
  test.cycles = test.testCycles;
  test.startTest(d.windowTestCycles);
  ASSERT_TRUE(test.biasHeld);
  test.testCycles = 40000;
  test.cycles = 39999;
  d.updateSharedBias(210002);
  EXPECT_EQ(test.testCycles, 40000uz);
  EXPECT_EQ(d.walkerJsons[0]["crossingTestExtensions"].size(), 1uz);
}

// Every step of a walker during its test counts for the links that it passes, and for no others.
TEST(TMMC_HYBRID, a_test_counts_the_steps_across_each_link)
{
  WindowTravelTest test;
  test.step(0, 1, 4);
  EXPECT_TRUE(test.coverageTrials.empty());  // No test is running.
  test.startTest(10);
  test.step(2, 2, 4);
  test.step(1, 5, 4);  // Outside the window.
  EXPECT_TRUE(test.coverageTrials.empty());
  EXPECT_FALSE(test.connected(4, 0));
  test.step(0, 3, 4);
  test.step(3, 1, 4);
  EXPECT_EQ(test.coverageTrials, (std::vector<double>{1, 0, 1, 1, 1, 1, 0, 0}));
  test.step(3, 4, 4);
  test.step(4, 0, 4);
  EXPECT_TRUE(test.connected(4, 1));
  EXPECT_FALSE(test.connected(4, 2));
  EXPECT_FALSE(test.connected(5, 1));
  EXPECT_EQ(test.crossings, 0uz);
  for (std::size_t i = 0; i < 10uz; ++i) test.endCycle(false, 4, 10);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_FALSE(test.connected(4, 1));

  for (const auto swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    SCOPED_TRACE(swap == Move::Types::SwapCBMC ? "integer" : "fractional");
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = 1000000;
    p.automaticWindows = p.automaticEquilibration = true;
    ParallelTMMC d(makeSystem(swap), {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    d.numberOfStepsPerCycle = 1;
    auto& system = d.systems.front();
    auto& m = system.tmmc;
    m.initialize();
    auto state = [&]
    { return m.chainIndex(system.numberOfIntegerMoleculesPerComponent[0], system.components[0].lambdaGC.currentBin); };
    auto& walker = d.windowTravelTests.front();
    walker.refining = true;
    walker.startTest(100000);
    std::vector<double> expected(2uz * (m.bias.size() - 1uz));
    double total = 0.0;
    for (std::size_t cycle = 1; cycle <= 2000uz; ++cycle)
    {
      const auto from = state();
      d.performWalkerCycle(0, d.simulationStage, 0, cycle);
      const auto to = state();
      for (auto j = std::min(from, to); j < std::max(from, to); ++j, ++total)
        ++expected[2uz * j + (to > from ? 0uz : 1uz)];
    }
    ASSERT_GT(total, 20.0);
    EXPECT_EQ(walker.coverageTrials, expected);
  }
}

// A crossing of a dense window can take longer than a test. Steps in both directions on every link show that such a
// window is slow, not blocked. Its test goes on, also in a retry, while the bias agrees and crossings keep coming.
TEST(TMMC_HYBRID, a_slow_test_that_passed_every_link_goes_on)
{
  for (const auto swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    SCOPED_TRACE(swap == Move::Types::SwapCBMC ? "integer" : "fractional");
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = 1000000;
    p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
    const auto system = makeSystem(swap, 18);
    ParallelTMMC d(system, {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.windowTravelTests.resize(1);
    d.walkerJsons.resize(1);
    auto& test = d.windowTravelTests.front();
    auto& m = d.systems.front().tmmc;
    m.minMacrostate = 16;
    m.initialize();
    test.localMaxUp.assign(m.cmatrix.size(), 1.0);
    test.localMaxDown.assign(m.cmatrix.size(), 1.0);
    test.localSquares.assign(m.cmatrix.size(), double3(100, 0, 200));
    if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3(500, 0, 500));
    m.localCMatrix.assign(m.cmatrix.size(), double3(100, 200, 200));
    m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 2.0);
    test.failedTests = 2;
    test.refining = test.pooledBias = test.biasHeld = true;
    test.testCycles = 40000;
    test.cycles = test.testCycles - 1uz;
    const auto links = m.bias.size() - 1uz;
    test.coverageTrials.assign(2uz * links, 4.0);
    test.coverageTrials[3] = 3.0;
    d.updateSharedBias(100000);
    EXPECT_EQ(test.testCycles, 40000uz);
    test.step(2, 1, links);
    // More time does not help when the counts contradict the bias of the test.
    const auto bias = m.bias;
    for (auto j = 0uz; j < m.bias.size(); ++j) m.bias[j] = 3.0 * static_cast<double>(j);
    d.updateSharedBias(100001);
    EXPECT_EQ(test.testCycles, 40000uz);
    m.bias = bias;
    // The steps are part of a restart file.
    ParallelTMMC restored(system, {300.0}, p);
    roundTrip(d, restored, "tmmc_connected_test");
    EXPECT_EQ(restored.windowTravelTests, d.windowTravelTests);
    for (ParallelTMMC* driver : {&d, &restored})
    {
      driver->updateSharedBias(100002);
      const auto& t = driver->windowTravelTests.front();
      EXPECT_EQ(t.testCycles, 120000uz);
      EXPECT_TRUE(t.biasHeld);
      const auto& extension = driver->walkerJsons[0]["crossingTestExtensions"].back();
      EXPECT_EQ(extension.at("reason"), "everyLinkPassed");
      EXPECT_EQ(extension.at("to"), 120000);
    }
    test.cycles = 119999;
    d.updateSharedBias(180002);
    EXPECT_EQ(test.testCycles, 240000uz);
    // From here on every 24 units need a crossing.
    test.cycles = 239999;
    d.updateSharedBias(300002);
    EXPECT_EQ(test.testCycles, 240000uz);
    test.crossings = 1;
    d.updateSharedBias(300003);
    EXPECT_EQ(test.testCycles, 360000uz);
    test.cycles = 359999;
    d.updateSharedBias(420002);
    EXPECT_EQ(test.testCycles, 480000uz);
    test.cycles = 479999;
    d.updateSharedBias(540002);
    EXPECT_EQ(test.testCycles, 480000uz);
    EXPECT_EQ(d.walkerJsons[0]["crossingTestExtensions"].size(), 4uz);
  }
}

// The counts of a slow window are as good as those of any other. A failed test sets them aside only if some link was
// not passed in both directions. The steps of the helpers count too.
TEST(TMMC_HYBRID, a_failed_test_that_passed_every_link_keeps_its_counts)
{
  for (const bool connected : {true, false})
  {
    SCOPED_TRACE(connected);
    ParallelTMMCParameters p;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = p.localFugacityRefinement = true;
    p.numberOfWindows = p.numberOfThreads = 3;
    p.numberOfEquilibrationCycles = 1000000;
    p.requiredWindowCrossings = 4;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(3);
    driver.walkerJsons.resize(3);
    const std::array low{0uz, 6uz, 13uz}, high{8uz, 15uz, 20uz};
    for (std::size_t id = 0; id < 3uz; ++id)
    {
      auto& s = driver.systems[id].tmmc;
      s.minMacrostate = low[id];
      s.maxMacrostate = high[id];
      s.initialize();
      s.localCMatrix.assign(s.cmatrix.size(), double3(100, 200, 100));
      s.localFugacityRatio.assign(s.cmatrix.size() + 1uz, 2.0);
      driver.windowTravelTests[id].refining = true;
      if (id) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
    }
    auto& test = driver.windowTravelTests[0];
    auto& m = driver.systems[0].tmmc;
    const auto links = m.bias.size() - 1uz;
    test.startTest(10000);
    driver.scheduleEquilibrationHelpers(100);
    ASSERT_FALSE(driver.equilibrationHelpers.empty());
    // The walker stays in the lower half of the window and a helper in the upper half.
    auto& helper = driver.equilibrationHelpers.front();
    ASSERT_TRUE(helper.travel.biasHeld);
    for (std::size_t i = 0; i < 4uz; ++i)
    {
      test.step(0, 4, links);
      test.step(4, 0, links);
      helper.travel.step(4, links, links);
      if (connected || i) helper.travel.step(links, 4, links);
    }
    EXPECT_FALSE(test.connected(links, 4));
    driver.collectEquilibrationHelpers();
    EXPECT_EQ(test.connected(links, 4), connected);
    EXPECT_TRUE(helper.travel.coverageTrials.empty());
    const auto counts = m.localCMatrix;

    driver.numberOfStepsPerCycle = 0;
    test.testCycles = 80000;
    test.cycles = test.testCycles - 1uz;
    driver.performWalkerCycle(0, driver.simulationStage, 0, 90000);
    driver.collectEquilibrationHelpers();
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(test.failedTests, 1uz);
    EXPECT_TRUE(test.coverageTrials.empty());
    EXPECT_EQ(test.refining, connected);
    EXPECT_EQ(driver.walkerJsons[0]["failedCrossingTests"].back().at("everyLinkPassed"), connected);
    EXPECT_EQ(driver.walkerJsons[0].contains("biasRecoveries"), !connected);
    if (connected)
    {
      EXPECT_EQ(m.localCMatrix, counts);
      EXPECT_EQ(test.batchCycle, 90000uz);
      EXPECT_FALSE(test.recoveryLink.has_value());
    }
    else
      EXPECT_TRUE(m.localCMatrix.empty());
  }
}

TEST(TMMC_SHARED_BIAS, dense_growth_and_timeouts_can_reach_a_distant_donor)
{
  for (bool growth : {true, false})
  {
    SCOPED_TRACE(growth);
    ParallelTMMCParameters p;
    p.numberOfWindows = 4;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfEquilibrationCycles = 1000000;
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = growth ? 28uz : 32uz;
    ParallelTMMC d(system, {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.adaptiveCeiling = d.ceilingFinalized = true;
    d.ceilingFloor = 28;
    d.ceilingLimit = 32;
    d.windowTravelTests.resize(4);
    const std::array low{0uz, 2uz, 11uz, 20uz};
    const std::array high{4uz, 13uz, 22uz, d.maxMacrostate};
    for (auto id = 0uz; id < 4uz; ++id)
    {
      auto& walker = d.systems[id];
      auto configuration = makeSystem(Move::Types::SwapCBMC, high[id] - 1uz);
      configuration.tmmc = std::move(walker.tmmc);
      walker = std::move(configuration);
      auto& m = walker.tmmc;
      m.minMacrostate = low[id];
      m.maxMacrostate = high[id];
      m.initialize();
    }
    auto& history = d.outputJson["output"]["tmmc"]["windowRebalances"];
    if (growth)
    {
      for (auto i = 0uz; i < 2uz; ++i)
        history.push_back({{"rightWalker", 3}, {"reason", "crossingTimeout"}});
      d.resizeCeiling(32, 50000);
      EXPECT_EQ(history.size(), 5uz);
    }
    else
    {
      auto& donor = d.windowTravelTests.front();
      donor.passed = donor.biasHeld = true;
      donor.heldSamples = 64;
      auto& slow = d.windowTravelTests.back();
      slow.heldSamples = 144;
      slow.failedTests = 2;
      ASSERT_TRUE(d.rebalanceWindows(3, 50000));
      EXPECT_EQ(history.size(), 3uz);
    }
    ASSERT_EQ(d.maxMacrostate, 32uz);
    for (auto id = 0uz; id < 4uz; ++id)
    {
      const auto& m = d.systems[id].tmmc;
      EXPECT_LE(m.maxMacrostate - m.minMacrostate, 10uz);
      if (id) EXPECT_EQ(m.minMacrostate + 2uz, d.systems[id - 1uz].tmmc.maxMacrostate);
    }
  }
}

TEST(TMMC_SHARED_BIAS, dense_tail_redistributes_growth_or_first_zero_timeout_across_three_windows)
{
  for (bool growth : {true, false})
  {
    SCOPED_TRACE(growth);
    ParallelTMMCParameters p;
    p.numberOfWindows = 3;
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.requiredWindowCrossings = 4;
    p.numberOfEquilibrationCycles = 1000000;
    auto system = makeSystem(Move::Types::SwapCBMC);
    system.tmmc.maxMacrostate = growth ? 24 : 28;
    ParallelTMMC d(system, {300.0}, p);
    d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    d.adaptiveCeiling = d.ceilingFinalized = true;
    d.ceilingFloor = 24;
    d.ceilingLimit = 28;
    d.windowTravelTests.resize(3);
    const std::array low{0uz, 4uz, 13uz};
    const std::array high{6uz, 15uz, d.maxMacrostate};
    for (auto id = 0uz; id < 3uz; ++id)
    {
      auto& walker = d.systems[id];
      auto configuration = makeSystem(Move::Types::SwapCBMC, high[id] - 1uz);
      configuration.tmmc = std::move(walker.tmmc);
      walker = std::move(configuration);
      auto& m = walker.tmmc;
      m.minMacrostate = low[id];
      m.maxMacrostate = high[id];
      m.initialize();
      std::iota(m.bias.begin(), m.bias.end(), 100.0 * static_cast<double>(id));
      auto& test = d.windowTravelTests[id];
      test.biasHeld = test.passed = id != 2uz;
      const auto width = high[id] - low[id];
      test.heldSamples = width * width * (test.passed ? 4uz : 1uz);
    }
    if (growth)
      d.resizeCeiling(28, 50000);
    else
    {
      auto& slow = d.windowTravelTests.back();
      slow.failedTests = slow.crossings = 1;
      EXPECT_FALSE(d.rebalanceWindows(2, 50000));
      slow.crossings = 0;
      ASSERT_TRUE(d.rebalanceWindows(2, 50000));
    }
    EXPECT_EQ(d.maxMacrostate, 28uz);
    ASSERT_EQ(d.outputJson["output"]["tmmc"]["windowRebalances"].size(), 2uz);
    for (auto i = 0uz; i < 3uz; ++i)
    {
      const auto& m = d.systems[i].tmmc;
      EXPECT_LE(m.maxMacrostate - m.minMacrostate, 11uz);
      if (i) EXPECT_EQ(m.minMacrostate + 2uz, d.systems[i - 1uz].tmmc.maxMacrostate);
      EXPECT_FALSE(d.windowTravelTests[i].passed);
      EXPECT_LE(d.systems[i].numberOfIntegerMoleculesPerComponent.front(), m.maxMacrostate);
      for (auto n = m.minMacrostate; n < m.maxMacrostate; ++n)
      {
        const auto j = n - m.minMacrostate;
        EXPECT_DOUBLE_EQ(m.bias[j + 1uz] - m.bias[j], growth && n >= 24uz ? 0.0 : 1.0);
      }
    }
  }
}

TEST(TMMC_HYBRID, handoff_bounds_inherited_weak_lambda_slopes_but_keeps_reliable_slopes)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  p.automaticWindows = p.automaticEquilibration = p.localFugacityRefinement = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  constexpr auto j = 18uz;
  // The first link is below the ordinary update threshold. Its neighbour
  // would receive a damped update too small to remove the opposite cliff.
  m.bias[j + 1uz] = -267.981;
  m.cmatrix[j].z = 1.0;
  m.cmatrix[j + 1uz].z = 3.0;
  test.maxUp.assign(m.cmatrix.size(), 1.0);
  test.maxDown.assign(m.cmatrix.size(), 1.0);
  test.maxUp[j + 2uz] = std::exp(-20.0);
  m.cmatrix[j + 2uz].z = 100.0 * test.maxUp[j + 2uz];
  test.cycles = 5000;
  driver.updateSharedBias(5000);
  ASSERT_TRUE(test.refining);
  for (auto k = 0uz; k < m.bias.size() - 1uz; ++k)
  {
    const double slope = k == j ? -16.0 : k == j + 1uz ? 16.0 : k == j + 2uz ? 20.0 : 0.0;
    EXPECT_NEAR(m.bias[k + 1uz] - m.bias[k], slope, 1.e-10);
    EXPECT_NEAR(std::log(m.localFugacityRatio[k + 1uz]), slope, 1.e-10);
  }
}

TEST(TMMC_HYBRID, stale_visits_do_not_mask_a_fresh_one_sided_stall)
{
  for (bool reverse : {false, true})
  {
    SCOPED_TRACE(reverse);
    ParallelTMMCParameters p;
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = 1000000;
    p.windowTestCycles = 20000;
    p.automaticWindows = p.automaticEquilibration = true;
    ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    auto& m = driver.systems.front().tmmc;
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(100, 0, 100));
    std::ranges::fill(m.cmatrix, double3(100, 100, 100));
    driver.updateSharedBias(100);
    ASSERT_TRUE(driver.windowTravelTests.front().refining);
    constexpr auto j = 18uz;
    auto& busy = reverse ? m.lambdaAttempts[j + 1uz].x : m.lambdaAttempts[j].z;
    auto& scarce = reverse ? m.lambdaAttempts[j].z : m.lambdaAttempts[j + 1uz].x;
    const double sign = reverse ? -1.0 : 1.0;
    std::fill(m.bias.begin() + j + 1uz, m.bias.end(), -267.981 * sign);
    busy = 3000000;
    scarce = 15;
    auto check = [&](std::size_t cycle, double expected)
    {
      driver.updateSharedBias(cycle);
      EXPECT_NEAR(m.bias[j + 1uz] - m.bias[j], expected * sign, 1.e-9);
    };
    check(5100, -267.981);   // Fresh visits on both sides.
    busy += 1000;
    check(5200, -267.981);   // Too soon.
    check(10100, -263.981);  // Only the busy side has fresh trials.
    check(15100, -263.981);  // No new trials.
    busy += 1000;
    scarce += 1;
    check(20100, -263.981);  // Progress on the scarce side.
    busy += 1000;
    check(25100, -259.981);
    scarce = 32;             // Fractional denominators count twice each direction.
    check(30100, -259.981);
    busy += 1000;
    check(35100, -259.981);
  }
}

TEST(TMMC_LOCAL_FUGACITY, fixed_windows_count_directional_trials_during_equilibration)
{
  ParallelTMMCParameters p;
  p.numberOfWindows = 1;
  p.sharedBias = false;
  p.localFugacity = true;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, p);
  driver.runStage(ParallelTMMC::SimulationStage::Equilibration, 0);
  const auto& m = driver.systems.front().tmmc;
  ASSERT_TRUE(m.lambdaChain());
  ASSERT_FALSE(m.cmatrix.empty());
  EXPECT_EQ(m.lambdaAttempts.size(), m.cmatrix.size());
}

TEST(WHAM, derivative_follows_the_optimized_grid_without_a_transition_matrix)
{
  auto system = makeSystem(Move::Types::SwapCFCMC);
  ASSERT_FALSE(system.tmmc.doTMMC);
  auto& lambda = system.components.front().lambdaGC;
  lambda.computeDUdlambda = true;
  lambda.dUdlambdaGroupId = 1;
  lambda.setCurrentBin(12);
  system.tmmc.lambdaGrid.resize(21);
  for (std::size_t k = 0; k < 21; ++k) system.tmmc.lambdaGrid[k] = static_cast<double>(k) / 40.0;
  system.runningEnergies.dudlambdaVDW[0] = 3.0;
  const double expected = system.currentDUdlambda(0.3, 1);
  ASSERT_NE(expected, system.currentDUdlambda(lambda.lambdaValue(), 1));
  system.sampleProperties(0, 0, 1);
  EXPECT_DOUBLE_EQ(lambda.bookKeepingDUdlambda[0][12].first, expected);
}
