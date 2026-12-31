#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import averages;
import double3;
import json;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import parallel_tmmc;
import isotherm_bet;
import mc_moves_move_types;
import mc_moves_probabilities;

// Production freezes every window. The step at the end of equilibration remains available for diagnostics.

namespace
{

class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : original_(std::filesystem::current_path())
  {
    std::filesystem::create_directories(path);
    std::filesystem::current_path(path);
  }

  ~ScopedCurrentPath()
  {
    std::error_code ignored;
    const std::filesystem::path used = std::filesystem::current_path();
    std::filesystem::current_path(original_);
    std::filesystem::remove_all(used, ignored);
  }

 private:
  std::filesystem::path original_;
};

System makeSwappingSystem(std::size_t population = 0, bool fractional = false, std::size_t lambdaBins = 5)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(fractional ? Move::Types::SwapCBMC : Move::Types::Swap, 1.0);
  if (fractional) probabilities.setProbability(Move::Types::SwapCBCFCMC, 3.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, fractional ? lambdaBins : 21,
                          probabilities, std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e6, 1.0, {}, {methane}, {}, {population},
                5);
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = 8;
  // a schedule that a short test can complete
  system.tmmc.wangLandauCheckEvery = 200;
  system.tmmc.wangLandauFlatness = 0.3;
  return system;
}

ParallelTMMCParameters makeParameters()
{
  ParallelTMMCParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 5;
  parameters.numberOfEquilibrationCycles = 50;
  parameters.numberOfProductionCycles = 400;
  parameters.numberOfWindows = 2;
  parameters.numberOfBlocks = 2;
  parameters.tmmcUpdateEvery = 100;
  parameters.randomSeed = 29;
  return parameters;
}

std::filesystem::path scratchDirectory(std::string_view name)
{
  return std::filesystem::temp_directory_path() /
         std::format("raspa3_test_{}_{}", test_support::uniqueSuffix(), name);
}

std::vector<double> biasDifferences(const System& system)
{
  std::vector<double> differences;
  for (std::size_t i = 0; i + 1uz < system.tmmc.bias.size(); ++i)
  {
    differences.push_back(system.tmmc.bias[i + 1uz] - system.tmmc.bias[i]);
  }
  return differences;
}

std::string combinedOutput()
{
  std::ifstream file("output/output.parallel_tmmc.txt");
  return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

}  // namespace

TEST(TMMC_HYBRID, programmatic_default_respects_schedule_and_bias_overrides)
{
  auto p = makeParameters();
  auto check = [&](bool hybrid, bool shared)
  {
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    EXPECT_EQ(driver.hybridTM, hybrid);
    EXPECT_EQ(driver.sharedBias, shared);
  };
  check(false, false);
  p.automaticWindows = true;
  check(false, false);
  p.automaticWindows = false;
  p.automaticEquilibration = true;
  check(false, false);
  p.automaticWindows = true;
  check(true, true);
  p.sharedBias = false;
  check(false, false);
  p.hybridTM = true;
  EXPECT_THROW(check(true, false), std::runtime_error);
  p.sharedBias.reset();
  check(true, true);
  p.hybridTM = false;
  check(false, false);
  p.sharedBias = true;
  check(false, true);
}

TEST(PARALLEL_TMMC_SEEDS, consecutive_runs_do_not_share_walker_streams)
{
  auto parameters = makeParameters();
  parameters.numberOfWindows = 8;
  parameters.minimumWalkersPerWindow = 2;
  parameters.numberOfThreads = 16;
  parameters.randomSeed = 711001;
  ParallelTMMC first(makeSwappingSystem(), {300.0}, parameters);
  ASSERT_EQ(first.randoms.size(), 16uz);

  // The number of workers executing the same walkers must not affect their streams.
  parameters.numberOfThreads = 2;
  ParallelTMMC replay(makeSwappingSystem(), {300.0}, parameters);
  EXPECT_EQ(first.randoms, replay.randoms);

  std::set<std::size_t> seeds;
  for (const auto& rng : first.randoms) EXPECT_TRUE(seeds.insert(rng.seed).second);
  for (auto seed : {711002uz, 711001uz + (1uz << 32)})
  {
    parameters.randomSeed = seed;
    ParallelTMMC other(makeSwappingSystem(), {300.0}, parameters);
    for (const auto& rng : other.randoms) EXPECT_TRUE(seeds.insert(rng.seed).second);
  }
}

TEST(PARALLEL_TMMC_SEEDS, helpers_have_distinct_streams_across_runs_slots_and_reassignments)
{
  auto parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 3;
  parameters.numberOfThreads = 3;
  std::set<std::size_t> seeds;
  for (auto seed : {711101uz, 711102uz})
  {
    parameters.randomSeed = seed;
    ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
    for (const auto& rng : simulation.randoms) EXPECT_TRUE(seeds.insert(rng.seed).second);
    simulation.activeWalkers = {1, 0, 0};
    const std::array<double, 3> priority{1.0, 0.0, 0.0};
    for (auto cycle : {10000uz, 20000uz})
    {
      simulation.scheduleHelpers(cycle, true, priority);
      ASSERT_EQ(simulation.helpers.size(), 2uz);
      for (const auto& helper : simulation.helpers) EXPECT_TRUE(seeds.insert(helper.rng.seed).second);
      simulation.scheduleHelpers(cycle + 5000uz, false, priority);
      ASSERT_TRUE(simulation.helpers.empty());
    }
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, a_converged_bias_is_fixed_in_production)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_converged"));
  ParallelTMMCParameters parameters = makeParameters();
  parameters.numberOfEquilibrationCycles = 20000;
  parameters.wangLandauTarget = 1.0e-2;

  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.runStage(ParallelTMMC::SimulationStage::PreInitialization, 0uz);
  simulation.runStage(ParallelTMMC::SimulationStage::Initialization, parameters.numberOfInitializationCycles);
  simulation.runStage(ParallelTMMC::SimulationStage::Equilibration, parameters.numberOfEquilibrationCycles);

  std::vector<std::vector<double>> before;
  for (const System& walker : simulation.systems)
  {
    ASSERT_LE(walker.tmmc.wangLandauFactor, 1.0e-2);
    before.push_back(biasDifferences(walker));
  }

  simulation.runStage(ParallelTMMC::SimulationStage::Production, parameters.numberOfProductionCycles);
  EXPECT_TRUE(simulation.unconvergedWalkers().empty());
  for (std::size_t walkerId = 0; walkerId < simulation.systems.size(); ++walkerId)
  {
    EXPECT_TRUE(simulation.systems[walkerId].tmmc.wangLandauBiasIsFixed());
    const std::vector<double> after = biasDifferences(simulation.systems[walkerId]);
    ASSERT_EQ(after.size(), before[walkerId].size());
    for (std::size_t i = 0; i < after.size(); ++i) EXPECT_NEAR(after[i], before[walkerId][i], 1.0e-9);
  }

  simulation.output();
  EXPECT_FALSE(combinedOutput().contains("above the Wang-Landau target"));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, an_unconverged_bias_is_reported)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_unconverged"));
  ParallelTMMCParameters parameters = makeParameters();
  parameters.wangLandauTarget = 1.0e-6;

  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();

  EXPECT_EQ(simulation.unconvergedWalkers().size(), simulation.systems.size());
  for (const System& walker : simulation.systems) EXPECT_TRUE(walker.tmmc.wangLandauBiasIsFixed());
  for (const auto& status : simulation.outputJson["output"]["tmmc"]["wangLandau"])
  {
    EXPECT_TRUE(status.at("fixedInProduction").get<bool>());
    EXPECT_FALSE(status.at("targetMet").get<bool>());
  }
  EXPECT_TRUE(combinedOutput().contains("above the Wang-Landau target"));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, the_wang_landau_steps_are_restored_from_a_restart_file)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_extension_restart"));
  ParallelTMMCParameters parameters = makeParameters();
  ParallelTMMC original(makeSwappingSystem(), {300.0}, parameters);
  original.wangLandauTarget = 3.0e-5;
  original.equilibrationWangLandauSteps = {1.0e-5, 2.0e-3};

  {
    std::ofstream stream("state.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  ParallelTMMC restored(makeSwappingSystem(), {300.0}, parameters);
  {
    std::ifstream stream("state.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  EXPECT_DOUBLE_EQ(restored.wangLandauTarget, 3.0e-5);
  EXPECT_EQ(restored.equilibrationWangLandauSteps, original.equilibrationWangLandauSteps);
  EXPECT_EQ(restored.unconvergedWalkers(), std::vector<std::size_t>{1uz});
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, window_overlap_uses_independent_production_rows_at_each_temperature)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_overlap"));
  System system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 16;
  ParallelTMMC simulation(system, {300.0, 320.0}, makeParameters());
  simulation.setup();
  for (System& walker : simulation.systems)
  {
    auto& rows = walker.tmmc.cmatrix;
    // The snapshots differ from zero to check that pre-production counts are subtracted.
    simulation.productionStartCollectionMatrices.emplace_back(rows.size(), double3(2.0, 4.0, 2.0));
    std::ranges::fill(rows, double3(3.0, 12.0, 3.0));
  }
  auto& right = simulation.systems[1].tmmc;
  const std::size_t first = right.minMacrostate;
  ASSERT_GT(first, 0uz);
  ASSERT_GE(simulation.systems[0].tmmc.maxMacrostate, first + 3uz);
  // A missing reverse probability on the first shared link must not hide the next disagreement.
  // ln(2) is below the HybridTM window drift limit but above the production threshold of 0.5.
  right.cmatrix[1] = double3(2.0, 12.0, 4.0);
  simulation.performTransitionMatrixAnalysis();
  simulation.stream.flush();
  const auto& pairs = simulation.outputJson.at("output").at("tmmc").at("windowOverlap");
  ASSERT_EQ(pairs.size(), 2uz);
  EXPECT_EQ(pairs[0].at("temperature"), 300.0);
  EXPECT_EQ(pairs[0].at("disagreements"), 1);
  EXPECT_EQ(pairs[0].at("compared").get<std::size_t>() + 1uz, pairs[0].at("shared"));
  const auto& links = pairs[0].at("increments");
  EXPECT_TRUE(links[0].at("right").is_null());
  EXPECT_EQ(links[1].at("N"), first + 1uz);
  EXPECT_NEAR(links[1].at("left").get<double>(), 0.0, 1e-12);
  EXPECT_NEAR(links[1].at("right").get<double>(), std::log(2.0), 1e-12);
  EXPECT_EQ(pairs[1].at("temperature"), 320.0);
  EXPECT_EQ(pairs[1].at("compared"), pairs[1].at("shared"));
  EXPECT_EQ(pairs[1].at("disagreements"), 0);
  // The table only counts the disagreement. The support of ln Pi warns about it at pressures where it matters.
  const auto text = combinedOutput();
  EXPECT_TRUE(text.contains(std::format("1 of {} shared increments differ by more than 0.5.",
                                        pairs[0].at("compared").get<std::size_t>())));
  EXPECT_TRUE(text.contains(std::format("without effect:   N = {}:", first + 1uz)));
  EXPECT_FALSE(text.contains("WARNING: poorly converged"));
  EXPECT_FALSE(text.contains("WARNING: window overlap"));
  EXPECT_TRUE(text.contains("WARNING: incomplete window overlap"));
  simulation.reweightingPressureRange = {1.0e3, 1.0e8};
  simulation.performTransitionMatrixAnalysis();
  simulation.stream.flush();
  EXPECT_TRUE(combinedOutput().contains(
      std::format("WARNING: poorly converged increments out of N = {}:", first + 1uz)));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, overlap_requires_every_lambda_link_in_both_windows)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_overlap_lambda"));
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, makeParameters());
  simulation.setup();
  for (System& walker : simulation.systems)
  {
    walker.tmmc.numberOfLambdaBins = 3;
    walker.tmmc.initialize();
    auto& rows = walker.tmmc.cmatrix;
    simulation.productionStartCollectionMatrices.push_back(rows);
    std::ranges::fill(rows, double3(1.0, 8.0, 1.0));
  }
  auto& rows = simulation.systems[1].tmmc.cmatrix;
  rows[1] = double3(1.0, 5.0, 4.0);
  rows[4] = double3(1.0, 9.0, 0.0);
  simulation.performTransitionMatrixAnalysis();
  const auto& pair = simulation.outputJson.at("output").at("tmmc").at("windowOverlap").at(0);
  EXPECT_EQ(pair.at("disagreements"), 1);
  EXPECT_NEAR(pair.at("increments")[0].at("right").get<double>(), std::log(4.0), 1e-12);
  EXPECT_TRUE(pair.at("increments")[1].at("right").is_null());
}

// Two of the five blocks did not see a transition between one and two molecules. By themselves they have no complete
// ln Pi, but with any one block left out the others do: the error is the jackknife one, over all five.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, the_errors_are_jackknife_estimates)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_jackknife"));
  System system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 2;
  ParallelTMMCParameters parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.numberOfBlocks = 5;
  ParallelTMMC simulation(system, {300.0}, parameters);
  simulation.setup();

  // per block the rows N = 0, 1, 2: the probabilities to remove, to stay and to insert
  const std::vector<double> up{10.0, 14.0, 0.0, 12.0, 0.0};
  const std::vector<double> down{20.0, 24.0, 0.0, 16.0, 0.0};
  std::vector<double3> total(3, double3(0.0, 0.0, 0.0));
  simulation.productionStartCollectionMatrices.assign(1, total);
  simulation.blockCollectionMatrices.assign(1, {});
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    total[0] += double3(0.0, 50.0, 50.0);
    total[1] += double3(30.0, 70.0 - up[block], up[block]);
    total[2] += double3(down[block], 100.0 - down[block], 0.0);
    simulation.blockCollectionMatrices[0].push_back(total);
  }
  simulation.systems[0].tmmc.cmatrix = total;
  simulation.performTransitionMatrixAnalysis();

  const double sumUp = std::accumulate(up.begin(), up.end(), 0.0);
  const double sumDown = std::accumulate(down.begin(), down.end(), 0.0);
  std::vector<double> leaveOneOut;
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    leaveOneOut.push_back(std::log((sumUp - up[block]) / (sumDown - down[block])));
  }
  const double expected = jackknifeErrorEstimate(leaveOneOut, std::log(sumUp / sumDown), 5uz);
  ASSERT_GT(expected, 0.0);

  std::ifstream file("tmmc/lnpi_300.parallel_tmmc.txt");
  std::vector<std::array<double, 6>> rows;
  for (std::string line; std::getline(file, line);)
  {
    if (line.empty() || line.front() == '#') continue;
    std::istringstream stream(line);
    std::array<double, 6> row{};
    for (double& value : row) stream >> value;
    rows.push_back(row);
  }
  ASSERT_EQ(rows.size(), 3uz);
  EXPECT_NEAR(rows[2][1] - rows[1][1], std::log(sumUp / sumDown), 1.0e-8);
  EXPECT_NEAR(rows[0][4], 0.0, 1.0e-8);  // the first increment is the same in every block
  EXPECT_NEAR(rows[1][4], expected, 1.0e-4 * expected);
  EXPECT_EQ(rows[0][5], 5.0);
  EXPECT_EQ(rows[1][5], 3.0);  // measured in three blocks, and still reported as poor
  simulation.stream.flush();
  EXPECT_TRUE(combinedOutput().contains("not measured in"));
}

// The walker has to arrive at the other end: hanging around at one end, or turning back halfway, is no crossing. A
// window that fails goes on with Wang-Landau for as long as the test took, and is tested again for twice as long.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, a_window_is_tested_with_its_bias_held)
{
  WindowTravelTest test;
  test.visit(0, 0, 8);
  test.endCycle(false, 2, 3);
  EXPECT_FALSE(test.biasHeld);
  test.endCycle(true, 2, 3);
  ASSERT_TRUE(test.biasHeld);
  EXPECT_EQ(test.testCycles, 3uz);

  for (const std::size_t N : {4uz, 8uz, 7uz, 8uz, 3uz, 8uz, 1uz, 0uz, 1uz, 0uz, 5uz}) test.visit(N, 0, 8);
  EXPECT_EQ(test.crossings, 1uz);
  for (std::size_t i = 0; i < 3uz; ++i) test.endCycle(true, 2, 3);
  EXPECT_FALSE(test.passed);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_EQ(test.failedTests, 1uz);

  for (std::size_t i = 0; i < 2uz; ++i) test.endCycle(true, 2, 3);
  EXPECT_FALSE(test.biasHeld);
  test.endCycle(true, 2, 3);
  ASSERT_TRUE(test.biasHeld);
  EXPECT_EQ(test.testCycles, 6uz);
  EXPECT_EQ(test.crossings, 0uz);
  for (const std::size_t N : {0uz, 8uz, 0uz}) test.visit(N, 0, 8);
  test.endCycle(true, 2, 3);
  EXPECT_TRUE(test.passed);
  EXPECT_TRUE(test.biasHeld);
}

TEST(TMMC_SHARED_BIAS, cooperative_parents_become_distinct_tested_production_windows)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_production"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.minimumWalkersPerWindow = 2;
  p.numberOfWindows = 2;
  p.numberOfThreads = 2;
  p.numberOfEquilibrationCycles = 40000;
  p.rescaleWangLandauEvery = 100;
  p.windowTestCycles = 500;
  p.wangLandauTarget = 0.01;
  p.swapEvery = 100;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  ASSERT_EQ(driver.systems.size(), 4uz);
  for (const auto& system : driver.systems)
  {
    EXPECT_EQ(system.tmmc.minMacrostate, 0uz);
    EXPECT_EQ(system.tmmc.maxMacrostate, 8uz);
  }
  driver.run();
  EXPECT_TRUE(driver.equilibrationHasConverged());
  EXPECT_EQ(driver.minimumWalkersPerWindow, 1uz);
  EXPECT_EQ(driver.numberOfWindows, 4uz);
  EXPECT_TRUE(driver.helpers.empty());
  const auto& stats = driver.outputJson.at("output").at("tmmc");
  EXPECT_EQ(stats.at("productionWindows").size(), 4uz);
  EXPECT_EQ(stats.at("windowSplits").size(), 3uz);
  EXPECT_FALSE(stats.at("sharedBiasUpdates").empty());
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
  {
    const auto& m = driver.systems[id].tmmc;
    EXPECT_TRUE(m.wangLandauBiasIsFixed());
    EXPECT_TRUE(driver.windowTravelTests[id].passed);
    EXPECT_EQ(m.numberOfSteps, 8uz * p.numberOfProductionCycles);
    if (id > 0uz)
    {
      const auto& previous = driver.systems[id - 1uz].tmmc;
      EXPECT_LT(previous.minMacrostate, m.minMacrostate);
      EXPECT_LT(previous.maxMacrostate, m.maxMacrostate);
      EXPECT_EQ(m.minMacrostate + 2uz, previous.maxMacrostate);
    }
  }
}

TEST(TMMC_SHARED_BIAS, retains_both_ceiling_lanes_until_the_last_tail_check)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_ceiling"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfWindows = 2;
  p.minimumWalkersPerWindow = 1;
  p.numberOfEquilibrationCycles = 40000;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.adaptiveCeiling = true;
  driver.nitrogenBETFillingCeiling.emplace().meanOccupancy = 5.0;
  driver.windowTravelTests.resize(2);
  driver.systems[1].numberOfIntegerMoleculesPerComponent[0] = 6;
  driver.refineWindows(20000);
  EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 8uz);
  EXPECT_EQ(driver.systems[1].tmmc.minMacrostate, 0uz);
  driver.refineWindows(30000);
  EXPECT_LT(driver.systems[0].tmmc.maxMacrostate, 8uz);
  EXPECT_GT(driver.systems[1].tmmc.minMacrostate, 0uz);
}

TEST(TMMC_SHARED_BIAS, stable_ceiling_releases_tail_early_and_children_inherit_the_annealed_bias)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_inherited_bias"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfEquilibrationCycles = 40000;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.adaptiveCeiling = driver.ceilingFinalized = true;
  driver.nitrogenBETFillingCeiling.emplace().meanOccupancy = 5.0;
  driver.windowTravelTests.resize(2);
  driver.systems[1].numberOfIntegerMoleculesPerComponent[0] = 6;
  for (auto& s : driver.systems)
  {
    s.tmmc.wangLandauFactor = 0.00005;
    std::iota(s.tmmc.bias.begin(), s.tmmc.bias.end(), 0.0);
    std::ranges::fill(s.tmmc.wangLandauHistogram, 50.0);
    std::ranges::fill(s.tmmc.cmatrix, double3(50, 0, 50));
  }
  driver.refineWindows(10000);
  ASSERT_LT(driver.systems[0].tmmc.maxMacrostate, 8uz);
  ASSERT_GT(driver.systems[1].tmmc.minMacrostate, 0uz);
  for (auto& s : driver.systems)
  {
    const auto& m = s.tmmc;
    EXPECT_DOUBLE_EQ(m.wangLandauFactor, 0.00005);
    EXPECT_DOUBLE_EQ(m.bias.front(), static_cast<double>(m.minMacrostate));
    EXPECT_DOUBLE_EQ(m.bias.back(), static_cast<double>(m.maxMacrostate));
    EXPECT_EQ(m.wangLandauHistogram, std::vector<double>(m.bias.size(), 0.0));
    EXPECT_EQ(m.cmatrix, std::vector<double3>(m.bias.size(), double3{}));
  }
}

TEST(TMMC_SHARED_BIAS, pooled_pass_freezes_the_tested_bias_without_claiming_the_wang_landau_target)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_pooled_production"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 40000;
  p.rescaleWangLandauEvery = 1000;
  p.wangLandauTarget = 1.0e-6;
  auto system = makeSwappingSystem();
  system.tmmc.wangLandauFactorFloor = 0.0002;
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.run();
  ASSERT_TRUE(driver.equilibrationHasConverged());
  EXPECT_TRUE(driver.systems.front().tmmc.wangLandauBiasIsFixed());
  EXPECT_TRUE(driver.unconvergedWalkers().empty());
  const auto& stats = driver.outputJson.at("output").at("tmmc");
  EXPECT_EQ(stats.at("windowTravel")[0].at("qualification"), "pooled");
  EXPECT_FALSE(stats.at("wangLandau")[0].at("targetMet").get<bool>());
  EXPECT_TRUE(stats.at("wangLandau")[0].at("passedWithPooledBias").get<bool>());
  EXPECT_EQ(combinedOutput().find("missed the Wang-Landau target"), std::string::npos);
}

TEST(TMMC_SHARED_BIAS, no_production_with_an_untested_final_bias)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_untested"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.sharedBias = true;
  p.hybridTM = false;
  p.numberOfEquilibrationCycles = 500;
  p.rescaleWangLandauEvery = 25;
  p.requiredWindowCrossings = 1000000;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  EXPECT_THROW(driver.run(), std::runtime_error);
  EXPECT_FALSE(driver.untravelledWalkers().empty());
  EXPECT_TRUE(driver.productionTravel.empty());
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, an_automatic_equilibration_waits_for_the_crossings)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_crossings"));
  ParallelTMMCParameters parameters = makeParameters();
  parameters.automaticEquilibration = true;
  parameters.numberOfEquilibrationCycles = 200000;
  parameters.rescaleWangLandauEvery = 50;
  parameters.windowTestCycles = 500;
  parameters.wangLandauTarget = 1.0e-2;

  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();
  EXPECT_LT(simulation.numberOfEquilibrationCycles, 200000uz);
  ASSERT_EQ(simulation.windowTravelTests.size(), simulation.systems.size());
  for (const WindowTravelTest& test : simulation.windowTravelTests)
  {
    EXPECT_TRUE(test.passed);
    EXPECT_GE(test.crossings, 4uz);
  }
  EXPECT_TRUE(simulation.untravelledWalkers().empty());
  EXPECT_TRUE(combinedOutput().contains("crossed from end to end"));
}

// The bias can meet the target while the crossings are missing: the equilibration then runs to its limit, and says so.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, missing_crossings_are_reported)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_no_crossings"));
  ParallelTMMCParameters parameters = makeParameters();
  parameters.automaticEquilibration = true;
  parameters.numberOfEquilibrationCycles = 3000;
  parameters.rescaleWangLandauEvery = 50;
  parameters.windowTestCycles = 100;
  parameters.wangLandauTarget = 1.0;
  parameters.requiredWindowCrossings = 100000000;

  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();
  EXPECT_EQ(simulation.numberOfEquilibrationCycles, 3000uz);
  EXPECT_TRUE(simulation.unconvergedWalkers().empty());
  EXPECT_EQ(simulation.untravelledWalkers().size(), simulation.systems.size());
  EXPECT_FALSE(simulation.outputJson["output"]["tmmc"]["windowTravel"][0].at("passed").get<bool>());
  const auto& failures = simulation.outputJson["output"]["tmmc"]["windowTravel"][0].at("failedCrossingTests");
  ASSERT_FALSE(failures.empty());
  EXPECT_EQ(failures.size(), simulation.windowTravelTests[0].failedTests);
  EXPECT_EQ(failures.front().at("testCycles"), parameters.windowTestCycles);
  EXPECT_TRUE(combinedOutput().contains("WARNING: 2 of 2 windows were not crossed"));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, the_window_tests_are_restored_from_a_restart_file)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_test_restart"));
  ParallelTMMC original(makeSwappingSystem(), {300.0}, makeParameters());
  original.windowTravelTests = {{true, false, WindowTravelTest::End::Upper, 3, 17, 40, 2}, {true, true}};
  {
    std::ofstream stream("state.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  ParallelTMMC restored(makeSwappingSystem(), {300.0}, makeParameters());
  {
    std::ifstream stream("state.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  EXPECT_EQ(restored.windowTravelTests, original.windowTravelTests);
  EXPECT_EQ(restored.untravelledWalkers(), std::vector<std::size_t>{0uz});
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, fractional_crossings_need_the_decoupled_endpoint)
{
  WindowTravelTest test;
  test.biasHeld = true;
  test.visit(8, 0, 8, 0);
  test.visit(0, 0, 8, 9);
  EXPECT_EQ(test.crossings, 0uz);
  test.visit(0, 0, 8, 0);
  EXPECT_EQ(test.crossings, 1uz);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, independent_replicas_split_in_place_and_keep_bias_differences)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_subdivision"));
  auto parameters = makeParameters();
  parameters.automaticWindows = true;
  parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.minimumWalkersPerWindow = 2;
  ParallelTMMC simulation(makeSwappingSystem(), {300.0, 320.0}, parameters);
  simulation.setup();
  ASSERT_EQ(simulation.systems.size(), 8uz);
  simulation.windowTravelTests.resize(8);
  for (std::size_t id = 0; id < 8; ++id)
  {
    auto& system = simulation.systems[id];
    EXPECT_EQ(system.tmmc.minMacrostate, 0uz);
    EXPECT_EQ(system.tmmc.maxMacrostate, 8uz);
    std::iota(system.tmmc.bias.begin(), system.tmmc.bias.end(), 0.0);
    if (id == 2 || id == 3) system.numberOfIntegerMoleculesPerComponent[0] = 6;
  }
  simulation.windowTravelTests[0].failedTests = 2;
  simulation.refineWindows(10);
  EXPECT_EQ(simulation.systems[0].tmmc.maxMacrostate, 5uz);
  EXPECT_EQ(simulation.systems[1].tmmc.maxMacrostate, 5uz);
  EXPECT_EQ(simulation.systems[2].tmmc.minMacrostate, 3uz);
  EXPECT_EQ(simulation.systems[3].tmmc.minMacrostate, 3uz);
  EXPECT_DOUBLE_EQ(simulation.systems[3].tmmc.bias.front(), 3.0);
  EXPECT_EQ(simulation.systems[4].tmmc.maxMacrostate, 8uz);
  EXPECT_EQ(simulation.windowTravelTests[0].failedTests, 0uz);
  EXPECT_NE(simulation.randoms[0].seed, simulation.randoms[1].seed);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, directional_trials_are_pooled_before_normalizing_each_block)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_directions"));
  auto parameters = makeParameters();
  parameters.numberOfWindows = 1;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 1;
  ParallelTMMC simulation(system, {300.0}, parameters);
  auto& m = simulation.systems[0].tmmc;
  m.numberOfLambdaBins = 2;
  m.initialize();
  simulation.productionStartCollectionMatrices = {m.cmatrix};
  m.lambdaAttempts.resize(m.cmatrix.size());

  // A hard rejection carries no direction in the matrix. The trial counts
  // distinguish it from a rejection in the opposite direction.
  auto attempt = [&](std::size_t n, std::size_t bin, bool up, double p)
  {
    m.recordLambdaAttempt(n, bin, up);
    m.updateMatrix(up ? double3(0, 1 - p, p) : double3(p, 1 - p, 0), n, bin);
  };
  for (std::size_t block = 0; block < 2; ++block)
  {
    attempt(0, 0, false, 0);
    attempt(0, 0, true, 1);
    if (block == 0) attempt(0, 0, true, 0);
    attempt(0, 1, false, 1);
    attempt(0, 1, true, 0.25);
    attempt(0, 1, true, 0.25);
    attempt(1, 0, false, 0.5);
    simulation.blockCollectionMatrices[0].push_back(simulation.productionCollectionMatrix(0));
  }
  EXPECT_NEAR(simulation.pooledLogPi(0, 0, false)[1], std::log(0.25), 1e-12);
  EXPECT_NEAR(simulation.pooledLogPi(0, 0, true)[1], std::log(0.5), 1e-12);
  EXPECT_NEAR(simulation.pooledLogPi(0, std::nullopt, false)[1], std::log(1.0 / 3.0), 1e-12);

  m.lambdaAttempts[2].x = 0;
  auto pi = simulation.pooledLogPi(0, std::nullopt, false, true);
  EXPECT_FALSE(pi[0] > -1e299 && pi[1] > -1e299);
  const auto& gaps = simulation.outputJson["output"]["tmmc"]["missingLinks"][0];
  ASSERT_EQ(gaps.size(), 1uz);
  EXPECT_EQ(gaps[0].at("N"), 0);
  EXPECT_EQ(gaps[0].at("lambdaBin"), 1);
  EXPECT_EQ(gaps[0].at("missingReverse"), true);
  EXPECT_EQ(gaps[0].at("missingForward"), false);
  m.clearStatisticsKeepBias();
  EXPECT_EQ(m.lambdaAttempts, std::vector<double3>(3));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, direct_cbmc_bridges_only_missing_fractional_paths)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_direct"));
  auto parameters = makeParameters();
  parameters.numberOfWindows = 1;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 2;
  ParallelTMMC simulation(system, {300.0}, parameters);
  auto& m = simulation.systems[0].tmmc;
  m.numberOfLambdaBins = 2;
  m.initialize();
  simulation.productionStartCollectionMatrices = {m.cmatrix};
  std::ranges::fill(m.cmatrix, double3(1, 1, 1));
  m.cmatrix[3] = double3(0, 0, 0);
  m.directCBMC.assign(3, double3(1, 1, 2));
  m.currentLambdaBin = 1;
  m.recordDirectCBMC(double3(0, 0, 1), 0);
  EXPECT_EQ(m.directCBMC[0].z, 2.0);
  const auto pi = simulation.pooledLogPi(0, std::nullopt, false, true);
  ASSERT_EQ(pi.size(), 3uz);
  EXPECT_NEAR(pi[1], 0.0, 1e-12);
  EXPECT_NEAR(pi[2], std::log(2.0), 1e-12);
  EXPECT_EQ(simulation.outputJson["output"]["tmmc"]["pathways"][0]["disagreements"], 1);
  EXPECT_TRUE(simulation.outputJson["output"]["tmmc"]["pathways"][0]["significantDisagreements"].empty());
  std::ranges::fill(m.cmatrix, double3(1000, 1000, 1000));
  std::ranges::fill(m.directCBMC, double3(1000, 1000, 2000));
  std::vector<std::size_t> significant;
  (void) simulation.pooledLogPi(0, std::nullopt, false, false, &significant);
  EXPECT_EQ(significant, (std::vector<std::size_t>{0, 1}));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, automatic_production_freezes_bias_and_obeys_the_limit)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_production_limit"));
  auto parameters = makeParameters();
  parameters.numberOfBlocks = 5;
  parameters.automaticProduction = true;
  parameters.requiredWindowCrossings = 10000000;
  parameters.minimumWalkersPerWindow = 2;
  parameters.swapEvery = 10;
  parameters.automaticWindows = true;
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();
  EXPECT_FALSE(simulation.productionConverged);
  EXPECT_EQ(simulation.numberOfProductionCycles, 400uz);
  EXPECT_GT(simulation.exchangeAttempts, 0uz);
  ASSERT_EQ(simulation.productionTravel.size(), 4uz);
  for (std::size_t i = 0; i < 4; ++i)
  {
    EXPECT_TRUE(simulation.systems[i].tmmc.wangLandauBiasIsFixed());
    EXPECT_EQ(simulation.stepsPerWalker[i], 400uz * 8uz);
    EXPECT_EQ(simulation.blockCollectionMatrices[i].size(), 5uz);
  }
  EXPECT_TRUE(combinedOutput().contains("automatic production reached"));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, incomplete_chain_suppresses_loadings)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_incomplete"));
  auto parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.numberOfProductionCycles = 1;
  parameters.reweightingNumberOfPressures = 3;
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();
  ASSERT_EQ(simulation.reweightedIsotherms.size(), 1uz);
  ASSERT_EQ(simulation.reweightedIsotherms.front().equilibrium.size(), 3uz);
  for (const auto& point : simulation.reweightedIsotherms.front().equilibrium) EXPECT_FALSE(point.valid);
  const auto& support = simulation.outputJson["output"]["tmmc"]["isothermSupport"][0];
  EXPECT_EQ(support["connected"], false);
  EXPECT_EQ(support["errorsAvailable"], false);
  std::ifstream file("tmmc/equilibrium_isotherm_300.parallel_tmmc.txt");
  std::string line;
  std::size_t rows = 0uz;
  while (std::getline(file, line))
  {
    if (line.empty() || line.front() == '#') continue;
    EXPECT_TRUE(line.contains("nan nan"));
    ++rows;
  }
  EXPECT_EQ(rows, 3uz);
}

TEST(PARALLEL_TMMC_BET, analytical_gradient_matches_fixed_window_refits_at_both_loading_scales)
{
  const BETProbeProperties probe{16.2, 57.7, 101325.0};
  std::vector<double> pi(21uz, std::log(80.0));
  pi.front() = 0.0;
  std::vector<double> shifts;
  for (int j = 1; j <= 30; ++j) shifts.push_back(std::log(0.01 * j));
  auto points = [&](const std::vector<double>& weights, double cells)
  {
    std::vector<SimulatedIsothermPoint> result;
    for (double delta : shifts)
    {
      double sum = 0.0, moment = 0.0;
      for (std::size_t n = 0; n < weights.size(); ++n)
      {
        const double w = std::exp(weights[n] + static_cast<double>(n) * delta);
        sum += w;
        moment += static_cast<double>(n) * w;
      }
      result.push_back({probe.saturationPressure * std::exp(delta), moment / sum / cells});
    }
    return result;
  };
  auto fit = [&](const std::vector<double>& weights, double cells)
  { return fitNitrogenBETFixedWindow(points(weights, cells), 1000.0, 1000.0, 0.035, 0.245, probe); };
  const auto gradient = tmmcBETLogAreaGradient(pi, 0, points(pi, 1.0), shifts, probe.saturationPressure, fit(pi, 1.0));
  const auto replicated =
      tmmcBETLogAreaGradient(pi, 0, points(pi, 8.0), shifts, probe.saturationPressure, fit(pi, 8.0));
  ASSERT_EQ(gradient.size(), pi.size() - 1uz);
  ASSERT_GT(std::abs(gradient[1]), 0.01);
  constexpr double step = 1.0e-5;
  for (std::size_t i = 0; i < gradient.size(); ++i)
  {
    auto shifted = pi;
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] += step;
    const auto plus = fit(shifted, 8.0);
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] -= 2.0 * step;
    const auto minus = fit(shifted, 8.0);
    EXPECT_NEAR(gradient[i], replicated[i], 1.0e-12);
    EXPECT_NEAR(gradient[i], std::log(plus.gravimetricArea / minus.gravimetricArea) / (2.0 * step), 1.0e-8);
  }
}

// An area that is read at the monolayer point follows the loadings at three pressures, and the point moves with them.
// The derivatives contain that: they are those of the area of an isotherm whose point is found again.
TEST(PARALLEL_TMMC_BET, analytical_gradient_matches_refits_at_the_monolayer_point)
{
  const BETProbeProperties probe{16.2, 57.7, 101325.0};
  // Two kinds of sites, so that the isotherm is no BET isotherm: ln Pi of a BET isotherm with C = 80 and a term
  // that fills the first loadings sooner.
  std::vector<double> pi(21uz, std::log(80.0));
  pi.front() = 0.0;
  for (std::size_t n = 1; n < pi.size(); ++n) pi[n] += 0.4 * std::exp(-0.3 * static_cast<double>(n));
  std::vector<double> shifts;
  for (int j = 1; j <= 30; ++j) shifts.push_back(std::log(0.01 * j));
  auto points = [&](const std::vector<double>& weights, double cells)
  {
    std::vector<SimulatedIsothermPoint> result;
    for (double delta : shifts)
    {
      double sum = 0.0, moment = 0.0;
      for (std::size_t n = 0; n < weights.size(); ++n)
      {
        const double w = std::exp(weights[n] + static_cast<double>(n) * delta);
        sum += w;
        moment += static_cast<double>(n) * w;
      }
      result.push_back({probe.saturationPressure * std::exp(delta), moment / sum / cells});
    }
    return result;
  };
  const auto full = fitNitrogenBET(points(pi, 8.0), 1000.0, 1000.0, probe);
  ASSERT_TRUE(full.monolayerPoint);
  ASSERT_EQ(full.betStatus(), "Valid");
  // (between two of the pressures, so that the point can move)
  const double position = full.monolayerPoint->relativePressure / 0.01;
  ASSERT_GT(std::abs(position - std::round(position)), 0.05);
  auto fit = [&](const std::vector<double>& weights, double cells)
  { return refitNitrogenBET(points(weights, cells), 1000.0, 1000.0, full, probe); };
  EXPECT_DOUBLE_EQ(fit(pi, 8.0).gravimetricArea, full.gravimetricArea);

  const auto gradient = tmmcBETLogAreaGradient(pi, 0, points(pi, 1.0), shifts, probe.saturationPressure, full);
  const auto replicated = tmmcBETLogAreaGradient(pi, 0, points(pi, 8.0), shifts, probe.saturationPressure, full);
  ASSERT_EQ(gradient.size(), pi.size() - 1uz);
  ASSERT_GT(std::abs(gradient[1]), 0.01);
  // (the point moves with a loading by many times the change of that loading, which makes the area bend: the
  // difference quotient is good to 1e-6 at best)
  constexpr double step = 3.0e-6;
  double moving = 0.0;
  for (std::size_t i = 0; i < gradient.size(); ++i)
  {
    auto shifted = pi;
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] += step;
    const auto plus = fit(shifted, 8.0);
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] -= 2.0 * step;
    const auto minus = fit(shifted, 8.0);
    ASSERT_TRUE(plus.monolayerPoint && minus.monolayerPoint);
    moving = std::max(moving, std::abs(plus.monolayerPoint->relativePressure - minus.monolayerPoint->relativePressure));
    EXPECT_NEAR(gradient[i], replicated[i], 1.0e-10);
    EXPECT_NEAR(gradient[i], std::log(plus.gravimetricArea / minus.gravimetricArea) / (2.0 * step), 1.0e-6);
  }
  EXPECT_GT(moving, 1.0e-9);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, automatic_production_extends_only_failing_walkers_until_all_pass)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_selective"));
  auto parameters = makeParameters();
  parameters.automaticProduction = true;
  parameters.automaticWindows = true;
  parameters.numberOfBlocks = 5;
  parameters.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.productionTravel.resize(2);
  for (std::size_t id = 0; id < 2; ++id)
  {
    auto& rows = simulation.systems[id].tmmc.cmatrix;
    simulation.productionStartCollectionMatrices.push_back(rows);
    for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
    {
      for (auto& row : rows) row += double3(1, 1, 1);
      simulation.blockCollectionMatrices[id].push_back(rows);
    }
  }
  simulation.productionTravel[0].crossings = parameters.requiredWindowCrossings;
  EXPECT_FALSE(simulation.checkProduction(10000));
  EXPECT_EQ(simulation.activeWalkers, (std::vector<std::size_t>{0, 1}));
  auto& rows = simulation.systems[1].tmmc.cmatrix;
  for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
  {
    for (auto& row : rows) row += double3(1, 1, 1);
    simulation.blockCollectionMatrices[1].push_back(rows);
  }
  simulation.productionTravel[1].crossings = parameters.requiredWindowCrossings;
  EXPECT_TRUE(simulation.checkProduction(20000));
  EXPECT_EQ(simulation.productionBlock(0, 2).front().x, 1.0);
  EXPECT_EQ(simulation.productionBlock(1, 2).front().x, 2.0);
  simulation.reweightingPressureRange = {1e6, 2e6};
  EXPECT_FALSE(simulation.checkProduction(30000));
  EXPECT_EQ(simulation.activeWalkers, (std::vector<std::size_t>{1, 1}));
  EXPECT_FALSE(simulation.productionRangeInsufficient);
  EXPECT_FALSE(simulation.checkProduction(40000));
  EXPECT_FALSE(simulation.checkProduction(50000));
  EXPECT_TRUE(simulation.productionRangeInsufficient);
}

// Equilibration accepts a range that misses less than 1e-4 of the loading, whatever the probability of its last
// loading. Production has to accept the same range, or it would run to its limit, and has to refuse one that misses
// more. A fixed range is judged in the same way.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, production_uses_the_boundary_limit_of_equilibration)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_boundary_limit"));
  auto parameters = makeParameters();
  parameters.automaticProduction = parameters.automaticWindows = true;
  parameters.numberOfBlocks = 5;
  parameters.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.productionTravel.resize(2);
  for (std::size_t id = 0; id < 2; ++id)
  {
    simulation.productionTravel[id].crossings = parameters.requiredWindowCrossings;
    auto& rows = simulation.systems[id].tmmc.cmatrix;
    simulation.productionStartCollectionMatrices.push_back(rows);
    for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
    {
      for (auto& row : rows) row += double3(1, 1, 1);
      simulation.blockCollectionMatrices[id].push_back(rows);
    }
  }
  auto missing = [&](std::size_t cycles)
  {
    simulation.checkProduction(cycles);
    const auto& check = simulation.outputJson["output"]["tmmc"]["productionChecks"][0];
    EXPECT_EQ(check.at("missingLoadingLimit"), 1.e-4);
    return check.at("maxMissingLoading").get<double>();
  };
  // Raise the pressure until the range misses a part of the loading just below the limit.
  double pressure = 100.0;
  std::size_t cycles = 10000;
  auto raise = [&](double target)
  {
    while (missing(cycles) < target && pressure < 1.e8)
    {
      pressure *= 1.02;
      cycles += 1000;
      simulation.reweightingPressureRange = {10.0, pressure};
    }
    return missing(cycles += 1000);
  };
  const double below = raise(5.e-5);
  ASSERT_GT(below, 5.e-5);
  ASSERT_LT(below, 1.e-4);
  EXPECT_TRUE(simulation.checkProduction(cycles += 1000));
  simulation.adaptiveCeiling = simulation.ceilingFinalized = true;
  EXPECT_TRUE(simulation.checkProduction(cycles += 1000));
  simulation.adaptiveCeiling = simulation.ceilingFinalized = false;

  const double above = raise(1.1e-4);
  ASSERT_GT(above, 1.e-4);
  EXPECT_FALSE(simulation.checkProduction(cycles += 1000));
  simulation.adaptiveCeiling = simulation.ceilingFinalized = true;
  EXPECT_FALSE(simulation.checkProduction(cycles += 1000));
}

// Production finishes on a range of which the missing loading exceeds the limit by less than its own error: more
// samples cannot make the range larger. The report of the isotherm has to judge the range in the same way. It compared
// without the error, and warned to increase the upper bound for a run that had just converged: CBMC of argon in FAU
// with 131 atoms, where the estimate was 0.015 +/- 0.084 % against the limit of 0.01 %.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, the_report_judges_the_range_as_production_does)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_report_range"));
  auto parameters = makeParameters();
  parameters.automaticProduction = parameters.automaticWindows = true;
  parameters.numberOfBlocks = 5;
  parameters.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.productionTravel.resize(2);
  for (std::size_t id = 0; id < 2; ++id)
  {
    simulation.productionTravel[id].crossings = parameters.requiredWindowCrossings;
    auto& m = simulation.systems[id].tmmc;
    simulation.productionStartCollectionMatrices.push_back(m.cmatrix);
    for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
    {
      for (auto& row : m.cmatrix) row += double3(100, 800, 100);
      // One block has most of the insertions into the last loading, so that the tail beyond it is poorly known.
      if (id == 1 && b == 2) m.cmatrix[m.maxMacrostate - 1uz - m.minMacrostate] += double3(0, 0, 100);
      simulation.blockCollectionMatrices[id].push_back(m.cmatrix);
    }
  }
  const double limit = 1.e-4;
  std::size_t cycles = 10000;
  struct Check
  {
    bool converged;
    double missing, error;
  };
  auto production = [&](double pressure)
  {
    simulation.reweightingPressureRange = {10.0, pressure};
    const bool converged = simulation.checkProduction(cycles += 1000);
    const auto& check = simulation.outputJson["output"]["tmmc"]["productionChecks"][0];
    EXPECT_EQ(check.at("missingLoadingLimit"), limit);
    return Check{converged, check.at("maxMissingLoading").get<double>(), check.at("missingLoadingError").get<double>()};
  };
  auto report = [&]
  {
    simulation.performTransitionMatrixAnalysis();
    simulation.stream.flush();
    const auto text = combinedOutput();
    return std::pair{simulation.outputJson["output"]["tmmc"]["isothermSupport"][0],
                     text.substr(text.rfind("Collection-matrix support"))};
  };

  // Raise the pressure until the estimate exceeds the limit, by less than its error.
  double pressure = 100.0;
  auto check = production(pressure);
  while (check.missing <= limit && pressure < 1.e8) check = production(pressure *= 1.02);
  ASSERT_GT(check.missing, limit);
  ASSERT_LT(check.missing - check.error, limit);
  EXPECT_TRUE(check.converged);
  {
    const auto [support, text] = report();
    EXPECT_NEAR(support.at("maxMissingLoading").get<double>(), check.missing, 1.e-12);
    EXPECT_NEAR(support.at("missingLoadingError").get<double>(), check.error, 1.e-12);
    EXPECT_FALSE(support.contains("ceilingPressuresPa")) << support.dump();
    EXPECT_FALSE(text.contains("Increase the upper bound")) << text;
  }

  // Raise it further, until the error no longer explains the excess.
  while (check.missing - check.error <= limit && pressure < 1.e8) check = production(pressure *= 1.02);
  ASSERT_GT(check.missing - check.error, limit);
  EXPECT_FALSE(check.converged);
  {
    const auto [support, text] = report();
    ASSERT_TRUE(support.contains("ceilingPressuresPa")) << support.dump();
    // (the pressures are listed from the lowest: the last one is the highest pressure of the isotherm)
    EXPECT_NEAR(support.at("ceilingPressuresPa").back().get<double>(), pressure, 1.e-9 * pressure);
    EXPECT_TRUE(text.contains(std::format("WARNING: the loadings above N = {} would change the loading by more than "
                                          "0.01 % at {} pressures, by {:.2g} +/- {:.2g} % at most. Increase the upper "
                                          "bound.",
                                          simulation.maxMacrostate, support.at("ceilingPressuresPa").size(),
                                          100.0 * check.missing, 100.0 * check.error)))
        << text;
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, loading_error_resumes_low_window_despite_unrelated_crossing_failure)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_loading_error"));
  auto parameters = makeParameters();
  parameters.automaticProduction = parameters.automaticWindows = true;
  parameters.numberOfWindows = 3;
  parameters.numberOfBlocks = 5;
  parameters.reweightingPressureRange = {10.0, 100.0};
  for (bool fractional : {false, true})
  {
    SCOPED_TRACE(fractional);
    ParallelTMMC simulation(makeSwappingSystem(0, fractional), {300.0, 310.0}, parameters);
    simulation.setup();
    simulation.productionTravel.resize(simulation.systems.size());
    for (std::size_t id = 0; id < simulation.systems.size(); ++id)
    {
      simulation.productionTravel[id].crossings = parameters.requiredWindowCrossings;
      auto& rows = simulation.systems[id].tmmc.cmatrix;
      simulation.productionStartCollectionMatrices.push_back(rows);
      for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
      {
        for (auto& row : rows) row += double3(10, 10, 10);
        // Only the 0 -> 1 increment fluctuates. Its uncertainty is below the
        // individual increment threshold but dominates the dilute loading.
        const double change = static_cast<double>(b) - 2.0;
        if (id == 0) rows.front() += double3(0, -change, change);
        simulation.blockCollectionMatrices[id].push_back(simulation.productionCollectionMatrix(id));
      }
    }
    simulation.productionTravel[2].crossings = 0;
    EXPECT_FALSE(simulation.checkProduction(10000));
    EXPECT_EQ(simulation.activeWalkers, (std::vector<std::size_t>{1, 0, 1, 0, 0, 0}));
    const auto& check = simulation.outputJson["output"]["tmmc"]["productionChecks"][0];
    EXPECT_GT(check.at("maxRelativeLoadingError").get<double>(), parameters.targetRelativeLoadingError.value_or(0.01));
    EXPECT_EQ(check.at("loadingErrorIncrements"), (std::vector<std::size_t>{0}));
    EXPECT_EQ(check.at("dominantLoadingIncrement").at("N"), 0);
    EXPECT_NEAR(check.at("maxRelativeLoadingErrorPressurePa").get<double>(), 10.0, 1e-8);

    simulation.productionTravel[2].crossings = parameters.requiredWindowCrossings;
    EXPECT_FALSE(simulation.checkProduction(20000));
    EXPECT_EQ(simulation.activeWalkers, (std::vector<std::size_t>{1, 0, 0, 0, 0, 0}));

    // Drop the first forward link in one block only. The middle window
    // should stay parked while the two local failures are addressed.
    simulation.blockCollectionMatrices[0].front().front().z = 0.0;
    simulation.productionTravel[2].crossings = 0;
    EXPECT_FALSE(simulation.checkProduction(30000));
    EXPECT_TRUE(check.at("connected").get<bool>());
    EXPECT_FALSE(check.at("allBlocksConnected").get<bool>());
    const auto& history = simulation.outputJson["output"]["tmmc"]["productionCheckHistory"][0];
    ASSERT_EQ(history.size(), 3uz);
    EXPECT_EQ(history[0].at("cycles"), 10000);
    EXPECT_EQ(history[2], check);
    EXPECT_EQ(simulation.activeWalkers, (std::vector<std::size_t>{1, 0, 1, 0, 0, 0}));
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, a_jackknife_gap_targets_only_windows_containing_the_missing_increment)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_jackknife_gap"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticProduction = true;
  p.numberOfWindows = 3;
  p.numberOfBlocks = 5;
  p.reweightingPressureRange = {10.0, 100.0};
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 30;
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.setup();
  driver.productionTravel.resize(3);
  for (std::size_t id = 0; id < 3; ++id)
  {
    driver.productionTravel[id].crossings = p.requiredWindowCrossings;
    auto& rows = driver.systems[id].tmmc.cmatrix;
    driver.productionStartCollectionMatrices.push_back(rows);
    for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
    {
      for (auto& row : rows) row += double3(10, 10, 10);
      driver.blockCollectionMatrices[id].push_back(rows);
    }
  }
  // Only the last block contains the forward weight at N=2. Integration
  // keeps the long segment above the gap and would hide its actual location.
  for (std::size_t b = 0; b + 1 < p.numberOfBlocks; ++b) driver.blockCollectionMatrices[0][b][2].z = 0.0;
  std::vector<double> priority(3);
  EXPECT_FALSE(driver.checkProduction(10000, priority));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  EXPECT_EQ(check.at("connected"), false);
  EXPECT_EQ(check.at("unsupportedIncrements"), std::vector<std::size_t>{2});
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{1, 0, 0}));
  EXPECT_EQ(priority, (std::vector<double>{1, 0, 0}));
  driver.scheduleHelpers(10000, true, priority);
  ASSERT_EQ(driver.helpers.size(), 2uz);
  for (const auto& helper : driver.helpers) EXPECT_EQ(helper.target, 0uz);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, scout_tail_checks_drift_fluctuations_peak_and_packing)
{
  NitrogenBETFillingCeiling ceiling;
  ceiling.maxMacrostate = 169;
  ceiling.gurvichCap = 450;
  ceiling.peakOccupancy = 95;
  EXPECT_FALSE(ceiling.applyStableTMMCTail({78.7, 79.1, 79.7, 80.4}, {}));
  EXPECT_FALSE(ceiling.applyStableTMMCTail({90, 94, 94, 90}, {}));
  // A dense start of argon in MFI: every step is below 1%, but the loading still falls.
  EXPECT_FALSE(ceiling.applyStableTMMCTail({194.4, 192.9, 191.4, 189.8}, {}));
  EXPECT_FALSE(ceiling.applyStableTMMCTail({0, 0, 0, 0}, {}));
  EXPECT_EQ(ceiling.maxMacrostate, 169uz);
  EXPECT_FALSE(ceiling.converged);

  const std::array<double, 4> means{92.6, 91.6, 92.1, 91.5};
  std::array<double, 4> moments;
  std::ranges::transform(means, moments.begin(), [](double m) { return m * m + 1.0; });
  ASSERT_TRUE(ceiling.applyStableTMMCTail(means, moments));
  EXPECT_TRUE(ceiling.converged);
  EXPECT_EQ(ceiling.maxMacrostate, 108uz);
  EXPECT_GT(ceiling.standardDeviation, 1.0);
  // LAU's fractional scout peaked at 85. Stopping at 95 would exceed
  // the 1e-4 boundary probability in all three reference distributions.
  ceiling.peakOccupancy = 85;
  const std::array<double, 4> fractional{83.4, 83.7, 83.6, 83.7};
  std::ranges::transform(fractional, moments.begin(), [](double m) { return m * m + 0.25; });
  ASSERT_TRUE(ceiling.applyStableTMMCTail(fractional, moments));
  EXPECT_EQ(ceiling.maxMacrostate, 98uz);
  // The noise of a nearly empty box is no drift.
  NitrogenBETFillingCeiling dilute;
  dilute.gurvichCap = 450;
  EXPECT_TRUE(dilute.applyStableTMMCTail({0.081, 0.084, 0.079, 0.083}, {0.09, 0.09, 0.09, 0.09}));
  ceiling.peakOccupancy = 110;
  ASSERT_TRUE(ceiling.applyStableTMMCTail({100, 100, 100, 100}, {10025, 10025, 10025, 10025}));
  EXPECT_EQ(ceiling.maxMacrostate, 125uz);
  ceiling.gurvichCap = 120;
  ASSERT_TRUE(ceiling.applyStableTMMCTail({100, 100, 100, 100}, {10025, 10025, 10025, 10025}));
  EXPECT_EQ(ceiling.maxMacrostate, 120uz);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, slow_dense_links_receive_a_narrower_window)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_dense_split"));
  auto parameters = makeParameters();
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.numberOfEquilibrationCycles = 10000;
  for (bool fractional : {false, true})
  {
    auto system = makeSwappingSystem(0, fractional);
    system.tmmc.maxMacrostate = 20;
    ParallelTMMC simulation(system, {300.0}, parameters);
    simulation.setup();
    simulation.windowTravelTests.resize(2);
    simulation.windowTravelTests[0].failedTests = 1;
    for (auto& walker : simulation.systems)
    {
      auto& m = walker.tmmc;
      std::ranges::fill(m.cmatrix, double3(500, 0, 500));
      for (std::size_t n = 15; n < 20; ++n)
        m.cmatrix[m.chainIndex(n, m.lastLambdaBin())] = double3(500, 500, 0);
    }
    simulation.systems[1].numberOfIntegerMoleculesPerComponent[0] = 18;
    simulation.refineWindows(100);
    const auto& lower = simulation.systems[0].tmmc;
    const auto& upper = simulation.systems[1].tmmc;
    EXPECT_EQ(lower.maxMacrostate, 16uz);
    EXPECT_EQ(upper.minMacrostate, 14uz);
    EXPECT_EQ(upper.maxMacrostate, 20uz);
    EXPECT_EQ(upper.cmatrix.size(), 6uz * upper.lambdaBinCount() + 1uz);
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, fractional_split_moves_the_cut_to_keep_coupled_walkers_below_the_wall)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_fractional_cut"));
  auto parameters = makeParameters();
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.numberOfEquilibrationCycles = 4000;
  ParallelTMMC simulation(makeSwappingSystem(0, true), {300.0}, parameters);
  simulation.setup();
  simulation.windowTravelTests.resize(2);
  for (auto& walker : simulation.systems)
  {
    walker.numberOfIntegerMoleculesPerComponent[0] = 6;
    walker.components[0].lambdaGC.currentBin = 2;
    walker.tmmc.numberOfSteps = 1000uz * simulation.numberOfStepsPerCycle;
  }
  simulation.refineWindows(999);
  EXPECT_EQ(simulation.systems[0].tmmc.maxMacrostate, 8uz);
  simulation.refineWindows(1000);
  EXPECT_EQ(simulation.systems[0].tmmc.maxMacrostate, 7uz);
  EXPECT_EQ(simulation.systems[1].tmmc.minMacrostate, 5uz);
  EXPECT_EQ(simulation.outputJson["output"]["tmmc"]["windowSplits"][0]["preferredCut"], 4uz);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, failed_travel_corrects_only_the_tested_bias_before_retrying)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_recovery"));
  auto parameters = makeParameters();
  parameters.automaticEquilibration = true;
  parameters.requiredWindowCrossings = 1000;
  parameters.windowTestCycles = 2;
  for (bool fractional : {false, true})
  {
    ParallelTMMC simulation(makeSwappingSystem(0, fractional), {300.0}, parameters);
    simulation.setup();
    simulation.windowTravelTests.resize(2);
    auto& test = simulation.windowTravelTests[0];
    auto& m = simulation.systems[0].tmmc;
    m.wangLandauFactor = parameters.wangLandauTarget / 4.0;
    std::ranges::fill(m.wangLandauHistogram, 1000.0);
    const auto stage = ParallelTMMC::SimulationStage::Equilibration;
    simulation.performWalkerCycle(0, stage, 0, 1);
    ASSERT_TRUE(test.biasHeld);
    EXPECT_EQ(std::accumulate(m.wangLandauHistogram.begin(), m.wangLandauHistogram.end(), 0.0), 0.0);
    const auto before = m.bias;
    simulation.performWalkerCycle(0, stage, 0, 2);
    EXPECT_EQ(before, m.bias);
    ++simulation.numberOfStepsPerCycle;
    simulation.performWalkerCycle(0, stage, 0, 3);
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(test.failedTests, 1uz);
    EXPECT_GT(m.wangLandauFactor, parameters.wangLandauTarget);
    EXPECT_NE(before, m.bias);
    for (std::size_t i = 0; i < before.size(); ++i)
      EXPECT_LE(std::abs(m.bias[i] - before[i]), std::log(2.0) + 1e-12);
    EXPECT_EQ(simulation.walkerJsons[0]["biasRecoveries"].size(), 1uz);
    EXPECT_FALSE(simulation.walkerJsons[1].contains("biasRecoveries"));
    simulation.performWalkerCycle(0, stage, 0, 4);
    EXPECT_FALSE(test.biasHeld);
    m.wangLandauFactor = parameters.wangLandauTarget;
    simulation.performWalkerCycle(0, stage, 0, 5);
    EXPECT_TRUE(test.biasHeld);
    EXPECT_EQ(test.testCycles, 4uz);
    EXPECT_EQ(test.crossings, 0uz);
    // At the stage limit there is no chance to test a new bias.
    const auto lastBias = m.bias;
    for (std::size_t cycle = 47; cycle <= 50; ++cycle)
      simulation.performWalkerCycle(0, stage, 0, cycle);
    EXPECT_EQ(test.failedTests, 2uz);
    EXPECT_EQ(lastBias, m.bias);
    EXPECT_EQ(simulation.walkerJsons[0]["biasRecoveries"].size(), 1uz);
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, slow_children_split_again_with_fixed_replica_budget)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_recursive"));
  auto parameters = makeParameters();
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.numberOfWindows = 4;
  parameters.minimumWalkersPerWindow = 2;
  parameters.numberOfEquilibrationCycles = 5000;
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.windowTravelTests.resize(8);
  // Reverse the loads to force redistribution between children at both levels.
  for (std::size_t id = 0; id < 8; ++id)
  {
    auto& system = simulation.systems[id];
    auto matrix = system.tmmc;
    system = makeSwappingSystem(8uz - id);
    system.tmmc = std::move(matrix);
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 8uz - id);
    std::iota(system.tmmc.bias.begin(), system.tmmc.bias.end(), 0.0);
  }
  simulation.windowTravelTests[0].failedTests = 2;
  simulation.refineWindows(100);
  ASSERT_EQ(simulation.systems[0].tmmc.maxMacrostate, 5uz);
  ASSERT_EQ(simulation.systems[4].tmmc.minMacrostate, 3uz);
  simulation.windowTravelTests[4].failedTests = 2;
  simulation.refineWindows(200);
  EXPECT_EQ(simulation.systems[0].tmmc.maxMacrostate, 5uz);
  EXPECT_EQ(simulation.systems[3].tmmc.minMacrostate, 0uz);
  EXPECT_EQ(simulation.systems[4].tmmc.maxMacrostate, 6uz);
  EXPECT_EQ(simulation.systems[6].tmmc.minMacrostate, 4uz);
  // These two leaves have no spare groups. The other half can still split.
  for (auto& test : simulation.windowTravelTests) test.failedTests = 2;
  simulation.refineWindows(300);
  simulation.refineWindows(400);
  EXPECT_EQ(simulation.outputJson["output"]["tmmc"]["windowSplits"].size(), 3uz);
  ASSERT_EQ(simulation.systems.size(), 8uz);
  std::vector<std::size_t> counts;
  for (std::size_t id = 0; id < 8; ++id)
  {
    const auto& system = simulation.systems[id];
    const auto n = system.numberOfIntegerMoleculesPerComponent[0];
    counts.push_back(n);
    const auto& matrix = system.tmmc;
    EXPECT_GE(n, matrix.minMacrostate);
    EXPECT_LE(n, matrix.maxMacrostate);
    EXPECT_EQ(matrix.bias.front(), static_cast<double>(matrix.minMacrostate));
    EXPECT_EQ(matrix.bias.back(), static_cast<double>(matrix.maxMacrostate));
    EXPECT_EQ(matrix.minMacrostate, simulation.systems[id ^ 1uz].tmmc.minMacrostate);
    EXPECT_EQ(matrix.maxMacrostate, simulation.systems[id ^ 1uz].tmmc.maxMacrostate);
    if (id > 0) EXPECT_LT(matrix.minMacrostate, simulation.systems[id - 1].tmmc.maxMacrostate);
  }
  std::ranges::sort(counts);
  EXPECT_EQ(counts, (std::vector<std::size_t>{1, 2, 3, 4, 5, 6, 7, 8}));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, measured_lambda_bottleneck_moves_only_its_temperature_grid)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_lambda_grid"));
  auto parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 2;
  ParallelTMMC simulation(makeSwappingSystem(0, true), {300.0, 320.0}, parameters);
  simulation.setup();
  simulation.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  simulation.windowTravelTests.resize(4);
  const auto initial = simulation.systems[0].tmmc.lambdaGrid;
  ASSERT_EQ(initial.size(), 5uz);
  for (auto& system : simulation.systems)
  {
    auto& m = system.tmmc;
    std::iota(m.bias.begin(), m.bias.end(), 0.0);
    std::ranges::fill(m.cmatrix, double3(500, 0, 500));
    std::ranges::fill(m.directCBMC, double3(0, 1, 0));
    // A hard change in N is not a lambda interval.
    for (std::size_t i = 4; i + 1 < m.cmatrix.size(); i += 5)
    {
      m.cmatrix[i] = double3(500, 500, 0);
      m.cmatrix[i + 1] = double3(0, 500, 500);
    }
  }
  auto& slow = simulation.systems[0].tmmc;
  for (std::size_t i = 1; i + 1 < slow.cmatrix.size(); i += 5)
  {
    slow.cmatrix[i] = double3(500, 500, 0);
    slow.cmatrix[i + 1] = double3(0, 500, 500);
  }
  simulation.windowTravelTests[0].passed = true;
  simulation.refineLambdaGrid(5000);
  const auto grid = slow.lambdaGrid;
  EXPECT_EQ(grid.front(), 0.0);
  EXPECT_EQ(grid.back(), 1.0);
  for (std::size_t k = 1; k < grid.size(); ++k) EXPECT_GT(grid[k], grid[k - 1]);
  EXPECT_GT(grid[1], initial[1]);
  EXPECT_LT(grid[2], initial[2]);
  EXPECT_EQ(simulation.systems[1].tmmc.lambdaGrid, grid);
  EXPECT_EQ(simulation.systems[2].tmmc.lambdaGrid, initial);
  EXPECT_EQ(simulation.systems[3].tmmc.lambdaGrid, initial);
  EXPECT_GT(slow.bias[1], 1.0);
  EXPECT_EQ(slow.bias[5], 5.0);
  EXPECT_EQ(slow.bias.back(), 40.0);
  EXPECT_FALSE(simulation.windowTravelTests[0].passed);
  EXPECT_EQ(slow.cmatrix[1].x, 0.0);
  EXPECT_EQ(slow.directCBMC[0].y, 0.0);
  EXPECT_EQ(simulation.outputJson["output"]["tmmc"]["lambdaUpdates"].size(), 1uz);
  simulation.refineLambdaGrid(10000);
  EXPECT_EQ(slow.lambdaGrid, grid);
  simulation.simulationStage = ParallelTMMC::SimulationStage::Production;
  slow.cmatrix[1].x = 100;
  simulation.refineLambdaGrid(20000);
  EXPECT_EQ(slow.cmatrix[1].x, 100.0);
  EXPECT_EQ(slow.lambdaGrid, grid);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, fractional_windows_subdivide_during_equilibration_and_freeze_in_production)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_recursive_run"));
  auto parameters = makeParameters();
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.numberOfWindows = 4;
  parameters.minimumWalkersPerWindow = 2;
  parameters.numberOfEquilibrationCycles = 2400;
  parameters.rescaleWangLandauEvery = 100;
  parameters.windowTestCycles = 20;
  parameters.wangLandauTarget = 1.0;
  parameters.requiredWindowCrossings = 10000000;
  ParallelTMMC simulation(makeSwappingSystem(0, true), {145.0}, parameters);
  simulation.run();
  const auto& stats = simulation.outputJson["output"]["tmmc"];
  ASSERT_TRUE(stats.contains("windowSplits"));
  ASSERT_GE(stats["windowSplits"].size(), 2uz);
  EXPECT_EQ(stats["windowSplits"][0]["parent"], (std::vector<std::size_t>{0, 8}));
  EXPECT_NE(stats["windowSplits"][1]["parent"], stats["windowSplits"][0]["parent"]);
  for (const auto& system : simulation.systems)
  {
    const auto& matrix = system.tmmc;
    EXPECT_TRUE(matrix.wangLandauBiasIsFixed());
    EXPECT_EQ(matrix.lambdaGrid, simulation.systems.front().tmmc.lambdaGrid);
    EXPECT_EQ(matrix.numberOfSteps, 8uz * parameters.numberOfProductionCycles);
    EXPECT_EQ(std::accumulate(matrix.histogram.begin(), matrix.histogram.end(), 0uz), matrix.numberOfSteps);
    EXPECT_EQ(matrix.cmatrix.size(), (matrix.maxMacrostate - matrix.minMacrostate) * 5uz + 1uz);
    EXPECT_EQ(matrix.directCBMC.size(), matrix.numberOfMoleculeStates());
  }
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, uneven_split_and_donation_preserve_replica_groups)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_transfer"));
  auto parameters = makeParameters();
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.hybridTM = false;
  parameters.numberOfWindows = 4;
  parameters.minimumWalkersPerWindow = 2;
  parameters.numberOfEquilibrationCycles = 5000;
  parameters.windowTestCycles = 50;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 20;
  ParallelTMMC simulation(system, {300.0}, parameters);
  simulation.setup();
  simulation.windowTravelTests.resize(8);
  // All current configurations are near the bottom. A feasible cut at 3
  // leaves much more work above the overlap than below it.
  for (auto& walker : simulation.systems)
  {
    auto matrix = std::move(walker.tmmc);
    walker = makeSwappingSystem(2);
    walker.tmmc = std::move(matrix);
  }
  simulation.windowTravelTests[0].failedTests = 2;
  simulation.refineWindows(100);
  const auto& output = simulation.outputJson["output"]["tmmc"];
  ASSERT_EQ(output["windowSplits"][0]["walkers"], (std::vector<std::size_t>{2, 6}));
  EXPECT_EQ(simulation.systems[0].tmmc.maxMacrostate, 4uz);
  for (std::size_t id = 2; id < 8; ++id) simulation.windowTravelTests[id].passed = true;
  const auto seed = simulation.randoms[2].seed;
  const auto file = simulation.systems[2].tmmc.statisticsFileName;
  simulation.windowTravelTests[0].failedTests = 1;
  simulation.refineWindows(200);
  ASSERT_EQ(output["walkerTransfers"].size(), 1uz);
  EXPECT_EQ(output["walkerTransfers"][0]["firstWalker"], 2);
  EXPECT_EQ(simulation.randoms[2].seed, seed);
  EXPECT_EQ(simulation.systems[2].tmmc.statisticsFileName, file);
  EXPECT_FALSE(simulation.windowTravelTests[2].passed);
  EXPECT_TRUE(simulation.windowTravelTests[4].passed);
  EXPECT_EQ(simulation.systems[4].tmmc.maxMacrostate, 20uz);
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, helpers_discard_warmup_and_pool_only_matching_blocks)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_helpers"));
  auto parameters = makeParameters();
  parameters.automaticProduction = true;
  parameters.numberOfBlocks = 3;
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 3;
  parameters.numberOfThreads = 2;
  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.setup();
  simulation.simulationStage = ParallelTMMC::SimulationStage::Production;
  simulation.productionTravel.resize(3);
  simulation.activeWalkers = {1, 0, 0};
  for (std::size_t id = 0; id < 3; ++id)
  {
    auto& matrix = simulation.systems[id].tmmc;
    matrix.fixWangLandauBias();
    simulation.productionStartCollectionMatrices.push_back(matrix.cmatrix);
    for (std::size_t b = 0; b < 3; ++b)
    {
      for (auto& row : matrix.cmatrix) row += double3(1, 0, 1);
      simulation.blockCollectionMatrices[id].push_back(simulation.productionCollectionMatrix(id));
    }
  }
  const auto paused = simulation.systems[1].tmmc.cmatrix;
  const auto initialRandom = simulation.randoms[1];
  const std::array<double, 3> priority{1.0, 0.0, 0.0};
  simulation.scheduleHelpers(10000, true, priority);
  ASSERT_EQ(simulation.helpers.size(), 1uz);
  auto& helper = simulation.helpers.front();
  EXPECT_EQ(helper.target, 0uz);
  EXPECT_EQ(helper.slot, 1uz);
  EXPECT_NE(helper.rng.seed, simulation.randoms[0].seed);
  helper.travel.crossings = simulation.requiredWindowCrossings;
  auto& matrix = helper.system.tmmc;
  matrix.cmatrix.front().z = 10000;
  matrix.numberOfSteps = 10000;
  simulation.collectHelpers(2);
  ASSERT_TRUE(helper.travel.passed);
  EXPECT_EQ(simulation.helperWarmupSteps, 10000uz);
  EXPECT_TRUE(simulation.helperBlocks.empty());
  for (std::size_t b = 0; b < 3; ++b)
  {
    matrix.numberOfSteps = 2;
    matrix.cmatrix.front() = b == 1 ? double3(0, 0, 2) : double3(1, 0, 1);
    matrix.histogram.front() = 2;
    simulation.collectHelpers(b);
  }
  EXPECT_EQ(simulation.helperSteps, 6uz);
  EXPECT_NEAR(simulation.pooledLogPi(0, 1, false)[1], std::log(1.25), 1e-12);
  EXPECT_NEAR(simulation.pooledLogPi(0, 1, true)[1], 0.0, 1e-12);
  EXPECT_NEAR(simulation.pooledLogPi(0, std::nullopt, false)[1], std::log(13.0 / 12.0), 1e-12);
  EXPECT_EQ(simulation.productionTravel[0].crossings, 0uz);
  // With two batches, the anomalous second snapshot belongs to the first
  // chronological block. Combining equal positions across batches would
  // incorrectly leave it in the second block.
  for (std::size_t b = 0; b < 3; ++b)
  {
    matrix.numberOfSteps = 2;
    matrix.cmatrix.front() = double3(1, 0, 1);
    matrix.histogram.front() = 2;
    simulation.collectHelpers(b);
  }
  EXPECT_NEAR(simulation.pooledLogPi(0, 0, false)[1], std::log(1.2), 1e-12);
  EXPECT_NEAR(simulation.pooledLogPi(0, 1, false)[1], 0.0, 1e-12);
  simulation.activeWalkers[1] = 1;
  simulation.scheduleHelpers(20000, true, priority);
  EXPECT_TRUE(simulation.helpers.empty());
  EXPECT_EQ(simulation.systems[1].tmmc.cmatrix, paused);
  EXPECT_EQ(simulation.randoms[1], initialRandom);
  EXPECT_NEAR(simulation.pooledLogPi(0, std::nullopt, false)[1], std::log(16.0 / 15.0), 1e-12);
}

TEST(TMMC_HYBRID, production_helpers_pool_local_rows_without_qualifying_a_slow_primary)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_local_helpers"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.automaticProduction = true;
  p.hybridTM = p.localFugacity = p.adaptiveWalkers = true;
  p.numberOfBlocks = 3;
  p.numberOfThreads = 2;
  p.numberOfEquilibrationCycles = 1000000;
  p.reweightingPressureRange = {10.0, 100.0};
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 20;
  auto& moves = system.components.front().mc_moves_probabilities;
  moves.setProbability(Move::Types::Swap, 0.0);
  moves.setProbability(Move::Types::SwapCBMC, 1.0);
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.refineWindows(20000);
  ASSERT_GT(driver.systems[1].tmmc.minMacrostate, 0uz);
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.productionTravel.resize(2);
  driver.productionTravel[1].crossings = p.requiredWindowCrossings;
  for (auto id : {0uz, 1uz})
  {
    auto& m = driver.systems[id].tmmc;
    m.fixWangLandauBias();
    driver.productionStartCollectionMatrices.push_back(m.cmatrix);
    m.localCMatrix.resize(m.cmatrix.size());
    m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
    if (!id) m.localFugacityRatio[1] = 2.0;
    for (auto b = 0uz; b < p.numberOfBlocks; ++b)
    {
      for (auto& row : m.cmatrix) row += double3(1, 2, 1);
      m.localCMatrix = m.cmatrix;
      if (!id) m.localCMatrix.front() = double3(1, 1, 2) * static_cast<double>(b + 1uz);
      driver.blockCollectionMatrices[id].push_back(driver.productionCollectionMatrix(id));
    }
  }

  // The loading is exact. Only walker zero still needs crossings.
  std::array<double, 2> priority{0.0, 99.0};
  ASSERT_FALSE(driver.checkProduction(10000, priority));
  EXPECT_GT(priority[0], 0.0);
  EXPECT_EQ(priority[1], 0.0);
  driver.scheduleHelpers(10000, true, priority);
  ASSERT_EQ(driver.helpers.size(), 1uz);
  auto& helper = driver.helpers.front();
  ASSERT_EQ(helper.target, 0uz);
  auto& m = helper.system.tmmc;
  EXPECT_EQ(m.localFugacityRatio, driver.systems[0].tmmc.localFugacityRatio);
  ASSERT_EQ(m.localCMatrix.size(), m.cmatrix.size());
  helper.travel.crossings = p.requiredWindowCrossings;
  m.localCMatrix.front().z = 10000;
  driver.collectHelpers(2);
  ASSERT_TRUE(helper.travel.passed);
  EXPECT_EQ(m.localCMatrix.front().z, 0.0);
  for (auto b = 0uz; b < p.numberOfBlocks; ++b)
  {
    std::ranges::fill(m.cmatrix, double3(1, 2, 1));
    m.localCMatrix = m.cmatrix;
    // A clipped insertion in the middle block changes only the local estimator.
    m.localCMatrix.front() = b == 1 ? double3(1, 2, 1) : double3(1, 1, 2);
    m.numberOfSteps = 4uz * m.cmatrix.size();
    driver.collectHelpers(b);
  }
  std::vector<double> shifts(driver.maxMacrostate - driver.minMacrostate);
  shifts.front() = std::log(2.0);
  EXPECT_NEAR(driver.pooledLogPi(0, 1, false, false, nullptr, shifts)[1], std::log(0.75), 1.e-12);
  EXPECT_NEAR(driver.pooledLogPi(0, 1, true, false, nullptr, shifts)[1], 0.0, 1.e-12);
  EXPECT_NEAR(driver.pooledLogPi(0, 1, false)[1], 0.0, 1.e-12);
  EXPECT_FALSE(driver.checkProduction(20000, priority));
  EXPECT_EQ(driver.productionTravel[0].crossings, 0uz);
  driver.productionTravel[0].crossings = p.requiredWindowCrossings;
  // The global rows are identical across blocks. The differing local
  // helper block must still prevent a false declaration of convergence.
  EXPECT_FALSE(driver.checkProduction(30000, priority));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  EXPECT_GT(check.at("maxRelativeLoadingError").get<double>(), p.targetRelativeLoadingError.value_or(0.01));
  EXPECT_EQ(check.at("estimator"), "local");
  EXPECT_GT(priority[0], 0.0);
  driver.performTransitionMatrixAnalysis();
  const auto& report = driver.outputJson["output"]["tmmc"]["localFugacity"][0];
  const auto& link = report.at("increments")[0];
  EXPECT_NEAR(link.at("local").get<double>(), std::log(11.0 / 12.0), 1.e-12);
  EXPECT_NEAR(link.at("global").get<double>(), 0.0, 1.e-12);
  EXPECT_NEAR(link.at("difference").get<double>(), std::log(11.0 / 12.0), 1.e-12);
  const auto& point = report.at("equilibrium")[0];
  const auto& primary = driver.reweightedIsotherms.front().equilibrium.front();
  EXPECT_NEAR(primary.moleculesPerCell, point.at("local").get<double>(), 1.e-12);
  EXPECT_NEAR(primary.moleculesPerCellError, point.at("localError").get<double>(), 1.e-12);
  EXPECT_GT(primary.moleculesPerCellError, point.at("globalError").get<double>());
  EXPECT_NEAR(point.at("differenceError").get<double>(), primary.moleculesPerCellError, 1.e-12);
}

// Near the ceiling a dense window samples slowest, and the poorly known increments there can be irrelevant at every
// requested pressure. They block production only if their errors together change the loading by more than 1%.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, only_increments_that_can_change_the_isotherm_block_production)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_negligible_increments"));
  auto parameters = makeParameters();
  parameters.automaticProduction = parameters.automaticWindows = true;
  parameters.numberOfBlocks = 5;
  parameters.reweightingNumberOfPressures = 7;
  auto system = makeSwappingSystem();
  system.components.front().fugacityCoefficient = 1.0;
  system.components.front().fugacityCoefficientGiven = true;
  ParallelTMMC simulation(std::move(system), {300.0}, parameters);
  simulation.setup();
  simulation.productionTravel.resize(2);
  const auto& left = simulation.systems[0].tmmc;
  const auto& right = simulation.systems[1].tmmc;
  ASSERT_GT(left.maxMacrostate, right.minMacrostate);
  ASSERT_LE(left.maxMacrostate, 6uz);
  for (std::size_t id = 0; id < 2; ++id)
  {
    simulation.productionTravel[id].crossings = parameters.requiredWindowCrossings;
    auto& m = simulation.systems[id].tmmc;
    simulation.productionStartCollectionMatrices.push_back(m.cmatrix);
    for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
    {
      for (auto& row : m.cmatrix) row += double3(100, 800, 100);
      if (id == 1)
      {
        // The windows disagree on the first shared increment, by the same amount in every block.
        m.cmatrix.front() += double3(0, -100, 100);
        // Two increments near the ceiling have most of their insertions in one block.
        for (auto n : {6uz, 7uz})
          m.cmatrix[n - m.minMacrostate] += double3(0, 90, b == 2 ? 200.0 + 40.0 * static_cast<double>(n) : -90.0);
      }
      simulation.blockCollectionMatrices[id].push_back(m.cmatrix);
    }
  }

  const auto logPi = simulation.pooledLogPi(0, std::nullopt, false);
  std::map<std::size_t, double> deviations{{right.minMacrostate, std::log(2.0)}};
  for (auto n : {6uz, 7uz})
  {
    std::vector<double> values;
    for (std::size_t b = 0; b < parameters.numberOfBlocks; ++b)
    {
      const auto jack = simulation.pooledLogPi(0, b, true);
      values.push_back(jack[n + 1uz] - jack[n]);
    }
    deviations[n] = jackknifeErrorEstimate(values, logPi[n + 1uz] - logPi[n], parameters.numberOfBlocks);
    ASSERT_GT(deviations[n], 0.5);
  }
  // Change the loading directly: shift ln Pi at every higher N.
  auto loading = [&](std::vector<double> weights, double pressure)
  {
    double sum = 0.0, moment = 0.0;
    for (std::size_t n = 0; n < weights.size(); ++n)
    {
      const double w = std::exp(weights[n] + static_cast<double>(n) * std::log(pressure / 1.0e6));
      sum += w;
      moment += static_cast<double>(n) * w;
    }
    return moment / sum;
  };
  auto gridPressure = [&](std::size_t i)
  {
    const auto [low, high] = simulation.reweightingPressureRange;
    return low * std::pow(high / low, static_cast<double>(i) / 6.0);
  };
  auto changeAt = [&](const std::vector<std::size_t>& increments, double pressure)
  {
    double total = 0.0;
    for (auto n : increments)
    {
      double change = 0.0;
      for (double sign : {-1.0, 1.0})
      {
        auto shifted = logPi;
        for (auto k = n + 1uz; k < shifted.size(); ++k) shifted[k] += sign * deviations.at(n);
        change = std::max(change, std::abs(loading(shifted, pressure) / loading(logPi, pressure) - 1.0));
      }
      total += change;
    }
    return total;
  };
  auto largestChange = [&](const std::vector<std::size_t>& increments)
  {
    double largest = 0.0;
    for (std::size_t i = 0; i < parameters.reweightingNumberOfPressures; ++i)
      largest = std::max(largest, changeAt(increments, gridPressure(i)));
    return largest;
  };

  std::size_t cycles = 0;
  std::set<std::size_t> counts;
  for (double pressure = 2.0e4; pressure < 1.2e6; pressure *= 1.3)
  {
    SCOPED_TRACE(pressure);
    simulation.reweightingPressureRange = {1.0e3, pressure};
    const bool converged = simulation.checkProduction(cycles += 10000);
    const auto& check = simulation.outputJson["output"]["tmmc"]["productionChecks"][0];
    const auto uncertain = check.at("uncertainIncrements").get<std::vector<std::size_t>>();
    const auto negligible = check.at("negligibleIncrements").get<std::vector<std::size_t>>();
    counts.insert(uncertain.size());
    ASSERT_EQ(uncertain.size() + negligible.size(), deviations.size());
    const double change = largestChange(negligible);
    EXPECT_LE(change, 0.01);
    EXPECT_NEAR(check.at("negligibleLoadingChange").get<double>(), change, 1.0e-10);
    for (auto n : uncertain)
    {
      auto more = negligible;
      more.push_back(n);
      EXPECT_GT(largestChange(more), 0.01);
    }
    if (pressure < 3.0e4)
    {
      // Nothing that matters is uncertain.
      EXPECT_TRUE(uncertain.empty());
      EXPECT_TRUE(converged);
    }
    if (!uncertain.empty())
    {
      EXPECT_FALSE(converged);
      EXPECT_TRUE(simulation.activeWalkers[1]);
    }
  }
  EXPECT_TRUE(counts.contains(0uz));
  EXPECT_TRUE(counts.contains(deviations.size()));

  // A stricter loading target leaves less room.
  simulation.reweightingPressureRange = {1.0e3, 1.2e5};
  simulation.checkProduction(cycles += 10000);
  const auto& check = simulation.outputJson["output"]["tmmc"]["productionChecks"][0];
  const auto before = check.at("negligibleIncrements").size();
  simulation.targetRelativeLoadingError = 1.0e-7;
  simulation.checkProduction(cycles += 10000);
  EXPECT_LT(check.at("negligibleIncrements").size(), before);
  EXPECT_LE(check.at("negligibleLoadingChange").get<double>(), 1.0e-7);

  // The final report has to say the same: no warning about the isotherm for an increment without effect.
  simulation.targetRelativeLoadingError.reset();
  auto report = [&](double pressure)
  {
    simulation.reweightingPressureRange = {1.0e3, pressure};
    simulation.performTransitionMatrixAnalysis();
    simulation.stream.flush();
    auto text = combinedOutput();
    return text.substr(text.rfind("Collection-matrix support"));
  };
  const auto& support = simulation.outputJson["output"]["tmmc"]["isothermSupport"][0];
  const auto low = report(2.0e4);
  EXPECT_FALSE(low.contains("WARNING: poorly converged")) << low;
  EXPECT_FALSE(support.contains("poorlyConvergedIncrements")) << support.dump();
  EXPECT_TRUE(combinedOutput().contains("shared increments differ by more than 0.5."));
  EXPECT_FALSE(combinedOutput().contains("WARNING: window overlap"));
  EXPECT_TRUE(low.contains(std::format("without effect:   N = {}, 6--7:", right.minMacrostate))) << low;
  const auto high = report(1.0e6);
  EXPECT_TRUE(high.contains(std::format("poorly converged increments out of N = {}, 6--7:", right.minMacrostate)))
      << high;
  EXPECT_FALSE(high.contains("without effect")) << high;

  // The warning names molecule counts. It also has to tell at which pressures the loading depends on them: those at
  // which these increments can change it by more than the limit of 1%.
  const std::vector<std::size_t> poor{right.minMacrostate, 6uz, 7uz};
  EXPECT_EQ(support.at("poorlyConvergedIncrements"), poor) << support.dump();
  EXPECT_EQ(support.at("poorlyConvergedLoadingLimit"), 0.01);
  EXPECT_NEAR(support.at("poorlyConvergedLoadingChange").get<double>(), largestChange(poor), 1.0e-6);
  std::vector<std::pair<double, double>> expected;
  bool open = false;
  for (std::size_t i = 0; i < parameters.reweightingNumberOfPressures; ++i)
  {
    const bool above = changeAt(poor, gridPressure(i)) > 0.01;
    if (above && !open) expected.push_back({gridPressure(i), gridPressure(i)});
    if (above) expected.back().second = gridPressure(i);
    open = above;
  }
  // (at the lowest of the seven pressures nothing above the first molecules is probable)
  ASSERT_FALSE(expected.empty());
  EXPECT_GT(expected.front().first, 1.0e3);
  const auto bands = support.at("poorlyConvergedPressuresPa").get<std::vector<std::pair<double, double>>>();
  ASSERT_EQ(bands.size(), expected.size()) << support.dump();
  EXPECT_TRUE(high.contains("These increments can change the loading by more than 1% at\n")) << high;
  for (std::size_t i = 0; i < bands.size(); ++i)
  {
    EXPECT_NEAR(bands[i].first, expected[i].first, 1.0e-9 * expected[i].first);
    EXPECT_NEAR(bands[i].second, expected[i].second, 1.0e-9 * expected[i].second);
    const auto [first, last] = bands[i];
    EXPECT_TRUE(high.contains(last > first ? std::format("                 {:.4g} -- {:.4g} Pa\n", first, last)
                                           : std::format("                 {:.4g} Pa\n", first)))
        << high;
  }
  // (no BET area here, so nothing about a BET window)
  EXPECT_TRUE(high.contains("not\n             reliable; run longer.")) << high;
  EXPECT_FALSE(high.contains("BET section")) << high;

  // Without pressures there is no isotherm that the increments could change. They are listed all the same, and nothing
  // is said of the pressures where they matter: the largest was taken from a list of no changes, and read beyond it.
  simulation.reweightingNumberOfPressures = 0;
  const auto without = report(1.0e6);
  EXPECT_TRUE(without.contains(std::format("poorly converged increments out of N = {}, 6--7:", right.minMacrostate)))
      << without;
  EXPECT_FALSE(without.contains("can change the loading")) << without;
  EXPECT_EQ(support.at("poorlyConvergedIncrements"), poor) << support.dump();
  EXPECT_TRUE(support.value("poorlyConvergedPressuresPa", nlohmann::json::array()).empty()) << support.dump();
  simulation.reweightingNumberOfPressures = 7;

  // Increments can stay within the limit by themselves and pass it only together with the ones without effect, which
  // were taken first. The report says so, and gives the pressure at which they change the loading most.
  std::size_t found = 0;
  for (double pressure = 2.0e4; pressure < 1.0e6; pressure *= 1.02)
  {
    const auto text = report(pressure);
    if (!support.contains("poorlyConvergedIncrements")) continue;
    const double change = support.at("poorlyConvergedLoadingChange").get<double>();
    if (change > 0.01) continue;
    ++found;
    SCOPED_TRACE(text);
    const auto within = support.at("poorlyConvergedIncrements").get<std::vector<std::size_t>>();
    EXPECT_NEAR(change, largestChange(within), 1.0e-6);
    const auto single = support.at("poorlyConvergedPressuresPa").get<std::vector<std::pair<double, double>>>();
    ASSERT_EQ(single.size(), 1uz);
    EXPECT_EQ(single[0].first, single[0].second);
    EXPECT_NEAR(changeAt(within, single[0].first), change, 1.0e-6);
    EXPECT_TRUE(text.contains(std::format("             These increments change the loading by at most {:.2g}% (at "
                                          "{:.4g} Pa),\n             which is more than 1% only together with the "
                                          "uncertain increments without effect.\n",
                                          100.0 * change, single[0].first)));
    EXPECT_TRUE(text.contains("uncertain increments without effect:   N = "));
    EXPECT_FALSE(text.contains("can change the loading by more than"));
  }
  EXPECT_GT(found, 0uz);
}

// A production with only a BET target stops the windows that the area does not need. The report has to say where the
// loadings are uncertain: inside the BET window or outside it.
TEST(TMMC_HYBRID, loading_errors_are_reported_inside_and_outside_the_BET_window)
{
  std::vector<TMMCIsothermPoint> points;
  for (auto [pressure, loading, error] :
       {std::tuple{0.0, 0.0, 0.0}, std::tuple{1.0, 1.0, 0.05}, std::tuple{10.0, 50.0, 4.0},
        std::tuple{80.0, 100.0, 1.5}, std::tuple{300.0, 200.0, 0.2}, std::tuple{500.0, 200.0, 0.4},
        std::tuple{600.0, 210.0, 0.21}, std::tuple{1000.0, 220.0, 0.022}})
    points.push_back({.pressure = pressure, .moleculesPerCell = loading, .moleculesPerCellError = error});
  points.push_back({.pressure = 700.0, .moleculesPerCell = 1.0, .moleculesPerCellError = 1.0, .valid = false});

  const auto result = tmmcLoadingPrecision(points, 300.0, 500.0, 0.01);
  EXPECT_DOUBLE_EQ(result.inside.error, 0.002);
  EXPECT_EQ(result.inside.pressure, 500.0);
  EXPECT_DOUBLE_EQ(result.below.error, 0.08);
  EXPECT_EQ(result.below.pressure, 10.0);
  EXPECT_DOUBLE_EQ(result.above.error, 0.001);
  EXPECT_EQ(result.above.pressure, 600.0);
  EXPECT_EQ(result.numberAboveLimit, 3uz);
  EXPECT_EQ(result.lowestAboveLimit, 1.0);
  EXPECT_EQ(result.highestAboveLimit, 80.0);
  EXPECT_EQ(tmmcLoadingPrecision(points, 300.0, 1000.0, 0.01).above.pressure, 0.0);
}

// The warning about poorly converged increments names molecule counts. The report gives the pressures at which the
// loading depends on them, and for a BET area whether those lie below, in or above its window.
TEST(TMMC_HYBRID, the_pressures_of_poorly_converged_increments_are_placed_to_the_BET_window)
{
  const std::vector<double> pressures{1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0};
  const std::vector<double> changes{0.02, 0.03, 0.01, 0.0, 0.011, 0.0, 0.5, 0.2};
  // (a change at the limit is not above it)
  const auto bands = tmmcPressureBands(pressures, changes, 0.01);
  ASSERT_EQ(bands.size(), 3uz);
  EXPECT_EQ(bands[0].low, 1.0);
  EXPECT_EQ(bands[0].high, 2.0);
  EXPECT_EQ(bands[1].low, 16.0);
  EXPECT_EQ(bands[1].high, 16.0);
  EXPECT_EQ(bands[2].low, 64.0);
  EXPECT_EQ(bands[2].high, 128.0);
  using Position = TMMCPressureBand::Position;
  EXPECT_EQ(bands[0].position(4.0, 32.0), Position::Below);
  EXPECT_EQ(bands[1].position(4.0, 32.0), Position::Inside);
  EXPECT_EQ(bands[2].position(4.0, 32.0), Position::Above);
  // A stretch that reaches into the window is in it.
  EXPECT_EQ(bands[0].position(2.0, 32.0), Position::Inside);
  EXPECT_EQ(bands[2].position(4.0, 64.0), Position::Inside);
  EXPECT_EQ(bands[2].position(4.0, 100.0), Position::Inside);
  EXPECT_EQ(bands[2].position(1.0, 1000.0), Position::Inside);
  EXPECT_TRUE(tmmcPressureBands(pressures, changes, 0.5).empty());
  EXPECT_TRUE(tmmcPressureBands({}, {}, 0.0).empty());
}

// Equilibration qualifies a slow window with the crossings of all test walkers together. Production has to accept the
// same: one walker can need longer than the whole run for four crossings.
TEST(TMMC_HYBRID, production_counts_the_crossings_of_helpers)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_shared_production_crossings"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.automaticProduction = true;
  p.hybridTM = p.localFugacity = p.adaptiveWalkers = true;
  p.numberOfBlocks = 3;
  p.numberOfThreads = 4;
  p.minimumWalkersPerWindow = 2;
  p.numberOfEquilibrationCycles = 1000000;
  p.reweightingPressureRange = {10.0, 100.0};
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 20;
  auto& moves = system.components.front().mc_moves_probabilities;
  moves.setProbability(Move::Types::Swap, 0.0);
  moves.setProbability(Move::Types::SwapCBMC, 1.0);
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.setup();
  const auto walkers = driver.systems.size();
  ASSERT_GE(walkers, 4uz);
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.productionTravel.resize(walkers);
  driver.activeWalkers.assign(walkers, 0uz);
  driver.activeWalkers[0] = 1;
  for (std::size_t id = 0; id < walkers; ++id)
  {
    driver.productionTravel[id].biasHeld = true;
    driver.productionTravel[id].crossings = id ? p.requiredWindowCrossings : 0uz;
    auto& m = driver.systems[id].tmmc;
    m.fixWangLandauBias();
    driver.productionStartCollectionMatrices.push_back(m.cmatrix);
    m.localCMatrix.resize(m.cmatrix.size());
    m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
    for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
    {
      for (auto& row : m.cmatrix) row += double3(100, 800, 100);
      m.localCMatrix = m.cmatrix;
      driver.blockCollectionMatrices[id].push_back(driver.productionCollectionMatrix(id));
    }
  }
  std::vector<double> priority(walkers);
  EXPECT_FALSE(driver.checkProduction(10000, priority));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  EXPECT_EQ(check.at("walkersWithoutCrossings"), (std::vector<std::size_t>{0}));
  driver.scheduleHelpers(10000, true, priority);
  ASSERT_GE(driver.helpers.size(), 3uz);
  while (driver.helpers.size() > 3uz) driver.helpers.pop_back();
  for (const auto& helper : driver.helpers) ASSERT_EQ(helper.target, 0uz);

  // Three crossings by one helper, then a fourth by another. The third helper has none.
  auto batch = [&]
  {
    for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
    {
      for (auto& helper : driver.helpers)
      {
        auto& m = helper.system.tmmc;
        std::ranges::fill(m.cmatrix, double3(100, 800, 100));
        m.localCMatrix = m.cmatrix;
        m.numberOfSteps = 1000uz * m.cmatrix.size();
      }
      driver.collectHelpers(b);
    }
  };
  driver.helpers[0].travel.crossings = 3;
  batch();
  EXPECT_FALSE(driver.windowTravelInProduction(0).travelled(p.requiredWindowCrossings));
  EXPECT_FALSE(driver.checkProduction(20000, priority));
  driver.helpers[1].travel.crossings = 1;
  batch();
  auto travel = driver.windowTravelInProduction(0);
  EXPECT_EQ(travel.crossings, 4uz);
  EXPECT_EQ(travel.helperWalkers, 2uz);
  EXPECT_TRUE(driver.checkProduction(30000, priority));
  EXPECT_TRUE(check.at("walkersWithoutCrossings").empty());
  EXPECT_EQ(driver.productionTravel[0].crossings, 0uz);
  // Their samples still wait for a test of their own.
  for (const auto& helper : driver.helpers) EXPECT_FALSE(helper.travel.passed);
  EXPECT_TRUE(driver.helperBlocks.empty());
  // A walker that does not reach all of its window blocks production, whatever the helpers do.
  for (auto& snapshot : driver.blockCollectionMatrices[0]) snapshot.front().z = 0.0;
  auto& primary = driver.systems[0].tmmc;
  primary.cmatrix.front().z = primary.localCMatrix.front().z = 0.0;
  EXPECT_FALSE(driver.checkProduction(40000, priority));
  EXPECT_TRUE(driver.activeWalkers[0]);

  // The crossings stay when helpers stop, whether or not they had passed.
  driver.helpers[0].travel.crossings = 4;
  batch();
  EXPECT_TRUE(driver.helpers[0].travel.passed);
  EXPECT_EQ(driver.windowTravelInProduction(0).crossings, 5uz);
  driver.scheduleHelpers(40000, true, std::vector<double>(walkers, 0.0));
  EXPECT_TRUE(driver.helpers.empty());
  EXPECT_EQ(driver.windowTravelInProduction(0).crossings, 5uz);
  std::ranges::fill(priority, 0.0);
  priority[0] = 1.0;
  driver.activeWalkers.assign(walkers, 0uz);
  driver.activeWalkers[0] = 1;
  driver.scheduleHelpers(50000, true, priority);
  ASSERT_FALSE(driver.helpers.empty());
  driver.helpers.front().travel.crossings = 2;
  EXPECT_EQ(driver.windowTravelInProduction(0).crossings, 7uz);
  driver.scheduleHelpers(60000, true, std::vector<double>(walkers, 0.0));
  EXPECT_TRUE(driver.helpers.empty());
  travel = driver.windowTravelInProduction(0);
  EXPECT_EQ(travel.crossings, 7uz);
  EXPECT_EQ(travel.helperWalkers, 3uz);
  // The log is part of a restart file.
  const auto log = driver.outputJson;
  driver.outputJson = nlohmann::json::parse(log.dump());
  EXPECT_EQ(driver.windowTravelInProduction(0), travel);
}

TEST(TMMC_LOCAL_FUGACITY, primary_support_and_overlap_follow_corrected_local_links)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_primary_references"));
  auto p = makeParameters();
  p.automaticProduction = p.localFugacity = true;
  p.numberOfBlocks = 3;
  p.reweightingPressureRange = {10.0, 100.0};
  for (bool fractional : {false, true})
  {
    SCOPED_TRACE(fractional);
    auto system = makeSwappingSystem(0, fractional);
    system.tmmc.maxMacrostate = 16;
    auto& moves = system.components.front().mc_moves_probabilities;
    moves.setProbability(Move::Types::Swap, 0.0);
    moves.setProbability(Move::Types::SwapCBMC, fractional ? 0.0 : 1.0);
    ParallelTMMC driver(std::move(system), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Production;
    driver.productionTravel.resize(2);
    const auto overlap = driver.systems[1].tmmc.minMacrostate;
    ASSERT_GT(overlap, 0uz);
    const auto bins = driver.systems[0].tmmc.lambdaBinCount();
    for (auto id : {0uz, 1uz})
    {
      driver.productionTravel[id].crossings = p.requiredWindowCrossings;
      auto& m = driver.systems[id].tmmc;
      driver.productionStartCollectionMatrices.push_back(m.cmatrix);
      m.localCMatrix.resize(m.cmatrix.size());
      m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
      // The final hop of the first shared increment must be corrected
      // identically in both windows despite different local indices.
      m.localFugacityRatio[(overlap + 1uz - m.minMacrostate) * bins] = 0.5;
      if (fractional) m.lambdaAttempts.resize(m.cmatrix.size());
      for (auto block = 0uz; block < p.numberOfBlocks; ++block)
      {
        for (auto& row : m.cmatrix) row += double3(1, 2, 1);
        for (auto& row : m.localCMatrix) row += double3(1, 2, 1);
        for (auto& row : m.lambdaAttempts) row += double3(2, 0, 2);
        // A missing global link must not veto an independently supported local estimate.
        if (id == 0) m.cmatrix.front().z = 0.0;
        driver.blockCollectionMatrices[id].push_back(driver.productionCollectionMatrix(id));
      }
    }
    ASSERT_TRUE(driver.checkProduction(10000));
    driver.performTransitionMatrixAnalysis();
    const auto& output = driver.outputJson["output"]["tmmc"];
    EXPECT_EQ(output.at("productionEstimator"), "local");
    EXPECT_TRUE(output.at("missingLinks")[0].empty());
    const auto& pair = output.at("windowOverlap")[0].at("increments")[0];
    EXPECT_NEAR(pair.at("left").get<double>(), std::log(2.0), 1.e-12);
    EXPECT_NEAR(pair.at("right").get<double>(), std::log(2.0), 1.e-12);
    const auto& report = output.at("localFugacity")[0];
    EXPECT_EQ(report.at("connected"), true);
    EXPECT_EQ(report.at("globalConnected"), false);
    EXPECT_TRUE(report.at("equilibrium")[0].at("global").is_null());
    EXPECT_TRUE(report.at("equilibrium")[0].at("localError").is_number());
    EXPECT_TRUE(report.at("equilibrium")[0].at("differenceError").is_null());

    // Do not patch a missing local link with an available global count.
    auto& m = driver.systems.front().tmmc;
    m.cmatrix.front().z = 3.0;
    m.localCMatrix.front().z = 0.0;
    EXPECT_FALSE(driver.checkProduction(20000));
    driver.performTransitionMatrixAnalysis();
    EXPECT_FALSE(driver.reweightedIsotherms.front().equilibrium.front().valid);
    EXPECT_FALSE(output.at("missingLinks")[0].empty());
    driver.systems[1].tmmc.localFugacityRatio[bins] = 0.25;
    EXPECT_THROW(driver.checkProduction(30000), std::runtime_error);
  }
}

TEST(TMMC_HYBRID, coverage_and_bounded_fallback_release_parent_windows)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_early_split"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  for (int mode = 0; mode < 3; ++mode)
  {
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    driver.systems[1].numberOfIntegerMoleculesPerComponent[0] = 6;
    if (mode == 2)
    {
      driver.adaptiveCeiling = true;
      driver.nitrogenBETFillingCeiling.emplace().meanOccupancy = 5.0;
    }
    const auto release = mode == 0 ? 500uz : (mode == 1 ? 20000uz : 100000uz);
    driver.refineWindows(release - 1uz);
    EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 8uz);
    if (mode == 0)
    {
      for (auto& system : driver.systems) std::ranges::fill(system.tmmc.cmatrix, double3(100, 100, 100));
      driver.updateSharedBias(release);
    }
    driver.refineWindows(release);
    EXPECT_LT(driver.systems[0].tmmc.maxMacrostate, 8uz);
    EXPECT_GT(driver.systems[1].tmmc.minMacrostate, 0uz);
  }
}

TEST(TMMC_HYBRID, uneven_split_targets_the_fraction_of_groups_on_each_side)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_cost_split"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 4;
  p.numberOfEquilibrationCycles = 1000000;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 40;
  ParallelTMMC driver(system, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(4);
  // One group at the dilute end and three near N=12. A quarter-cost
  // cut is feasible without preparing any new configurations.
  for (std::size_t i = 1; i < 4; ++i)
  {
    auto matrix = std::move(driver.systems[i].tmmc);
    driver.systems[i] = makeSwappingSystem(12);
    driver.systems[i].tmmc = std::move(matrix);
  }
  driver.refineWindows(20000);
  const auto& split = driver.outputJson["output"]["tmmc"]["windowSplits"][0];
  EXPECT_EQ(split["walkers"], (std::vector<std::size_t>{1, 3}));
  EXPECT_EQ(split["preferredCut"], 10uz);
  EXPECT_EQ(split["preparedWalkers"], 0uz);
  EXPECT_EQ(driver.systems.front().tmmc.maxMacrostate, 11uz);
  EXPECT_EQ(driver.systems.back().tmmc.minMacrostate, 9uz);
}

// The walkers of a wide window have sampled only the increments near them when it is split. An increment without
// samples had the cost of a free one, so that the measured part took every cut, and the rest of the range stayed one
// window that no walker could fill.
TEST(TMMC_HYBRID, a_split_does_not_take_unsampled_increments_for_free_ones)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_unsampled_split"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = 2;
  p.numberOfEquilibrationCycles = 1000000;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 40;
  // The same rows for all increments, for the lowest five, and for none.
  for (const std::size_t sampled : {40uz, 5uz, 0uz})
  {
    SCOPED_TRACE(sampled);
    ParallelTMMC driver(system, {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    for (auto& walker : driver.systems)
    {
      ASSERT_EQ(walker.tmmc.minMacrostate, 0uz);
      ASSERT_EQ(walker.tmmc.maxMacrostate, 40uz);
      // (a mobility of 0.002: a cost of 22 for a measured increment)
      for (std::size_t n = 0; sampled && n <= sampled; ++n) walker.tmmc.cmatrix[n] = double3(1, 998, 1);
    }
    driver.refineWindows(20000);
    const auto& splits = driver.outputJson["output"]["tmmc"]["windowSplits"];
    ASSERT_EQ(splits.size(), 1uz);
    // Nothing tells the increments apart: the cut is in the middle in all three cases.
    EXPECT_EQ(splits[0]["preferredCut"], 20uz) << splits.dump();
    EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 21uz);
    EXPECT_EQ(driver.systems[1].tmmc.minMacrostate, 19uz);
  }
  // Increments that are measured as harder than the others still draw the cut.
  ParallelTMMC driver(system, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  for (auto& walker : driver.systems)
    for (std::size_t n = 0; n <= 40uz; ++n)
      walker.tmmc.cmatrix[n] = n <= 10uz ? double3(1, 998, 1) : double3(400, 200, 400);
  driver.refineWindows(20000);
  EXPECT_LT(driver.outputJson["output"]["tmmc"]["windowSplits"][0]["preferredCut"].get<std::size_t>(), 10uz);
}

TEST(TMMC_HYBRID, balanced_split_requires_room_for_both_children_and_overlap)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_tight_split"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  for (const auto groups : {14uz, 15uz, 16uz})
  {
    p.numberOfWindows = groups;
    auto system = makeSwappingSystem();
    system.tmmc.maxMacrostate = 20;
    ParallelTMMC driver(system, {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    ASSERT_EQ(driver.systems.size(), groups);
    driver.windowTravelTests.resize(groups);
    // Put every group in the same 16-increment parent at the dilute wall.
    auto& parent = driver.systems.front();
    parent.tmmc.maxMacrostate = 16;
    parent.tmmc.initialize();
    for (std::size_t i = 1; i < groups; ++i) driver.systems[i] = parent;
    driver.refineWindows(20000);
    // Fourteen groups leave exactly one feasible cut. More cannot split.
    EXPECT_EQ(driver.systems.front().tmmc.maxMacrostate, groups == 14uz ? 9uz : 16uz);
    EXPECT_EQ(driver.systems.back().tmmc.minMacrostate, groups == 14uz ? 7uz : 0uz);
  }
}

TEST(TMMC_HYBRID, balanced_split_prepares_wide_children_and_pins_helpers_until_testing)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_balanced"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfEquilibrationCycles = 1000000;
  for (bool fractional : {false, true})
  {
    auto system = makeSwappingSystem(0, fractional);
    system.tmmc.maxMacrostate = 40;
    ParallelTMMC driver(system, {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(2);
    // Both walkers start at the dilute wall.
    driver.refineWindows(20000);
    auto& lower = driver.systems[0].tmmc;
    auto& higher = driver.systems[1];
    auto& m = higher.tmmc;
    EXPECT_LE(lower.maxMacrostate, 25uz);
    EXPECT_GE(m.minMacrostate, 15uz);
    ASSERT_EQ(lower.maxMacrostate, m.minMacrostate + 2uz);
    EXPECT_EQ(higher.numberOfIntegerMoleculesPerComponent[0], m.minMacrostate);
    EXPECT_TRUE(std::ranges::all_of(m.cmatrix, [](const auto& row) { return row == double3{}; }));
    EXPECT_FALSE(driver.windowTravelTests[1].refining);
    driver.windowTravelTests[0].passed = driver.windowTravelTests[0].biasHeld = true;
    const auto frozen = lower.bias;
    driver.scheduleEquilibrationHelpers(20000);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 1uz);
    auto& helper = driver.equilibrationHelpers.front();
    EXPECT_EQ(helper.slot, 0uz);
    EXPECT_EQ(helper.target, 1uz);
    EXPECT_NE(helper.rng, driver.randoms[1]);
    for (int i = 0; i < 5; ++i) driver.performEquilibrationHelperCycle(helper);
    auto counts = helper.system.tmmc.cmatrix;
    auto squares = helper.travel.squares;
    ASSERT_FALSE(squares.empty());
    EXPECT_TRUE(std::ranges::any_of(counts, [](const auto& row) { return row.x + row.y + row.z > 0.0; }));
    const auto rng = helper.rng;
    driver.collectEquilibrationHelpers();
    driver.scheduleEquilibrationHelpers(20100);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 1uz);
    EXPECT_EQ(driver.equilibrationHelpers.front().rng, rng);
    EXPECT_EQ(m.cmatrix, counts);
    EXPECT_EQ(driver.windowTravelTests[1].squares, squares);
    EXPECT_EQ(lower.bias, frozen);
    // Checkpoint between pooling updates while the owner is exploring.
    // No scheduling call should be needed to make the helper restartable.
    driver.performWalkerCycle(1, driver.simulationStage, 0, 20101);
    ASSERT_NE(driver.equilibrationHelpers.front().system.tmmc.bias, m.bias);
    driver.performEquilibrationHelperCycle(driver.equilibrationHelpers.front());
    driver.collectEquilibrationHelpers();
    EXPECT_EQ(driver.equilibrationHelpers.front().system.tmmc.bias, m.bias);
    const auto checkpointRng = driver.equilibrationHelpers.front().rng;
    {
      std::ofstream out("pinned.bin", std::ios::binary);
      Archive<std::ofstream> archive(out);
      archive << driver;
    }
    ParallelTMMC restored(system, {300.0}, p);
    {
      std::ifstream in("pinned.bin", std::ios::binary);
      Archive<std::ifstream> archive(in);
      archive >> restored;
    }
    ASSERT_EQ(restored.equilibrationHelpers.size(), 1uz);
    EXPECT_EQ(restored.equilibrationHelpers.front().rng, checkpointRng);
    EXPECT_EQ(restored.equilibrationHelpers.front().system.tmmc.bias, restored.systems[1].tmmc.bias);
    EXPECT_EQ(restored.systems[1].tmmc.bias, m.bias);
    restored.windowTravelTests[1].startTest(10000);
    restored.scheduleEquilibrationHelpers(20200);
    // The helper goes on as a second walker of the test.
    ASSERT_EQ(restored.equilibrationHelpers.size(), 1uz);
    EXPECT_TRUE(restored.equilibrationHelpers.front().tested);
    EXPECT_TRUE(restored.equilibrationHelpers.front().travel.biasHeld);
    EXPECT_EQ(restored.equilibrationHelpers.front().rng, checkpointRng);
    EXPECT_EQ(restored.windowTravelTests[1].testHelpers, 1uz);
    EXPECT_EQ(restored.windowTravelTests[1].crossings, 0uz);
    EXPECT_FALSE(restored.windowTravelTests[1].passed);
  }
}

TEST(TMMC_HYBRID, singleton_exploration_is_bounded_between_bias_updates)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_exploration_limit"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 1000000;
  p.tmmcUpdateEvery = 10000;
  p.automaticWindows = p.automaticEquilibration = true;
  auto system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 158;
  ParallelTMMC driver(system, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.numberOfStepsPerCycle = 158;
  auto& bias = driver.systems.front().tmmc.bias;
  // Keep the walker at N=0, with no reliable links. The first pooling
  // barrier is at ceil(10000 / 158) = 64 cycles.
  std::ranges::fill(bias, -100.0);
  bias.front() = 0.0;
  for (std::size_t cycle = 1; cycle <= 64; ++cycle) driver.performWalkerCycle(0, driver.simulationStage, 0, cycle);
  const auto attempts = driver.windowTravelTests.front().explorationAttempts;
  ASSERT_GT(attempts, 1000uz);
  EXPECT_NEAR(bias.front(), -2.0 * static_cast<double>(attempts) / (64 * 158), 1.e-12);
  EXPECT_GE(bias.front(), -2.0 - 1.e-12);
  EXPECT_EQ(bias[1], -100.0);
}

TEST(TMMC_HYBRID, late_exploration_retains_gain_and_preserves_segment_slopes)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_late_exploration"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.explorationAttempts = 100000000;
  driver.previousSharedMass = {std::vector<double>(8, 100)};
  driver.previousSharedMass.front()[3] = 0.0;
  driver.numberOfStepsPerCycle = 32;
  const auto& bias = driver.systems.front().tmmc.bias;
  const auto before = bias;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 1);
  ASSERT_GT(test.explorationAttempts, 100000000uz);
  double penalty = 0;
  for (std::size_t i = 0; i < bias.size(); ++i)
  {
    penalty += before[i] - bias[i];
    if (i && i != 4uz) EXPECT_NEAR(bias[i] - bias[i - 1], before[i] - before[i - 1], 1.e-12);
  }
  // Three cycles per update (50 / 16), 32 steps per cycle. Each attempt
  // shifts all four or five states of the visited segment by the floor.
  const double perState = 0.1 * static_cast<double>(test.explorationAttempts - 100000000uz) / (3 * 32);
  EXPECT_GE(penalty, 4.0 * perState - 1.e-12);
  EXPECT_LE(penalty, 5.0 * perState + 1.e-12);
  const auto explored = bias;
  test.refining = true;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 2);
  EXPECT_EQ(bias, explored);
}

TEST(TMMC_HYBRID, stalled_exploration_lifts_only_the_undersampled_side)
{
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfEquilibrationCycles = 1000000;
  p.windowTestCycles = 10000;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 200, 100));
  m.cmatrix[0] = m.cmatrix[1] = double3(10, 20, 10);
  test.cycles = 9900;
  driver.updateSharedBias(9900);
  EXPECT_EQ(test.lastCoverageCorrection, 0uz);
  test.cycles = 10000;
  driver.updateSharedBias(10000);
  EXPECT_EQ(test.lastCoverageCorrection, 10000uz);
  EXPECT_EQ(driver.walkerJsons[0]["exploration"]["lastCoverageCorrection"]["link"], 1);
  EXPECT_NEAR(m.bias[0] - m.bias[1], 0.0, 1.e-12);
  EXPECT_NEAR(m.bias[1] - m.bias[2], 1.0, 1.e-12);
  EXPECT_NEAR(m.bias[2] - m.bias.back(), 0.0, 1.e-12);
  EXPECT_FALSE(test.refining);
  EXPECT_FALSE(test.biasHeld);
  driver.updateSharedBias(10100);
  EXPECT_EQ(test.lastCoverageCorrection, 10000uz);
  std::ranges::fill(m.cmatrix, double3(100, 200, 100));
  driver.updateSharedBias(10200);
  EXPECT_TRUE(test.refining);
  EXPECT_EQ(test.lastCoverageCorrection, 0uz);
  EXPECT_FALSE(test.biasHeld);
}

TEST(TMMC_HYBRID, failed_crossing_reopens_a_link_in_a_fully_supported_chain)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_recovery"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.windowTestCycles = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.previousSharedMass = {std::vector<double>(8, 100)};
  auto& test = driver.windowTravelTests.front();
  test.refining = true;
  test.startTest(1);
  test.explorationAttempts = 1000000;
  auto& matrix = driver.systems.front().tmmc;
  driver.numberOfStepsPerCycle = 1;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 1);
  ASSERT_EQ(test.crossings, 0uz);
  ASSERT_TRUE(test.recoveryLink);
  EXPECT_FALSE(test.refining);
  EXPECT_EQ(test.explorationAttempts, 256uz * matrix.bias.size());
  driver.numberOfStepsPerCycle = 32;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 2);
  EXPECT_GT(test.explorationAttempts, 256uz * matrix.bias.size());
  EXPECT_NE(matrix.bias.front(), matrix.bias.back());
}

TEST(TMMC_HYBRID, a_fresh_passage_restores_the_split_even_if_the_far_wall_is_unsupported)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_recovery_fresh_passage"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.windowTestCycles = 10000;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC d(makeSwappingSystem(), {300.0}, p);
  d.setup();
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  d.windowTravelTests.resize(1);
  auto& test = d.windowTravelTests.front();
  auto& m = d.systems.front().tmmc;
  test.recoveryLink = 2uz;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.cmatrix.back().x = 0.0;
  m.cmatrix[2] = double3(100, 150, 50);
  std::ranges::fill(m.bias, 0.0);
  std::fill(m.bias.begin() + 3, m.bias.end(), 6.7);
  m.wangLandauHistogram[2] = 100;
  d.updateSharedBias(100);
  ASSERT_TRUE(test.recoveryLink);
  EXPECT_NEAR(m.bias[3] - m.bias[2], 6.7, 1.e-12);
  m.wangLandauHistogram[3] = 1;
  d.updateSharedBias(200);
  EXPECT_FALSE(test.recoveryLink);
  EXPECT_FALSE(test.refining);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_NEAR(m.bias[3] - m.bias[2], std::log(2.0), 1.e-12);
  EXPECT_EQ(m.cmatrix[2].z, 50.0);
}

TEST(TMMC_HYBRID, recovery_without_fresh_passage_restores_the_split_at_handoff)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_recovery_handoff"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.windowTestCycles = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  driver.numberOfStepsPerCycle = 32;
  test.cycles = p.windowTestCycles;
  test.recoveryLink = 0uz;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.cmatrix.back().x = 0.0;
  driver.updateSharedBias(1);
  ASSERT_FALSE(test.refining);
  // Only the far edge is missing. Restrict this check to the known
  // segment so its exploratory slope can change only via the reopened link.
  driver.previousSharedMass = {std::vector<double>(8, 100)};
  driver.performWalkerCycle(0, driver.simulationStage, 0, 2);
  EXPECT_GT(test.explorationAttempts, 0uz);
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  // The split carries a spurious -8.6 slope. The measured forward and
  // reverse probabilities are 50/300 and 100/300, respectively.
  std::ranges::fill(m.bias, -8.6);
  m.bias.front() = 0.0;
  m.cmatrix[0] = double3(100, 150, 50);
  driver.updateSharedBias(2);
  EXPECT_TRUE(test.refining);
  EXPECT_FALSE(test.recoveryLink);
  EXPECT_NEAR(m.bias[1] - m.bias[0], std::log(2.0), 1.e-12);
  EXPECT_NEAR(m.bias.back() - m.bias[1], 0.0, 1.e-12);
  EXPECT_EQ(m.cmatrix[0].z, 0.0);
}

TEST(TMMC_HYBRID, partial_travel_extends_a_single_frozen_test_then_requalifies_without_reheating)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_partial"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.windowTestCycles = 10;
  p.numberOfEquilibrationCycles = 100000;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSwappingSystem(4), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.numberOfStepsPerCycle = 1;
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  const auto frozen = m.bias;
  test.refining = true;
  test.startTest(10);
  test.pooledBias = true;
  test.explorationAttempts = 1000000;
  // Advance to each deadline, adding a genuine endpoint visit between them.
  test.visit(0, 0, 8);
  for (auto k = 1uz; k <= 3uz; ++k)
  {
    test.visit(k % 2 ? 8 : 0, 0, 8);
    test.cycles = test.testCycles - 1uz;
    driver.performWalkerCycle(0, driver.simulationStage, 0, test.testCycles);
    EXPECT_EQ(test.testCycles, (1uz + 2uz * k) * p.windowTestCycles);
    EXPECT_TRUE(test.biasHeld);
    EXPECT_EQ(test.failedTests, 0uz);
    EXPECT_EQ(test.heldSamples, k);
    EXPECT_EQ(test.crossings, k);
    EXPECT_FALSE(test.passed);
    EXPECT_EQ(m.bias, frozen);
  }
  {
    std::ofstream out("extended.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  ParallelTMMC restored(makeSwappingSystem(4), {300.0}, p);
  {
    std::ifstream in("extended.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restored;
  }
  auto& resumed = restored.windowTravelTests.front();
  ASSERT_EQ(test, resumed);
  resumed.visit(0, 0, 8);
  resumed.endCycle(false, p.requiredWindowCrossings, p.windowTestCycles);
  EXPECT_TRUE(resumed.passed);

  // No fourth crossing before the extended deadline. Start fresh batches
  // with the same refined pool and no reopened link.
  test.cycles = test.testCycles - 1uz;
  driver.performWalkerCycle(0, driver.simulationStage, 0, 70);
  EXPECT_FALSE(test.biasHeld);
  EXPECT_FALSE(test.passed);
  EXPECT_TRUE(test.refining);
  EXPECT_EQ(test.failedTests, 1uz);
  EXPECT_EQ(test.testCycles, p.windowTestCycles);
  EXPECT_FALSE(test.recoveryLink);
  EXPECT_EQ(test.explorationAttempts, 1000000uz);
  EXPECT_EQ(driver.walkerJsons[0]["failedCrossingTests"][0]["testCycles"], 70);
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  driver.updateSharedBias(71);
  EXPECT_EQ(test.batchCycle, 71uz);
  EXPECT_EQ(driver.walkerJsons[0]["refinement"]["lastCheck"]["result"], "partialCrossingTimeout");
  EXPECT_FALSE(test.batchTotals.empty());
  EXPECT_TRUE(test.batchCounts.empty());
}

TEST(TMMC_HYBRID, fractional_deadline_scales_with_chain_length_and_caps_retry_credit)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_deadline"));
  for (auto [width, failures, units] :
       {std::array{4uz, 0uz, 2uz}, std::array{4uz, 1uz, 3uz}, std::array{4uz, 2uz, 4uz}, std::array{4uz, 3uz, 4uz},
        std::array{8uz, 0uz, 3uz}, std::array{16uz, 0uz, 4uz}, std::array{16uz, 3uz, 6uz}})
  {
    auto p = makeParameters();
    p.numberOfWindows = 1;
    p.windowTestCycles = 10;
    p.numberOfEquilibrationCycles = 100000;
    p.automaticWindows = p.automaticEquilibration = true;
    auto system = makeSwappingSystem(0, true, 10);
    system.tmmc.maxMacrostate = width;
    ParallelTMMC driver(system, {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    auto& test = driver.windowTravelTests.front();
    test.refining = true;
    test.failedTests = failures;
    test.startTest(p.windowTestCycles);  // A checkpoint using the old deadline.
    driver.numberOfStepsPerCycle = 1;
    test.cycles = 9;
    driver.performWalkerCycle(0, driver.simulationStage, 0, 10);
    EXPECT_TRUE(test.biasHeld);
    ASSERT_EQ(test.testCycles, units * 10uz);
    test.cycles = test.testCycles - 1uz;
    driver.performWalkerCycle(0, driver.simulationStage, 0, units * 10uz);
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(test.failedTests, failures + 1uz);
    EXPECT_TRUE(test.recoveryLink);
  }
}

// In a dense window a crossing can take several test lengths. A retry without one ends before the crossings of the
// walkers together could earn more time.
TEST(TMMC_HYBRID, an_integer_retry_lasts_four_test_lengths)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_integer_retry"));
  for (auto [failures, units] :
       {std::array{0uz, 1uz}, std::array{1uz, 4uz}, std::array{2uz, 4uz}, std::array{5uz, 4uz}})
  {
    auto p = makeParameters();
    p.numberOfWindows = 1;
    p.windowTestCycles = 10;
    p.numberOfEquilibrationCycles = 100000;
    p.automaticWindows = p.automaticEquilibration = true;
    ParallelTMMC driver(makeSwappingSystem(4), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(1);
    driver.numberOfStepsPerCycle = 1;
    auto& test = driver.windowTravelTests.front();
    test.refining = true;
    test.failedTests = failures;
    test.startTest(p.windowTestCycles);
    test.cycles = p.windowTestCycles - 1uz;
    driver.performWalkerCycle(0, driver.simulationStage, 0, p.windowTestCycles);
    if (failures)
    {
      ASSERT_TRUE(test.biasHeld);
      EXPECT_EQ(test.testCycles, units * p.windowTestCycles);
      test.cycles = test.testCycles - 1uz;
      driver.performWalkerCycle(0, driver.simulationStage, 0, units * p.windowTestCycles);
    }
    EXPECT_FALSE(test.biasHeld);
    EXPECT_EQ(test.failedTests, failures + 1uz);
    EXPECT_EQ(driver.walkerJsons[0]["failedCrossingTests"][0]["testCycles"], units * p.windowTestCycles);
  }
}

TEST(TMMC_HYBRID, second_fractional_retry_can_complete_four_slow_crossings)
{
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 500000;
  p.automaticWindows = p.automaticEquilibration = true;
  auto system = makeSwappingSystem(0, true, 10);
  system.tmmc.maxMacrostate = 4;
  ParallelTMMC driver(system, {300.0}, p);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  auto& m = driver.systems.front().tmmc;
  test.failedTests = 2;
  test.cycles = test.testCycles = p.windowTestCycles;
  for (auto cycle : {5000uz, 10000uz, 15000uz})
  {
    const double weight = static_cast<double>(cycle) / 100.0;
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(4 * weight, 0, 4 * weight));
    std::ranges::fill(m.cmatrix, double3(weight, 10 * weight, weight));
    driver.updateSharedBias(cycle);
  }
  ASSERT_TRUE(test.biasHeld);
  ASSERT_EQ(test.testCycles, 40000uz);
  // Replay endpoint visits every 25,000 cycles, including one on the final deadline.
  driver.numberOfStepsPerCycle = 0;
  test.visit(0, 0, 4);
  for (auto cycle = 1uz; cycle <= 100000uz; ++cycle)
  {
    if (cycle % 25000uz == 0uz) test.visit(cycle % 50000uz ? 4 : 0, 0, 4);
    driver.performWalkerCycle(0, driver.simulationStage, 0, 15000uz + cycle);
  }
  EXPECT_TRUE(test.passed);
  EXPECT_EQ(test.cycles, 100000uz);
  EXPECT_EQ(test.failedTests, 2uz);
}

TEST(TMMC_HYBRID, enabled_equilibration_exchanges_use_the_faster_clock_for_pair_parity)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_exchange_clock"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.swapEvery = 500;
  auto methane = makeSwappingSystem(0, true, 8);
  methane.tmmc.minMacrostate = 3;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  using Stage = ParallelTMMC::SimulationStage;
  driver.simulationStage = Stage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& lower = driver.systems[0].tmmc;
  lower.minMacrostate = 0;
  lower.maxMacrostate = 5;
  lower.initialize();
  EXPECT_EQ(driver.windowExchangeInterval(Stage::Equilibration), 50uz);
  EXPECT_EQ(driver.windowExchangeInterval(Stage::Production), 500uz);
  for (auto cycle : {49uz, 50uz, 100uz, 150uz}) driver.exchangeWindows(cycle);
  EXPECT_EQ(driver.equilibrationExchangeAttempts, 2uz);
  driver.windowTravelTests[0].startTest(p.windowTestCycles);
  driver.exchangeWindows(250);
  EXPECT_EQ(driver.equilibrationExchangeAttempts, 2uz);
  driver.swapEvery = 10;
  EXPECT_EQ(driver.windowExchangeInterval(Stage::Equilibration), 10uz);
  driver.swapEvery = 0;
  EXPECT_EQ(driver.windowExchangeInterval(Stage::Equilibration), 0uz);
  EXPECT_EQ(driver.windowExchangeInterval(Stage::Production), 0uz);
}

TEST(TMMC_HYBRID, passed_ceiling_exchanges_only_before_the_neighbour_freezes)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_ceiling_exchange"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.swapEvery = 1;
  auto methane = makeSwappingSystem(0, true, 10);
  methane.tmmc.minMacrostate = 3;  // Grow both configurations into the overlap.
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  auto& lower = driver.systems[0].tmmc;
  lower.minMacrostate = 0;
  lower.maxMacrostate = 5;
  lower.initialize();
  auto& upper = driver.windowTravelTests[1];
  upper.startTest(p.windowTestCycles);
  driver.adaptiveCeiling = driver.ceilingFinalized = true;
  driver.exchangeWindows(1);  // Upper test still in progress.
  EXPECT_EQ(driver.equilibrationExchangeAttempts, 0uz);
  upper.crossings = p.requiredWindowCrossings;
  upper.endCycle(false, p.requiredWindowCrossings, p.windowTestCycles);
  driver.exchangeWindows(3);
  EXPECT_EQ(driver.equilibrationExchangeAccepted, 1uz);
  EXPECT_TRUE(upper.passed && upper.biasHeld);
  EXPECT_EQ(upper.crossings, p.requiredWindowCrossings);
  driver.ceilingFinalized = false;
  driver.exchangeWindows(5);  // Parked.
  driver.ceilingFinalized = true;
  driver.windowTravelTests[0].startTest(p.windowTestCycles);
  driver.exchangeWindows(7);
  EXPECT_EQ(driver.equilibrationExchangeAttempts, 1uz);
}

TEST(TMMC_HYBRID, passed_neighbours_mix_on_both_sides_until_the_target_freezes)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_donors"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 3;
  p.swapEvery = 1;
  auto methane = makeSwappingSystem(0, true, 8);
  methane.tmmc.minMacrostate = 3;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(3);
  for (auto id : {0uz, 1uz, 2uz})
  {
    auto& m = driver.systems[id].tmmc;
    m.minMacrostate = id + 1;
    m.maxMacrostate = id + 5;
    m.initialize();
    auto& test = driver.windowTravelTests[id];
    test.refining = true;
    if (id == 1) continue;
    test.startTest(10);
    test.crossings = p.requiredWindowCrossings;
    test.endCycle(false, p.requiredWindowCrossings, 10);
    ASSERT_TRUE(test.passed);
  }
  driver.scheduleEquilibrationHelpers(1);
  EXPECT_TRUE(driver.equilibrationHelpers.empty());
  driver.exchangeWindows(1);
  driver.exchangeWindows(2);
  EXPECT_EQ(driver.equilibrationExchangeAccepted, 2uz);
  auto& target = driver.windowTravelTests[1];
  target.startTest(1);
  driver.exchangeWindows(3);
  driver.exchangeWindows(4);
  EXPECT_EQ(driver.equilibrationExchangeAttempts, 2uz);
  EXPECT_EQ(target.crossings, 0uz);
  target.endCycle(false, p.requiredWindowCrossings, 1);
  target.refining = false;
  ASSERT_EQ(target.failedTests, 1uz);
  driver.exchangeWindows(5);
  driver.exchangeWindows(6);
  EXPECT_EQ(driver.equilibrationExchangeAccepted, 4uz);
  for (auto id : {0uz, 2uz})
  {
    auto& donor = driver.windowTravelTests[id];
    donor.visit(0, 0, 1);
    donor.visit(1, 0, 1);
    EXPECT_EQ(donor.crossings, p.requiredWindowCrossings);
    EXPECT_TRUE(donor.passed && donor.biasHeld);
  }
  driver.swapEvery = 0;
  driver.scheduleEquilibrationHelpers(7);
  EXPECT_EQ(driver.equilibrationHelpers.size(), 2uz);
}

TEST(TMMC_HYBRID, failed_window_helpers_borrow_only_in_range_configurations_and_keep_the_target_bias)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_helper_sources"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 7;
  p.swapEvery = 50;
  auto methane = makeSwappingSystem(0, true, 8);
  methane.tmmc.minMacrostate = 3;
  methane.tmmc.maxMacrostate = 16;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(7);
  for (auto& test : driver.windowTravelTests) test.passed = test.biasHeld = true;
  auto& retry = driver.windowTravelTests[3];
  retry.passed = retry.biasHeld = false;
  retry.failedTests = 1;
  for (auto id : {2uz, 3uz, 4uz})
  {
    auto& s = driver.systems[id];
    auto& m = s.tmmc;
    m.minMacrostate = id - 1;
    m.maxMacrostate = id + 3;
    m.initialize();
    m.bias.front() = static_cast<double>(id);
    const auto bin = id == 3 ? 0uz : id;
    s.components[0].lambdaGC.currentBin = m.currentLambdaBin = bin;
    const auto slot = s.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, 0);
    for (auto& atom : s.spanOfMolecule(0, slot)) atom.setScaling(s.components[0].lambdaGC.lambdaValue());
    s.rebuildConfigurationDerivedState();
  }
  auto& owner = driver.systems[3].tmmc;
  owner.cmatrix.front().z = 17.0;
  driver.scheduleEquilibrationHelpers(100);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 4uz);
  const std::array expected{4uz, 0uz, 2uz, 0uz};
  for (std::size_t i = 0; i < expected.size(); ++i)
  {
    const auto& helper = driver.equilibrationHelpers[i];
    EXPECT_EQ(helper.target, 3uz);
    EXPECT_NE(helper.slot, 2uz);
    EXPECT_NE(helper.slot, 4uz);
    EXPECT_EQ(helper.system.components[0].lambdaGC.currentBin, expected[i]);
    EXPECT_EQ(helper.system.tmmc.currentLambdaBin, expected[i]);
    EXPECT_EQ(helper.system.tmmc.bias, owner.bias);
    EXPECT_EQ(helper.system.tmmc.cmatrix.front().z, 0.0);
  }
  EXPECT_EQ(owner.cmatrix.front().z, 17.0);
  EXPECT_EQ(driver.systems[4].components[0].lambdaGC.currentBin, 4uz);
  // The same helpers take the next test. The neighbours do not exchange during a test: their slots join it.
  retry.biasHeld = true;
  driver.scheduleEquilibrationHelpers(200);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 6uz);
  for (std::size_t i = 0; i < expected.size(); ++i)
  {
    EXPECT_TRUE(driver.equilibrationHelpers[i].tested);
    EXPECT_EQ(driver.equilibrationHelpers[i].system.components[0].lambdaGC.currentBin, expected[i]);
  }
  EXPECT_EQ(retry.testHelpers, 6uz);
  // Both donors are now at the upper wall with nonzero lambda.
  retry.biasHeld = false;
  owner.maxMacrostate = 3;
  owner.initialize();
  driver.scheduleEquilibrationHelpers(300);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 4uz);
  for (const auto& helper : driver.equilibrationHelpers)
    EXPECT_EQ(helper.system.components[0].lambdaGC.currentBin, 0uz);
}

// The helpers of a failed window start together, at the barrier that ends its test. A neighbour that has been in the
// overlap during the test, but is elsewhere at that barrier, still supplies its last state there. All helpers were
// copies of the walker that had failed.
TEST(TMMC_HYBRID, helpers_start_from_the_last_state_of_a_neighbour_in_the_overlap)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_recorded_sources"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 7;
  p.swapEvery = 50;
  auto methane = makeSwappingSystem(0, true, 8);
  methane.tmmc.minMacrostate = 3;
  methane.tmmc.maxMacrostate = 16;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(7);
  for (auto& test : driver.windowTravelTests) test.passed = test.biasHeld = true;
  auto place = [&](std::size_t id, std::size_t population, std::size_t bin)
  {
    auto& walker = driver.systems[id];
    auto state = makeSwappingSystem(population, true, 8);
    state.tmmc = std::move(walker.tmmc);
    walker = std::move(state);
    auto& m = walker.tmmc;
    m.minMacrostate = id - 1;
    m.maxMacrostate = id + 3;
    m.initialize();
    walker.components[0].lambdaGC.currentBin = m.currentLambdaBin = bin;
    const auto slot = walker.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, 0);
    for (auto& atom : walker.spanOfMolecule(0, slot)) atom.setScaling(walker.components[0].lambdaGC.lambdaValue());
    walker.rebuildConfigurationDerivedState();
  };
  place(2, 4, 2);
  place(3, 5, 0);
  place(4, 4, 4);
  auto& retry = driver.windowTravelTests[3];  // [2, 6]
  retry.passed = false;                       // The test is running, both neighbours are in the window.
  // Idle slots join the test, from the packings of the neighbours as well.
  driver.scheduleEquilibrationHelpers(100);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 6uz);
  for (const auto& helper : driver.equilibrationHelpers) EXPECT_TRUE(helper.tested && helper.travel.biasHeld);
  place(2, 1, 5);
  place(4, 7, 0);
  driver.scheduleEquilibrationHelpers(150);
  {
    std::ofstream out("recorded.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  ParallelTMMC restored(methane, {300.0}, p);
  {
    std::ifstream in("recorded.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restored;
  }
  for (ParallelTMMC* d : {&driver, &restored})
  {
    auto& test = d->windowTravelTests[3];
    test.biasHeld = false;
    test.failedTests = 1;
    d->scheduleEquilibrationHelpers(200);
    ASSERT_EQ(d->equilibrationHelpers.size(), 4uz);
    const std::array bins{4uz, 0uz, 2uz, 0uz};
    const std::array populations{4uz, 5uz, 4uz, 5uz};
    for (std::size_t i = 0; i < bins.size(); ++i)
    {
      const auto& helper = d->equilibrationHelpers[i];
      EXPECT_EQ(helper.target, 3uz);
      EXPECT_EQ(helper.system.components[0].lambdaGC.currentBin, bins[i]);
      EXPECT_EQ(helper.system.numberOfIntegerMoleculesPerComponent[0], populations[i]);
      EXPECT_EQ(helper.system.tmmc.bias, d->systems[3].tmmc.bias);
    }
    const auto& log = d->outputJson["output"]["tmmc"]["equilibrationHelpers"];
    EXPECT_EQ(log.back()["recordedState"], false);
    EXPECT_EQ(log[log.size() - 2uz]["recordedState"], true);
    EXPECT_EQ(log[log.size() - 2uz]["source"], 2uz);
    // Nothing is kept for a window that has passed.
    test.passed = test.biasHeld = true;
    d->scheduleEquilibrationHelpers(250);
    for (const auto& states : d->overlapStates) EXPECT_FALSE(states[0] || states[1]);
  }
}

// The helpers of a window that still explores its links were copies of its own walker, all at one place. Every other
// one starts from a neighbouring window, whose states lie at the ends of this one, so that it fills from both sides.
TEST(TMMC_HYBRID, helpers_of_an_exploring_window_start_from_its_neighbours_too)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_exploring_sources"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 5;
  auto methane = makeSwappingSystem();
  methane.tmmc.maxMacrostate = 24;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(5);
  for (auto& test : driver.windowTravelTests) test.passed = test.biasHeld = true;
  const std::array<std::pair<std::size_t, std::size_t>, 5> bounds{{{0, 5}, {3, 8}, {6, 18}, {16, 21}, {19, 24}}};
  auto place = [&](std::size_t id, std::size_t population)
  {
    auto matrix = std::move(driver.systems[id].tmmc);
    driver.systems[id] = makeSwappingSystem(population);
    auto& m = driver.systems[id].tmmc = std::move(matrix);
    std::tie(m.minMacrostate, m.maxMacrostate) = bounds[id];
    m.initialize();
  };
  for (auto [id, population] : {std::pair{0uz, 2uz}, {1uz, 7uz}, {2uz, 9uz}, {3uz, 17uz}, {4uz, 22uz}})
    place(id, population);
  // The walker of [6, 18] is at 9 molecules and has not found counts on all links. Its neighbours are at 7 and 17.
  auto& test = driver.windowTravelTests[2];
  test = {};
  driver.scheduleEquilibrationHelpers(100);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 4uz);
  std::multiset<std::size_t> populations;
  for (const auto& helper : driver.equilibrationHelpers)
  {
    EXPECT_EQ(helper.target, 2uz);
    EXPECT_FALSE(helper.tested);
    EXPECT_EQ(helper.system.tmmc.minMacrostate, 6uz);
    EXPECT_EQ(helper.system.tmmc.maxMacrostate, 18uz);
    EXPECT_EQ(helper.system.tmmc.bias, driver.systems[2].tmmc.bias);
    populations.insert(helper.system.numberOfIntegerMoleculesPerComponent[0]);
  }
  EXPECT_EQ(populations, (std::multiset<std::size_t>{7, 9, 9, 17}));
  // Neither the window's own walker nor those of its neighbours have changed.
  EXPECT_EQ(driver.systems[1].numberOfIntegerMoleculesPerComponent[0], 7uz);
  EXPECT_EQ(driver.systems[2].numberOfIntegerMoleculesPerComponent[0], 9uz);
  EXPECT_EQ(driver.systems[3].numberOfIntegerMoleculesPerComponent[0], 17uz);

  // A refinement that does not wait for counts keeps the copies of its own walker, as before.
  driver.equilibrationHelpers.clear();
  test.refining = true;
  test.refinementStart = test.batchCycle = 200;
  driver.scheduleEquilibrationHelpers(200);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 4uz);
  for (const auto& helper : driver.equilibrationHelpers)
    EXPECT_EQ(helper.system.numberOfIntegerMoleculesPerComponent[0], 9uz);
}

// A refinement that waits for counts on some link has all of its walkers in one packing, because its helpers were copies
// of its own walker. After the longest batch they start again, every other one from the packing of a neighbour.
TEST(TMMC_HYBRID, helpers_of_a_refinement_that_waits_for_counts_start_again_from_the_neighbours)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_waiting_refinement"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 7;
  auto methane = makeSwappingSystem(0, true, 8);
  methane.tmmc.minMacrostate = 3;
  methane.tmmc.maxMacrostate = 16;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(7);
  for (auto& test : driver.windowTravelTests) test.passed = test.biasHeld = true;
  auto place = [&](std::size_t id, std::size_t population)
  {
    auto& walker = driver.systems[id];
    auto state = makeSwappingSystem(population, true, 8);
    state.tmmc = std::move(walker.tmmc);
    walker = std::move(state);
    auto& m = walker.tmmc;
    m.minMacrostate = id - 1;
    m.maxMacrostate = id + 3;
    m.initialize();
    walker.rebuildConfigurationDerivedState();
  };
  place(2, 3);
  place(3, 6);
  place(4, 4);
  auto& test = driver.windowTravelTests[3];  // [2, 6]
  test.passed = test.biasHeld = false;
  test.refining = true;
  auto populations = [&]
  {
    std::vector<std::size_t> result;
    for (const auto& helper : driver.equilibrationHelpers)
    {
      EXPECT_EQ(helper.target, 3uz);
      EXPECT_FALSE(helper.tested);
      result.push_back(helper.system.numberOfIntegerMoleculesPerComponent[0]);
    }
    return result;
  };
  auto events = [&] { return driver.outputJson["output"]["tmmc"]["equilibrationHelpers"].size(); };

  // Copies of the walker itself, as long as the batches complete or the longest one can still do so.
  const std::vector<std::size_t> own(6uz, 6uz);
  for (const std::size_t cycle : {0uz, 20000uz, 40000uz})
  {
    driver.scheduleEquilibrationHelpers(cycle);
    EXPECT_EQ(populations(), own);
  }
  EXPECT_EQ(events(), 6uz);

  // The lower neighbour leaves the overlap just before the helpers start again: its last state there is used.
  place(2, 1);
  driver.scheduleEquilibrationHelpers(40100);
  const std::vector<std::size_t> mixed{4, 6, 3, 6, 4, 6};
  EXPECT_EQ(populations(), mixed);
  EXPECT_EQ(events(), 18uz);

  // The new helpers get the same time to add their counts. After that they start again if the window still waits.
  for (const std::size_t cycle : {40200uz, 60000uz, 80000uz}) driver.scheduleEquilibrationHelpers(cycle);
  EXPECT_EQ(events(), 18uz);
  driver.scheduleEquilibrationHelpers(80100);
  EXPECT_EQ(events(), 30uz);

  // A new batch ends the wait, however long the helpers have been running.
  test.batchCycle = 100000;
  driver.scheduleEquilibrationHelpers(140000);
  EXPECT_EQ(events(), 30uz);

  // Without a neighbour in the overlap another start would only repeat the same packing.
  place(4, 7);
  driver.overlapStates.clear();
  driver.scheduleEquilibrationHelpers(140100);
  EXPECT_EQ(events(), 30uz);
}

TEST(TMMC_HYBRID, crossings_count_when_made_by_the_walker_or_by_two_walkers)
{
  WindowTravelTest test;
  auto travelled = [&](std::size_t total, std::size_t byHelpers, std::size_t helpers)
  {
    test.crossings = total;
    test.helperCrossings = byHelpers;
    test.helperWalkers = helpers;
    return test.travelled(4);
  };
  EXPECT_FALSE(travelled(3, 0, 0));
  EXPECT_TRUE(travelled(4, 0, 0));
  EXPECT_FALSE(travelled(9, 9, 1));  // One helper in a favourable packing.
  EXPECT_TRUE(travelled(4, 4, 2));
  EXPECT_TRUE(travelled(4, 3, 1));  // The walker and one helper.
  EXPECT_FALSE(travelled(3, 2, 2));
}

// The helpers that refined the bias of a window take its crossing test along with its own walker.
TEST(TMMC_HYBRID, helpers_share_the_crossing_test_of_their_window)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_shared_test"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 4;
  p.requiredWindowCrossings = 4;
  p.numberOfEquilibrationCycles = 1000000;
  auto methane = makeSwappingSystem();
  methane.tmmc.maxMacrostate = 16;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(4);
  for (std::size_t id = 0; id < 4uz; ++id)
  {
    System state = makeSwappingSystem(3uz * id + 2uz);
    driver.systems[id].exchangeConfiguration(state);
    driver.systems[id].invalidateCellList();
    driver.systems[id].rebuildConfigurationDerivedState();
    auto& m = driver.systems[id].tmmc;
    m.minMacrostate = 3uz * id;
    m.maxMacrostate = 3uz * id + 5uz;
    m.initialize();
  }
  for (auto id : {0uz, 1uz, 2uz}) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
  auto& test = driver.windowTravelTests[3];
  test.refining = true;
  driver.scheduleEquilibrationHelpers(100);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 3uz);
  for (const auto& helper : driver.equilibrationHelpers) EXPECT_FALSE(helper.tested || helper.travel.biasHeld);
  test.startTest(1000);
  driver.scheduleEquilibrationHelpers(200);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 3uz);
  ASSERT_EQ(test.testHelpers, 3uz);

  // Visits by a helper: to an end, and across.
  auto cross = [](ParallelTMMC& d, std::size_t index, std::size_t crossings, std::size_t samples)
  {
    auto& travel = d.equilibrationHelpers[index].travel;
    ASSERT_TRUE(travel.biasHeld);
    if (travel.lastEnd == WindowTravelTest::End::None) travel.visit(9, 9, 14);
    for (std::size_t i = 0; i < crossings; ++i)
      travel.visit(travel.lastEnd == WindowTravelTest::End::Lower ? 14 : 9, 9, 14);
    travel.heldSamples += samples;
  };
  test.heldSamples = 100;
  cross(driver, 0, 3, 50);
  cross(driver, 1, 0, 30);
  driver.collectEquilibrationHelpers();
  EXPECT_EQ(test.crossings, 3uz);
  EXPECT_EQ(test.helperCrossings, 3uz);
  EXPECT_EQ(test.helperWalkers, 1uz);
  EXPECT_EQ(test.heldSamples, 180uz);
  driver.collectEquilibrationHelpers();  // Nothing counts twice.
  EXPECT_EQ(test.crossings, 3uz);
  EXPECT_EQ(test.heldSamples, 180uz);
  cross(driver, 0, 2, 0);
  driver.collectEquilibrationHelpers();
  EXPECT_EQ(test.crossings, 5uz);
  EXPECT_FALSE(test.passed);  // All by one helper.
  driver.scheduleEquilibrationHelpers(300);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 3uz);
  EXPECT_EQ(test.testHelpers, 3uz);

  // The state of the test goes through the checkpoint, with the end that each helper visited last.
  {
    std::ofstream out("shared.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  ParallelTMMC restored(methane, {300.0}, p);
  {
    std::ifstream in("shared.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restored;
  }
  for (ParallelTMMC* d : {&driver, &restored})
  {
    auto& shared = d->windowTravelTests[3];
    ASSERT_EQ(d->equilibrationHelpers.size(), 3uz);
    EXPECT_EQ(shared, test);
    auto& second = d->equilibrationHelpers[1];
    EXPECT_EQ(second.travel.lastEnd, WindowTravelTest::End::Lower);
    cross(*d, 1, 1, 0);
  }
  driver.collectEquilibrationHelpers();
  restored.collectEquilibrationHelpers();
  for (ParallelTMMC* d : {&driver, &restored})
  {
    const auto& shared = d->windowTravelTests[3];
    EXPECT_TRUE(shared.passed && shared.biasHeld);
    EXPECT_EQ(shared.crossings, 6uz);
    EXPECT_EQ(shared.helperWalkers, 2uz);
    d->scheduleEquilibrationHelpers(400);
    EXPECT_TRUE(d->equilibrationHelpers.empty());
    EXPECT_TRUE(d->untravelledWalkers().empty());
  }
}

TEST(TMMC_HYBRID, the_walker_of_a_window_takes_over_a_configuration_that_crossed)
{
  for (const bool own : {false, true})
  {
    SCOPED_TRACE(own);
    ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_takeover"));
    auto p = makeParameters();
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = p.numberOfThreads = 3;
    p.requiredWindowCrossings = 4;
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(3);
    for (std::size_t id = 0; id < 3uz; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      m.minMacrostate = 2uz * id;
      m.maxMacrostate = 2uz * id + 4uz;
      m.initialize();
    }
    for (auto id : {1uz, 2uz}) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
    auto& test = driver.windowTravelTests[0];
    test.refining = true;
    test.startTest(1000);
    driver.scheduleEquilibrationHelpers(100);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 2uz);
    ASSERT_EQ(driver.systems[0].numberOfIntegerMoleculesPerComponent[0], 0uz);
    for (auto& helper : driver.equilibrationHelpers)
    {
      System state = makeSwappingSystem(3);
      helper.system.exchangeConfiguration(state);
      helper.system.invalidateCellList();
      helper.system.rebuildConfigurationDerivedState();
      for (auto n : {0uz, 4uz, 0uz}) helper.travel.visit(n, 0, 4);
    }
    if (own)
      for (auto n : {0uz, 4uz}) test.visit(n, 0, 4);
    const auto bias = driver.systems[0].tmmc.bias;
    driver.collectEquilibrationHelpers();
    EXPECT_TRUE(test.passed);
    auto& walker = driver.systems[0];
    EXPECT_EQ(walker.numberOfIntegerMoleculesPerComponent[0], own ? 0uz : 3uz);
    EXPECT_EQ(walker.tmmc.bias, bias);
    EXPECT_NEAR(walker.runningEnergies.potentialEnergy(), walker.computeTotalEnergies().potentialEnergy(), 1.e-8);
    driver.performWalkerCycle(0, driver.simulationStage, 0, 101);
    EXPECT_NEAR(walker.runningEnergies.potentialEnergy(), walker.computeTotalEnergies().potentialEnergy(), 1.e-8);
  }
}

TEST(TMMC_HYBRID, helpers_restart_after_a_test_without_a_crossing_and_stay_after_a_partial_one)
{
  for (const std::size_t crossings : {0uz, 1uz})
  {
    SCOPED_TRACE(crossings);
    ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_failed_shared"));
    auto p = makeParameters();
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = p.numberOfThreads = 3;
    p.requiredWindowCrossings = 4;
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.windowTravelTests.resize(3);
    for (std::size_t id = 0; id < 3uz; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      m.minMacrostate = 2uz * id;
      m.maxMacrostate = 2uz * id + 4uz;
      m.initialize();
    }
    for (auto id : {1uz, 2uz}) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
    auto& test = driver.windowTravelTests[0];
    test.refining = true;
    driver.scheduleEquilibrationHelpers(100);
    test.startTest(1);
    driver.scheduleEquilibrationHelpers(200);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 2uz);
    const std::array rngs{driver.equilibrationHelpers[0].rng, driver.equilibrationHelpers[1].rng};
    auto& travel = driver.equilibrationHelpers[0].travel;
    travel.visit(0, 0, 4);
    if (crossings) travel.visit(4, 0, 4);
    travel.heldSamples = 10;
    driver.collectEquilibrationHelpers();
    test.endCycle(false, 4, 1);
    ASSERT_EQ(test.failedTests, 1uz);
    // Counts from the rest of the interval in which the test ended.
    driver.equilibrationHelpers[1].travel.heldSamples = 7;
    driver.collectEquilibrationHelpers();
    driver.collectEquilibrationHelpers();
    EXPECT_EQ(test.failedSamples, 17uz);
    EXPECT_EQ(test.failedCrossings, crossings);
    driver.scheduleEquilibrationHelpers(300);
    ASSERT_EQ(driver.equilibrationHelpers.size(), 2uz);
    for (std::size_t i = 0; i < 2uz; ++i)
    {
      const auto& helper = driver.equilibrationHelpers[i];
      EXPECT_FALSE(helper.tested || helper.crossed || helper.travel.biasHeld);
      EXPECT_EQ(helper.rng == rngs[i], crossings == 1uz);
    }
  }
}

// A test that starts early does not keep the helpers that the other windows need.
TEST(TMMC_HYBRID, a_crossing_test_keeps_a_share_of_the_helpers)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_share"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 6;
  auto methane = makeSwappingSystem();
  methane.tmmc.maxMacrostate = 20;
  ParallelTMMC driver(methane, {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(6);
  for (std::size_t id = 0; id < 6uz; ++id)
  {
    auto& m = driver.systems[id].tmmc;
    m.minMacrostate = 3uz * id;
    m.maxMacrostate = 3uz * id + 5uz;
    m.initialize();
  }
  for (std::size_t id = 1; id < 6uz; ++id)
    driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
  driver.windowTravelTests[0].refining = true;
  driver.scheduleEquilibrationHelpers(100);
  auto helpersOf = [&](std::size_t id)
  { return std::ranges::count(driver.equilibrationHelpers, id, &ParallelTMMC::ProductionHelper::target); };
  ASSERT_EQ(helpersOf(0), 5);
  // A second window opens again. Its own walker takes one of the threads.
  driver.windowTravelTests[5] = {};
  driver.windowTravelTests[0].startTest(10000);
  driver.scheduleEquilibrationHelpers(200);
  EXPECT_EQ(driver.equilibrationHelpers.size(), 4uz);
  EXPECT_EQ(helpersOf(0), 3);
  EXPECT_EQ(helpersOf(5), 1);
  // Without another window that needs them, all take the test.
  driver.windowTravelTests[5].passed = driver.windowTravelTests[5].biasHeld = true;
  driver.scheduleEquilibrationHelpers(300);
  EXPECT_EQ(helpersOf(0), 5);
  for (const auto& helper : driver.equilibrationHelpers) EXPECT_TRUE(helper.tested);
}

TEST(TMMC_HYBRID, an_equilibration_at_its_limit_can_be_extended_from_the_restart_file)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_extend"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 2;
  p.numberOfEquilibrationCycles = 40;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  ASSERT_EQ(driver.writeBinaryRestartEvery, 0uz);
  EXPECT_THROW(driver.run(), std::runtime_error);
  // The checkpoint is there without periodic ones.
  ASSERT_TRUE(std::filesystem::exists("restart_data.bin"));
  ParallelTMMC restored(makeSwappingSystem(), {300.0}, p);
  readBinaryRestartFile(restored, "restart_data.bin");
  EXPECT_EQ(restored.numberOfEquilibrationCycles, 40uz);
  EXPECT_EQ(restored.cyclesCompletedThisStage, 40uz);
  restored.extendEquilibration(20);
  EXPECT_EQ(restored.numberOfEquilibrationCycles, 40uz);
  restored.extendEquilibration(90);
  EXPECT_EQ(restored.numberOfEquilibrationCycles, 90uz);
  EXPECT_THROW(restored.run(), std::runtime_error);
  EXPECT_EQ(restored.cyclesCompletedThisStage, 90uz);
  // One that has converged ended below its limit and stays finished, as does a run in production.
  for (auto& test : restored.windowTravelTests) test.passed = test.biasHeld = test.pooledBias = true;
  ASSERT_TRUE(restored.equilibrationHasConverged());
  restored.extendEquilibration(200);
  EXPECT_EQ(restored.numberOfEquilibrationCycles, 90uz);
  for (auto& test : restored.windowTravelTests) test.passed = false;
  restored.simulationStage = ParallelTMMC::SimulationStage::Production;
  restored.extendEquilibration(200);
  EXPECT_EQ(restored.numberOfEquilibrationCycles, 90uz);
}

// The windows of an adaptive range can pass their tests before anything has shown that the range ends high enough. The
// stage goes on for that check while it has cycles left. A run that was stopped there and is started with a larger
// limit has not finished its equilibration: it was taken to have, and the limit stayed as it was.
TEST(TMMC_HYBRID, an_equilibration_whose_ceiling_is_not_checked_can_be_extended)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_extend_ceiling"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 2;
  p.numberOfEquilibrationCycles = 40;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.assign(driver.systems.size(), WindowTravelTest{});
  for (auto& test : driver.windowTravelTests) test.passed = test.biasHeld = test.pooledBias = true;
  ASSERT_TRUE(driver.equilibrationHasConverged());
  auto& stats = driver.outputJson["output"]["tmmc"];
  if (stats.is_null()) stats = nlohmann::json::object();

  driver.cyclesCompletedThisStage = 20;
  driver.hybridTM = driver.adaptiveCeiling = true;
  driver.ceilingLimit = driver.maxMacrostate + 10uz;
  for (const char* key : {"closedCeiling", "missingLoading", "ceilingUpdates"}) stats.erase(key);
  driver.extendEquilibration(90);
  EXPECT_EQ(driver.numberOfEquilibrationCycles, 90uz);
  // at its limit the stage ends without the check, as 'runStage' has it, and is finished
  driver.cyclesCompletedThisStage = 90;
  driver.extendEquilibration(200);
  EXPECT_EQ(driver.numberOfEquilibrationCycles, 90uz);
  // and so is one whose range has been checked, and one whose range was given
  driver.cyclesCompletedThisStage = 20;
  stats["missingLoading"] = {{"maximum", driver.maxMacrostate}};
  driver.extendEquilibration(200);
  EXPECT_EQ(driver.numberOfEquilibrationCycles, 90uz);
  stats.erase("missingLoading");
  driver.adaptiveCeiling = false;
  driver.extendEquilibration(200);
  EXPECT_EQ(driver.numberOfEquilibrationCycles, 90uz);
}

// The lambda grid is checked after one, two and four intervals of the limit that the equilibration started with. Taken
// from a larger limit the checks came back at later cycles, where a change of the grid clears the counts and the
// crossing tests of its temperature, also the ones that had passed.
TEST(TMMC_HYBRID, an_extended_equilibration_keeps_the_schedule_of_its_lambda_grid_checks)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_extend_grid"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = true;
  p.numberOfWindows = 1;
  p.numberOfEquilibrationCycles = 40;
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  driver.setup();
  ASSERT_TRUE(driver.sharedBias);
  ASSERT_GE(driver.systems.front().tmmc.lambdaBinCount(), 3uz);
  // An equilibration at its limit, as a restart file of an earlier version has it: without a record of the schedule.
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.cyclesCompletedThisStage = 40;
  driver.windowTravelTests.assign(driver.systems.size(), WindowTravelTest{});
  ASSERT_FALSE(driver.equilibrationHasConverged());
  auto& stats = driver.outputJson["output"]["tmmc"];
  ASSERT_FALSE(stats.contains("lambdaGridInterval"));
  driver.extendEquilibration(400);
  ASSERT_EQ(driver.numberOfEquilibrationCycles, 400uz);
  // 40 cycles: a pooled update every 40 / 16 = 2 cycles, with checks after 2, 4 and 8 cycles. The interval of 400
  // cycles is 25, with checks at cycles 50 and 100 that the run would still meet.
  ASSERT_TRUE(stats.contains("lambdaGridInterval"));
  EXPECT_EQ(stats["lambdaGridInterval"].get<std::size_t>(), 2uz);
  driver.extendEquilibration(4000);
  ASSERT_EQ(driver.numberOfEquilibrationCycles, 4000uz);
  EXPECT_EQ(stats["lambdaGridInterval"].get<std::size_t>(), 2uz);
}

// With fewer production cycles than blocks the first block boundaries coincide at cycle zero, and the first cycle is
// not in block 0. No snapshot of nothing is put in front of it: every block holds the counts of a cycle.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, fewer_production_cycles_than_blocks_leave_no_empty_block)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_short_production"));
  auto p = makeParameters();
  p.numberOfBlocks = 5;
  p.numberOfProductionCycles = 2;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.runStage(ParallelTMMC::SimulationStage::Production, 2uz);
  ASSERT_EQ(driver.blockCollectionMatrices.size(), driver.systems.size());
  for (const auto& snapshots : driver.blockCollectionMatrices) EXPECT_EQ(snapshots.size(), 2uz);
}

// Production has no use for the counts of failed tests. An equilibration that continues from its limit still needs
// them.
TEST(TMMC_HYBRID, retained_counts_last_until_the_equilibration_converges)
{
  for (const bool converged : {false, true})
  {
    SCOPED_TRACE(converged);
    ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_retained_end"));
    auto p = makeParameters();
    p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
    p.numberOfWindows = p.numberOfThreads = 2;
    p.numberOfEquilibrationCycles = 40;
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    EXPECT_THROW(driver.run(), std::runtime_error);
    ParallelTMMC restored(makeSwappingSystem(), {300.0}, p);
    readBinaryRestartFile(restored, "restart_data.bin");
    restored.extendEquilibration(90);
    ASSERT_EQ(restored.numberOfEquilibrationCycles, 90uz);
    // (at a reference of its own, so that no window uses it)
    RetainedLink record;
    record.counts = {8.0, 8.0, 1000.0, 1000.0};
    record.counts.fugacityRatio = 3.0;
    restored.retainedLinks.assign(1, std::vector<RetainedLink>(2, record));
    if (converged)
      for (auto& test : restored.windowTravelTests) test.passed = test.biasHeld = test.pooledBias = true;
    ASSERT_EQ(restored.equilibrationHasConverged(), converged);
    restored.runStage(ParallelTMMC::SimulationStage::Equilibration, 90);
    EXPECT_EQ(restored.retainedLinks.empty(), converged);
    if (converged) continue;
    ParallelTMMC again(makeSwappingSystem(), {300.0}, p);
    readBinaryRestartFile(again, "restart_data.bin");
    EXPECT_EQ(again.cyclesCompletedThisStage, 90uz);
    ASSERT_FALSE(again.retainedLinks.empty());
    EXPECT_EQ(again.retainedLinks[0][1], record);
  }
}

TEST(TMMC_HYBRID, idle_slots_can_help_unsplit_parents_but_never_held_tests)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_parent_helpers"));
  auto p = makeParameters();
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.numberOfWindows = p.numberOfThreads = 4;
  p.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(4);
  driver.refineWindows(20000);
  ASSERT_EQ(driver.systems[2].tmmc.minMacrostate, driver.systems[3].tmmc.minMacrostate);
  ASSERT_EQ(driver.systems[2].tmmc.maxMacrostate, driver.systems[3].tmmc.maxMacrostate);
  for (auto id : {0uz, 1uz}) driver.windowTravelTests[id].passed = driver.windowTravelTests[id].biasHeld = true;
  driver.scheduleEquilibrationHelpers(20000);
  ASSERT_EQ(driver.equilibrationHelpers.size(), 2uz);
  EXPECT_EQ(driver.equilibrationHelpers[0].target, 2uz);
  EXPECT_EQ(driver.equilibrationHelpers[1].target, 3uz);
  for (auto id : {2uz, 3uz}) driver.windowTravelTests[id].startTest(10000);
  driver.scheduleEquilibrationHelpers(20100);
  EXPECT_TRUE(driver.equilibrationHelpers.empty());
}

TEST(TMMC_HYBRID, ceiling_checks_are_independent_of_fast_bias_updates)
{
  for (auto [start, limit, first, last] : {std::array{4000uz, 40000uz, 5000uz, 15000uz},
                                          std::array{19000uz, 26309uz, 20000uz, 26309uz}})
  {
    ScopedCurrentPath scratch(scratchDirectory("tmmc_hybrid_ceiling_cadence"));
    auto p = makeParameters();
    p.numberOfWindows = 1;
    p.numberOfEquilibrationCycles = limit;
    p.automaticWindows = p.automaticEquilibration = true;
    p.requiredWindowCrossings = 1000000;
    p.tmmcUpdateEvery = 8 * 103;  // Pool every 103 cycles, off the 5000-cycle grid.
    p.writeBinaryRestartEvery = 0;
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    driver.setup();
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.cyclesCompletedThisStage = start;
    driver.adaptiveCeiling = driver.ceilingFinalized = true;
    driver.ceilingLimit = 12;
    driver.denseScoutDone = true;  // Isolate cadence from the separate dense-start scout.
    driver.nitrogenBETFillingCeiling.emplace();
    driver.nitrogenBETFillingCeiling->maxMacrostate = 8;
    driver.nitrogenBETFillingCeiling->saturationPressure = driver.referencePressure;
    driver.windowTravelTests.resize(1);
    driver.windowTravelTests[0].startTest(100000);
    auto& m = driver.systems.front().tmmc;
    std::ranges::fill(m.cmatrix, double3(1000000, 0, 1000000));
    driver.runStage(driver.simulationStage, limit);
    const auto& checks = driver.outputJson["output"]["tmmc"]["ceilingSafetyChecks"];
    // The final off-cadence check still reports an unsafe wall but
    // cannot invalidate the window when there is no time to qualify.
    ASSERT_GE(checks.size(), 3uz);
    EXPECT_EQ(checks[0]["cycle"], first);
    EXPECT_EQ(checks[1]["cycle"], first + 5000uz);
    EXPECT_EQ(checks[2]["cycle"], last);
    if (last == limit)
    {
      EXPECT_EQ(checks[2]["timeForGrowth"], false);
      EXPECT_EQ(driver.maxMacrostate, 8uz);
      EXPECT_GT(driver.lastCeilingProbability, 1.e-4);
      EXPECT_FALSE(driver.equilibrationHasConverged());
      continue;
    }
    EXPECT_EQ(checks[2]["unsafeChecks"], 3uz);
    const auto& updates = driver.outputJson["output"]["tmmc"]["ceilingUpdates"];
    ASSERT_EQ(updates.size(), 1uz);
    EXPECT_EQ(updates[0]["cycle"], last);
    for (std::size_t i = 3; i < checks.size(); ++i)
    {
      EXPECT_EQ(checks[i]["maximum"], 12uz);
      EXPECT_EQ(checks[i]["cycle"].get<std::size_t>() % 5000uz, 0uz);
    }
    EXPECT_EQ(driver.maxMacrostate, 12uz);
  }
}

TEST(TMMC_MIXED, freezes_diagonal_weights_per_temperature_and_rejects_rare_events)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_precision"));
  auto p = makeParameters();
  p.combinePathways = true;
  p.numberOfWindows = 1;
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0, 310.0}, p);
  driver.setup();
  for (auto& walker : driver.systems)
  {
    auto& m = walker.tmmc;
    // Each directional fractional mean has variance proxy (200/100 - 1)/199.
    m.cmatrix.assign(m.cmatrix.size(), double3(100, 200, 100));
    m.lambdaAttempts.assign(m.cmatrix.size(), double3(200, 0, 200));
    m.chainSquares.assign(m.cmatrix.size(), double3(100, 0, 100));
    // Direct row totals are 200. The same variance applies on this path.
    m.directCBMC.assign(m.directCBMC.size(), double3(100, 0, 100));
    m.directSquares.assign(m.directCBMC.size(), double3(100, 0, 100));
    m.directCBMC[1] = double3(100, 99, 1);
    m.directSquares[1].z = 1;
    m.chainSquares[2 * m.lambdaBinCount()].z = 1;
    m.cmatrix[2 * m.lambdaBinCount()].z = 1;
  }
  driver.systems.back().tmmc.directSquares.front().z = 50;
  driver.runStage(ParallelTMMC::SimulationStage::Production, 2uz);
  ASSERT_EQ(driver.directWeights.size(), 2uz);
  const auto& first = driver.systems.front().tmmc;
  const double bins = static_cast<double>(first.lambdaBinCount());
  EXPECT_NEAR(driver.directWeights[0][0], bins / (bins + 1), 1.e-12);
  EXPECT_NEAR(driver.directWeights[1][0], bins / (bins + 0.5), 1.e-12);
  EXPECT_EQ(driver.directWeights[0][1], 0.0);
  EXPECT_EQ(driver.directWeights[0][2], 1.0);
  EXPECT_TRUE(first.chainSquares.empty());
  EXPECT_TRUE(first.directSquares.empty());
}

TEST(TMMC_MIXED, jackknife_keeps_both_paths_and_rejects_missing_contributions)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_jackknife"));
  auto p = makeParameters();
  p.combinePathways = true;
  p.numberOfWindows = 1;
  p.numberOfBlocks = 3;
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  driver.setup();
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  driver.directWeights = {std::vector<double>(m.directCBMC.size() - 1uz, 0.25)};
  m.lambdaAttempts.resize(m.cmatrix.size());
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
  {
    for (auto& row : m.lambdaAttempts) row += double3(100, 0, 100);
    for (auto& row : m.cmatrix) row += double3(50, 100, 50);
    for (auto& row : m.directCBMC) row += double3(50, 100, 50);
    // Only the first block supports direct insertion at N=0.
    if (b > 0) m.directCBMC.front() += double3(0, 50, -50);
    driver.blockCollectionMatrices.front().push_back(driver.productionCollectionMatrix(0));
  }
  std::vector<double> weights;
  auto full = driver.pooledLogPi(0, std::nullopt, false, false, nullptr, {}, nullptr, {}, &weights);
  EXPECT_EQ(weights, driver.directWeights.front());
  EXPECT_NEAR(full[1], -0.25 * std::log(3.0), 1.e-12);
  auto supported = driver.pooledLogPi(0, 1, true, false, nullptr, {}, nullptr, {}, &weights);
  EXPECT_NEAR(supported[1], -0.25 * std::log(2.0), 1.e-12);
  auto missing = driver.pooledLogPi(0, 0, true, false, nullptr, {}, nullptr, {}, &weights);
  EXPECT_LT(missing.front(), -1.e299);
}

// Without 'combinePathways' the direct increment is a fallback for a fractional link that is not measured. The full
// estimate below has every fractional link, the one at N = 0 from the first block alone: a replicate without that
// block has a gap there. It took the direct increment, and the error bar held the difference of two estimators.
TEST(TMMC_MIXED, a_jackknife_replicate_does_not_fall_back_where_the_full_estimate_did_not)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_jackknife_fallback"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.numberOfBlocks = 3;
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  ASSERT_FALSE(driver.combinePathways);
  driver.setup();
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  m.lambdaAttempts.resize(m.cmatrix.size());
  const std::size_t bins = m.lambdaBinCount();
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
  {
    for (auto& row : m.lambdaAttempts) row += double3(100, 0, 100);
    for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
    {
      // Only the first block has fractional transitions between N = 0 and N = 1.
      const bool missing = b > 0 && i < bins;
      m.cmatrix[i] += missing ? double3(0, 200, 0) : double3(50, 100, 50);
    }
    for (auto& row : m.directCBMC) row += double3(20, 120, 60);
    // No block has fractional transitions between N = 1 and N = 2: there the full estimate is the direct one.
    // (the row at the start of the path also holds the way back to N = 0)
    for (std::size_t i = bins + 1; i < 2 * bins; ++i) m.cmatrix[i] = double3(0, 200, 0);
    driver.blockCollectionMatrices.front().push_back(driver.productionCollectionMatrix(0));
  }
  std::vector<double> weights;
  const auto full = driver.pooledLogPi(0, std::nullopt, false, false, nullptr, {}, nullptr, {}, &weights);
  ASSERT_GE(weights.size(), 3uz);
  EXPECT_EQ(weights[0], 0.0);
  EXPECT_EQ(weights[1], 1.0);
  EXPECT_EQ(weights[2], 0.0);
  EXPECT_GT(full.front(), -1.e299);
  EXPECT_GT(full.back(), -1.e299);

  std::vector<std::size_t> gaps;
  const auto missing =
      driver.pooledLogPi(0, 0, true, false, nullptr, {}, nullptr, {}, &weights, &gaps);
  EXPECT_EQ(gaps, (std::vector<std::size_t>{0uz}));
  EXPECT_LT(missing.front(), -1.e299);
  // The replicates that keep the block have the estimate of all of them.
  gaps.clear();
  const auto supported =
      driver.pooledLogPi(0, 1, true, false, nullptr, {}, nullptr, {}, &weights, &gaps);
  EXPECT_TRUE(gaps.empty());
  EXPECT_GT(supported.front(), -1.e299);
}

// A step of the fractional chain that the walker of a window has not taken is not waited for when its helpers have: they
// are independent samples of the same window at the same bias. It was waited for in a window with direct insertions
// beside its chain, whose direct counts say nothing about the chain.
TEST(TMMC_MIXED, a_fractional_step_that_the_helpers_have_measured_does_not_extend_the_window)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_helper_steps"));
  auto p = makeParameters();
  p.automaticProduction = true;
  p.numberOfWindows = 1;
  p.numberOfBlocks = 3;
  p.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.productionTravel.resize(1);
  driver.productionTravel.front().crossings = p.requiredWindowCrossings;
  auto& m = driver.systems.front().tmmc;
  ASSERT_FALSE(m.directCBMC.empty());
  driver.productionStartCollectionMatrices = {m.cmatrix};
  m.lambdaAttempts.resize(m.cmatrix.size());
  const std::size_t bins = m.lambdaBinCount();
  // two states in the middle of the path between N = 1 and N = 2, where the walker never was
  const std::size_t step = bins + bins / 2uz;
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
  {
    for (auto& row : m.lambdaAttempts) row += double3(2000, 0, 2000);
    for (auto& row : m.cmatrix) row += double3(1000, 2000, 1000);
    for (const std::size_t state : {step, step + 1uz}) m.lambdaAttempts[state] = m.cmatrix[state] = double3{};
    for (auto& row : m.directCBMC) row += double3(1000, 2000, 1000);
    driver.blockCollectionMatrices.front().push_back(driver.productionCollectionMatrix(0));
  }
  EXPECT_FALSE(driver.checkProduction(10000));
  EXPECT_EQ(driver.activeWalkers, std::vector<std::size_t>{1uz});

  // the same counts of a helper, which has been there
  std::vector<double3> rows(m.cmatrix.size(), double3(1000, 2000, 1000));
  rows.insert(rows.end(), m.directCBMC.size(), double3(1000, 2000, 1000));
  rows.insert(rows.end(), m.lambdaAttempts.size(), double3(2000, 0, 2000));
  driver.helperTargets = {0uz};
  driver.helperBlocks = {std::vector<std::vector<double3>>(p.numberOfBlocks, rows)};
  EXPECT_TRUE(driver.checkProduction(20000)) << driver.outputJson["output"]["tmmc"]["productionChecks"].dump();

  // two pathways of the walker that disagree still ask for more samples of it
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b) m.directCBMC[3] += double3(0, -2000, 2000);
  EXPECT_FALSE(driver.checkProduction(30000));
}

// The counts of the helpers that are taken for those of a walker are held to the comparison of the two pathways that
// those of a walker are. The pooled comparison has the counts of the other walkers of the window as well: a difference
// between the pathways of these was lost in a hundred times as many counts of another walker, and the window was done.
TEST(TMMC_MIXED, pathways_that_differ_in_the_counts_of_the_helpers_extend_the_window)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_helper_pathways"));
  auto p = makeParameters();
  p.automaticProduction = true;
  p.numberOfWindows = 1;
  p.minimumWalkersPerWindow = 2;
  p.numberOfBlocks = 3;
  p.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.productionTravel.resize(2);
  for (auto& travel : driver.productionTravel) travel.crossings = p.requiredWindowCrossings;
  driver.productionStartCollectionMatrices.clear();
  for (auto& system : driver.systems)
  {
    ASSERT_FALSE(system.tmmc.directCBMC.empty());
    driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
    system.tmmc.lambdaAttempts.resize(system.tmmc.cmatrix.size());
  }
  // the first walker was never at two states in the middle of the path between N = 1 and N = 2
  const std::size_t bins = driver.systems.front().tmmc.lambdaBinCount();
  const std::size_t step = bins + bins / 2uz;
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
  {
    for (std::size_t id = 0; id < 2uz; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      const double weight = id == 0uz ? 1.0 : 100.0;
      for (auto& row : m.lambdaAttempts) row += weight * double3(2000, 0, 2000);
      for (auto& row : m.cmatrix) row += weight * double3(1000, 2000, 1000);
      for (auto& row : m.directCBMC) row += weight * double3(1000, 2000, 1000);
      if (id == 0uz)
        for (const std::size_t state : {step, step + 1uz}) m.lambdaAttempts[state] = m.cmatrix[state] = double3{};
      driver.blockCollectionMatrices[id].push_back(driver.productionCollectionMatrix(id));
    }
  }
  const auto& m = driver.systems.front().tmmc;
  std::vector<double3> rows(m.cmatrix.size(), double3(1000, 2000, 1000));
  rows.insert(rows.end(), m.directCBMC.size(), double3(1000, 2000, 1000));
  rows.insert(rows.end(), m.lambdaAttempts.size(), double3(2000, 0, 2000));
  driver.helperTargets = {0uz};
  driver.helperBlocks = {std::vector<std::vector<double3>>(p.numberOfBlocks, rows)};
  EXPECT_TRUE(driver.checkProduction(10000)) << driver.outputJson["output"]["tmmc"]["productionChecks"].dump();

  // the direct insertions of the helper at N = 3 now say three times as much as its fractional chain
  rows[m.cmatrix.size() + 3uz] = double3(1000, 0, 3000);
  driver.helperBlocks = {std::vector<std::vector<double3>>(p.numberOfBlocks, rows)};
  std::vector<std::size_t> pooled;
  driver.pooledLogPi(0, std::nullopt, false, false, &pooled);
  EXPECT_TRUE(pooled.empty());
  EXPECT_FALSE(driver.checkProduction(20000));
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{1uz, 0uz}));
}

TEST(TMMC_LOCAL_FUGACITY, mixed_production_checks_compare_corrected_uncombined_estimates)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_mixed_local_check"));
  auto p = makeParameters();
  p.automaticProduction = p.localFugacity = true;
  p.numberOfWindows = 1;
  p.numberOfBlocks = 3;
  p.reweightingPressureRange = {10.0, 100.0};
  ParallelTMMC driver(makeSwappingSystem(0, true), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.productionTravel.resize(1);
  driver.productionTravel.front().crossings = p.requiredWindowCrossings;
  auto& m = driver.systems.front().tmmc;
  driver.productionStartCollectionMatrices = {m.cmatrix};
  m.lambdaAttempts.resize(m.cmatrix.size());
  m.localCMatrix.resize(m.cmatrix.size());
  m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
  m.localFugacityRatio[1] = 0.25;
  m.localDirectCBMC.resize(m.directCBMC.size());
  m.directLocalFugacityRatio.assign(m.directCBMC.size() + 1uz, 1.0);
  m.directLocalFugacityRatio[1] = 0.25;
  for (std::size_t b = 0; b < p.numberOfBlocks; ++b)
  {
    for (auto& row : m.lambdaAttempts) row += double3(2000, 0, 2000);
    for (auto& row : m.localCMatrix) row += double3(1000, 2000, 1000);
    for (auto& row : m.localDirectCBMC) row += double3(1000, 2000, 1000);
    // The global control deliberately disagrees with the local estimate.
    for (auto& row : m.cmatrix) row += double3(1000, 2000, 1000);
    for (auto& row : m.directCBMC) row += double3(500, 3000, 500);
    driver.blockCollectionMatrices.front().push_back(driver.productionCollectionMatrix(0));
  }
  EXPECT_TRUE(driver.checkProduction(10000));
  driver.combinePathways = true;
  driver.directWeights = {std::vector<double>(m.directCBMC.size() - 1uz, 0.99)};
  EXPECT_TRUE(driver.checkProduction(15000));
  m.localDirectCBMC.front() = double3(3000, 8500, 500);
  EXPECT_FALSE(driver.checkProduction(20000));
  driver.performTransitionMatrixAnalysis();
  const auto& paths = driver.outputJson["output"]["tmmc"]["pathways"][0];
  EXPECT_NEAR(paths.at("increments")[0]["combined"].get<double>(), 0.01 * std::log(4.0) + 0.99 * std::log(2.0 / 3.0),
              1.e-12);
  ASSERT_EQ(paths.at("significantDisagreements").size(), 1uz);
  EXPECT_EQ(paths.at("significantDisagreements")[0], 0);
  EXPECT_NEAR(paths.at("increments")[0]["fractional"].get<double>(), std::log(4.0), 1.e-12);
  EXPECT_NEAR(paths.at("increments")[0]["direct"].get<double>(), std::log(2.0 / 3.0), 1.e-12);
}

TEST(TMMC_LOCAL_FUGACITY, mixed_direct_references_span_the_full_path_across_window_walls)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_local_mixed_walls"));
  auto p = makeParameters();
  p.localFugacity = true;
  auto system = makeSwappingSystem(0, true);
  system.tmmc.maxMacrostate = 16;
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.setup();
  for (auto& walker : driver.systems)
  {
    auto& m = walker.tmmc;
    ASSERT_FALSE(m.directCBMC.empty());
    EXPECT_TRUE(m.localDirectCBMC.empty());
    // All hops lack observations. Use a different bias slope for each N.
    for (std::size_t j = 1; j < m.bias.size(); ++j)
    {
      const auto n = m.minMacrostate + (j - 1uz) / m.lambdaBinCount();
      const double step = n == 0 ? 40.0 : n == 1 ? -40.0 : 0.01 * static_cast<double>(n);
      m.bias[j] = m.bias[j - 1uz] + step;
    }
  }
  driver.runStage(ParallelTMMC::SimulationStage::Production, 2uz);
  for (const auto& walker : driver.systems)
  {
    const auto& m = walker.tmmc;
    ASSERT_EQ(m.directLocalFugacityRatio.size(), m.directCBMC.size() + 1uz);
    ASSERT_EQ(m.localDirectCBMC.size(), m.directCBMC.size());
    for (std::size_t j = 0; j < m.directLocalFugacityRatio.size(); ++j)
    {
      const auto upper = m.minMacrostate + j;
      const double expected = upper == 0 || upper > 16 ? 0.0
                              : upper == 1             ? 60.0
                              : upper == 2             ? -60.0
                                                       : 0.01 * static_cast<double>((upper - 1uz) * m.lambdaBinCount());
      EXPECT_NEAR(std::log(m.directLocalFugacityRatio[j]), expected, 1.e-12);
    }
  }
  auto& right = driver.systems.back().tmmc;
  right.directLocalFugacityRatio.front() *= 2.0;
  EXPECT_THROW(driver.performTransitionMatrixAnalysis(), std::runtime_error);
}

TEST(TMMC_LOCAL_FUGACITY, production_uses_corrected_local_slopes_and_frozen_bias_for_gaps)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_local_production_seeds"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  p.localFugacity = p.localFugacityRefinement = true;
  auto system = makeSwappingSystem();
  auto& moves = system.components.front().mc_moves_probabilities;
  moves.setProbability(Move::Types::Swap, 0.0);
  moves.setProbability(Move::Types::SwapCBMC, 1.0);
  ParallelTMMC driver(std::move(system), {300.0}, p);
  driver.setup();
  driver.windowTravelTests.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.passed = test.refining = test.biasHeld = test.pooledBias = true;
  auto& m = driver.systems.front().tmmc;
  std::ranges::fill(m.cmatrix, double3(100, 100, 100));
  m.localCMatrix.assign(m.cmatrix.size(), double3(50, 150, 100));
  m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 0.25);
  m.localCMatrix[2] = double3(0, 200, 100);
  m.bias[2] = std::log(3.0);
  driver.runStage(ParallelTMMC::SimulationStage::Production, 2uz);
  // A measured ratio of two at a quarter of the global reference gives
  // a production factor of one eighth. The next link lacks reverse data.
  EXPECT_NEAR(m.localFugacityRatio[1], 0.125, 1.e-12);
  EXPECT_NEAR(m.localFugacityRatio[2], 3.0, 1.e-12);
  EXPECT_DOUBLE_EQ(m.localFugacityRatio.front(), 1.0);
  EXPECT_DOUBLE_EQ(m.localFugacityRatio.back(), 1.0);
  EXPECT_LT(m.localCMatrix.front().z, 100.0);
}

TEST(TMMC_HYBRID, neutral_six_bin_grid_keeps_a_short_final_vdw_interval)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_dense_endpoint"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  ParallelTMMC d(makeSwappingSystem(0, true, 6), {300.0}, p);
  d.setup();
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  auto& m = d.systems.front().tmmc;
  ASSERT_EQ(m.lambdaGrid.size(), 6uz);
  EXPECT_NEAR(m.lambdaGrid[4], lambdaForVDW(0.90), 1.e-12);
  for (auto k : {3uz, 4uz, 4uz})
  {
    std::ranges::fill(m.cmatrix, double3(500, 0, 500));
    for (auto j = k; j + 1uz < m.cmatrix.size(); j += 6uz)
    {
      m.cmatrix[j] = double3(500, 500, 0);
      m.cmatrix[j + 1uz] = double3(0, 500, 500);
    }
    d.refineLambdaGrid(5000);
    EXPECT_GE(m.lambdaGrid[4], lambdaForVDW(0.75) - 1.e-12);
    if (k == 3uz)
      EXPECT_LT(m.lambdaGrid[4], lambdaForVDW(0.90));
    else
      EXPECT_GT(m.lambdaGrid[4], lambdaForVDW(0.80));
    EXPECT_LE(m.lambdaGrid[4], lambdaForVDW(0.95) + 1.e-12);
    EXPECT_EQ(m.lambdaGrid.back(), 1.0);
    for (auto i = 1uz; i < 6uz; ++i) EXPECT_GT(m.lambdaGrid[i], m.lambdaGrid[i - 1uz]);
  }
}

TEST(TMMC_HYBRID, dense_lambda_bottleneck_outweighs_identical_dilute_bottleneck)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_dense_grid"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  ParallelTMMC d(makeSwappingSystem(0, true), {300.0}, p);
  d.setup();
  d.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  auto& m = d.systems.front().tmmc;
  ASSERT_EQ(m.lambdaBinCount(), 5uz);
  std::ranges::fill(m.cmatrix, double3(500, 0, 500));
  m.cmatrix[0] = double3(500, 499, 1);
  m.cmatrix[1] = double3(1, 499, 500);
  const auto last = m.cmatrix.size() - 3uz;
  m.cmatrix[last] = double3(500, 499, 1);
  m.cmatrix[last + 1uz] = double3(1, 499, 500);
  const auto before = m.lambdaGrid;
  d.refineLambdaGrid(5000);
  const auto& costs = d.outputJson["output"]["tmmc"]["lambdaUpdates"].at(0).at("costs");
  EXPECT_GT(costs.at(3).get<double>(), costs.at(0).get<double>());
  EXPECT_GT(m.lambdaGrid[3], before[3]);
}

TEST(TMMC_HYBRID, exploration_cannot_deepen_an_open_edge_across_intervals)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_segment_edge_limit"));
  auto p = makeParameters();
  p.numberOfWindows = 1;
  p.automaticWindows = p.automaticEquilibration = true;
  ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(1);
  driver.previousSharedMass = {std::vector<double>(8, 100.0)};
  driver.previousSharedMass.front()[3] = 0.0;
  auto& bias = driver.systems.front().tmmc.bias;
  // Keep the walker at N=0. The open edge from 3 to 4 has only
  // 0.01 log units left before the cumulative exploration limit.
  std::ranges::fill(bias, -84.01);
  std::fill_n(bias.begin(), 4, -100.0);
  bias.front() = 0.0;
  for (auto cycle = 1uz; cycle <= 12uz; ++cycle)
    driver.performWalkerCycle(0, driver.simulationStage, 0, cycle);
  EXPECT_GT(driver.windowTravelTests.front().explorationAttempts, 10uz);
  EXPECT_NEAR(bias[4] - bias[3], 16.0, 1.e-10);
  EXPECT_NEAR(bias[0] - bias[1], 100.0, 1.e-10);
  EXPECT_NEAR(bias[0], -0.01, 1.e-10);
}

namespace
{
// The data rows of the ln Pi table, kept as text: an error that is not available is written as 'nan'.
std::vector<std::array<std::string, 6>> readLnPiRows(const std::string& fileName)
{
  std::ifstream file(fileName);
  std::vector<std::array<std::string, 6>> rows;
  for (std::string line; std::getline(file, line);)
  {
    if (line.empty() || line.front() == '#') continue;
    std::istringstream stream(line);
    std::array<std::string, 6> row{};
    for (std::string& value : row) stream >> value;
    rows.push_back(row);
  }
  return rows;
}

// Four macrostates; the increment out of N = 1 is measured in the first block only, the two others in
// every block. Every row has a hundred trials in every block, so that an increment is the logarithm of
// the ratio of the summed counts.
struct SparseIncrementBlocks
{
  std::vector<double> up0, down1, up1, down2, up2, down3;

  explicit SparseIncrementBlocks(std::size_t blocks)
  {
    const std::array<double, 5> a{50.0, 40.0, 45.0, 55.0, 60.0}, b{30.0, 28.0, 33.0, 31.0, 29.0};
    const std::array<double, 5> c{10.0, 14.0, 9.0, 12.0, 11.0}, d{20.0, 24.0, 18.0, 16.0, 22.0};
    for (std::size_t block = 0; block < blocks; ++block)
    {
      up0.push_back(a[block]);
      down1.push_back(b[block]);
      up1.push_back(block == 0uz ? 10.0 : 0.0);
      down2.push_back(block == 0uz ? 20.0 : 0.0);
      up2.push_back(c[block]);
      down3.push_back(d[block]);
    }
  }

  void fill(ParallelTMMC& simulation) const
  {
    std::vector<double3> total(4, double3(0.0, 0.0, 0.0));
    simulation.productionStartCollectionMatrices.assign(1, total);
    simulation.blockCollectionMatrices.assign(1, {});
    for (std::size_t block = 0; block < up0.size(); ++block)
    {
      total[0] += double3(0.0, 100.0 - up0[block], up0[block]);
      total[1] += double3(down1[block], 100.0 - down1[block] - up1[block], up1[block]);
      total[2] += double3(down2[block], 100.0 - down2[block] - up2[block], up2[block]);
      total[3] += double3(down3[block], 100.0 - down3[block], 0.0);
      simulation.blockCollectionMatrices[0].push_back(total);
    }
    simulation.systems[0].tmmc.cmatrix = total;
  }

  // The three increments and the normalized ln Pi with one block left out ('without' past the last
  // block: none). An increment without counts is left at zero and must not be used.
  std::pair<std::array<double, 3>, std::array<double, 4>> estimate(std::size_t without) const
  {
    std::array<double, 6> sum{};
    for (std::size_t block = 0; block < up0.size(); ++block)
    {
      if (block == without) continue;
      sum[0] += up0[block];
      sum[1] += down1[block];
      sum[2] += up1[block];
      sum[3] += down2[block];
      sum[4] += up2[block];
      sum[5] += down3[block];
    }
    std::array<double, 3> increment{};
    for (std::size_t i = 0; i < 3uz; ++i)
      if (sum[2uz * i] > 0.0 && sum[2uz * i + 1uz] > 0.0) increment[i] = std::log(sum[2uz * i] / sum[2uz * i + 1uz]);
    std::array<double, 4> logPi{0.0, increment[0], increment[0] + increment[1],
                                increment[0] + increment[1] + increment[2]};
    double total = 0.0;
    for (const double value : logPi) total += std::exp(value);
    for (double& value : logPi) value -= std::log(total);
    return {increment, logPi};
  }
};
}  // namespace

// An increment is measured by a block, or by the blocks that are left of a replicate, when its own
// transitions are there. The blocks and the replicates were asked through their integrated ln Pi, which
// holds the longest connected run only: the four blocks without the increment out of N = 1 then did not
// count for the increment out of N = 2 either, and the replicate without the first block dropped out of
// its error. The same replicate, normalized over the two macrostates it kept, went into the error of
// ln Pi of those two.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, an_increment_counts_where_it_is_measured_and_ln_pi_errors_need_the_same_macrostates)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_increment_support"));
  System system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 3;
  ParallelTMMCParameters parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.numberOfBlocks = 5;
  ParallelTMMC simulation(system, {300.0}, parameters);
  simulation.setup();
  const SparseIncrementBlocks blocks(5);
  blocks.fill(simulation);
  simulation.performTransitionMatrixAnalysis();

  const auto full = blocks.estimate(5);
  std::array<std::vector<double>, 3> leaveOneOutIncrements;
  std::array<std::vector<double>, 4> comparableLogPi;
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    const auto [increment, logPi] = blocks.estimate(block);
    leaveOneOutIncrements[0].push_back(increment[0]);
    leaveOneOutIncrements[2].push_back(increment[2]);
    // (the replicate without the first block has no increment out of N = 1: it does not span the
    // macrostates of the full estimate)
    if (block == 0uz) continue;
    for (std::size_t n = 0; n < 4uz; ++n) comparableLogPi[n].push_back(logPi[n]);
  }

  const auto rows = readLnPiRows("tmmc/lnpi_300.parallel_tmmc.txt");
  ASSERT_EQ(rows.size(), 4uz);
  EXPECT_EQ(rows[0][5], "5");
  EXPECT_EQ(rows[1][5], "1");
  EXPECT_EQ(rows[2][5], "5");
  for (const std::size_t i : {0uz, 2uz})
  {
    const double expected = jackknifeErrorEstimate(leaveOneOutIncrements[i], full.first[i], 5uz);
    ASSERT_GT(expected, 0.0);
    EXPECT_NEAR(std::stod(rows[i][4]), expected, 1.0e-4 * expected) << "increment out of N = " << i;
  }
  for (std::size_t n = 0; n < 4uz; ++n)
  {
    const double expected = jackknifeErrorEstimate(comparableLogPi[n], full.second[n], 5uz);
    ASSERT_GT(expected, 0.0);
    EXPECT_NEAR(std::stod(rows[n][1]), full.second[n], 1.0e-8);
    ASSERT_NE(rows[n][2], "nan");
    EXPECT_NEAR(std::stod(rows[n][2]), expected, 1.0e-4 * expected) << "ln Pi of N = " << n;
  }
}

// With three blocks two replicates are left that span the macrostates of the full estimate: no error of
// ln Pi can be made of those, and none is given. (It was a number, from the two and the cut replicate.)
TEST(PARALLEL_TMMC_CONVERGED_BIAS, ln_pi_has_no_error_without_three_replicates_over_the_same_macrostates)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_lnpi_no_error"));
  System system = makeSwappingSystem();
  system.tmmc.maxMacrostate = 3;
  ParallelTMMCParameters parameters = makeParameters();
  parameters.numberOfWindows = 1;
  parameters.numberOfBlocks = 3;
  ParallelTMMC simulation(system, {300.0}, parameters);
  simulation.setup();
  const SparseIncrementBlocks blocks(3);
  blocks.fill(simulation);
  simulation.performTransitionMatrixAnalysis();

  const auto rows = readLnPiRows("tmmc/lnpi_300.parallel_tmmc.txt");
  ASSERT_EQ(rows.size(), 4uz);
  const auto full = blocks.estimate(3);
  for (std::size_t n = 0; n < 4uz; ++n)
  {
    EXPECT_NEAR(std::stod(rows[n][1]), full.second[n], 1.0e-8);
    EXPECT_EQ(rows[n][2], "nan");
  }
  EXPECT_EQ(rows[0][5], "3");
  EXPECT_EQ(rows[1][5], "1");
  EXPECT_EQ(rows[2][5], "3");
}

// The coexistence of a bulk box: two peaks of ln Pi, at two and at eight molecules. Its errors are those
// of the jackknife over the blocks, and there is none with two blocks, nor when a replicate has lost a
// link and holds one of the peaks only. Zero was printed in the first case; in the second the replicates
// that still found a coexistence were used, without the one that says most about the error.
TEST(PARALLEL_TMMC_CONVERGED_BIAS, coexistence_errors_need_three_complete_leave_one_out_solutions)
{
  enum class Mode { TwoBlocks, FiveBlocks, LinkInOneBlock };
  for (const Mode mode : {Mode::TwoBlocks, Mode::FiveBlocks, Mode::LinkInOneBlock})
  {
    ScopedCurrentPath scratch(scratchDirectory("tmmc_coexistence_errors"));
    System system = makeSwappingSystem();
    system.tmmc.maxMacrostate = 10;
    ParallelTMMCParameters parameters = makeParameters();
    parameters.numberOfWindows = 1;
    parameters.numberOfBlocks = mode == Mode::TwoBlocks ? 2uz : 5uz;
    parameters.reweightingPressureRange = {1.0e5, 1.0e7};
    ParallelTMMC simulation(system, {300.0}, parameters);
    simulation.setup();

    // ln Pi rises by one per molecule up to two, falls to five, rises to eight and falls again; a
    // few percent of scatter between the blocks
    const std::array<double, 10> slope{1.0, 1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, -1.0, -1.0};
    std::vector<double3> total(11, double3(0.0, 0.0, 0.0));
    simulation.productionStartCollectionMatrices.assign(1, total);
    simulation.blockCollectionMatrices.assign(1, {});
    for (std::size_t block = 0; block < parameters.numberOfBlocks; ++block)
    {
      std::array<double, 11> up{}, down{};
      for (std::size_t n = 0; n < 10uz; ++n)
      {
        if (mode == Mode::LinkInOneBlock && n == 4uz && block != 0uz) continue;
        const double scatter = 1.0 + 0.02 * (static_cast<double>((7uz * block + 3uz * n) % 5uz) - 2.0);
        up[n] = (slope[n] > 0.0 ? 20.0 : 20.0 * std::exp(-1.0)) * scatter;
        down[n + 1uz] = slope[n] > 0.0 ? 20.0 * std::exp(-1.0) : 20.0;
      }
      for (std::size_t n = 0; n < 11uz; ++n) total[n] += double3(down[n], 100.0 - down[n] - up[n], up[n]);
      simulation.blockCollectionMatrices[0].push_back(total);
    }
    simulation.systems[0].tmmc.cmatrix = total;
    simulation.performTransitionMatrixAnalysis();

    const auto& tmmc = simulation.outputJson.at("output").at("tmmc");
    ASSERT_TRUE(tmmc.contains("vaporLiquidEquilibrium"));
    const auto& point = tmmc.at("vaporLiquidEquilibrium").at(0);
    EXPECT_TRUE(point.at("fugacity").is_number());
    EXPECT_TRUE(point.at("saturationPressure").is_number());
    for (const char* key : {"fugacityError", "saturationPressureError", "vaporDensityError", "liquidDensityError"})
    {
      if (mode == Mode::FiveBlocks)
      {
        ASSERT_TRUE(point.at(key).is_number()) << key;
        EXPECT_GT(point.at(key).get<double>(), 0.0) << key;
      }
      else
      {
        EXPECT_TRUE(point.at(key).is_null()) << key;
      }
    }
    std::ifstream file("output/vle_coexistence.parallel_tmmc.txt");
    bool withoutError = false;
    for (std::string line; std::getline(file, line);)
      if (!line.empty() && line.front() != '#') withoutError = withoutError || line.contains(" nan");
    EXPECT_EQ(withoutError, mode != Mode::FiveBlocks);
  }
}

// Until the ceiling is settled it is estimated from the walkers with an even and with an odd index
// apart. With one walker per group a tail window of one group has only one of the two, and the
// estimate has no proposal from then on. A shared bias kept the pairs together; without one the
// first slow window was split at once.
TEST(TMMC_ADAPTIVE_CEILING, a_tail_window_of_single_walkers_keeps_both_ceiling_lanes_without_a_shared_bias)
{
  for (const bool adaptiveCeiling : {false, true})
  {
    ScopedCurrentPath scratch(scratchDirectory("tmmc_unshared_ceiling_lanes"));
    auto p = makeParameters();
    p.automaticWindows = p.automaticEquilibration = true;
    p.sharedBias = false;
    p.hybridTM = false;
    p.numberOfWindows = 2;
    p.minimumWalkersPerWindow = 1;
    p.numberOfEquilibrationCycles = 40000;
    ParallelTMMC driver(makeSwappingSystem(), {300.0}, p);
    driver.setup();
    ASSERT_FALSE(driver.sharedBias);
    ASSERT_EQ(driver.systems.size(), 2uz);
    if (adaptiveCeiling)
    {
      driver.adaptiveCeiling = true;
      driver.nitrogenBETFillingCeiling.emplace().meanOccupancy = 5.0;
    }
    driver.windowTravelTests.resize(2);
    driver.windowTravelTests[0].failedTests = 2;
    driver.systems[1].numberOfIntegerMoleculesPerComponent[0] = 6;
    driver.refineWindows(20000);
    if (adaptiveCeiling)
    {
      // (both walkers stay on the whole range until the last ceiling check, at three quarters of
      // the equilibration)
      EXPECT_EQ(driver.systems[0].tmmc.maxMacrostate, 8uz);
      EXPECT_EQ(driver.systems[1].tmmc.minMacrostate, 0uz);
      driver.refineWindows(30000);
    }
    EXPECT_LT(driver.systems[0].tmmc.maxMacrostate, 8uz);
    EXPECT_GT(driver.systems[1].tmmc.minMacrostate, 0uz);
  }
}
