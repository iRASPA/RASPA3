#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "input_reader_fixtures.hpp"
#include "molecule_fixtures.hpp"

import std;

import archive;
import randomnumbers;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import simulation_schedule;
import property_lambda_probability_histogram;
import monte_carlo;
import parallel_tmmc;
import reweighted_histogram;
import input_reader;
import json;
import isotherm_bet;
import mc_moves_move_types;
import mc_moves_acceptance;
import mc_moves_probabilities;

// 'NumberOfEquilibrationCycles' : 'auto' ends the equilibration when the bias has converged: that of the lambda
// coordinates (Monte Carlo, reweighted histograms), or that of the macrostates (parallel transition matrix).

namespace
{

using Phase = PropertyLambdaProbabilityHistogram::WangLandauPhase;

class ScopedScratch
{
 public:
  explicit ScopedScratch(std::string_view name) : original_(std::filesystem::current_path())
  {
    path_ = std::filesystem::temp_directory_path() /
            std::format("raspa3_test_{}_{}", test_support::uniqueSuffix(), name);
    std::filesystem::create_directories(path_);
    std::filesystem::current_path(path_);
  }
  ~ScopedScratch()
  {
    std::error_code ignored;
    std::filesystem::current_path(original_);
    std::filesystem::remove_all(path_, ignored);
  }

 private:
  std::filesystem::path original_;
  std::filesystem::path path_;
};

System makeSystem(Move::Types swap, std::size_t blocks = 2)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(swap, 4.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, blocks, 5, probabilities,
                          std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e6, 1.0, {}, {methane}, {}, {0}, blocks);
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = 8;
  return system;
}

void write(const std::filesystem::path& path, std::string_view text) { std::ofstream(path) << text; }

std::string readerError(const nlohmann::json& input)
{
  write("simulation.json", input.dump());
  try
  {
    InputReader reader("simulation.json");
  }
  catch (const std::exception& error)
  {
    return error.what();
  }
  return "";
}

}  // namespace

TEST(AUTOMATIC_EQUILIBRATION, the_lambda_factor_is_halved_on_a_flat_histogram_only)
{
  PropertyLambdaProbabilityHistogram histogram(2, 3);
  histogram.WangLandauIteration(Phase::Initialize);
  const double start = histogram.WangLandauScalingFactor;

  histogram.histogram = {100.0, 100.0, 10.0};
  histogram.WangLandauIteration(Phase::AdjustBiasingFactorsWhenFlat);
  EXPECT_DOUBLE_EQ(histogram.WangLandauScalingFactor, start);
  EXPECT_DOUBLE_EQ(histogram.histogram[0], 100.0) << "the visits accumulate until the histogram is flat";

  histogram.histogram = {100.0, 100.0, 95.0};
  histogram.WangLandauIteration(Phase::AdjustBiasingFactorsWhenFlat);
  EXPECT_DOUBLE_EQ(histogram.WangLandauScalingFactor, 0.5 * start);
  EXPECT_DOUBLE_EQ(histogram.histogram[0], 0.0);

  // a given number of cycles keeps the unconditional schedule
  histogram.histogram = {100.0, 100.0, 10.0};
  histogram.WangLandauIteration(Phase::AdjustBiasingFactors);
  EXPECT_DOUBLE_EQ(histogram.WangLandauScalingFactor, 0.25 * start);
}

TEST(AUTOMATIC_EQUILIBRATION, only_systems_with_a_lambda_walk_have_a_factor)
{
  EXPECT_FALSE(makeSystem(Move::Types::SwapCBMC).largestLambdaWangLandauFactor().has_value());
  EXPECT_TRUE(makeSystem(Move::Types::SwapCFCMC).largestLambdaWangLandauFactor().has_value());
  EXPECT_TRUE(makeSystem(Move::Types::SwapCBCFCMC).largestLambdaWangLandauFactor().has_value());
}

TEST(AUTOMATIC_EQUILIBRATION, monte_carlo_stops_when_the_lambda_bias_has_converged)
{
  for (const Move::Types swap : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
  {
    ScopedScratch scratch("auto_mc");
    SimulationSchedule schedule;
    schedule.numberOfInitializationCycles = 20;
    schedule.numberOfEquilibrationCycles = 100000;
    schedule.automaticEquilibration = true;
    schedule.rescaleWangLandauEvery = 50;
    schedule.numberOfProductionCycles = 10;
    MonteCarlo mc(schedule, {makeSystem(swap)}, 11uz, 2, false);
    mc.setup();
    mc.initialize();
    mc.equilibrate();
    EXPECT_LT(mc.numberOfEquilibrationCycles, 100000uz);
    EXPECT_GE(mc.numberOfEquilibrationCycles, 500uz) << "ten halvings at most one per 50 cycles";
    EXPECT_EQ(mc.numberOfEquilibrationCycles % 50uz, 0uz);
    EXPECT_LE(mc.systems.front().largestLambdaWangLandauFactor().value(), lambdaWangLandauTarget);
    EXPECT_GT(mc.productionCycleLength.numberOfSamples, 0uz);

    // the flag and the number of cycles that were done are in the restart file
    {
      std::ofstream stream("mc.bin", std::ios::binary);
      Archive<std::ofstream> archive(stream);
      archive << mc;
    }
    MonteCarlo restored(SimulationSchedule{}, {makeSystem(swap)}, 11uz, 2, false);
    {
      std::ifstream stream("mc.bin", std::ios::binary);
      Archive<std::ifstream> archive(stream);
      archive >> restored;
    }
    EXPECT_TRUE(restored.automaticEquilibration);
    EXPECT_EQ(restored.numberOfEquilibrationCycles, mc.numberOfEquilibrationCycles);
  }
}

TEST(AUTOMATIC_EQUILIBRATION, wham_lambda_matrix_recovers_bias_from_physical_probabilities)
{
  WHAMLambdaMatrix matrix(3);
  std::vector<double> bias(3);
  auto sample = [&](bool wrap)
  {
    for (int i = 0; i < 64; ++i)
    {
      // The forward mean on the first link is 1/2 including overlap rejections.
      matrix.record({0, 1, i % 2 ? 1.0 : 0.0}, bias);
      matrix.record({1, -1, 1.0}, bias);
      matrix.record({1, 1, 0.5}, bias);
      matrix.record({2, -1, 1.0}, bias);
      matrix.record({2, 1, 1.0}, bias);
      matrix.record({0, -1, wrap ? 0.25 : 0.0}, bias);
    }
    matrix.update(bias);
    EXPECT_NEAR(bias[1] - bias[0], std::log(2.0), 1e-12);
    EXPECT_NEAR(bias[2] - bias[0], std::log(4.0), 1e-12);
    matrix.check(bias);
  };
  sample(true);
  sample(true);
  EXPECT_FALSE(matrix.ready());
  sample(true);
  EXPECT_TRUE(matrix.ready());
  matrix.check(bias);
  EXPECT_FALSE(matrix.ready());  // No new visits.
  // Very short loading batches can be smaller than one update interval.
  for (int repeat = 0; repeat < 16; ++repeat)
  {
    matrix.record({0, 1, 0.5}, bias);
    matrix.record({1, -1, 1.0}, bias);
    matrix.record({1, 1, 0.5}, bias);
    matrix.record({2, -1, 1.0}, bias);
    matrix.record({2, 1, 1.0}, bias);
    matrix.record({0, -1, 0.25}, bias);
    matrix.check(bias);
  }
  EXPECT_TRUE(matrix.ready());
  matrix = WHAMLambdaMatrix(3);
  sample(false);  // Interior alone still spans the chain.
  EXPECT_EQ(matrix.links.back().reverse.trials, 64uz);
  EXPECT_EQ(matrix.links.back().reverse.sum, 0.0);
}

// A chain of ten bins with places of two kinds and exact detailed balance: the right bias is minus the log weight of
// the bin. In the first two bins the places from which the molecule can grow are rare (4 %), and from the others the
// step up has a probability of about 1e-9, as for nitrogen in FAU.
TEST(AUTOMATIC_EQUILIBRATION, wham_lambda_matrix_is_not_locked_by_an_unlucky_first_contact)
{
  constexpr std::size_t bins = 10;
  const std::array<double, bins> exact{0.0, 0.85, 1.79, -3.59, -6.95, -7.25, -7.26, -7.39, -7.59, -7.65};
  std::array<std::array<double, 2>, bins> weight{};
  for (std::size_t i = 0; i < bins; ++i)
  {
    const double good = i < 2 ? 0.04 : 1.0 - 1e-9;
    weight[i] = {std::exp(-exact[i]) * good, std::exp(-exact[i]) * (1.0 - good)};
  }
  for (std::size_t seed = 1; seed <= 24; ++seed)
  {
    RandomNumber random(seed);
    WHAMLambdaMatrix matrix(bins);
    std::vector<double> bias(bins);
    std::vector<std::size_t> visits(bins);
    std::size_t bin = 5, place = 0;
    auto renew = [&] { place = random.uniform() * (weight[bin][0] + weight[bin][1]) < weight[bin][0] ? 0 : 1; };
    constexpr std::size_t attempts = 100000;
    for (std::size_t i = 0; i < attempts; ++i)
    {
      if (random.uniform() < 0.02) renew();
      const int direction = random.uniform() < 0.5 ? 1 : -1;
      const std::size_t next = (bin + bins + static_cast<std::size_t>(direction)) % bins;
      const bool wrap = direction > 0 ? next == 0 : bin == 0;
      const double ratio = wrap ? std::exp(exact[bin] - exact[next]) : weight[next][place] / weight[bin][place];
      const bool accepted = random.uniform() < ratio * std::exp(bias[next] - bias[bin]);
      matrix.record({bin, direction, std::min(1.0, ratio)}, bias);
      if (accepted) bin = next;
      if (accepted && wrap) renew();
      if (i >= attempts / 2) ++visits[bin];
    }
    for (std::size_t i = 0; i < bins; ++i)
    {
      EXPECT_NEAR(bias[i] - bias[0], exact[i], 0.25) << "seed " << seed << " bin " << i;
      EXPECT_GT(visits[i], attempts / 2 / bins / 2) << "seed " << seed << " bin " << i;
    }
  }
}

TEST(AUTOMATIC_EQUILIBRATION, wham_lambda_matrix_counts_rejections_before_and_after_the_bias)
{
  ScopedScratch scratch("wham_rejections");
  for (auto move : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
  {
    ReweightedHistogramParameters p;
    p.numberOfBlocks = 2;
    p.randomSeed = 42;
    ReweightedHistogram run(makeSystem(move), {300.0}, {5.e5}, p);
    run.setup();
    auto& lambda = run.systems[0].components[0].lambdaGC;
    ASSERT_EQ(lambda.currentBin, 0uz);
    lambda.biasFactor[0] = 1000.0;  // Reject all hops, even physically favorable ones.
    // Fewer than 16 attempts per bin, so the imposed bias stays fixed.
    for (int i = 0; i < 8; ++i)
      run.performReplicaCycle(0, ReweightedHistogram::SimulationStage::Initialization, 0);
    EXPECT_EQ(lambda.currentBin, 0uz);
    const auto& links = run.lambdaMatrices.at(0).links;
    EXPECT_GT(links.front().forward.sum, 0.0);
    EXPECT_GT(links.back().reverse.trials, 0uz);
    EXPECT_EQ(links.back().reverse.sum, 0.0);  // Empty box, no deletion possible.
  }
}

TEST(AUTOMATIC_EQUILIBRATION, wham_lambda_training_survives_restart_and_freezes_before_production)
{
  ScopedScratch scratch("wham_tm");
  using Stage = ReweightedHistogram::SimulationStage;
  for (auto move : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
  {
    ReweightedHistogramParameters p;
    p.numberOfBlocks = 2;
    p.randomSeed = 42;
    p.numberOfInitializationCycles = 300;
    p.numberOfEquilibrationCycles = 600;
    p.numberOfProductionCycles = 100;
    ReweightedHistogram run(makeSystem(move), {300.0}, {5.e5, 1.e6}, p);
    run.setup();
    run.runStage(Stage::Initialization, 300);
    ASSERT_EQ(run.lambdaMatrices.size(), 2uz);
    auto& matrix = run.lambdaMatrices[0];
    auto& lambda = run.systems[0].components[0].lambdaGC;
    EXPECT_GT(matrix.attempts, 1000uz);
    EXPECT_GT(matrix.links.back().forward.sum, 0.0);
    EXPECT_GT(matrix.links.back().reverse.sum, 0.0);
    EXPECT_GT(std::ranges::max(lambda.biasFactor), 0.0);
    run.runStage(Stage::Equilibration, 600);
    EXPECT_EQ(lambda.WangLandauScalingFactor, 0.0);
    matrix.check(lambda.biasFactor);
    {
      std::ofstream file("lambda.bin", std::ios::binary);
      Archive<std::ofstream> archive(file);
      archive << run;
    }
    p.wham.transitionMatrixLambda = false;
    ReweightedHistogram restored(makeSystem(move), {300.0}, {5.e5, 1.e6}, p);
    {
      std::ifstream file("lambda.bin", std::ios::binary);
      Archive<std::ifstream> archive(file);
      archive >> restored;
    }
    ASSERT_EQ(restored.lambdaMatrices.size(), 2uz);
    EXPECT_EQ(restored.lambdaMatrices[0].previousBias, matrix.previousBias);
    EXPECT_EQ(restored.lambdaMatrices[0].previousVisits, matrix.previousVisits);
    EXPECT_EQ(restored.lambdaMatrices[0].links.back().reverse.sum, matrix.links.back().reverse.sum);
    for (int i = 0; i < 50; ++i)
    {
      restored.performReplicaCycle(0, Stage::Equilibration, 0);
      run.performReplicaCycle(0, Stage::Equilibration, 0);
    }
    EXPECT_EQ(restored.systems[0].components[0].lambdaGC.biasFactor, lambda.biasFactor);
    const auto frozen = lambda.biasFactor;
    const auto attempts = matrix.attempts;
    run.runStage(Stage::Production, 100);
    EXPECT_EQ(matrix.attempts, attempts);
    EXPECT_EQ(lambda.biasFactor, frozen);
    EXPECT_FALSE(run.reweightingSamples[0].empty());
  }
}

TEST(AUTOMATIC_EQUILIBRATION, reweighted_histogram_stops_when_every_replica_has_converged)
{
  ScopedScratch scratch("auto_wham");
  ReweightedHistogramParameters parameters;
  parameters.numberOfInitializationCycles = 20;
  parameters.numberOfEquilibrationCycles = 100000;
  parameters.automaticEquilibration = true;
  parameters.rescaleWangLandauEvery = 50;
  parameters.numberOfProductionCycles = 200;
  parameters.numberOfBlocks = 2;
  parameters.randomSeed = 5;
  ReweightedHistogram simulation(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, {5e5, 1e6}, parameters);
  simulation.run();
  EXPECT_LT(simulation.numberOfEquilibrationCycles, 100000uz);
  EXPECT_TRUE(simulation.equilibrationHasConverged());
  EXPECT_EQ(simulation.absoluteCycleOffset, 20uz + simulation.numberOfEquilibrationCycles + 200uz);
}

TEST(AUTOMATIC_EQUILIBRATION, wham_checks_lambda_readiness_between_loading_batches)
{
  ScopedScratch scratch("wham_intermediate_exit");
  using Stage = ReweightedHistogram::SimulationStage;
  for (bool connected : {true, false})
  {
    ReweightedHistogramParameters p;
    p.numberOfBlocks = 2;
    p.automaticEquilibration = true;
    p.rescaleWangLandauEvery = 64;
    p.numberOfEquilibrationCycles = 833;
    p.writeBinaryRestartEvery = 0;
    p.randomSeed = 42;
    ReweightedHistogram run(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, {5.e5, 1.e6}, p);
    run.setup();
    // Resume one cycle before an overlap check. The next loading check is at 1024.
    run.simulationStage = Stage::Equilibration;
    run.cyclesCompletedThisStage = 831;
    run.outputJson["output"]["equilibration"]["loadingBatchCycles"] = 256uz;
    run.stationaryChecks = 2;
    run.previousLoadingMeans = {1.0, 1.0};
    run.previousLoadingVariances = {0.0, 0.0};
    run.ladderHistograms.assign(2, std::vector<std::size_t>{10000, 0});
    if (!connected) run.ladderHistograms[1] = {0, 10000};
    ASSERT_EQ(run.lambdaMatrices.size(), 2uz);
    for (std::size_t i = 0; i < 2; ++i)
    {
      auto& matrix = run.lambdaMatrices[i];
      auto& lambda = run.systems[i].components[0].lambdaGC;
      lambda.WangLandauScalingFactor = 0.0;
      for (int batch = 0; batch < 3; ++batch)
      {
        for (int repeat = 0; repeat < 32; ++repeat)
          for (std::size_t bin = 0; bin < matrix.links.size(); ++bin)
          {
            matrix.record({bin, 1, 1.0}, lambda.biasFactor);
            matrix.record({bin, -1, 1.0}, lambda.biasFactor);
          }
        if (batch < 2) matrix.check(lambda.biasFactor);
      }
      ASSERT_FALSE(matrix.ready());
    }
    run.runStage(Stage::Equilibration, p.numberOfEquilibrationCycles);
    EXPECT_TRUE(std::ranges::all_of(run.lambdaMatrices, &WHAMLambdaMatrix::ready));
    EXPECT_EQ(run.numberOfEquilibrationCycles, connected ? 832uz : 833uz);
    EXPECT_EQ(run.stationaryChecks, connected ? 2uz : 0uz);
  }
}

TEST(AUTOMATIC_EQUILIBRATION, parallel_tmmc_stops_when_every_window_has_converged)
{
  for (const Move::Types swap : {Move::Types::SwapCBMC, Move::Types::SwapCBCFCMC})
  {
    ScopedScratch scratch("auto_tmmc");
    System system = makeSystem(swap);
    system.tmmc.wangLandauCheckEvery = 200;
    system.tmmc.wangLandauFlatness = 0.3;
    if (swap == Move::Types::SwapCBCFCMC) system.tmmc.numberOfLambdaBins = 5;
    ParallelTMMCParameters parameters;
    parameters.numberOfInitializationCycles = 20;
    parameters.numberOfEquilibrationCycles = 200000;
    parameters.automaticEquilibration = true;
    parameters.wangLandauTarget = 1.0e-2;
    parameters.rescaleWangLandauEvery = 50;
    parameters.numberOfProductionCycles = 200;
    parameters.numberOfWindows = 2;
    parameters.numberOfBlocks = 2;
    parameters.randomSeed = 5;
    ParallelTMMC simulation(system, {300.0}, parameters);
    simulation.run();
    EXPECT_LT(simulation.numberOfEquilibrationCycles, 200000uz);
    EXPECT_TRUE(simulation.unconvergedWalkers().empty());
    for (const System& walker : simulation.systems) EXPECT_TRUE(walker.tmmc.wangLandauBiasIsFixed());
    EXPECT_EQ(simulation.absoluteCycleOffset, 20uz + simulation.numberOfEquilibrationCycles + 200uz);
  }
}

TEST(AUTOMATIC_EQUILIBRATION, the_limit_ends_an_equilibration_that_does_not_converge)
{
  ScopedScratch scratch("auto_limit");
  ParallelTMMCParameters parameters;
  parameters.numberOfInitializationCycles = 5;
  parameters.numberOfEquilibrationCycles = 120;
  parameters.automaticEquilibration = true;
  parameters.rescaleWangLandauEvery = 50;
  parameters.numberOfProductionCycles = 100;
  parameters.numberOfWindows = 2;
  parameters.numberOfBlocks = 2;
  ParallelTMMC simulation(makeSystem(Move::Types::SwapCBMC), {300.0}, parameters);
  simulation.run();
  EXPECT_EQ(simulation.numberOfEquilibrationCycles, 120uz);
  EXPECT_EQ(simulation.absoluteCycleOffset, 225uz);
  EXPECT_FALSE(simulation.unconvergedWalkers().empty());
  EXPECT_FALSE(simulation.equilibrationHasConverged());
  for (const System& walker : simulation.systems) EXPECT_TRUE(walker.tmmc.wangLandauBiasIsFixed());
}

TEST(AUTOMATIC_EQUILIBRATION, the_input_reader_takes_auto_where_there_is_a_bias)
{
  ScopedScratch scratch("auto_reader");
  write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  write("methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["NumberOfEquilibrationCycles"] = "auto";

  input["SimulationType"] = "MonteCarloTransitionMatrix";
  EXPECT_TRUE(readerError(input).contains("is supported for"));

  // plain grand-canonical Monte Carlo has no bias to converge
  input["SimulationType"] = "MonteCarlo";
  for (auto& system : input["Systems"])
  {
    for (const char* key : {"MacroStateUseBias", "MacroStateMinimumNumberOfMolecules",
                            "MacroStateMaximumNumberOfMolecules", "MacroStateUseWangLandau",
                            "MacroStateRezeroAfterInitialization"})
      system.erase(key);
  }
  for (auto& component : input["Components"])
  {
    component.erase("SwapConventionalProbability");
    component["SwapProbability"] = 1.0;
  }
  EXPECT_TRUE(readerError(input).contains("no move of this input has one")) << readerError(input);

  for (auto& component : input["Components"])
  {
    component.erase("SwapProbability");
    component["CFCMC_CBMC_SwapProbability"] = 1.0;
  }
  EXPECT_EQ(readerError(input), "");
  InputReader reader("simulation.json");
  EXPECT_TRUE(reader.automaticEquilibration);
  EXPECT_EQ(reader.numberOfEquilibrationCycles, automaticEquilibrationLimit);

  input["NumberOfEquilibrationCycles"] = "automatic";
  EXPECT_TRUE(readerError(input).contains("non-negative integer or 'auto'"));
}

TEST(AUTOMATIC_EQUILIBRATION, wham_cbmc_waits_for_loading_and_preserves_samples_with_fewer_workers)
{
  ScopedScratch scratch("auto_wham_cbmc");
  auto run = [](std::size_t workers)
  {
    ReweightedHistogramParameters parameters;
    parameters.numberOfInitializationCycles = 20;
    parameters.numberOfEquilibrationCycles = 10000;
    parameters.automaticEquilibration = true;
    parameters.rescaleWangLandauEvery = 100;
    parameters.numberOfProductionCycles = 200;
    parameters.numberOfBlocks = 2;
    parameters.randomSeed = 42;
    parameters.wham.threads = workers;
    ReweightedHistogram simulation(makeSystem(Move::Types::SwapCBMC), {300.0}, {5.e5, 1.e6, 1.5e6}, parameters);
    EXPECT_EQ(simulation.workerCount(), std::min(workers, 3uz));
    simulation.run();
    EXPECT_GE(simulation.numberOfEquilibrationCycles, 300uz);
    EXPECT_LT(simulation.numberOfEquilibrationCycles, 10000uz);
    EXPECT_TRUE(simulation.equilibrationHasConverged());
    std::vector<std::pair<std::uint32_t, double>> result;
    for (const auto& samples : simulation.reweightingSamples)
      for (const auto& sample : samples) result.emplace_back(sample.numberOfMolecules, sample.energy);
    EXPECT_FALSE(result.empty());
    return result;
  };
  EXPECT_EQ(run(1), run(6));
}

TEST(AUTOMATIC_EQUILIBRATION, wham_bet_neutral_probe_uses_the_vdw_grid_and_preserves_it_on_restart)
{
  ScopedScratch scratch("wham_grid");
  ReweightedHistogramParameters parameters;
  parameters.computeBET = true;
  parameters.numberOfBlocks = 2;
  parameters.wham.threads = 1;
  parameters.wham.vaporRoot = true;
  ReweightedHistogram simulation(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, {5.e5, 1.e6}, parameters);
  simulation.ladderHistograms = {{41, 12}, {9, 23, 8}};
  simulation.lastPairAttempts = simulation.swapAttemptsPerPressurePair = {55};
  simulation.lastPairAccepted = simulation.swapAcceptedPerPressurePair = {4};
  const auto grid = simulation.systems.front().tmmc.lambdaGrid;
  ASSERT_EQ(grid.size(), 5uz);
  EXPECT_LT(grid[2], 0.5);
  EXPECT_EQ(grid.front(), 0.0);
  EXPECT_EQ(grid.back(), 1.0);
  {
    std::ofstream file("wham.bin", std::ios::binary);
    Archive<std::ofstream> archive(file);
    archive << simulation;
  }
  parameters.wham.optimizeLambda = false;
  parameters.wham.threads = 2;
  parameters.wham.vaporRoot = false;
  ReweightedHistogram restored(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, {5.e5, 1.e6}, parameters);
  EXPECT_TRUE(restored.systems.front().tmmc.lambdaGrid.empty());
  {
    std::ifstream file("wham.bin", std::ios::binary);
    Archive<std::ifstream> archive(file);
    archive >> restored;
  }
  EXPECT_EQ(restored.workerCount(), 1uz);
  EXPECT_TRUE(restored.wham.vaporRoot);
  EXPECT_EQ(restored.ladderHistograms, simulation.ladderHistograms);
  EXPECT_EQ(restored.lastPairAttempts, simulation.lastPairAttempts);
  EXPECT_EQ(restored.lastPairAccepted, simulation.lastPairAccepted);
  EXPECT_EQ(restored.systems.front().tmmc.lambdaGrid, grid);
}

TEST(AUTOMATIC_EQUILIBRATION, wham_v2_warmup_resumes_without_ladder_statistics)
{
  ScopedScratch scratch("wham_v2");
  ReweightedHistogramParameters parameters;
  parameters.numberOfEquilibrationCycles = 5000;
  parameters.numberOfBlocks = 2;
  const std::vector<double> pressures{1.e4, 2.e4, 4.e4};
  ReweightedHistogram original(makeSystem(Move::Types::SwapCBMC), {300.0}, pressures, parameters);
  original.autoExternalPressures = true;
  original.swapSweeps = 400;
  original.swapAttemptsPerPressurePair = {200, 200};
  original.swapAcceptedPerPressurePair = {10, 100};
  original.outputJson["initialization"]["ladderWarmup"] =
      {{"sweeps", 200}, {"attempts", {100, 100}}, {"accepted", {10, 10}}};
  original.wham.transitionMatrixLambda = false;
  ASSERT_EQ(original.versionNumber, 2uz);
  ASSERT_TRUE(original.ladderHistograms.empty());
  {
    std::ofstream file("v2.bin", std::ios::binary);
    Archive<std::ofstream> archive(file);
    archive << original;
  }
  ReweightedHistogram restored(makeSystem(Move::Types::SwapCBMC), {300.0}, pressures, parameters);
  restored.ladderHistograms = {{1}, {2}, {3}};
  restored.lastPairAttempts = {5, 6};
  restored.lastPairAccepted = {2, 1};
  {
    std::ifstream file("v2.bin", std::ios::binary);
    Archive<std::ifstream> archive(file);
    archive >> restored;
    EXPECT_EQ(file.peek(), std::char_traits<char>::eof());
  }
  EXPECT_EQ(restored.versionNumber, 2uz);
  EXPECT_FALSE(restored.wham.transitionMatrixLambda);
  EXPECT_TRUE(restored.ladderHistograms.empty());
  EXPECT_TRUE(restored.lastPairAttempts.empty());
  EXPECT_TRUE(restored.lastPairAccepted.empty());
  restored.refinePressureLadder();
  EXPECT_LT(restored.pressures[1], pressures[1]);
  const auto& report = restored.outputJson.at("initialization").at("ladderRefinement");
  EXPECT_EQ(report.at("sweeps"), 200uz);
  EXPECT_EQ(report.at("accepted"), nlohmann::json::array({0, 90}));
}

TEST(AUTOMATIC_EQUILIBRATION, wham_defers_the_initial_ladder_adjustment_only_for_automatic_cfcmc)
{
  ScopedScratch scratch("wham_ladder_warmup");
  const std::vector<double> initial{1.e4, 2.e4, 4.e4};
  for (const auto move : {Move::Types::SwapCBMC, Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC})
    for (const bool automatic : {false, true})
    {
      ReweightedHistogramParameters parameters;
      parameters.automaticEquilibration = automatic;
      parameters.numberOfEquilibrationCycles = 100000;
      parameters.numberOfBlocks = 2;
      ReweightedHistogram simulation(makeSystem(move), {300.0}, initial, parameters);
      simulation.setup();
      simulation.autoExternalPressures = true;
      simulation.nitrogenBETFillingCeiling = NitrogenBETFillingCeiling{.meanOccupancy = 580, .converged = true};
      // The top pressure looks filled, while an interior replica is still hundreds of molecules behind.
      simulation.ladderHistograms.assign(3, std::vector<std::size_t>(545));
      simulation.ladderHistograms[0][244] = 1000;
      simulation.ladderHistograms[1][244] = 1000;
      simulation.ladderHistograms[2][544] = 1000;
      simulation.swapAttemptsPerPressurePair = {250, 250};
      simulation.swapAcceptedPerPressurePair = {175, 0};
      simulation.refinePressureLadder();
      const bool deferred = automatic && move != Move::Types::SwapCBMC;
      EXPECT_EQ(simulation.pressures == initial, deferred);
      EXPECT_EQ(simulation.outputJson.at("initialization").at("ladderRefinements").empty(), deferred);
    }
}

TEST(AUTOMATIC_EQUILIBRATION, wham_pressure_changes_reset_only_moved_lambda_matrices)
{
  ScopedScratch scratch("wham_moved_tm");
  ReweightedHistogramParameters p;
  p.numberOfEquilibrationCycles = 50000;
  p.automaticEquilibration = true;
  p.numberOfBlocks = 2;
  const std::vector<double> initial{1.e4, 2.e4, 4.e4, 1.e5};
  ReweightedHistogram run(makeSystem(Move::Types::SwapCFCMC), {300.0}, initial, p);
  run.setup();
  run.autoExternalPressures = true;
  run.swapAttemptsPerPressurePair = {250, 250, 250};
  run.swapAcceptedPerPressurePair = {125, 125, 0};
  run.ladderHistograms.assign(4, std::vector<std::size_t>(36));
  ASSERT_EQ(run.lambdaMatrices.size(), 4uz);
  for (std::size_t i = 0; i < 4; ++i)
  {
    run.ladderHistograms[i][i == 3 ? 35 : 10] = 1000;
    auto& lambda = run.systems[i].components[0].lambdaGC;
    lambda.biasFactor[1] = 2.5;
    lambda.WangLandauScalingFactor = 0.0;
    run.lambdaMatrices[i].record({1, 1, 0.5}, lambda.biasFactor);
    run.lambdaMatrices[i].check(lambda.biasFactor);
  }
  run.loadingBatchSums.assign(4, std::vector<double>(8, 100.0));
  run.outputJson["output"]["equilibration"]["loadingBatchCycles"] = 20000uz;
  run.refinePressureLadder(15000);
  ASSERT_NE(run.pressures, initial);
  EXPECT_EQ(run.outputJson["output"]["equilibration"]["loadingBatchCycles"], run.rescaleWangLandauEvery);
  for (const auto& sums : run.loadingBatchSums) EXPECT_EQ(std::accumulate(sums.begin(), sums.end(), 0.0), 0.0);
  for (std::size_t i = 0; i < 4; ++i)
  {
    const auto& lambda = run.systems[i].components[0].lambdaGC;
    const bool moved = run.pressures[i] != initial[i];
    EXPECT_EQ(run.lambdaMatrices[i].attempts, moved ? 0uz : 1uz);
    EXPECT_EQ(run.lambdaMatrices[i].previousBias.empty(), moved);
    EXPECT_EQ(lambda.biasFactor[1], 2.5);
    EXPECT_EQ(lambda.WangLandauScalingFactor, 0.0);
  }
}

TEST(AUTOMATIC_EQUILIBRATION, wham_rechecks_late_filling_and_reheats_only_moved_replicas)
{
  ScopedScratch scratch("wham_late_filling");
  ReweightedHistogramParameters parameters;
  parameters.numberOfEquilibrationCycles = 130000;
  parameters.wham.transitionMatrixLambda = false;
  parameters.automaticEquilibration = true;
  parameters.rescaleWangLandauEvery = 5000;
  parameters.numberOfBlocks = 2;
  const std::vector<double> initial{1.e4, 2.e4, 4.e4, 1.e5};
  ReweightedHistogram simulation(makeSystem(Move::Types::SwapCBCFCMC), {300.0}, initial, parameters);
  simulation.setup();
  simulation.autoExternalPressures = true;
  simulation.nitrogenBETFillingCeiling = NitrogenBETFillingCeiling{.meanOccupancy = 35, .converged = true};
  auto observe = [&](std::size_t cycle, std::size_t top)
  {
    simulation.ladderHistograms.assign(4, std::vector<std::size_t>(36));
    for (std::size_t i = 0; i < 4; ++i) simulation.ladderHistograms[i][i == 3 ? top : 10] = 1000;
    for (std::size_t i = 0; i < 3; ++i)
    {
      simulation.swapAttemptsPerPressurePair[i] += 250;
      simulation.swapAcceptedPerPressurePair[i] += i == 2 ? 0 : 125;
    }
    simulation.stationaryChecks = 2;
    simulation.previousLoadingMeans.assign(4, 10.0);
    simulation.previousLoadingVariances.assign(4, 0.0);
    simulation.refinePressureLadder(cycle);
  };
  observe(0, 10);  // An unfilled top replica must not waste the initialization pass.
  EXPECT_EQ(simulation.pressures, initial);
  observe(5000, 10);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  observe(10000, 35);  // Nucleation during equilibration.
  EXPECT_EQ(simulation.pressures, initial);
  for (auto& system : simulation.systems)
  {
    auto& lambda = system.components[0].lambdaGC;
    lambda.WangLandauScalingFactor = 0.5 * lambdaWangLandauTarget;
    lambda.biasFactor[1] = 2.5;
    lambda.histogram[1] = 7;
  }
  observe(15000, 35);
  EXPECT_GT(simulation.pressures[1], initial[2]);
  EXPECT_EQ(simulation.pressures.front(), initial.front());
  EXPECT_EQ(simulation.pressures.back(), initial.back());
  EXPECT_TRUE(simulation.previousLoadingMeans.empty());
  EXPECT_TRUE(simulation.previousLoadingVariances.empty());
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  const auto& overlap = simulation.outputJson.at("output").at("equilibration").at("lastOverlap");
  EXPECT_EQ(overlap.at("attempts")[2], 250uz);
  EXPECT_EQ(overlap.at("pairs")[2].at("gap"), 25uz);
  for (std::size_t i = 0; i < 4; ++i)
  {
    const auto& lambda = simulation.systems[i].components[0].lambdaGC;
    const bool moved = i == 1 || i == 2;
    EXPECT_EQ(lambda.biasFactor[1], 2.5);
    EXPECT_EQ(lambda.histogram[1], moved ? 0 : 7);
    EXPECT_EQ(lambda.WangLandauScalingFactor, (moved ? 8.0 : 0.5) * lambdaWangLandauTarget);
  }
  for (std::size_t cycle = 20000; cycle <= 105000; cycle += 5000) observe(cycle, 35);
  const auto& init = simulation.outputJson.at("initialization");
  ASSERT_EQ(init.at("ladderRefinements").size(), 8uz);
  for (std::size_t i = 0; i < 8; ++i)
    EXPECT_EQ(init.at("ladderRefinements")[i].at("cycle"), 15000uz + i * 10000uz);
  EXPECT_EQ(init.at("ladderRefinement").at("initialPressures"), initial);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);  // Exhausting the cap cannot relax the gate.
}

TEST(AUTOMATIC_EQUILIBRATION, wham_uses_late_swaps_and_checks_short_production_twice)
{
  ScopedScratch scratch("wham_short_production");
  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 8;
  parameters.numberOfInitializationCycles = 273;
  parameters.parallelTemperingSwapEvery = 2;
  parameters.numberOfEquilibrationCycles = 20;
  parameters.numberOfProductionCycles = 1001;
  parameters.sampleReweightingEvery = 1;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 42;
  parameters.wham.threads = 2;
  parameters.wham.automaticProduction = true;
  parameters.wham.targetRelativeLoadingError = 0.9;
  ReweightedHistogram simulation(makeSystem(Move::Types::SwapCBMC, 5), {300.0}, {5.e5, 6.e5, 7.e5}, parameters);
  simulation.autoExternalPressures = true;
  simulation.run();

  // Only 68 of the 136 initialization sweeps belong to the measurement.
  const auto& refinement = simulation.outputJson.at("initialization").at("ladderRefinement");
  EXPECT_EQ(refinement.at("sweeps"), 68uz);
  EXPECT_EQ(refinement.at("attempts"), nlohmann::json::array({34, 34}));
  const auto& output = simulation.outputJson.at("output");
  const auto& checks = output.at("productionChecks");
  ASSERT_EQ(checks.size(), 2uz);
  EXPECT_EQ(checks[0].at("cycles"), 501uz);
  EXPECT_EQ(checks[1].at("cycles"), 1001uz);
  EXPECT_TRUE(output.at("productionConverged").get<bool>());

  simulation.stream.flush();
  std::ifstream log("output/output.reweighted_histogram.txt");
  std::size_t summaries = 0, headers = 0, iterations = 0, jackknives = 0;
  for (std::string line; std::getline(log, line);)
  {
    if (line.starts_with("WHAM production check at")) ++summaries;
    if (line.starts_with("Multiple-histogram reweighting (WHAM) analysis")) ++headers;
    if (line.contains("WHAM iterations:")) ++iterations;
    if (line.contains("error bars:              jackknife")) ++jackknives;
  }
  EXPECT_EQ(summaries, 2uz);
  EXPECT_EQ(headers, 1uz);
  EXPECT_EQ(iterations, 1uz);
  EXPECT_EQ(jackknives, 1uz);
}
