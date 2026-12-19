#include <gtest/gtest.h>

import std;

import archive;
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

// The BET auto-setup state of the transition-matrix and reweighted-histogram drivers (the auto flags, the
// scouted pressure plan and the filling ceiling) is produced by scouts that are not rerun on a binary restart,
// so it has to come back from the restart file.

namespace
{

System makeSystem(Move::Types swap = Move::Types::Swap)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(swap, 1.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                          std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {5}, 5);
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

TEST(TMMC_RESTART_STATE, adaptive_ceiling_rechecks_the_lambda_chain_across_a_checkpoint)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 1;
  parameters.minimumWalkersPerWindow = 2;
  parameters.automaticWindows = true;
  parameters.automaticEquilibration = true;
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
