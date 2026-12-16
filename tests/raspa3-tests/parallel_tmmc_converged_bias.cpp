#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import parallel_tmmc;
import mc_moves_move_types;
import mc_moves_probabilities;

// A window of the parallel transition-matrix driver whose Wang-Landau step became small in equilibration keeps its
// bias fixed for all of production; a window that has not converged goes on as before (Wang-Landau for a quarter of
// production, then the transition-matrix bias) and is reported.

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

System makeSwappingSystem()
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Swap, 1.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                          std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e6, 1.0, {}, {methane}, {}, {0}, 5);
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
  EXPECT_FALSE(combinedOutput().contains("before the bias had converged"));
}

TEST(PARALLEL_TMMC_CONVERGED_BIAS, an_unconverged_bias_is_reported)
{
  ScopedCurrentPath scratch(scratchDirectory("tmmc_unconverged"));
  ParallelTMMCParameters parameters = makeParameters();
  parameters.wangLandauTarget = 1.0e-6;

  ParallelTMMC simulation(makeSwappingSystem(), {300.0}, parameters);
  simulation.run();

  EXPECT_EQ(simulation.unconvergedWalkers().size(), simulation.systems.size());
  // the scheme of an unconverged window is the one without a fixed bias
  for (const System& walker : simulation.systems) EXPECT_FALSE(walker.tmmc.useWangLandau);
  EXPECT_TRUE(combinedOutput().contains("before the bias had converged"));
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
