#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import atom;
import averages;
import component;
import forcefield;
import isotherm_bet;
import json;
import mc_moves_move_types;
import mc_moves_probabilities;
import property_loading;
import randomnumbers;
import reweighted_histogram;
import simulationbox;
import system;
import units;

namespace
{

class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : original_(std::filesystem::current_path())
  {
    std::filesystem::current_path(path);
  }

  ~ScopedCurrentPath() { std::filesystem::current_path(original_); }

 private:
  std::filesystem::path original_;
};

System makeIdealParticleSystem()
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component particle(forceField, "particle", 1.0, 1.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {particle}, {}, {0}, 5);
  system.components[0].fugacityCoefficient = 1.0;
  return system;
}

ReweightedHistogram makeSingleStateDriver()
{
  System system = makeIdealParticleSystem();
  system.tmmc.maxMacrostate = 50;
  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfBlocks = 5;
  parameters.parallelTemperingSwapEvery = 0;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingPressureRange = std::make_pair(1e4, 1e4);
  parameters.reweightingNumberOfPressures = 1;
  return ReweightedHistogram(std::move(system), {300.0}, {1e4}, parameters);
}

void addBalancedSamples(ReweightedHistogram& simulation)
{
  simulation.reweightingSamples.assign(1, {});
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    for (std::size_t sample = 0; sample < 20uz; ++sample)
    {
      simulation.reweightingSamples.front().push_back(ReweightedHistogram::Sample{
          .energy = 0.0, .numberOfMolecules = 0, .block = static_cast<std::uint32_t>(block)});
      simulation.reweightingSamples.front().push_back(ReweightedHistogram::Sample{
          .energy = 0.0, .numberOfMolecules = 1, .block = static_cast<std::uint32_t>(block)});
    }
  }
}

}  // namespace

TEST(REWEIGHTED_HISTOGRAM_WHAM, recovers_sampled_mean_and_reports_convergence)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeSingleStateDriver();
  addBalancedSamples(simulation);
  simulation.computeBET = true;
  simulation.setup();
  simulation.performReweightingAnalysis();

  EXPECT_TRUE(simulation.whamConverged);
  EXPECT_LE(simulation.whamResidual, 1.0e-6);
  EXPECT_GT(simulation.whamIterations, 0uz);
  EXPECT_EQ(simulation.whamUnconvergedBlocks, 0uz);
  EXPECT_TRUE(simulation.whamUnconvergedBlockDetails.empty());
  ASSERT_TRUE(simulation.outputJson["output"]["reweighting"]["unconvergedBlockDetails"].is_array());
  EXPECT_TRUE(simulation.outputJson["output"]["reweighting"]["unconvergedBlockDetails"].empty());
  ASSERT_TRUE(simulation.outputJson["output"]["reweighting"]["states"].is_array());
  ASSERT_FALSE(simulation.outputJson["output"]["reweighting"]["states"].empty());
  EXPECT_NEAR(simulation.outputJson["output"]["reweighting"]["states"][0]["reweightedLoading"].get<double>(), 0.5,
              1.0e-8);
  EXPECT_TRUE(std::filesystem::exists("wham/reweighted_isotherm_300.reweighted_histogram.txt"));
  EXPECT_TRUE(std::filesystem::exists("wham/density_of_states.reweighted_histogram.txt"));
  EXPECT_TRUE(std::filesystem::exists("wham/reweighted_free_energies.reweighted_histogram.txt"));
}

// A replica that was run with another 'IdealGasRosenbluthWeight' than that of the growth (twice it here) samples half
// the activity of its fugacity. The reweighted isotherm is at the fugacity it is reported at, for the temperature of
// the replica as for one next to it: it took the normalization of the replica at the former, and jumped there.
TEST(REWEIGHTED_HISTOGRAM_WHAM, a_given_rosenbluth_weight_belongs_to_the_replica_and_not_to_its_temperature)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeSingleStateDriver();
  addBalancedSamples(simulation);
  simulation.reweightingTemperatures = {300.0, 300.0001};
  simulation.setup();
  simulation.systems[0].components[0].logInsertionNormalization = std::log(2.0);
  simulation.reweightingLogNormalization = {0.0, 0.0};
  simulation.performReweightingAnalysis();

  // the replica against its own samples: half of them hold a molecule
  EXPECT_NEAR(simulation.outputJson["output"]["reweighting"]["states"][0]["reweightedLoading"].get<double>(), 0.5,
              1.0e-8);
  // at twice the activity the odds of the molecule are two to one
  ASSERT_EQ(simulation.reweightedIsotherms.size(), 2uz);
  for (const auto& isotherm : simulation.reweightedIsotherms)
  {
    ASSERT_EQ(isotherm.points.size(), 1uz);
    EXPECT_NEAR(isotherm.points[0].moleculesPerCell, 2.0 / 3.0, 1.0e-5) << isotherm.temperature;
  }
}

// The ideal-gas Rosenbluth weight of a molecule of one conformation is known. One that was given for it divided the
// activity of each replica, and the analysis, which takes the replicas to sample their fugacity, reported the loading
// of half of it for a weight of two. The replicas now run with the known one, whatever was given.
TEST(REWEIGHTED_HISTOGRAM_WHAM, a_weight_given_for_a_molecule_of_one_conformation_is_not_in_the_replicas)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  const std::vector<double> temperatures{300.0, 400.0};
  System system = makeIdealParticleSystem();
  system.tmmc.maxMacrostate = 50;
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  system.components[0].swappable = true;
  ReweightedHistogramParameters parameters;
  parameters.numberOfProductionCycles = 10;
  parameters.writeBinaryRestartEvery = 0;
  for (const std::vector<double>& ladder : {std::vector<double>{}, std::vector<double>{0.5, 2.0}})
  {
    system.components[0].idealGasRosenbluthWeight = 2.0;
    system.components[0].idealGasRosenbluthWeightLadder = ladder;
    const ReweightedHistogram simulation(system, temperatures, {1e4}, parameters);
    ASSERT_EQ(simulation.systems.size(), 2uz);
    for (const System& replica : simulation.systems)
    {
      EXPECT_EQ(replica.components[0].logIdealGasRosenbluthWeight(), 0.0);
      EXPECT_EQ(replica.components[0].logInsertionNormalization.value_or(0.0), 0.0);
    }
  }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, empty_samples_skip_analysis)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeSingleStateDriver();
  simulation.reweightingSamples.assign(1, {});
  simulation.setup();
  simulation.performReweightingAnalysis();

  // nothing was solved: an empty analysis is not reported as a converged one
  EXPECT_FALSE(simulation.whamConverged);
  EXPECT_EQ(simulation.whamIterations, 0uz);
  EXPECT_TRUE(simulation.reweightedIsotherms.empty());
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, molecules_per_cell_is_box_total_without_framework)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeSingleStateDriver();
  simulation.reweightingSamples.assign(1, {});
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    for (std::size_t sample = 0; sample < 10uz; ++sample)
    {
      simulation.reweightingSamples.front().push_back(ReweightedHistogram::Sample{
          .energy = 0.0, .numberOfMolecules = 4, .block = static_cast<std::uint32_t>(block)});
    }
  }
  simulation.setup();
  simulation.performReweightingAnalysis();

  ASSERT_FALSE(simulation.reweightedIsotherms.empty());
  ASSERT_FALSE(simulation.reweightedIsotherms.front().points.empty());
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().moleculesPerCell, 4.0, 1.0e-12);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, reweighting_at_the_sampled_state_of_a_mixture_component_recovers_its_mean)
{
  // The front component of an equimolar ideal mixture: the walker ran at the fugacity y phi P, so reweighting to
  // its own temperature and pressure must reproduce the sampled mean (a target fugacity without the mole fraction
  // doubles it, and the reweighted loading of N = 0, 1 becomes 2/3).
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component first(forceField, "first", 0.0, 0.0, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                        {}, {}, 5, 21);
  const Component second(forceField, "second", 0.0, 0.0, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 1, false, false)},
                         {}, {}, 5, 21);
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {first, second}, {}, {0, 0},
                5);
  system.components[0].molFraction = 0.5;
  system.components[1].molFraction = 0.5;
  system.tmmc.maxMacrostate = 50;

  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfBlocks = 5;
  parameters.parallelTemperingSwapEvery = 0;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingPressureRange = std::make_pair(1e4, 1e4);
  parameters.reweightingNumberOfPressures = 1;
  ReweightedHistogram simulation(std::move(system), {300.0}, {1e4}, parameters);
  addBalancedSamples(simulation);
  simulation.setup();
  for (System& replica : simulation.systems)
  {
    for (Component& component : replica.components) component.fugacityCoefficient = 1.0;
  }
  simulation.performReweightingAnalysis();

  ASSERT_FALSE(simulation.reweightedIsotherms.empty());
  ASSERT_FALSE(simulation.reweightedIsotherms.front().points.empty());
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().moleculesPerCell, 0.5, 1.0e-8);
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().fugacity, 0.5e4, 1.0e-6);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, reweighting_takes_the_adsorbate_behind_a_fixed_cation)
{
  // Fixed cations listed before the adsorbate: the state fugacity, the reweighted fugacity and the direct loading
  // were those of component 0, the cation, whose mole fraction is zero (ln(beta f) of minus infinity).
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  Component cation(forceField, "cation", 0.0, 0.0, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {},
                   {}, 5, 21);
  cation.type = Component::Type::Cation;
  const Component particle(forceField, "particle", 0.0, 0.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 1, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {cation, particle}, {},
                {3, 0}, 5);
  system.components[0].molFraction = 0.0;
  system.components[1].molFraction = 1.0;
  system.tmmc.maxMacrostate = 50;
  ASSERT_EQ(system.tmmcComponent(), 1uz);

  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfBlocks = 5;
  parameters.parallelTemperingSwapEvery = 0;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingPressureRange = std::make_pair(1e4, 1e4);
  parameters.reweightingNumberOfPressures = 1;
  ReweightedHistogram simulation(std::move(system), {300.0}, {1e4}, parameters);
  addBalancedSamples(simulation);
  simulation.setup();
  for (System& replica : simulation.systems)
  {
    for (Component& component : replica.components) component.fugacityCoefficient = 1.0;
  }
  simulation.performReweightingAnalysis();

  EXPECT_TRUE(simulation.whamConverged);
  ASSERT_FALSE(simulation.reweightedIsotherms.empty());
  ASSERT_FALSE(simulation.reweightedIsotherms.front().points.empty());
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().moleculesPerCell, 0.5, 1.0e-8);
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().fugacity, 1.0e4, 1.0e-6);
  EXPECT_NEAR(simulation.outputJson["output"]["reweighting"]["states"][0]["fugacity"].get<double>(), 1.0e4, 1.0e-6);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, constructor_refuses_runs_it_can_not_analyse)
{
  auto make = [](auto&& change)
  {
    System system = makeIdealParticleSystem();
    system.tmmc.maxMacrostate = 50;
    system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
    system.components[0].swappable = true;
    ReweightedHistogramParameters parameters;
    parameters.numberOfProductionCycles = 10;
    parameters.writeBinaryRestartEvery = 0;
    std::vector<double> pressures{1e4, 2e4};
    change(system, parameters, pressures);
    return ReweightedHistogram(std::move(system), {300.0}, pressures, parameters);
  };
  EXPECT_NO_THROW(make([](System&, ReweightedHistogramParameters&, std::vector<double>&) {}));
  // zero blocks wrote past the end of the per-block histograms
  EXPECT_THROW(make([](System&, ReweightedHistogramParameters& parameters, std::vector<double>&)
                    { parameters.numberOfBlocks = 0; }),
               std::runtime_error);
  // ln(beta f) of a zero pressure
  EXPECT_THROW(make([](System&, ReweightedHistogramParameters&, std::vector<double>& pressures) { pressures[0] = 0.0; }),
               std::runtime_error);
  EXPECT_THROW(make([](System&, ReweightedHistogramParameters& parameters, std::vector<double>&)
                    { parameters.reweightingPressureRange = std::make_pair(0.0, 1e5); }),
               std::runtime_error);
  // a transition-matrix bias is not the Boltzmann distribution the reduced potentials assume
  EXPECT_THROW(make([](System& system, ReweightedHistogramParameters&, std::vector<double>&)
                    { system.tmmc.doTMMC = true; }),
               std::runtime_error);
  EXPECT_THROW(make([](System& system, ReweightedHistogramParameters&, std::vector<double>&)
                    { system.components[0].mc_moves_probabilities.setProbability(Move::Types::IdentityChangeCBMC, 1.0); }),
               std::runtime_error);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, inner_steps_equal_filling_ceiling)
{
  ReweightedHistogram simulation = makeSingleStateDriver();
  EXPECT_EQ(simulation.numberOfStepsPerCycle, 50uz);
  EXPECT_EQ(simulation.numberOfStepsPerCycle, simulation.systems.front().tmmc.maxMacrostate);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, lambda0_block_error_needs_three_blocks)
{
  const double mean = 2.0;
  const std::vector<double> twoBlocks{1.5, 2.5};
  EXPECT_DOUBLE_EQ(blockErrorEstimate(twoBlocks, mean), 0.0);

  const std::vector<double> fiveBlocks{1.6, 1.8, 2.0, 2.2, 2.4};
  EXPECT_GT(blockErrorEstimate(fiveBlocks, mean), 0.0);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, weight_ignores_lambda_bias_without_fractional_molecule)
{
  System system = makeIdealParticleSystem();
  ASSERT_FALSE(system.components[0].hasFractionalMolecule);
  EXPECT_FALSE(system.lambdaWangLandauIsActive(0));

  system.components[0].lambdaGC.biasFactor.assign(system.components[0].lambdaGC.numberOfSamplePoints, -1.0e4);
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  EXPECT_TRUE(std::isfinite(system.weight()));

  // a fractional molecule alone is not a GC lambda coordinate (it may be a pair's, a group's or a Gibbs one)
  system.components[0].hasFractionalMolecule = true;
  EXPECT_FALSE(system.lambdaWangLandauIsActive(0));
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  system.numberOfGCFractionalMoleculesPerComponent_CFCMC[0] = 1;
  EXPECT_TRUE(system.lambdaWangLandauIsActive(0));
  // (decoupled: one, whatever the bias of the bin; coupled: not a configuration of the system asked for)
  system.components[0].lambdaGC.biasFactor[0] = std::log(2.0);
  system.components[0].lambdaGC.setCurrentBin(0);
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  system.components[0].lambdaGC.setCurrentBin(1);
  EXPECT_DOUBLE_EQ(system.weight(), 0.0);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, weight_includes_pair_and_group_swap_lambda_bias)
{
  const ForceField forceField({{"A", false, 1.0, 1.0, 0.0, 1, false}, {"B", false, 1.0, -1.0, 0.0, 2, false}},
                              {{0.0, 1.0}, {0.0, 1.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                              true, false, false);
  const Component a(forceField, "A", 1.0, 1.0, 0.0, {Atom({0.0, 0.0, 0.0}, 1.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5,
                    21);
  const Component b(forceField, "B", 1.0, 1.0, 0.0, {Atom({0.0, 0.0, 0.0}, -1.0, 1.0, 0, 1, 1, false, false)}, {}, {},
                    5, 21);
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {a, b}, {}, {0, 0}, 5);

  // component 0 drives an ion-pair with component 1 and a group with two satellites of component 1
  system.components[0].pairComponentId = 1;
  system.components[1].pairComponentId = 0;
  system.components[0].groupComponentIds = {1, 1};
  system.components[0].hasFractionalMolecule = true;
  system.components[1].hasFractionalMolecule = true;

  // no CFCMC pair/group move enabled: the (arbitrary) pair/group bias factors must not leak into the weight
  for (Component& component : system.components)
  {
    component.lambdaPairSwap.biasFactor.assign(component.lambdaPairSwap.numberOfSamplePoints, -1.0e4);
    component.lambdaPairSwapCB.biasFactor.assign(component.lambdaPairSwapCB.numberOfSamplePoints, -1.0e4);
    component.lambdaGroupSwap.biasFactor.assign(component.lambdaGroupSwap.numberOfSamplePoints, -1.0e4);
    component.lambdaGroupSwapCB.biasFactor.assign(component.lambdaGroupSwapCB.numberOfSamplePoints, -1.0e4);
  }
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);

  // enabling the moves on the driving component activates exactly its four histograms, not the partner's
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwapCFCMC, 1.0);
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwapCBCFCMC, 1.0);
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCFCMC, 1.0);
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCBCFCMC, 1.0);
  ASSERT_TRUE(system.componentDrivesPairSwapLambda(0, Move::Types::PairSwapCFCMC));
  ASSERT_FALSE(system.componentDrivesPairSwapLambda(1, Move::Types::PairSwapCFCMC));
  ASSERT_TRUE(system.componentDrivesGroupSwapLambda(0, Move::Types::GroupSwapCFCMC));

  Component& driver = system.components[0];
  driver.lambdaPairSwap.biasFactor.assign(driver.lambdaPairSwap.numberOfSamplePoints, std::log(2.0));
  driver.lambdaPairSwapCB.biasFactor.assign(driver.lambdaPairSwapCB.numberOfSamplePoints, std::log(3.0));
  driver.lambdaGroupSwap.biasFactor.assign(driver.lambdaGroupSwap.numberOfSamplePoints, std::log(5.0));
  driver.lambdaGroupSwapCB.biasFactor.assign(driver.lambdaGroupSwapCB.numberOfSamplePoints, std::log(7.0));
  // every one of them decoupled: the configuration counts, with one whatever the biases
  for (auto* histogram :
       {&driver.lambdaPairSwap, &driver.lambdaPairSwapCB, &driver.lambdaGroupSwap, &driver.lambdaGroupSwapCB})
  {
    histogram->setCurrentBin(0);
  }
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  // any one of them coupled: it does not
  for (auto* histogram :
       {&driver.lambdaPairSwap, &driver.lambdaPairSwapCB, &driver.lambdaGroupSwap, &driver.lambdaGroupSwapCB})
  {
    histogram->setCurrentBin(1);
    EXPECT_DOUBLE_EQ(system.weight(), 0.0);
    // (its own histogram is sampled at every lambda of its own)
    EXPECT_DOUBLE_EQ(system.decoupledWeight(histogram), 1.0);
    histogram->setCurrentBin(0);
  }

  // the GC lambda counts alongside the pair/group ones once the component has that coordinate
  driver.lambdaGC.biasFactor.assign(driver.lambdaGC.numberOfSamplePoints, std::log(11.0));
  driver.lambdaGC.setCurrentBin(1);
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  system.numberOfGCFractionalMoleculesPerComponent_CFCMC[0] = 1;
  EXPECT_DOUBLE_EQ(system.weight(), 0.0);
  driver.lambdaGC.setCurrentBin(0);
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, empty_loading_average_is_finite)
{
  const SimulationBox box(10.0, 10.0, 10.0);
  const LoadingData empty(1, {0uz}, box);
  EXPECT_TRUE(std::isfinite(empty.inverseNumberDensities[0]));
  EXPECT_DOUBLE_EQ(empty.inverseNumberDensities[0], 0.0);

  PropertyLoading loadings(5, 1);
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    loadings.addSample(block, empty, 1.0);
    loadings.addSample(block, LoadingData(1, {8uz}, box), 1.0);
  }

  const auto [mean, error] = loadings.average();
  EXPECT_TRUE(std::isfinite(mean.numberOfMolecules[0]));
  EXPECT_TRUE(std::isfinite(mean.inverseNumberDensities[0]));
  EXPECT_NEAR(mean.numberOfMolecules[0], 4.0, 1.0e-12);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, equal_occupancy_keeps_log_spacing_for_henry_isotherm)
{
  const std::vector<double> pressures{1.0e-2, 1.0e-1, 1.0, 1.0e1, 1.0e2};
  std::vector<double> occupancies(pressures.size());
  for (std::size_t i = 0; i < pressures.size(); ++i)
  {
    occupancies[i] = std::log(pressures[i]);
  }

  const std::vector<double> placed = placePressuresByEqualOccupancy(pressures, occupancies);
  ASSERT_EQ(placed.size(), pressures.size());
  EXPECT_DOUBLE_EQ(placed.front(), pressures.front());
  EXPECT_DOUBLE_EQ(placed.back(), pressures.back());
  for (std::size_t i = 0; i < pressures.size(); ++i)
  {
    EXPECT_NEAR(placed[i], pressures[i], 1.0e-6 * pressures[i]);
  }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, equal_occupancy_clusters_rungs_in_type_I_step)
{
  const std::vector<double> pressures{1.0e-4, 1.0e-3, 1.0e-2, 1.0e-1, 1.0, 1.0e1, 1.0e2, 1.0e5};
  const std::vector<double> occupancies{0.0, 0.0, 0.1, 9.9, 10.0, 10.0, 10.0, 10.0};

  const std::vector<double> placed = placePressuresByEqualOccupancy(pressures, occupancies);
  ASSERT_EQ(placed.size(), pressures.size());
  EXPECT_DOUBLE_EQ(placed.front(), pressures.front());
  EXPECT_DOUBLE_EQ(placed.back(), pressures.back());

  std::size_t inJump = 0uz;
  for (std::size_t i = 1; i + 1 < placed.size(); ++i)
  {
    if (placed[i] >= 1.0e-3 && placed[i] <= 1.0)
    {
      ++inJump;
    }
  }
  EXPECT_GE(inJump, 4uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, equal_occupancy_keeps_flat_ladder)
{
  const std::vector<double> pressures{1.0, 10.0, 100.0};
  const std::vector<double> occupancies{5.0, 5.0, 5.0};
  const std::vector<double> placed = placePressuresByEqualOccupancy(pressures, occupancies);
  ASSERT_EQ(placed, pressures);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, langmuir_equal_occupancy_keeps_endpoints)
{
  const double henry = 600.0;
  const double nSat = 23.0;
  const double lo = 1.0e-4;
  const double hi = 1.0e5;
  const std::vector<double> placed = placePressuresByLangmuirEqualOccupancy(lo, hi, 8uz, henry, nSat);
  ASSERT_EQ(placed.size(), 8uz);
  EXPECT_DOUBLE_EQ(placed.front(), lo);
  EXPECT_DOUBLE_EQ(placed.back(), hi);
  for (std::size_t i = 1; i < placed.size(); ++i)
  {
    EXPECT_GT(placed[i], placed[i - 1]);
  }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, langmuir_equal_occupancy_clusters_rungs_at_half_filling)
{
  const double henry = 600.0;
  const double nSat = 23.0;
  const double halfFilling = nSat / henry;
  const std::vector<double> placed = placePressuresByLangmuirEqualOccupancy(1.0e-4, 1.0e5, 16uz, henry, nSat);

  std::size_t nearStep = 0uz;
  for (std::size_t i = 1; i + 1 < placed.size(); ++i)
  {
    if (placed[i] >= 0.1 * halfFilling && placed[i] <= 10.0 * halfFilling)
    {
      ++nearStep;
    }
  }
  EXPECT_GE(nearStep, 3uz);

  const double maxLogGap = nitrogenBETMaxLogSpacingMultiplier * std::log(placed.back() / placed.front()) / 15.0;
  EXPECT_GT(placed[placed.size() - 2], std::exp(std::log(placed.back()) - maxLogGap * 1.000001));
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, langmuir_log_gap_at_most_twice_equal_spacing)
{
  const std::vector<double> placed = placePressuresByLangmuirEqualOccupancy(1.0e-4, 1.0e5, 16uz, 600.0, 23.0);
  ASSERT_EQ(placed.size(), 16uz);

  const double maxLogGap = nitrogenBETMaxLogSpacingMultiplier * std::log(placed.back() / placed.front()) / 15.0;
  double largest = 0.0;
  for (std::size_t i = 1; i < placed.size(); ++i)
  {
    largest = std::max(largest, std::log(placed[i] / placed[i - 1]));
    EXPECT_LE(std::log(placed[i] / placed[i - 1]), maxLogGap * (1.0 + 1.0e-12));
  }
  EXPECT_GT(largest, 0.5 * maxLogGap);
  EXPECT_GT(placed[placed.size() - 2], 1.0e2);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, langmuir_equal_occupancy_falls_back_without_henry)
{
  const std::vector<double> placed = placePressuresByLangmuirEqualOccupancy(1.0e-2, 1.0e2, 5uz, 0.0, 20.0);
  ASSERT_EQ(placed.size(), 5uz);
  EXPECT_DOUBLE_EQ(placed.front(), 1.0e-2);
  EXPECT_DOUBLE_EQ(placed.back(), 1.0e2);
  EXPECT_NEAR(placed[2], 1.0, 1.0e-12);
}

namespace
{
// ln Pi(N; P0) of a small microporous cell: 40 strong sites that are full far below P0, and 60 weak ones that fill
// slowly around the monolayer point (n is flat there, as in the zeolite SAF).
std::vector<double> microporousLogProbability()
{
  constexpr std::size_t strong = 40, weak = 60;
  auto logBinomial = [](std::size_t n, std::size_t k)
  { return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0); };
  std::vector<double> result(strong + weak + 1uz);
  for (std::size_t n = 0; n < result.size(); ++n)
  {
    double sum = 0.0;
    for (std::size_t k = n > weak ? n - weak : 0uz; k <= std::min(n, strong); ++k)
      sum += std::exp(logBinomial(strong, k) + static_cast<double>(k) * std::log(2.0e4) +
                      logBinomial(weak, n - k) + static_cast<double>(n - k) * std::log(3.0) - 400.0);
    result[n] = std::log(sum);
  }
  return result;
}

std::vector<double> loadingProbability(std::span<const double> logProbability, double relativePressure)
{
  std::vector<double> p(logProbability.size());
  for (std::size_t n = 0; n < p.size(); ++n)
    p[n] = logProbability[n] + static_cast<double>(n) * std::log(relativePressure);
  const double maximum = std::ranges::max(p);
  double sum = 0.0;
  for (double& value : p) sum += value = std::exp(value - maximum);
  for (double& value : p) value /= sum;
  return p;
}

std::vector<std::vector<std::size_t>> loadingHistograms(std::span<const double> logProbability,
                                                        std::span<const double> pressures, double saturationPressure,
                                                        std::size_t samples)
{
  std::vector<std::vector<std::size_t>> histograms;
  for (const double pressure : pressures)
  {
    auto& histogram = histograms.emplace_back();
    for (const double p : loadingProbability(logProbability, pressure / saturationPressure))
      histogram.push_back(static_cast<std::size_t>(std::llround(p * static_cast<double>(samples))));
  }
  return histograms;
}

std::vector<double> logSpaced(double lowest, double highest, std::size_t count)
{
  std::vector<double> pressures(count);
  for (std::size_t i = 0; i < count; ++i)
    pressures[i] = lowest * std::pow(highest / lowest, static_cast<double>(i) / static_cast<double>(count - 1uz));
  pressures.back() = highest;
  return pressures;
}
}  // namespace

TEST(REWEIGHTED_HISTOGRAM_WHAM, half_of_the_rungs_go_to_where_they_determine_the_bet_area)
{
  constexpr double p0 = 101325.0;
  const auto logProbability = microporousLogProbability();
  const auto pressures = logSpaced(1.0, p0, 24);
  const auto placement =
      placePressuresForBETArea(pressures, loadingHistograms(logProbability, pressures, p0, 1000000uz), p0, 0.02);
  ASSERT_TRUE(placement);
  ASSERT_EQ(placement->pressures.size(), pressures.size());
  EXPECT_EQ(placement->pressures.front(), pressures.front());
  EXPECT_EQ(placement->pressures.back(), pressures.back());
  EXPECT_TRUE(std::ranges::adjacent_find(placement->pressures, std::ranges::greater_equal{}) ==
              placement->pressures.end());
  EXPECT_EQ(placement->overlapRungs, 12uz);

  // the monolayer point from the exact isotherm
  auto monolayer = [&](std::span<const double> logPi)
  {
    double largest = 0.0, loading = 0.0, position = 0.0;
    for (double y = std::log(1.0e-3); y < std::log(0.5); y += 0.004)
    {
      const auto p = loadingProbability(logPi, std::exp(y));
      double mean = 0.0;
      for (std::size_t n = 0; n < p.size(); ++n) mean += p[n] * static_cast<double>(n);
      const double free = 1.0 - std::exp(y);
      if (mean * free * free > largest) std::tie(largest, loading, position) = std::tuple(mean * free * free, mean, y);
    }
    return std::pair{loading, p0 * std::exp(position)};
  };
  const auto [exactLoading, exactPressure] = monolayer(logProbability);
  EXPECT_NEAR(std::log(placement->monolayerPressure / exactPressure), 0.0, 0.03);

  // The overlap stays that of a connected ladder.
  for (std::size_t i = 1; i < pressures.size(); ++i)
  {
    const auto a = loadingProbability(logProbability, placement->pressures[i - 1uz] / p0);
    const auto b = loadingProbability(logProbability, placement->pressures[i] / p0);
    double overlap = 0.0;
    for (std::size_t n = 0; n < a.size(); ++n) overlap += std::min(a[n], b[n]);
    EXPECT_GE(overlap, 0.02);
  }

  // The predicted gain is the real one: the scatter of the loading at the monolayer point over repeated samplings of
  // both ladders. (Pi from the counts of every pair of neighboring loadings, by the same conditional likelihood.)
  std::mt19937_64 generator(20261231);
  auto scatter = [&](std::span<const double> ladder)
  {
    constexpr std::size_t samples = 20000, repeats = 60;
    std::vector<std::vector<double>> cumulative;
    for (const double pressure : ladder)
    {
      auto p = loadingProbability(logProbability, pressure / p0);
      std::partial_sum(p.begin(), p.end(), p.begin());
      cumulative.push_back(std::move(p));
    }
    double sum = 0.0;
    for (std::size_t repeat = 0; repeat < repeats; ++repeat)
    {
      std::vector<std::vector<double>> counts(ladder.size(), std::vector<double>(logProbability.size()));
      for (std::size_t i = 0; i < ladder.size(); ++i)
        for (std::size_t k = 0; k < samples; ++k)
        {
          const double drawn = std::uniform_real_distribution<double>(0.0, cumulative[i].back())(generator);
          const auto n = std::ranges::upper_bound(cumulative[i], drawn) - cumulative[i].begin();
          ++counts[i][std::min(static_cast<std::size_t>(n), logProbability.size() - 1uz)];
        }
      std::vector<double> logPi(logProbability);  // exact where the ladder has no counts, far from the point
      for (std::size_t n = 0; n + 1uz < logPi.size(); ++n)
      {
        double below = 0.0, above = 0.0;
        for (const auto& row : counts)
        {
          below += row[n];
          above += row[n + 1uz];
        }
        double low = logProbability[n + 1uz] - logProbability[n] - 5.0, high = low + 10.0;
        for (int step = 0; below > 0.0 && above > 0.0 && step < 40; ++step)
        {
          const double middle = 0.5 * (low + high);
          double excess = 0.0;
          for (std::size_t i = 0; i < ladder.size(); ++i)
            excess += counts[i][n + 1uz] -
                      (counts[i][n] + counts[i][n + 1uz]) / (1.0 + std::exp(-middle - std::log(ladder[i] / p0)));
          (excess > 0.0 ? low : high) = middle;
        }
        logPi[n + 1uz] = logPi[n] + 0.5 * (low + high);
      }
      const double deviation = monolayer(logPi).first - exactLoading;
      sum += deviation * deviation / static_cast<double>(repeats);
    }
    return sum;
  };
  const double measured = scatter(pressures) / scatter(placement->pressures);
  EXPECT_GT(placement->varianceRatio, 2.0);
  // (a ratio of two variances from 60 samples each: a standard error of 26 %)
  EXPECT_NEAR(std::log(measured / placement->varianceRatio), 0.0, 0.8);
}

// A BET isotherm (a monolayer of 50 molecules, C = 50) up to x = 0.22, where the pores fill to 105 molecules, as in
// COF-5. Then n(1 - x)^2 has two maxima: 38.6 at the monolayer point, x = 0.13, and 55.6 after the step, at 0.25, where
// no BET window is valid. The rungs go to the first one.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_placement_ignores_a_higher_maximum_after_the_pores_have_filled)
{
  constexpr double p0 = 101325.0;
  std::vector<double> logProbability{0.0};
  for (std::size_t n = 0; n < 130; ++n)
  {
    const double loading = static_cast<double>(n) + 0.5;
    double low = 0.0, high = 0.22;
    while (high - low > 1.0e-12)
    {
      const double x = 0.5 * (low + high);
      (50.0 * 50.0 * x / ((1.0 - x) * (1.0 + 49.0 * x)) < loading ? low : high) = x;
    }
    logProbability.push_back(logProbability.back() - std::log(high) - 0.6 * std::max(0.0, loading - 105.0));
  }
  const auto pressures = logSpaced(1.0e-3 * p0, p0, 24);
  const auto placement =
      placePressuresForBETArea(pressures, loadingHistograms(logProbability, pressures, p0, 1000000uz), p0, 0.02);
  ASSERT_TRUE(placement);
  EXPECT_NEAR(placement->monolayerPressure / p0, 0.13, 0.01);
  auto between = [&](double low, double high)
  { return std::ranges::count_if(placement->pressures, [&](double p) { return p > low * p0 && p < high * p0; }); };
  EXPECT_GE(between(0.08, 0.20), 10);
  EXPECT_LE(between(0.23, 0.40), 4);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_placement_bridges_loadings_that_were_not_visited)
{
  constexpr double p0 = 101325.0;
  const auto logProbability = microporousLogProbability();
  const auto pressures = logSpaced(1.0, p0, 24);
  auto histograms = loadingHistograms(logProbability, pressures, p0, 1000000uz);
  const auto complete = placePressuresForBETArea(pressures, histograms, p0, 0.02);
  for (auto& histogram : histograms) histogram[15] = histogram[16] = histogram[23] = 0;
  const auto bridged = placePressuresForBETArea(pressures, histograms, p0, 0.02);
  ASSERT_TRUE(complete && bridged);
  EXPECT_NEAR(bridged->monolayerPressure, complete->monolayerPressure, 1.0e-3 * complete->monolayerPressure);
  EXPECT_NEAR(bridged->varianceRatio, complete->varianceRatio, 0.1 * complete->varianceRatio);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_placement_keeps_a_ladder_that_it_can_not_improve)
{
  constexpr double p0 = 101325.0;
  const auto logProbability = microporousLogProbability();
  auto place = [&](const std::vector<double>& pressures, double overlap)
  {
    return placePressuresForBETArea(pressures, loadingHistograms(logProbability, pressures, p0, 1000000uz), p0,
                                    overlap);
  };
  // no monolayer point inside the ladder: n(1 - x)^2 still rises at its top
  EXPECT_FALSE(place(logSpaced(1.0, 500.0, 16), 0.02));
  // the overlap needs all rungs
  EXPECT_FALSE(place(logSpaced(1.0, p0, 24), 0.9));
  // nothing measured
  const auto pressures = logSpaced(1.0, p0, 24);
  EXPECT_FALSE(placePressuresForBETArea(pressures, std::vector<std::vector<std::size_t>>(24), p0, 0.02));
  EXPECT_FALSE(placePressuresForBETArea(pressures, {}, p0, 0.02));
  // a second placement has next to nothing to gain
  const auto placed = place(pressures, 0.02);
  ASSERT_TRUE(placed);
  const auto again = place(placed->pressures, 0.02);
  if (again) EXPECT_LT(again->varianceRatio, 1.1);
}

namespace
{
// ln Pi(N; P0) of a pore that fills in one step (a lattice gas with the attraction J of a mean field) next to strong
// sites that are full before it.
std::vector<double> condensingLogProbability(std::size_t sites, double logAffinity, double attraction,
                                             std::size_t strong, double logStrongAffinity)
{
  auto logBinomial = [](std::size_t n, std::size_t k)
  { return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0); };
  std::vector<double> result(sites + strong + 1uz);
  for (std::size_t n = 0; n < result.size(); ++n)
  {
    std::vector<double> terms;
    for (std::size_t k = n > sites ? n - sites : 0uz; k <= std::min(n, strong); ++k)
    {
      const double weak = static_cast<double>(n - k);
      terms.push_back(logBinomial(strong, k) + static_cast<double>(k) * logStrongAffinity + logBinomial(sites, n - k) +
                      weak * logAffinity + attraction * weak * weak / (2.0 * static_cast<double>(sites)));
    }
    const double largest = std::ranges::max(terms);
    double sum = 0.0;
    for (const double term : terms) sum += std::exp(term - largest);
    result[n] = largest + std::log(sum);
  }
  return result;
}
}  // namespace

// With a condensation step between two pressures the two sides of the ladder share as little as 1e-20 of their
// loadings. The variance of the BET area on such a ladder was lost in rounding: NaN, negative (the placement was then
// refused and the ladder with the gap kept), or too small by any factor. The ratios to compare with are from the same
// equations in 120 decimal digits.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_placement_measures_a_ladder_with_a_gap)
{
  constexpr double p0 = 101325.0;
  struct Case
  {
    std::size_t sites;
    double logAffinity, attraction;
    std::size_t strong;
    double logStrongAffinity;
    std::size_t rungs;
    double ratio;
  };
  for (const Case& pore : {Case{200, 2.0, 8.0, 20, 12.0, 8, 5.182e17}, Case{400, 1.0, 8.0, 40, 10.0, 16, 4.617e15},
                           Case{400, 2.0, 8.0, 20, 12.0, 12, 1.953e7}, Case{1000, 1.0, 8.0, 40, 10.0, 24, 1.386e13},
                           // the step plays no part where the monolayer point is well away from it
                           Case{100, 3.0, 6.0, 0, 0.0, 8, 3.300}, Case{100, 3.0, 8.0, 0, 0.0, 16, 2.831},
                           // and a ladder without a gap
                           Case{400, 1.0, 8.0, 40, 10.0, 24, 31.98}})
  {
    SCOPED_TRACE(std::format("{} sites, {} rungs", pore.sites, pore.rungs));
    const auto logProbability = condensingLogProbability(pore.sites, pore.logAffinity, pore.attraction, pore.strong,
                                                         pore.logStrongAffinity);
    const auto pressures = logSpaced(1.0, p0, pore.rungs);
    const auto placement =
        placePressuresForBETArea(pressures, loadingHistograms(logProbability, pressures, p0, 1000000uz), p0, 0.02);
    ASSERT_TRUE(placement);
    EXPECT_NEAR(std::log(placement->varianceRatio / pore.ratio), 0.0, 0.01);
    EXPECT_EQ(placement->pressures.size(), pressures.size());
    EXPECT_TRUE(std::ranges::adjacent_find(placement->pressures, std::ranges::greater_equal{}) ==
                placement->pressures.end());
  }
}

// Pressures that lie within 1e-8 of one another, around the monolayer point: every candidate coincides with a rung that
// is there already, and the first of an empty list was read and erased. (The loadings of four sites that are half full
// have var(N) / n = 1/2 = 2x / (1 - x) at x = 0.2, which is the condition for the largest n(1 - x)^2. The measured
// point is next to that, as the ratios of the probabilities are solved to 1e-6.)
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_placement_needs_room_between_the_pressures)
{
  constexpr double p0 = 101325.0;
  const std::vector<std::vector<std::size_t>> histograms(16, {1000uz, 4000uz, 6000uz, 4000uz, 1000uz});
  for (const double width : {1.0e-8, 3.0e-9})
    for (int step = -400; step <= 400; ++step)
    {
      const double middle = 0.2 * p0 * (1.0 + 0.5 * width * static_cast<double>(step));
      const auto pressures = logSpaced(middle * (1.0 - 0.5 * width), middle * (1.0 + 0.5 * width), 16);
      EXPECT_FALSE(placePressuresForBETArea(pressures, histograms, p0, 0.02)) << width << " " << step;
    }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, preisotherm_keeps_langmuir_when_probes_match)
{
  const double nSat = 23.0;
  const double henry = 600.0;
  const double b = henry / nSat;
  std::vector<SimulatedIsothermPoint> probes;
  for (double theta : nitrogenBETLangmuirProbeCoverages)
  {
    const double P = langmuirPressureAtCoverage(theta, b);
    probes.push_back(SimulatedIsothermPoint{P, nSat * theta});
  }

  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 90.0, probes);
  EXPECT_EQ(fit.model, NitrogenBETIsothermModel::Langmuir);
  EXPECT_FALSE(fit.langmuirRejected);
  EXPECT_TRUE(fit.hillPlotFlat);
  EXPECT_NEAR(fit.exponent, 1.0, 1.0e-8);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, preisotherm_selects_sips_when_m_is_not_one)
{
  const double nSat = 23.4;
  const double b = 8.5;
  const double m = 0.63;
  const double henry = 600.0;
  std::vector<SimulatedIsothermPoint> probes;
  for (double thetaL : nitrogenBETLangmuirProbeCoverages)
  {
    const double P = langmuirPressureAtCoverage(thetaL, henry / 22.6);
    const double x = std::pow(b * P, m);
    probes.push_back(SimulatedIsothermPoint{P, nSat * x / (1.0 + x)});
  }

  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, 22.6, 90.0, probes);
  EXPECT_EQ(fit.model, NitrogenBETIsothermModel::LangmuirFreundlich);
  EXPECT_TRUE(fit.langmuirRejected);
  EXPECT_TRUE(fit.hillPlotFlat);
  EXPECT_NEAR(fit.exponent, m, 0.08);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, preisotherm_selects_toth_when_hill_plot_drifts)
{
  const double n1 = 16.0;
  const double n2 = 7.0;
  const double nSat = n1 + n2;
  const double henry = 600.0;
  const double b1 = henry / n1;
  const double b2 = 1.0e-4;
  std::vector<SimulatedIsothermPoint> probes;
  for (double thetaL : nitrogenBETLangmuirProbeCoverages)
  {
    const double P = langmuirPressureAtCoverage(thetaL, henry / nSat);
    const double n = n1 * (b1 * P) / (1.0 + b1 * P) + n2 * (b2 * P) / (1.0 + b2 * P);
    probes.push_back(SimulatedIsothermPoint{P, n});
  }

  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 90.0, probes);
  EXPECT_EQ(fit.model, NitrogenBETIsothermModel::Toth);
  EXPECT_FALSE(fit.hillPlotFlat);
  EXPECT_LT(fit.exponent, 0.85);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, sips_fisher_shifts_interior_rungs_up)
{
  NitrogenBETPreIsothermFit langmuir;
  langmuir.model = NitrogenBETIsothermModel::Langmuir;
  langmuir.saturationLoadingPerCell = 22.6;
  langmuir.affinity = 600.0 / 22.6;
  langmuir.exponent = 1.0;

  NitrogenBETPreIsothermFit sips;
  sips.model = NitrogenBETIsothermModel::LangmuirFreundlich;
  sips.saturationLoadingPerCell = 23.4;
  sips.affinity = 8.5;
  sips.exponent = 0.63;

  const std::vector<double> langmuirPlaced = placePressuresByPreIsothermFisher(1.0e-4, 1.0e5, 16uz, langmuir);
  const std::vector<double> sipsPlaced = placePressuresByPreIsothermFisher(1.0e-4, 1.0e5, 16uz, sips);
  ASSERT_EQ(langmuirPlaced.size(), 16uz);
  ASSERT_EQ(sipsPlaced.size(), 16uz);

  double langmuirLogSum = 0.0;
  double sipsLogSum = 0.0;
  for (std::size_t i = 1; i + 1 < langmuirPlaced.size(); ++i)
  {
    langmuirLogSum += std::log(langmuirPlaced[i]);
    sipsLogSum += std::log(sipsPlaced[i]);
  }
  EXPECT_GT(sipsLogSum, langmuirLogSum);

  std::size_t sipsAboveOne = 0uz;
  std::size_t langmuirAboveOne = 0uz;
  for (std::size_t i = 1; i + 1 < sipsPlaced.size(); ++i)
  {
    if (sipsPlaced[i] >= 1.0)
    {
      ++sipsAboveOne;
    }
    if (langmuirPlaced[i] >= 1.0)
    {
      ++langmuirAboveOne;
    }
  }
  EXPECT_GE(sipsAboveOne, langmuirAboveOne);
}

namespace
{

// Two state points of a pressure ladder, with the samples given by hand: 'samples[i]' are the molecule counts of
// replica i, repeated in every block (all at zero energy).
ReweightedHistogram makeTwoStateDriver()
{
  System system = makeIdealParticleSystem();
  system.tmmc.maxMacrostate = 50;
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfBlocks = 5;
  parameters.parallelTemperingSwapEvery = 0;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingNumberOfPressures = 3;
  return ReweightedHistogram(std::move(system), {300.0}, {1e4, 2e4}, parameters);
}

void setSamples(ReweightedHistogram& simulation, const std::vector<std::vector<std::uint32_t>>& samples)
{
  simulation.reweightingSamples.assign(2, {});
  for (std::size_t replica = 0; replica < 2uz; ++replica)
  {
    for (std::size_t block = 0; block < 5uz; ++block)
    {
      for (std::size_t repeat = 0; repeat < 20uz; ++repeat)
      {
        for (const std::uint32_t count : samples[replica])
        {
          simulation.reweightingSamples[replica].push_back(ReweightedHistogram::Sample{
              .energy = 0.0, .numberOfMolecules = count, .block = static_cast<std::uint32_t>(block)});
        }
      }
    }
  }
}

}  // namespace

// One replica stays in the empty box and the other in a filled one, on either side of a barrier neither crosses.
// The WHAM iteration has a fixed point all the same, g_1 = -(N_1 / 2) ln(f_1 / f_0), on which it converges with
// each state credited with a share of the samples of the other: reported as converged and connected, with a step
// in the reweighted isotherm at sqrt(f_0 f_1) that no sample measured.
TEST(REWEIGHTED_HISTOGRAM_WHAM, states_without_a_common_bin_are_not_connected)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeTwoStateDriver();
  setSamples(simulation, {{0}, {15}});
  simulation.setup();
  simulation.performReweightingAnalysis();
  EXPECT_FALSE(simulation.whamConverged);
  EXPECT_EQ(simulation.whamUnconvergedBlocks, 5uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, states_with_a_common_bin_are_connected)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeTwoStateDriver();
  setSamples(simulation, {{0, 1}, {1, 2}});
  simulation.setup();
  simulation.performReweightingAnalysis();
  EXPECT_TRUE(simulation.whamConverged);
  EXPECT_EQ(simulation.whamUnconvergedBlocks, 0uz);
}

// A single state point that is reweighted to other pressures needs what a ladder needs: one adsorbate whose count
// changes. Only the programmatic constructor can make such a run, and it passed with a system without an
// insertion move, or with a binary mixture.
TEST(REWEIGHTED_HISTOGRAM_WHAM, a_single_state_reweighted_elsewhere_is_held_to_the_rules_of_a_ladder)
{
  auto make = [](std::pair<double, double> range, std::vector<double> reweightingTemperatures, bool swap)
  {
    System system = makeIdealParticleSystem();
    system.tmmc.maxMacrostate = 50;
    if (swap)
    {
      system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
      system.components[0].swappable = true;
    }
    ReweightedHistogramParameters parameters;
    parameters.numberOfProductionCycles = 10;
    parameters.writeBinaryRestartEvery = 0;
    parameters.reweightingTemperatures = std::move(reweightingTemperatures);
    parameters.reweightingPressureRange = range;
    return ReweightedHistogram(std::move(system), {300.0}, {1e4}, parameters);
  };
  // at the sampled state point nothing is reweighted
  EXPECT_NO_THROW(make({1e4, 1e4}, {300.0}, false));
  EXPECT_THROW(make({1e3, 1e5}, {300.0}, false), std::runtime_error);
  EXPECT_THROW(make({1e4, 1e4}, {320.0}, false), std::runtime_error);
  EXPECT_NO_THROW(make({1e3, 1e5}, {300.0}, true));
}

// A group swap inserts the counted molecule with others, at the activity of the group, and its fractional molecules
// are not carried by the configuration swaps: a homodimer group is one swappable component and passed the checks.
TEST(REWEIGHTED_HISTOGRAM_WHAM, pair_and_group_swaps_are_refused)
{
  for (const Move::Types move : {Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC, Move::Types::GroupSwap,
                                 Move::Types::PairSwapCFCMC})
  {
    System system = makeIdealParticleSystem();
    system.tmmc.maxMacrostate = 50;
    system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
    system.components[0].swappable = true;
    ReweightedHistogramParameters parameters;
    parameters.numberOfProductionCycles = 10;
    parameters.writeBinaryRestartEvery = 0;
    EXPECT_NO_THROW(ReweightedHistogram(system, {300.0}, {1e4, 2e4}, parameters));
    system.components[0].mc_moves_probabilities.setProbability(move, 1.0);
    EXPECT_THROW(ReweightedHistogram(system, {300.0}, {1e4, 2e4}, parameters), std::runtime_error);
  }
}

// With a fractional molecule every inner step at lambda = 0 is a sample. For an ideal gas the answer is known: the
// loading is beta f V, and the probability of lambda = 0 follows from the bias.
TEST(REWEIGHTED_HISTOGRAM_WHAM, every_inner_step_at_lambda_zero_is_sampled)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 4.0);
  // (the driver computes the fugacity coefficient from the critical constants)
  const Component particle(forceField, "particle", 190.564, 4599200, 0.01142,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 5, probabilities,
                           std::nullopt, false);
  System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e6, 1.0, {}, {particle}, {}, {0}, 5);
  system.tmmc.maxMacrostate = 40;

  ReweightedHistogramParameters parameters;
  parameters.numberOfInitializationCycles = 100;
  parameters.numberOfEquilibrationCycles = 1000;
  parameters.numberOfProductionCycles = 10000;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 12;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingPressureRange = std::make_pair(1.2e6, 1.2e6);
  parameters.reweightingNumberOfPressures = 1;
  ReweightedHistogram simulation(std::move(system), {300.0}, {1.0e6, 1.5e6}, parameters);
  simulation.run();

  for (std::size_t replica = 0; replica != simulation.reweightingSamples.size(); ++replica)
  {
    const std::vector<ReweightedHistogram::Sample>& samples = simulation.reweightingSamples[replica];
    ASSERT_FALSE(samples.empty());
    double weight = 0.0;
    for (const ReweightedHistogram::Sample& sample : samples) weight += sample.weight;
    // a whole number of inner steps
    EXPECT_NEAR(40.0 * weight, std::round(40.0 * weight), 1.0e-6);
    // the share of the steps at lambda = 0 is set by the bias of the sample points of lambda alone
    double normalization = 0.0;
    const std::vector<double>& bias = simulation.systems[replica].components[0].lambdaGC.biasFactor;
    for (double value : bias) normalization += std::exp(value - bias[0]);
    EXPECT_NEAR(weight / 10000.0, 1.0 / normalization, 0.01);
    // all energies are zero: one merged sample per molecule count and block, and the tail since the last merge
    EXPECT_LT(samples.size(), 1000uz);
  }

  ASSERT_FALSE(simulation.reweightedIsotherms.empty());
  const auto& point = simulation.reweightedIsotherms.front().points.front();
  const double ideal = point.fugacity * 25.0 * 25.0 * 25.0 * 1.0e-30 / (1.380649e-23 * 300.0);
  EXPECT_NEAR(point.moleculesPerCell, ideal, 0.15);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, merging_keeps_the_weight_and_the_mean_energy)
{
  using Sample = ReweightedHistogram::Sample;
  std::vector<Sample> samples{{.energy = -1.0, .numberOfMolecules = 1, .block = 0, .weight = 1.0},
                              {.energy = -1.0, .numberOfMolecules = 1, .block = 0, .weight = 1.0},
                              {.energy = -2.75, .numberOfMolecules = 2, .block = 1, .weight = 1.0},
                              {.energy = -2.25, .numberOfMolecules = 3, .block = 1, .weight = 1.0},
                              {.energy = -2.25, .numberOfMolecules = 2, .block = 1, .weight = 3.0},
                              {.energy = -1.75, .numberOfMolecules = 2, .block = 1, .weight = 1.0}};
  ReweightedHistogram::mergeSamplesOfLastBlock(samples, 1.0);

  // the first block is left alone; of the last one the cell [-3, -2) of N = 2 is merged
  ASSERT_EQ(samples.size(), 5uz);
  EXPECT_EQ(samples[0].block, 0u);
  EXPECT_EQ(samples[1].block, 0u);
  EXPECT_EQ(samples[2].numberOfMolecules, 2u);
  EXPECT_DOUBLE_EQ(samples[2].weight, 4.0);
  EXPECT_DOUBLE_EQ(samples[2].energy, -2.375);
  EXPECT_DOUBLE_EQ(samples[3].energy, -1.75);
  EXPECT_EQ(samples[4].numberOfMolecules, 3u);

  std::vector<Sample> none;
  ReweightedHistogram::mergeSamplesOfLastBlock(none, 1.0);
  EXPECT_TRUE(none.empty());
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, the_weights_of_the_samples_enter_the_average_and_survive_a_restart)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram original = makeSingleStateDriver();
  addBalancedSamples(original);
  for (ReweightedHistogram::Sample& sample : original.reweightingSamples.front())
  {
    sample.weight = sample.numberOfMolecules == 1u ? 0.75 : 0.25;
  }
  {
    std::ofstream stream("restart.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  ReweightedHistogram simulation = makeSingleStateDriver();
  {
    std::ifstream stream("restart.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> simulation;
  }
  simulation.setup();
  simulation.performReweightingAnalysis();

  ASSERT_FALSE(simulation.reweightedIsotherms.empty());
  EXPECT_NEAR(simulation.reweightedIsotherms.front().points.front().moleculesPerCell, 0.75, 1.0e-8);
}

// The raw spread of leave-one-out averages is four times too small with five blocks. The jackknife corrects for that:
// for a plain average it is the block error, to the last digits.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_jackknife_error_of_an_average_is_the_block_error)
{
  const std::vector<double> blocks{4.1, 3.7, 4.6, 3.9, 4.4};
  const double sum = std::accumulate(blocks.begin(), blocks.end(), 0.0);
  const double average = sum / 5.0;
  std::vector<double> leaveOneOut;
  for (double value : blocks) leaveOneOut.push_back((sum - value) / 4.0);

  const double blockError = blockErrorEstimate(blocks, average);
  EXPECT_GT(blockError, 0.0);
  EXPECT_NEAR(jackknifeErrorEstimate(leaveOneOut, average, 5uz), blockError, 1.0e-12);
  EXPECT_NEAR(blockErrorEstimate(leaveOneOut, average), 0.25 * blockError, 1.0e-12);

  // an estimate that could not be made does not count as one without a deviation
  EXPECT_GT(jackknifeErrorEstimate(std::vector<double>(leaveOneOut.begin(), leaveOneOut.begin() + 3), average, 5uz),
            0.0);
  EXPECT_EQ(jackknifeErrorEstimate(std::vector<double>{4.0, 4.1}, average, 5uz), 0.0);
}

// The driver gives the same: one state point, reweighted to itself, is a plain average over the blocks.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_error_of_a_single_state_is_the_block_error)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeSingleStateDriver();
  simulation.reweightingSamples.assign(1, {});
  const std::vector<std::size_t> filled{8, 12, 10, 14, 6};  // of 20 samples in the block, those with one molecule
  std::vector<double> blocks;
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    for (std::size_t sample = 0; sample < 20uz; ++sample)
    {
      simulation.reweightingSamples.front().push_back(
          ReweightedHistogram::Sample{.energy = 0.0,
                                      .numberOfMolecules = sample < filled[block] ? 1u : 0u,
                                      .block = static_cast<std::uint32_t>(block)});
    }
    blocks.push_back(static_cast<double>(filled[block]) / 20.0);
  }
  simulation.setup();
  simulation.performReweightingAnalysis();

  const nlohmann::json& state = simulation.outputJson["output"]["reweighting"]["states"][0];
  EXPECT_NEAR(state["reweightedLoading"].get<double>(), 0.5, 1.0e-8);
  EXPECT_NEAR(state["reweightedLoadingError"].get<double>(), blockErrorEstimate(blocks, 0.5), 1.0e-6);
}

// The overlap of two state points was sampled in two of the five blocks only. Three blocks do not converge by
// themselves, which left two values and no error; with one block left out the states are always connected.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_jackknife_needs_the_overlap_in_the_run_not_in_every_block)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  ReweightedHistogram simulation = makeTwoStateDriver();
  auto fill = [&](std::size_t blocksWithOverlap)
  {
    simulation.reweightingSamples.assign(2, {});
    for (std::size_t replica = 0; replica < 2uz; ++replica)
    {
      for (std::uint32_t block = 0; block < 5u; ++block)
      {
        const bool overlap = block < blocksWithOverlap;
        for (std::size_t i = 0; i < 20uz; ++i)
        {
          // the first replica visits 0 and 1, the second 2 and 3, and both 1 and 2 where they overlap
          const std::uint32_t count = static_cast<std::uint32_t>(2uz * replica + i % 2uz);
          const std::uint32_t common = static_cast<std::uint32_t>(1uz + i % 2uz);
          simulation.reweightingSamples[replica].push_back(ReweightedHistogram::Sample{
              .energy = 0.0, .numberOfMolecules = overlap && i < 4uz + block ? common : count, .block = block});
        }
      }
    }
  };

  fill(2uz);
  simulation.setup();
  simulation.performReweightingAnalysis();
  EXPECT_TRUE(simulation.whamConverged);
  EXPECT_EQ(simulation.whamDisconnectedBlocks, 3uz);
  EXPECT_EQ(simulation.whamUnconvergedBlocks, 0uz);
  EXPECT_GT(simulation.outputJson["output"]["reweighting"]["states"][0]["reweightedLoadingError"].get<double>(), 0.0);

  simulation.performReweightingAnalysis(5000);
  const auto& check = simulation.outputJson.at("output").at("productionChecks").back();
  EXPECT_TRUE(check.at("complete").get<bool>());
  ASSERT_EQ(check.at("disconnectedPairs").size(), 3uz);
  for (const auto& pair : check.at("disconnectedPairs")) EXPECT_TRUE(pair.contains("block"));

  // with the overlap in a single block the result rests on that block, and that is reported
  fill(1uz);
  simulation.performReweightingAnalysis();
  EXPECT_TRUE(simulation.whamConverged);
  EXPECT_EQ(simulation.whamDisconnectedBlocks, 4uz);
  EXPECT_EQ(simulation.whamUnconvergedBlocks, 1uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, isothermal_newton_matches_energy_resolved_solution)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto solve = [](bool reduced)
  {
    auto simulation = makeTwoStateDriver();
    if (!reduced) simulation.reweightingTemperatures.push_back(305.0);
    simulation.whamTolerance = 1.e-12;
    setSamples(simulation, {{0, 0, 1, 2}, {0, 1, 2, 2}});
    for (auto& samples : simulation.reweightingSamples)
      for (auto& sample : samples)
      {
        sample.energy = (0.25 + 0.1 * sample.block) * sample.numberOfMolecules;
        sample.weight = 1.0 + 0.1 * sample.block * sample.numberOfMolecules;
      }
    simulation.setup();
    simulation.performReweightingAnalysis();
    EXPECT_TRUE(simulation.whamConverged);
    EXPECT_EQ(simulation.whamUnconvergedBlocks, 0uz);
    const auto& result = simulation.outputJson["output"]["reweighting"];
    EXPECT_EQ(result.at("isothermalReduction"), reduced);
    EXPECT_GT(result.at("newtonSteps").get<std::size_t>(), 0uz);
    std::ifstream table("wham/reweighted_isotherm_300.reweighted_histogram.txt");
    std::vector<std::string> rows;
    for (std::string line; std::getline(table, line);)
      if (!line.empty() && line.front() != '#') rows.push_back(line);
    EXPECT_EQ(rows.size(), 3uz);
    return std::pair{result.at("states"), rows};
  };
  const auto [reduced, rows] = solve(true);
  const auto [full, reference] = solve(false);
  EXPECT_EQ(rows, reference);
  for (std::size_t j = 0; j < 2; ++j)
    for (const auto key : {"freeEnergy", "reweightedLoading", "reweightedLoadingError", "effectiveSamples"})
      EXPECT_NEAR(reduced[j][key].get<double>(), full[j][key].get<double>(), 1.e-9);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, warmup_exchange_rates_refine_only_automatic_ladders)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  ReweightedHistogramParameters parameters;
  parameters.numberOfEquilibrationCycles = 5000;
  const std::vector<double> initial{1.e2, 1.e3, 1.e4, 1.e5};
  ReweightedHistogram simulation(std::move(system), {300.0}, initial, parameters);
  simulation.setup();
  simulation.swapAttemptsPerPressurePair = {1000, 1000, 1000};
  simulation.swapAcceptedPerPressurePair = {0, 700, 800};
  simulation.refinePressureLadder();
  EXPECT_EQ(simulation.pressures, initial);
  simulation.autoExternalPressures = true;
  simulation.swapAttemptsPerPressurePair[0] = 3;
  simulation.refinePressureLadder();
  EXPECT_EQ(simulation.pressures, initial);
  simulation.stream.flush();
  std::ifstream log("output/output.reweighted_histogram.txt");
  std::string text(std::istreambuf_iterator<char>{log}, {});
  EXPECT_NE(text.find("Pressure ladder refinement skipped"), std::string::npos);
  simulation.swapAttemptsPerPressurePair[0] = 1000;
  simulation.refinePressureLadder();
  EXPECT_EQ(simulation.pressures.front(), initial.front());
  EXPECT_EQ(simulation.pressures.back(), initial.back());
  EXPECT_LT(simulation.pressures[1], initial[1]);
  for (std::size_t i = 1; i < initial.size(); ++i)
  {
    EXPECT_GT(simulation.pressures[i], simulation.pressures[i - 1]);
    EXPECT_LE(std::log(simulation.pressures[i] / simulation.pressures[i - 1]),
              2.0 * std::log(initial.back() / initial.front()) / static_cast<double>(initial.size() - 1) + 1.e-12);
    EXPECT_EQ(simulation.systems[i].input_pressure, simulation.pressures[i]);
    EXPECT_EQ(simulation.systems[i].components[0].fugacityCoefficient, 1.0);
    EXPECT_EQ(simulation.swapAttemptsPerPressurePair[i - 1], 0uz);
  }
}

// Once equilibration has converged, the ladder is placed for the BET area, once, from the loadings since the last
// drift; the equilibration then starts its checks again. The loadings are part of the checkpoint.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_ladder_is_placed_for_the_bet_area_without_waiting_for_stationary_loadings)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  constexpr double p0 = 101325.0;
  const auto logProbability = microporousLogProbability();
  const auto initial = logSpaced(1.0, p0, 24);
  auto make = [&]
  {
    auto system = makeIdealParticleSystem();
    system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
    system.components[0].swappable = true;
    system.components[0].fugacityCoefficientGiven = true;
    system.components[0].saturationPressure = p0;
    system.tmmc.maxMacrostate = logProbability.size() - 1uz;
    ReweightedHistogramParameters parameters;
    parameters.numberOfEquilibrationCycles = 100000;
    parameters.automaticEquilibration = true;
    parameters.rescaleWangLandauEvery = 5000;
    return ReweightedHistogram(std::move(system), {300.0}, initial, parameters);
  };
  ReweightedHistogram simulation = make();
  simulation.setup();
  simulation.autoExternalPressures = true;
  simulation.computeBET = true;
  auto observe = [&](ReweightedHistogram& run, std::size_t cycle, std::size_t stationary)
  {
    run.ladderHistograms = loadingHistograms(logProbability, run.pressures, p0, 100000uz);
    run.stationaryChecks = stationary;
    run.refinePressureLadder(cycle);
  };
  auto stored = [](const ReweightedHistogram& run)
  {
    std::size_t sum = 0;
    for (const auto& row : run.outputJson.at("output").at("equilibration").at("loadingHistograms"))
      for (const auto& count : row) sum += count.get<std::size_t>();
    return static_cast<double>(sum) / static_cast<double>(run.numberOfPressures);
  };
  observe(simulation, 5000uz, 1uz);
  observe(simulation, 10000uz, 0uz);  // a drift: what was measured before it does not count
  EXPECT_NEAR(stored(simulation), 1.0e5, 100.0);
  observe(simulation, 15000uz, 1uz);
  observe(simulation, 20000uz, 0uz);
  EXPECT_NEAR(stored(simulation), 1.0e5, 100.0);
  EXPECT_FALSE(simulation.equilibrationHasConverged());
  EXPECT_EQ(simulation.pressures, initial);

  // not with biases that are not ready, a gap in the ladder, or a top replica that is filling
  auto& last = simulation.outputJson["output"]["equilibration"]["lastOverlap"];
  simulation.lambdaMatrices.emplace_back(simulation.systems[0].components[0].lambdaGC.numberOfSamplePoints);
  ASSERT_FALSE(simulation.lambdaMatrices[0].ready());
  EXPECT_FALSE(simulation.placeLadderForBETArea(20000uz));
  simulation.lambdaMatrices.clear();
  for (const auto& [key, bad] : {std::pair{"connected", false}, std::pair{"filling", true}})
  {
    last[key] = bad;
    EXPECT_FALSE(simulation.placeLadderForBETArea(20000uz)) << key;
    last[key] = !bad;
  }

  EXPECT_FALSE(simulation.placeLadderForBETArea(90000uz));  // no room for the checks that have to follow
  simulation.wham.adaptiveLadder = false;
  EXPECT_FALSE(simulation.placeLadderForBETArea(20000uz));
  simulation.wham.adaptiveLadder = true;
  EXPECT_EQ(simulation.pressures, initial);

  ReweightedHistogram restored = make();
  {
    std::ofstream stream("state.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << simulation;
  }
  {
    std::ifstream stream("state.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }

  simulation.previousLoadingMeans.assign(24, 10.0);
  ASSERT_TRUE(simulation.placeLadderForBETArea(20000uz));
  EXPECT_EQ(simulation.pressures.front(), initial.front());
  EXPECT_EQ(simulation.pressures.back(), initial.back());
  EXPECT_NE(simulation.pressures, initial);
  for (std::size_t i = 0; i < initial.size(); ++i)
    EXPECT_EQ(simulation.systems[i].input_pressure, simulation.pressures[i]);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  EXPECT_TRUE(simulation.previousLoadingMeans.empty());
  EXPECT_FALSE(simulation.equilibrationHasConverged());
  EXPECT_FALSE(simulation.outputJson.at("output").at("equilibration").contains("loadingHistograms"));
  const auto& history = simulation.outputJson.at("initialization").at("ladderRefinements");
  ASSERT_EQ(history.size(), 1uz);
  EXPECT_GT(history.back().at("betPlacement").at("varianceRatio").get<double>(), 2.0);
  EXPECT_EQ(history.back().at("newPressures"), simulation.pressures);

  // the placed ladder stays, before the loadings are stationary and after it
  const auto placed = simulation.pressures;
  for (const std::size_t stationary : {0uz, 2uz})
  {
    observe(simulation, 25000uz + 5000uz * stationary, stationary);
    EXPECT_FALSE(simulation.placeLadderForBETArea(25000uz + 5000uz * stationary));
    EXPECT_EQ(simulation.pressures, placed);
  }

  // a ladder that was placed in the wrong spot, with more to gain than it had promised, moves when it has converged
  simulation.outputJson["initialization"]["ladderRefinements"].back()["betPlacement"]["varianceRatio"] = 1.5;
  simulation.pressures = initial;
  observe(simulation, 40000uz, 0uz);
  EXPECT_FALSE(simulation.placeLadderForBETArea(40000uz));
  observe(simulation, 45000uz, 2uz);
  EXPECT_TRUE(simulation.placeLadderForBETArea(45000uz));
  EXPECT_EQ(simulation.pressures, placed);

  ASSERT_TRUE(restored.placeLadderForBETArea(20000uz));
  EXPECT_EQ(restored.pressures, placed);
}

// The top replica goes on to a higher loading after the ladder was placed for the BET area, and the pair below it
// loses its overlap. One rung goes from the dense part of the ladder to the gap and the others stay; equal overlap for
// all of them would undo the placement.
TEST(REWEIGHTED_HISTOGRAM_WHAM, a_gap_in_the_ladder_placed_for_the_bet_area_does_not_undo_the_placement)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  constexpr double p0 = 101325.0;
  const auto logProbability = microporousLogProbability();
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  system.components[0].saturationPressure = p0;
  system.tmmc.maxMacrostate = logProbability.size() + 20uz;
  ReweightedHistogramParameters parameters;
  parameters.numberOfEquilibrationCycles = 100000;
  parameters.automaticEquilibration = true;
  parameters.rescaleWangLandauEvery = 5000;
  ReweightedHistogram simulation(std::move(system), {300.0}, logSpaced(1.0, p0, 24), parameters);
  simulation.setup();
  simulation.autoExternalPressures = true;
  simulation.computeBET = true;

  simulation.ladderHistograms = loadingHistograms(logProbability, simulation.pressures, p0, 100000uz);
  simulation.refinePressureLadder(5000uz);
  ASSERT_TRUE(simulation.placeLadderForBETArea(5000uz));
  const auto& history = simulation.outputJson.at("initialization").at("ladderRefinements");
  const auto first = history.back().at("betPlacement");
  const double monolayer = first.at("monolayerPressure").get<double>();
  auto nearMonolayer = [&]
  {
    return std::ranges::count_if(simulation.pressures,
                                 [&](double p) { return p > monolayer / 2.0 && p < 2.0 * monolayer; });
  };
  const auto rungs = nearMonolayer();
  ASSERT_GE(rungs, 6);

  auto histograms = loadingHistograms(logProbability, simulation.pressures, p0, 100000uz);
  histograms.back().insert(histograms.back().begin(), 12uz, 0uz);
  for (const std::size_t cycle : {20000uz, 25000uz})
  {
    // (the first interval after the jump counts as filling)
    ASSERT_EQ(history.size(), 1uz);
    simulation.ladderHistograms = histograms;
    for (auto& attempts : simulation.swapAttemptsPerPressurePair) attempts += 250uz;
    simulation.refinePressureLadder(cycle);
  }

  ASSERT_EQ(history.size(), 2uz);
  ASSERT_TRUE(history.back().contains("betPlacement")) << history.back().dump();
  const auto second = history.back().at("betPlacement");
  EXPECT_EQ(second.at("overlapRungs").get<std::size_t>(), first.at("overlapRungs").get<std::size_t>() + 1uz);
  EXPECT_EQ(second.at("monolayerPressure"), first.at("monolayerPressure"));
  EXPECT_GE(nearMonolayer(), rungs - 1);
  const auto before = history.back().at("pressures").get<std::vector<double>>();
  EXPECT_NEAR(simulation.pressures[22], std::sqrt(before[22] * p0), 1.0e-9 * p0);
  EXPECT_TRUE(std::ranges::is_sorted(simulation.pressures));
  std::size_t kept = 0;
  for (const double p : before) kept += static_cast<std::size_t>(std::ranges::contains(simulation.pressures, p));
  EXPECT_EQ(kept, 23uz);
  EXPECT_FALSE(simulation.placeLadderForBETArea(30000uz));
}

// A ladder has one direction, visited at every sweep: the two sets of disjoint pairs take turns from sweep to sweep.
// With the offset of the grid (which visits a direction every other sweep) each set was used twice in a row.
TEST(REWEIGHTED_HISTOGRAM_WHAM, swap_sweeps_of_a_ladder_alternate_between_the_two_sets_of_pairs)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  ReweightedHistogramParameters parameters;
  const std::vector<double> ladder{1.e2, 1.e3, 1.e4, 1.e5};
  ReweightedHistogram simulation(std::move(system), {300.0}, ladder, parameters);
  simulation.setup();
  ASSERT_EQ(simulation.swapAttemptsPerPressurePair.size(), 3uz);
  const auto stage = ReweightedHistogram::SimulationStage::Equilibration;
  simulation.performSwapSweep(stage, 1000);
  EXPECT_EQ(simulation.swapAttemptsPerPressurePair, (std::vector<std::size_t>{1, 0, 1}));
  simulation.performSwapSweep(stage, 1000);
  EXPECT_EQ(simulation.swapAttemptsPerPressurePair, (std::vector<std::size_t>{1, 1, 1}));
  simulation.performSwapSweep(stage, 1000);
  EXPECT_EQ(simulation.swapAttemptsPerPressurePair, (std::vector<std::size_t>{2, 1, 2}));
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, explicit_ladder_checks_overlap_without_moving_pressures)
{
  auto simulation = makeTwoStateDriver();
  simulation.numberOfEquilibrationCycles = 100000;
  const auto initial = simulation.pressures;
  const auto check = [&](std::vector<std::size_t> right, std::size_t accepted, std::size_t attempts = 250)
  {
    simulation.stationaryChecks = 2;
    simulation.ladderHistograms = {{100, 0, 100}, std::move(right)};
    simulation.swapAttemptsPerPressurePair[0] += attempts;
    simulation.swapAcceptedPerPressurePair[0] += accepted;
    simulation.refinePressureLadder(5000);
    EXPECT_EQ(simulation.pressures, initial);
    return simulation.stationaryChecks;
  };
  EXPECT_EQ(check({0, 200}, 20), 0uz);  // Equal means and intersecting ranges, no common N.
  EXPECT_EQ(check({100, 0, 100}, 0, 50), 2uz);
  EXPECT_EQ(check({100, 0, 100}, 0), 2uz);
  EXPECT_EQ(check({5, 995}, 0), 2uz);
  EXPECT_EQ(check({4, 996}, 20), 0uz);
  EXPECT_EQ(check({}, 20), 0uz);
  EXPECT_EQ(check({100, 0, 100}, 20), 2uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, measured_overlap_preserves_the_ladder_despite_zero_swaps_or_large_separation)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  ReweightedHistogramParameters parameters;
  parameters.numberOfEquilibrationCycles = 100000;
  const std::vector<double> initial{1.e3, 1.e4, 1.e5};
  ReweightedHistogram simulation(std::move(system), {300.0}, initial, parameters);
  simulation.setup();
  simulation.autoExternalPressures = true;
  simulation.stationaryChecks = 2;
  // Reproduce the two MWF overlap fractions in a single three-replica ladder.
  auto observe = [&](std::size_t cycle, std::size_t shared)
  {
    std::vector<std::size_t> top(12);
    top[1] = shared;
    top[11] = 10000 - shared;
    simulation.ladderHistograms = {{9838, 162}, {0, 10000}, std::move(top)};
    for (auto& attempts : simulation.swapAttemptsPerPressurePair) attempts += 250;
    simulation.swapAcceptedPerPressurePair[1] += 12;
    simulation.refinePressureLadder(cycle);
  };
  observe(30000, 400);
  const auto& pairs = simulation.outputJson.at("output").at("equilibration").at("lastOverlap").at("pairs");
  EXPECT_DOUBLE_EQ(pairs[0].at("overlap").get<double>(), 0.0162);
  EXPECT_DOUBLE_EQ(pairs[1].at("overlap").get<double>(), 0.04);
  EXPECT_GT(pairs[1].at("separation").get<double>(), 4.0);
  EXPECT_FALSE(pairs[0].at("weak").get<bool>());
  EXPECT_FALSE(pairs[1].at("weak").get<bool>());
  EXPECT_EQ(simulation.stationaryChecks, 2uz);
  EXPECT_EQ(simulation.pressures, initial);
  const auto& history = simulation.outputJson.at("initialization").at("ladderRefinements");
  EXPECT_TRUE(history.empty());

  observe(35000, 40);  // Accepted swaps cannot rescue a pair with only 0.4% shared mass.
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  ASSERT_EQ(history.size(), 1uz);
  EXPECT_GT(simulation.pressures[1], initial[1]);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, automatic_precision_needs_two_complete_connected_estimates)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto simulation = makeTwoStateDriver();
  simulation.wham.automaticProduction = true;
  simulation.wham.targetRelativeLoadingError = 0.01;
  simulation.setup();
  setSamples(simulation, {{0}, {2}});
  EXPECT_FALSE(simulation.checkProductionPrecision(10000));
  EXPECT_EQ(simulation.successfulChecks, 0uz);
  const auto& check = simulation.outputJson.at("output").at("productionChecks").back();
  EXPECT_EQ(check.at("disconnectedBlocks"), 5uz);
  const auto& pairs = check.at("disconnectedPairs");
  ASSERT_EQ(pairs.size(), 11uz);  // Pooled, five single blocks and five leave-one-out estimates.
  EXPECT_EQ(pairs.front().at("replicas"), nlohmann::json::array({0, 1}));
  EXPECT_EQ(pairs.front().at("gap"), 2uz);
  EXPECT_EQ(pairs[1].at("block"), 0uz);
  EXPECT_EQ(pairs[2].at("omittedBlock"), 0uz);
  setSamples(simulation, {{0, 1}, {1, 2}});
  EXPECT_FALSE(simulation.checkProductionPrecision(20000));
  EXPECT_EQ(simulation.successfulChecks, 1uz);
  simulation.productionEpochs = 2;
  for (auto& samples : simulation.reweightingSamples)
    for (auto& sample : samples) sample.block *= 2;
  EXPECT_TRUE(simulation.checkProductionPrecision(30000));
  simulation.reweightingSamples[1].clear();
  EXPECT_FALSE(simulation.checkProductionPrecision(40000));
  EXPECT_EQ(simulation.successfulChecks, 0uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, scout_sizes_ladder_independently_of_output_grid)
{
  NitrogenBETPressurePlan plan;
  plan.lowestPressure = 0.0064;
  plan.highestPressure = 101325.0;
  plan.sizeWHAMLadder(0, 625);
  ASSERT_EQ(plan.samplingPressures.size(), 56uz);
  EXPECT_EQ(plan.samplingPressures.front(), plan.lowestPressure);
  EXPECT_EQ(plan.samplingPressures.back(), plan.highestPressure);
  EXPECT_TRUE(std::ranges::is_sorted(plan.samplingPressures));
  plan.sizeWHAMLadder(0, 1500);
  EXPECT_EQ(plan.samplingPressures.size(), 64uz);
  plan.lowestPressure = 1.e4;
  plan.sizeWHAMLadder(0, 625);
  EXPECT_LT(plan.samplingPressures.size(), 56uz);
  plan.sizeWHAMLadder(51, 625);
  EXPECT_EQ(plan.samplingPressures.size(), 51uz);
  EXPECT_EQ(plan.whamReweightingNumberOfPressures, 400uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, longer_loading_batches_preserve_overlap_cadence_and_restart)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto simulation = makeTwoStateDriver();
  simulation.automaticEquilibration = true;
  simulation.rescaleWangLandauEvery = 64;
  simulation.numberOfEquilibrationCycles = 17 * 64;
  simulation.setup();
  simulation.autoExternalPressures = true;
  auto& scout = simulation.nitrogenBETFillingCeiling.emplace();
  scout.converged = true;
  scout.meanOccupancy = 10000.0;  // Keep the filling gate closed.
  simulation.runStage(ReweightedHistogram::SimulationStage::Equilibration, simulation.numberOfEquilibrationCycles);
  const auto& report = simulation.outputJson.at("output").at("equilibration");
  EXPECT_EQ(report.at("lastLoadingBatchCycles"), 128uz);
  EXPECT_EQ(report.at("lastOverlap").at("cycle"), 17uz * 64uz);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  {
    std::ofstream stream("extended.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << simulation;
  }
  auto restored = makeTwoStateDriver();
  {
    std::ifstream stream("extended.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  ASSERT_EQ(restored.loadingBatchSums, simulation.loadingBatchSums);
  restored.loadingBatchSums.assign(2, std::vector<double>(8, 80.0));
  restored.checkLoadingStationarity();
  EXPECT_DOUBLE_EQ(restored.previousLoadingMeans.back(), 5.0);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, stationarity_accounts_for_persistent_phase_visits)
{
  auto simulation = makeTwoStateDriver();
  simulation.rescaleWangLandauEvery = 80;
  auto batch = [&](double lo, double hi, bool correlated)
  {
    simulation.loadingBatchSums.assign(2, std::vector<double>(8));
    for (std::size_t k = 0; k < 8; ++k)
      simulation.loadingBatchSums[1][k] = 10.0 * ((correlated ? k < 4 : k % 2 == 0) ? lo : hi);
    simulation.checkLoadingStationarity();
  };
  batch(60, 100, true);
  batch(100, 140, true);
  batch(60, 100, true);
  EXPECT_EQ(simulation.stationaryChecks, 2uz);
  batch(180, 220, true);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  batch(60, 100, false);
  batch(100, 140, false);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, stationarity_rejects_empty_and_still_filling_high_pressure_replicas)
{
  auto simulation = makeTwoStateDriver();
  simulation.rescaleWangLandauEvery = 80;
  auto batch = [&](double molecules)
  {
    simulation.loadingBatchSums = {std::vector<double>(8, 0.0), std::vector<double>(8, molecules * 10)};
    simulation.checkLoadingStationarity();
  };
  batch(0);
  batch(0);
  batch(0);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  batch(1);
  batch(3);
  batch(5);
  EXPECT_EQ(simulation.stationaryChecks, 0uz);
  batch(5);
  batch(5);
  EXPECT_EQ(simulation.stationaryChecks, 2uz);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, disconnected_temperature_pair_reports_both_temperatures)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  ReweightedHistogramParameters parameters;
  parameters.numberOfBlocks = 5;
  ReweightedHistogram simulation(std::move(system), {300.0, 400.0}, {1.e4}, parameters);
  simulation.setup();
  setSamples(simulation, {{0}, {2}});
  simulation.performReweightingAnalysis(5000);
  const auto& pairs = simulation.outputJson.at("output").at("productionChecks").back().at("disconnectedPairs");
  ASSERT_FALSE(pairs.empty());
  EXPECT_EQ(pairs.front().at("temperatures"), nlohmann::json::array({300.0, 400.0}));
  EXPECT_EQ(pairs.front().at("pressures"), nlohmann::json::array({1.e4, 1.e4}));
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, trapezoidal_seed_crosses_temperature_at_fixed_pressure)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  auto system = makeIdealParticleSystem();
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[0].swappable = true;
  system.components[0].fugacityCoefficientGiven = true;
  ReweightedHistogramParameters parameters;
  parameters.whamMaximumIterations = 1;
  ReweightedHistogram simulation(std::move(system), {300.0, 400.0}, {1.e4, 2.e4}, parameters);
  simulation.setup();
  // N = 1 everywhere. The low-pressure column has zero energy, so the seed
  // cancels the activity on both rows. For the other energy the hot/cold
  // weight ratio is three. The first update compares 1/2+3/4 to 1/2+1/4.
  const double energy = std::log(3.0) / (simulation.systems[0].beta - simulation.systems[2].beta);
  for (std::size_t i = 0; i < 4; ++i)
    for (std::uint32_t block = 0; block < 5; ++block)
      simulation.reweightingSamples[i].push_back(
          {.energy = i % 2 ? energy : 0.0, .numberOfMolecules = 1, .block = block});
  simulation.performReweightingAnalysis();
  EXPECT_NEAR(simulation.whamResidual, std::log(5.0 / 3.0), 1.e-10);
}
