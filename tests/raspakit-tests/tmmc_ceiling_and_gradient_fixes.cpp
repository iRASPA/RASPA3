#include <gtest/gtest.h>

import std;

import atom;
import component;
import double3;
import forcefield;
import framework;
import int3;
import isotherm_bet;
import json;
import mc_moves_move_types;
import mc_moves_probabilities;
import parallel_tmmc;
import reweighted_histogram;
import simulationbox;
import system;
import transition_matrix;

namespace
{

// Methane in an empty box of 30 Å, with one fractional molecule when the swap is a CFCMC one (21 lambda bins).
System makeSystem(Move::Types swap, std::size_t maximum)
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
  system.tmmc.maxMacrostate = maximum;
  return system;
}

// The loadings [molecules per cell] of a distribution ln Pi at the fugacities exp(shift) times that of ln Pi.
std::vector<SimulatedIsothermPoint> loadings(const std::vector<double>& logPi, std::span<const double> pressures,
                                             std::span<const double> shifts, double cells)
{
  std::vector<SimulatedIsothermPoint> result;
  for (std::size_t i = 0; i < pressures.size(); ++i)
  {
    double sum = 0.0, moment = 0.0;
    for (std::size_t n = 0; n < logPi.size(); ++n)
    {
      const double weight = std::exp(logPi[n] + static_cast<double>(n) * shifts[i]);
      sum += weight;
      moment += static_cast<double>(n) * weight;
    }
    result.push_back({pressures[i], moment / sum / cells});
  }
  return result;
}

// Methane as a BET probe, in a cell with one carbon atom for a framework: the drivers fit a BET area only to the
// isotherm of an adsorbent. The pressure of the system is the saturation pressure of the probe.
System makeAdsorbentSystem()
{
  const ForceField forceField({{"C", true, 12.011, 0.0, 0.0, 6, false}, {"CH4", false, 16.04246, 0.0, 0.0, 6, false}},
                              {{28.0, 3.4}, {158.5, 3.72}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                              true, false, false);
  const SimulationBox box(30.0, 30.0, 30.0);
  const std::vector<Atom> carbon{Atom({15.0, 15.0, 15.0}, 0.0, 1.0, 0, 0, 0, 0, true)};
  const Framework framework(forceField, "carbon", box, 1, carbon, carbon, int3(1, 1, 1));
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Swap, 1.0);
  Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                    {Atom({0, 0, 0}, 0.0, 1.0, 0, 1, 0, false, false)}, {}, {}, 5, 21, probabilities, std::nullopt,
                    false);
  methane.crossSection = 16.2;
  methane.liquidVolume = 57.7;
  methane.saturationPressure = 101325.0;
  System system(forceField, box, false, 300.0, 101325.0, 1.0, framework, {methane}, {}, {0}, 5);
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = 20;
  return system;
}

// Runs in a directory of its own below the current one, and removes it afterwards.
class ScratchDirectory
{
 public:
  explicit ScratchDirectory(std::string_view name)
      : original(std::filesystem::current_path()), path(original / "tmmc_ceiling_and_gradient_fixes" / name)
  {
    std::filesystem::remove_all(path);
    std::filesystem::create_directories(path);
    std::filesystem::current_path(path);
  }
  ScratchDirectory(const ScratchDirectory&) = delete;
  ScratchDirectory& operator=(const ScratchDirectory&) = delete;
  ~ScratchDirectory()
  {
    std::error_code ignored;
    std::filesystem::current_path(original, ignored);
    std::filesystem::remove_all(path, ignored);
    // (the directory above it goes when it is empty)
    std::filesystem::remove(path.parent_path(), ignored);
  }

 private:
  std::filesystem::path original, path;
};

// The entry of a BET fit tells how its fits with one block left out were made: here the full fit has a monolayer
// point, which is found again in each of them, and no window was held fixed.
void expectMonolayerPointRefits(const nlohmann::json& entry)
{
  ASSERT_FALSE(entry.at("diagnosticOnly").get<bool>()) << entry.dump();
  ASSERT_FALSE(entry.at("monolayerPoint").is_null()) << entry.dump();
  EXPECT_EQ(entry.at("betBlocksUsed"), 5uz);
  EXPECT_FALSE(entry.at("fixedWindowJackknifeErrors").get<bool>());
  ASSERT_TRUE(entry.contains("monolayerPointJackknifeErrors"));
  EXPECT_TRUE(entry.at("monolayerPointJackknifeErrors").get<bool>());
}

}  // namespace

// The walkers of a lambda chain get a grid that is even in the van der Waals coupling. A template whose fractional
// molecule is part of the way in came with the coupling of its bin on the uniform grid, and the walkers kept it:
// they sampled that bin, and measured their first hops out of it, at a coupling that is not on their grid.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, a_fractional_molecule_part_of_the_way_in_gets_the_coupling_of_its_bin_on_the_grid)
{
  const std::size_t bin = 12;
  System system = makeSystem(Move::Types::SwapCBCFCMC, 20);
  const std::size_t id = system.tmmcComponent();
  const std::size_t molecule = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, id);
  auto& lambda = system.components[id].lambdaGC;
  ASSERT_EQ(lambda.numberOfSamplePoints, 21uz);
  lambda.setCurrentBin(bin);
  const double uniform = lambda.lambdaValue();
  for (Atom& atom : system.spanOfMolecule(id, molecule)) atom.setScaling(uniform);
  system.computeTailCorrectionCounts();

  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 2;
  parameters.optimizeLambda = true;
  ParallelTMMC driver(std::move(system), {300.0}, parameters);
  ASSERT_EQ(driver.systems.size(), 2uz);
  for (const System& walker : driver.systems)
  {
    const auto& grid = walker.tmmc.lambdaGrid;
    ASSERT_EQ(grid.size(), 21uz);
    ASSERT_EQ(walker.components[id].lambdaGC.currentBin, bin);
    // (the grid is not the uniform one in this bin)
    ASSERT_GT(std::abs(grid[bin] - uniform), 0.01);
    Atom expected = walker.spanOfMolecule(id, molecule).front();
    expected.setScaling(grid[bin]);
    for (const Atom& atom : walker.spanOfMolecule(id, molecule))
    {
      EXPECT_DOUBLE_EQ(atom.scalingVDW, expected.scalingVDW);
      EXPECT_DOUBLE_EQ(atom.scalingCoulomb, expected.scalingCoulomb);
    }
    // The counts of the tail correction are those of the atoms as they are now.
    System recounted = walker;
    recounted.computeTailCorrectionCounts();
    EXPECT_EQ(walker.effectiveNumberOfPseudoAtomsVDW, recounted.effectiveNumberOfPseudoAtomsVDW);
  }

  // A molecule at an end of the chain has the same coupling on every grid.
  System decoupled = makeSystem(Move::Types::SwapCBCFCMC, 20);
  const auto before = decoupled.spanOfMolecule(id, molecule).front();
  ParallelTMMC untouched(std::move(decoupled), {300.0}, parameters);
  EXPECT_EQ(untouched.systems.front().spanOfMolecule(id, molecule).front().scalingVDW, before.scalingVDW);
}

// Two checks in a row have to ask for the same shorter range before a range is cut to what the loading needs, and
// such a cut is final. A check without new counts at the top of the range that did not ask for it left the proposal of
// the check before it standing: the next check that asked, however much later, made the cut at once.
// Here every step has reliable counts and 8 molecules are enough. The window at the top has refined for longer than
// its longest batch at the first check, which asks for 8. It is tested at the second check, which leaves such a top
// to its window, and has failed that test at the third.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, a_check_that_leaves_the_range_alone_ends_the_series_of_checks_that_shorten_it)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 1;
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.sharedBias = parameters.hybridTM = true;
  parameters.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, parameters);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  NitrogenBETPressurePlan plan;
  plan.lowestPressure = 0.75;
  plan.highestPressure = 101325.0;
  plan.samplingPressures = {0.75, 10.0, 1000.0, 101325.0};
  driver.nitrogenBETPressurePlan = plan;
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.peakOccupancy = 6;
  scout.saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 9;
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.refining = true;
  test.refinementStart = test.batchCycle = 0;
  auto& stats = driver.outputJson["output"]["tmmc"];
  stats["denseCeilingScout"] = {{"agreement", true}};
  driver.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
  // The probability falls by exp(-3) per molecule above 5 molecules. No walker comes to the top of the range after
  // the first check: the counts stay as they are.
  auto& rows = driver.systems.front().tmmc.cmatrix;
  ASSERT_EQ(rows.size(), 11uz);
  for (std::size_t n = 0; n <= 10; ++n)
  {
    const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
    rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
  }

  driver.refineCeiling(200000);
  ASSERT_EQ(stats.at("neededCeiling").at("proposal"), 8uz);
  EXPECT_EQ(driver.maxMacrostate, 10uz);
  EXPECT_EQ(driver.previousCeilingProposal, 8uz);

  test.biasHeld = true;
  driver.refineCeiling(205000);
  ASSERT_EQ(stats.at("neededCeiling").at("proposal"), 10uz);
  EXPECT_EQ(driver.maxMacrostate, 10uz);
  EXPECT_EQ(driver.previousCeilingProposal, 0uz);

  // The check after it is the first of two again.
  test.biasHeld = false;
  test.failedTests = 1;
  driver.refineCeiling(210000);
  ASSERT_EQ(stats.at("neededCeiling").at("proposal"), 8uz);
  EXPECT_EQ(driver.maxMacrostate, 10uz);
  EXPECT_EQ(driver.ceilingLimit, 25uz);
  EXPECT_EQ(driver.previousCeilingProposal, 8uz);

  driver.refineCeiling(215000);
  EXPECT_EQ(driver.maxMacrostate, 8uz);
  EXPECT_EQ(driver.ceilingLimit, 8uz);
  EXPECT_EQ(stats.at("neededCeiling").at("final"), 8uz);
}

// The same counts ask for a range of 8 molecules, where a production found such a range too low. The counts of an
// unrelaxed packing that shortened it once can do so again. The range stays longer than that.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, a_range_that_production_found_too_low_is_not_shortened_to_that_end_again)
{
  ParallelTMMCParameters parameters;
  parameters.numberOfWindows = 1;
  parameters.automaticWindows = parameters.automaticEquilibration = true;
  parameters.sharedBias = parameters.hybridTM = true;
  parameters.numberOfEquilibrationCycles = 1000000;
  ParallelTMMC driver(makeSystem(Move::Types::SwapCBMC, 10), {300.0}, parameters);
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  NitrogenBETPressurePlan plan;
  plan.lowestPressure = 0.75;
  plan.highestPressure = 101325.0;
  plan.samplingPressures = {0.75, 10.0, 1000.0, 101325.0};
  driver.nitrogenBETPressurePlan = plan;
  auto& scout = driver.nitrogenBETFillingCeiling.emplace();
  scout.meanOccupancy = 5.0;
  scout.peakOccupancy = 6;
  scout.saturationPressure = driver.referencePressure;
  driver.adaptiveCeiling = driver.ceilingFinalized = driver.denseScoutDone = true;
  driver.ceilingFloor = 9;  // (one above the end that production rejected)
  driver.ceilingLimit = 25;
  driver.windowTravelTests.resize(1);
  driver.walkerJsons.resize(1);
  auto& test = driver.windowTravelTests.front();
  test.refining = true;
  test.refinementStart = test.batchCycle = 0;
  auto& stats = driver.outputJson["output"]["tmmc"];
  stats["denseCeilingScout"] = {{"agreement", true}};
  driver.outputJson["initialization"]["ceilingScouts"] = {{"highestScoutPeak", 6uz}};
  // The probability falls by exp(-3) per molecule above 5 molecules. No walker comes to the top of the range after
  // the first check: the counts stay as they are.
  auto& rows = driver.systems.front().tmmc.cmatrix;
  ASSERT_EQ(rows.size(), 11uz);
  for (std::size_t n = 0; n <= 10; ++n)
  {
    const double up = 1.0e5 * std::exp(n < 5 ? 1.0 : -3.0);
    rows[n] = double3(1.0e5, 1.0e6 - 1.0e5 - up, up);
  }

  // (as 'returnToEquilibration' leaves it)
  stats["ceilingSafetyChecks"].push_back(
      {{"cycle", 100000uz}, {"maximum", 8uz}, {"production", true}, {"tailProposal", 10uz}});

  driver.refineCeiling(200000);
  EXPECT_EQ(stats.at("neededCeiling").at("floor"), 9uz);
  EXPECT_EQ(stats.at("neededCeiling").at("proposal"), 9uz);
  driver.refineCeiling(205000);
  EXPECT_EQ(driver.maxMacrostate, 9uz);
}

// The derivatives of the area at the monolayer point are those of the area that a refit gives. A refit takes one
// loading per pressure, the mean of those that were given for it, before it looks for the point. The derivatives took
// two loadings at one pressure for two pressures, between which there is no point: they were those of another maximum,
// or all nought. Here every pressure has two loadings, the second one at a fugacity that is 10 % higher, so that the
// two follow the distribution differently and the mean follows each by its share.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, the_gradient_at_the_monolayer_point_takes_one_loading_per_pressure_like_a_refit)
{
  const BETProbeProperties probe{16.2, 57.7, 101325.0};
  // ln Pi of a BET isotherm with C = 80, with a term that fills the first loadings sooner.
  std::vector<double> pi(21uz, std::log(80.0));
  pi.front() = 0.0;
  for (std::size_t n = 1; n < pi.size(); ++n) pi[n] += 0.4 * std::exp(-0.3 * static_cast<double>(n));
  std::vector<double> pressures, shifts;
  for (int j = 1; j <= 30; ++j)
    for (const double offset : {0.0, std::log(1.1)})
    {
      pressures.push_back(probe.saturationPressure * (0.01 * j));
      shifts.push_back(std::log(0.01 * j) + offset);
    }
  const auto points = [&](const std::vector<double>& weights) { return loadings(weights, pressures, shifts, 8.0); };

  const auto full = fitNitrogenBET(points(pi), 1000.0, 1000.0, probe);
  ASSERT_TRUE(full.monolayerPoint);
  ASSERT_EQ(full.betStatus(), "Valid");
  const auto fit = [&](const std::vector<double>& weights)
  { return refitNitrogenBET(points(weights), 1000.0, 1000.0, full, probe); };
  EXPECT_DOUBLE_EQ(fit(pi).gravimetricArea, full.gravimetricArea);

  const auto gradient = tmmcBETLogAreaGradient(pi, 0, points(pi), shifts, probe.saturationPressure, full);
  ASSERT_EQ(gradient.size(), pi.size() - 1uz);
  // (the point moves with the loadings, which makes the area bend: a difference quotient is good to 1e-6 at best)
  constexpr double step = 3.0e-6;
  double largest = 0.0;
  for (std::size_t i = 0; i < gradient.size(); ++i)
  {
    auto shifted = pi;
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] += step;
    const auto plus = fit(shifted);
    for (auto k = i + 1uz; k < pi.size(); ++k) shifted[k] -= 2.0 * step;
    const auto minus = fit(shifted);
    ASSERT_TRUE(plus.monolayerPoint && minus.monolayerPoint);
    const double quotient = std::log(plus.gravimetricArea / minus.gravimetricArea) / (2.0 * step);
    largest = std::max(largest, std::abs(quotient));
    EXPECT_NEAR(gradient[i], quotient, 1.0e-6) << i;
  }
  // (the area does depend on the distribution)
  EXPECT_GT(largest, 0.01);
}

// A refit does not read a pressure within 1e-12 of saturation: the loading there is that of the filled pores, and
// its place in the BET plot is at infinity. The derivatives kept such a point, and with it the pressure below it had
// a pressure on either side: it was a candidate for the monolayer point that the refit does not have. Here the
// isotherm ends on the rise below its monolayer, so that a refit finds no point at all.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, the_gradient_at_the_monolayer_point_leaves_out_the_pressure_at_saturation)
{
  const BETProbeProperties probe{16.2, 57.7, 101325.0};
  std::vector<double> pi(21uz, std::log(80.0));
  pi.front() = 0.0;
  // (the monolayer of this isotherm is at P/P0 = 1 / (1 + sqrt(80)) = 0.1006)
  std::vector<double> pressures, shifts;
  for (int j = 1; j <= 8; ++j)
  {
    pressures.push_back(probe.saturationPressure * (0.01 * j));
    shifts.push_back(std::log(0.01 * j));
  }
  BETSurfaceArea reference;
  reference.monolayerPoint =
      BETSurfaceArea::MonolayerPoint{.relativePressure = 0.1, .windows = 1uz, .searchLow = 0.01, .searchHigh = 0.30};
  const auto zero = std::vector<double>(pi.size() - 1uz, 0.0);
  for (const bool saturation : {false, true})
  {
    SCOPED_TRACE(saturation);
    if (saturation)
    {
      pressures.push_back(probe.saturationPressure * (1.0 - 1.0e-13));
      shifts.push_back(0.0);
    }
    const auto points = loadings(pi, pressures, shifts, 8.0);
    const auto refit = refitNitrogenBET(points, 1000.0, 1000.0, reference, probe);
    ASSERT_FALSE(refit.monolayerPoint);
    ASSERT_EQ(refit.gravimetricArea, 0.0);
    EXPECT_EQ(tmmcBETLogAreaGradient(pi, 0, points, shifts, probe.saturationPressure, reference), zero);
  }
}

// The JSON entry of a BET fit says how the fits with one block left out were made. 'fixedWindowJackknifeErrors' was
// set for every fit that counts, also where the monolayer point was found again in each of them and no window was
// held fixed. Here the distribution is that of a BET isotherm with C = 80 and a monolayer of one molecule, the same
// in every block.
TEST(TMMC_CEILING_AND_GRADIENT_FIXES, the_bet_entry_of_a_tmmc_isotherm_tells_how_the_blocks_were_refitted)
{
  const ScratchDirectory scratch("tmmc");
  ParallelTMMCParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfWindows = 1;
  parameters.numberOfBlocks = 5;
  parameters.reweightingPressureRange = {1013.25, 30397.5};
  parameters.reweightingNumberOfPressures = 30;
  parameters.computeBET = true;
  ParallelTMMC driver(makeAdsorbentSystem(), {300.0}, parameters);
  driver.setup();

  // The rows of N molecules: the trials to remove one, to stay and to insert one. An insertion into the empty cell
  // is accepted 80 times as often as the removal that undoes it, any other one as often.
  std::vector<double3> total(21uz, double3(0.0, 0.0, 0.0));
  driver.productionStartCollectionMatrices.assign(1, total);
  driver.blockCollectionMatrices.assign(1, {});
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    total[0] += double3(0.0, 200.0, 800.0);
    for (std::size_t n = 1; n < 20uz; ++n) total[n] += double3(10.0, 980.0, 10.0);
    total[20] += double3(10.0, 990.0, 0.0);
    driver.blockCollectionMatrices[0].push_back(total);
  }
  driver.systems[0].tmmc.cmatrix = total;
  driver.performTransitionMatrixAnalysis();

  const auto& fits = driver.outputJson.at("output").at("tmmc").at("bet");
  ASSERT_EQ(fits.size(), 1uz);
  expectMonolayerPointRefits(fits[0].at("equilibrium"));
}

TEST(TMMC_CEILING_AND_GRADIENT_FIXES, the_bet_entry_of_a_reweighted_isotherm_tells_how_the_blocks_were_refitted)
{
  const ScratchDirectory scratch("wham");
  ReweightedHistogramParameters parameters;
  parameters.numberOfPreInitializationCycles = 0;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfEquilibrationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.numberOfBlocks = 5;
  parameters.parallelTemperingSwapEvery = 0;
  parameters.writeBinaryRestartEvery = 0;
  parameters.reweightingTemperatures = {300.0};
  parameters.reweightingPressureRange = std::make_pair(1013.25, 30397.5);
  parameters.reweightingNumberOfPressures = 30;
  parameters.computeBET = true;
  ReweightedHistogram driver(makeAdsorbentSystem(), {300.0}, {101325.0}, parameters);

  // One replica at the saturation pressure, where a cell with molecules is found 80 times as often as the empty one,
  // whatever their number.
  driver.reweightingSamples.assign(1, {});
  for (std::uint32_t block = 0; block < 5u; ++block)
    for (std::uint32_t n = 0; n <= 20u; ++n)
      driver.reweightingSamples.front().push_back(ReweightedHistogram::Sample{
          .energy = 0.0, .numberOfMolecules = n, .block = block, .weight = n == 0u ? 1.0 : 80.0});
  driver.setup();
  driver.performReweightingAnalysis();

  const auto& fits = driver.outputJson.at("output").at("reweighting").at("bet");
  ASSERT_EQ(fits.size(), 1uz);
  expectMonolayerPointRefits(fits[0]);
}
