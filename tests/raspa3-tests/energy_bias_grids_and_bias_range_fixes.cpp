#include <gtest/gtest.h>

import std;

import int3;
import uint3;
import double3;
import atom;
import randomnumbers;
import mc_moves_parallel_tempering_swap;
import simulationbox;
import forcefield;
import framework;
import component;
import system;
import energy_bias_grid;
import transition_matrix;
import transition_matrix_nd;
import property_lambda_probability_histogram;
import isotherm_bet;
import dctst_free_energy;
import dctst_free_energy_settings;
import run_simulation;

// The maps of the energy-biased insertion in the drivers that run replicas of one system, the range of the bias of
// a joint transition matrix, the lambda of a status report on a grid that is not uniform, the Toth coverage next to
// the largest numbers, and the records of the local collection matrix.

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

double fromBits(std::uint64_t bits) { return std::bit_cast<double>(bits); }

// A framework of a fixed pair and a mobile pair of atoms with two molecules, with maps of the energy bias made from
// the host as it is here: the mobile pair is moved by 'displacement'.
System systemWithMobileHost(double temperature, double3 displacement, std::optional<std::size_t> rebuildEvery)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  const auto type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("O"));
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.25, 1.0, 0, type, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, -0.25, 1.0, 0, type, 0, 0, true),
                                  Atom({0.17, 0.54, 0.55}, 0.23, 1.0, 0, type, 0, 0, true),
                                  Atom({0.28, 0.52, 0.57}, -0.23, 1.0, 0, type, 0, 0, true)};
  Framework host(forceField, "live", SimulationBox(26.0, 28.0, 30.0), 1, unit, unit, {1, 1, 1});
  host.rigid = false;
  host.mixed = true;
  host.fixedAtomCount = 2;
  host.flexibleAtomCount = 2;
  host.groups = {{FrameworkGroupType::Fixed, {0, 1}}, {FrameworkGroupType::Flexible, {2, 3}}};
  host.atomGroupIds = {0, 0, 1, 1};
  host.setBondDipoles({{0, 1, -0.31}, {1, 2, 0.08}, {2, 3, 0.16}});
  const Component co2 = Component::makeCO2(forceField, 0, true);
  System system(forceField, std::nullopt, false, temperature, 1.0e4, 1.0, {host}, {co2}, {}, {2}, 5);
  system.energyBiasSettings.enabled = true;
  system.energyBiasSettings.gridSize = uint3(8, 8, 8);
  system.energyBiasSettings.rebuildEveryFrameworkMoves = rebuildEvery;
  for (Atom& atom : system.spanOfFrameworkAtoms().subspan(2)) atom.position += displacement;
  system.invalidateFrameworkCellList();
  system.rebuildConfigurationDerivedState();
  std::ostringstream discard;
  system.createEnergyBiasGrids(discard, false);
  return system;
}

std::vector<double> weightsOfMap(const System& system)
{
  const EnergyBiasGrid* map = system.energyBiasGridForComponent(0);
  return map ? map->logWeights : std::vector<double>{};
}

// The map that is made from the host that the system has now.
std::vector<double> weightsOfHost(const System& system)
{
  System copy = system;
  copy.invalidateFrameworkCellList();
  std::ostringstream discard;
  copy.createEnergyBiasGrids(discard, false);
  return weightsOfMap(copy);
}

const double3 shifted{0.0, 4.0, -3.0};

}  // namespace

// A map that follows the host ('EnergyBiasRebuildEvery' 1) is a function of the current host only. An exchange of
// replicas gives a system another host, and left it the map of the host that had gone: the insertions until the next
// accepted move of the framework were then proposed from a map that depends on the exchange, and so on the guests.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, a_map_that_follows_the_host_goes_with_it_in_an_exchange)
{
  // (one temperature, where the maps are exchanged, and two, where each system makes its own again)
  for (const double temperature : {300.0, 310.0})
  {
    SCOPED_TRACE(temperature);
    bool accepted = false;
    for (std::size_t seed = 1; seed <= 50 && !accepted; ++seed)
    {
      System a = systemWithMobileHost(300.0, double3(0.0, 0.0, 0.0), 1uz);
      System b = systemWithMobileHost(temperature, shifted, 1uz);
      const std::vector<double> before = weightsOfMap(a);
      ASSERT_FALSE(before.empty());
      ASSERT_EQ(before, weightsOfHost(a));
      ASSERT_NE(before, weightsOfMap(b));
      const double3 arriving = b.spanOfFrameworkAtoms()[2].position;

      RandomNumber random(seed);
      accepted = MC_Moves::ParallelTemperingSwap(random, a, b, true).has_value();
      if (!accepted) continue;
      ASSERT_EQ(a.spanOfFrameworkAtoms()[2].position, arriving);
      EXPECT_EQ(weightsOfMap(a), weightsOfHost(a));
      EXPECT_EQ(weightsOfMap(b), weightsOfHost(b));
      EXPECT_NE(weightsOfMap(a), before);
      const std::size_t made = temperature == 300.0 ? 0uz : 1uz;
      EXPECT_EQ(a.energyBiasRebuildCount, made);
      EXPECT_EQ(b.energyBiasRebuildCount, made);
    }
    EXPECT_TRUE(accepted);
  }
}

// A map that does not follow the host is part of the moves of a system: it stays the one the run started with.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, a_map_that_is_kept_for_the_run_stays_in_an_exchange)
{
  for (const std::optional<std::size_t> rebuildEvery : {std::optional<std::size_t>{}, std::optional(0uz)})
  {
    System a = systemWithMobileHost(300.0, double3(0.0, 0.0, 0.0), rebuildEvery);
    System b = systemWithMobileHost(300.0, shifted, rebuildEvery);
    const std::vector<double> ofA = weightsOfMap(a), ofB = weightsOfMap(b);
    a.exchangeConfiguration(b);
    a.rebuildConfigurationDerivedState();
    b.rebuildConfigurationDerivedState();
    EXPECT_EQ(weightsOfMap(a), ofA);
    EXPECT_EQ(weightsOfMap(b), ofB);
    EXPECT_NE(weightsOfMap(a), weightsOfHost(a));
  }
}

// A helper of a TMMC window starts from the configuration of a neighbour, which is recorded without its maps.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, a_configuration_that_is_taken_over_without_maps_gets_the_map_of_its_host)
{
  System helper = systemWithMobileHost(300.0, double3(0.0, 0.0, 0.0), 1uz);
  System recorded = systemWithMobileHost(300.0, shifted, 1uz);
  const std::vector<double> ofRecorded = weightsOfMap(recorded);
  recorded.energyBiasGrids.clear();
  helper.exchangeConfiguration(recorded);
  helper.rebuildConfigurationDerivedState();
  EXPECT_EQ(weightsOfMap(helper), ofRecorded);
  // a state that is made again for the same host does not make the map again
  const std::size_t made = helper.energyBiasRebuildCount;
  helper.rebuildConfigurationDerivedState();
  EXPECT_EQ(helper.energyBiasRebuildCount, made);
}

// The replicas of a run that continues from a restart file have each their own host. The map of the first one was
// copied to all of them.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, replicas_with_other_hosts_do_not_share_a_map_that_follows_the_host)
{
  for (const std::size_t rebuildEvery : {1uz, 0uz})
  {
    SCOPED_TRACE(rebuildEvery);
    const System first = systemWithMobileHost(300.0, double3(0.0, 0.0, 0.0), rebuildEvery);
    System same = systemWithMobileHost(300.0, double3(0.0, 0.0, 0.0), rebuildEvery);
    System other = systemWithMobileHost(300.0, shifted, rebuildEvery);
    for (System* system : {&same, &other})
    {
      system->energyBiasGrids.assign(1, std::nullopt);
      std::ostringstream discard;
      system->shareOrCreateInterpolationGrids(first, discard);
    }
    EXPECT_EQ(weightsOfMap(same), weightsOfMap(first));
    if (rebuildEvery == 1uz)
      EXPECT_EQ(weightsOfMap(other), weightsOfHost(other));
    else
      EXPECT_EQ(weightsOfMap(other), weightsOfMap(first));
  }
}

// The replicas of a driver are copies of one system, and the first one builds the grids: the interpolation grids
// were copied to the others by hand, the maps of the energy bias were not. Every replica has its map.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, every_replica_of_a_driver_has_the_map_of_the_energy_bias)
{
  ScopedCurrentPath workspace(
      std::filesystem::temp_directory_path() /
      std::format("raspa3_energy_bias_replicas_{}", std::chrono::steady_clock::now().time_since_epoch().count()));

  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  const Component co2 = Component::makeCO2(forceField, 0, true);
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {co2}, {}, {2}, 5);
  system.energyBiasSettings.enabled = true;
  system.energyBiasSettings.gridSize = uint3(4, 4, 4);

  DcTSTFreeEnergySettings settings;
  settings.taggedComponentName = "CO2";
  settings.taggedComponent = 0;
  settings.barrierPosition = double3(0.25, 0.0, 0.0);
  settings.barrierNormal = double3(1.0, 0.0, 0.0);
  settings.latticeDistance = 11.8671;
  settings.numberOfWindows = 2;
  settings.flatteningBias = false;
  settings.numberOfPilotCycles = 0;
  settings.maximumTranslationTagged = 0.5;
  settings.numberOfReplicas = 3;

  DcTSTFreeEnergyParameters parameters;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 17;
  DynamicallyCorrectedTSTFreeEnergy driver(system, settings, parameters);
  driver.setup();

  ASSERT_EQ(driver.systems.size(), 3uz);
  const EnergyBiasGrid* first = driver.systems.front().energyBiasGridForComponent(0);
  ASSERT_NE(first, nullptr);
  for (std::size_t replicaId = 1; replicaId < driver.systems.size(); ++replicaId)
  {
    const EnergyBiasGrid* map = driver.systems[replicaId].energyBiasGridForComponent(0);
    ASSERT_NE(map, nullptr) << "replica " << replicaId;
    EXPECT_FALSE(map->empty()) << "replica " << replicaId;
    // (the interpolation grids are shared as before)
    EXPECT_EQ(driver.systems[replicaId].interpolationGrids.size(), driver.systems.front().interpolationGrids.size());
  }
}

// The cap of the bias is on how far a state is lifted above the least lifted one. The normalized ln pi leaves a
// common offset in the bias, and without 'centerBias' the cap was held against the bias with the offset in it: a
// state 25 above the lowest one, with the lowest at 10, was cut off at 20 above it.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, the_cap_of_a_joint_bias_is_counted_from_the_lowest_bias)
{
  const std::vector<double> start{20.0, 30.0, 45.0, 60.0};
  // With as many visits everywhere and gamma = 1/2 an update adds the same number to every state:
  // half the logarithm of the sum of exp(-bias).
  double sum = 0.0;
  for (double b : start) sum += std::exp(-(b - start.front()));
  const double shift = 0.5 * (std::log(sum) - start.front());

  for (const bool centered : {false, true})
  {
    TransitionMatrixMultidimensional matrix({0, 0}, {1, 1}, {0, 1}, 4, 10, true);
    ASSERT_DOUBLE_EQ(matrix.maxBias, 30.0);
    ASSERT_DOUBLE_EQ(matrix.gamma, 0.5);
    matrix.centerBias = centered;
    matrix.bias = start;
    matrix.histogram = {5, 5, 5, 5};
    matrix.adjustBias(4);

    // what is not capped keeps its difference, the last state is at the cap above the lowest
    EXPECT_NEAR(matrix.bias[1] - matrix.bias[0], 10.0, 1e-10) << centered;
    EXPECT_NEAR(matrix.bias[2] - matrix.bias[0], 25.0, 1e-10) << centered;
    EXPECT_NEAR(matrix.bias[3] - matrix.bias[0], 30.0, 1e-10) << centered;
    // without centering the numbers that are not capped are those of the update itself, with their offset
    EXPECT_NEAR(matrix.bias[0], centered ? 0.0 : start[0] + shift, 1e-10) << centered;
  }

  // (nothing near the cap: the update as it was)
  TransitionMatrixMultidimensional matrix({0, 0}, {1, 1}, {0, 1}, 4, 10, true);
  matrix.histogram = {2, 4, 8, 2};
  matrix.adjustBias(4);
  EXPECT_NEAR(matrix.bias[0], -0.5 * std::log(2.0 / 16.0), 1e-12);
  EXPECT_NEAR(matrix.bias[2], -0.5 * std::log(8.0 / 16.0), 1e-12);
}

// The strength of the coupling of the current bin on a grid that is not uniform is the point of that grid, and it is
// what a status report prints; the bin times its width stays the coordinate the moves step along.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, a_status_report_prints_the_coupling_of_a_grid_that_is_not_uniform)
{
  PropertyLambdaProbabilityHistogram histogram(5, 21);
  histogram.setCurrentBin(3);
  EXPECT_DOUBLE_EQ(histogram.lambdaValue(), 3.0 * histogram.delta);
  EXPECT_DOUBLE_EQ(histogram.currentCoordinate(), histogram.lambdaValue());
  histogram.physicalLambda.resize(21);
  for (std::size_t i = 0; i < 21; ++i) histogram.physicalLambda[i] = 0.0025 * static_cast<double>(i * i);
  EXPECT_DOUBLE_EQ(histogram.currentCoordinate(), 0.0225);
  EXPECT_DOUBLE_EQ(histogram.lambdaValue(), 3.0 * histogram.delta);
  EXPECT_EQ(histogram.binOfLambda(histogram.lambdaValue()), 3uz);
  // (a grid of another size than the histogram is not read past its end)
  histogram.physicalLambda.resize(2);
  EXPECT_DOUBLE_EQ(histogram.currentCoordinate(), histogram.lambdaValue());

  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  System system(forceField, SimulationBox(26.0, 28.0, 30.0), false, 300.0, 1.e4, 1.0, {},
                {Component::makeMethane(forceField, 0)}, {}, {1}, 5);
  PropertyLambdaProbabilityHistogram& lambda = system.components[0].lambdaGC;
  ASSERT_EQ(lambda.numberOfSamplePoints, 21uz);
  lambda.physicalLambda.resize(21);
  for (std::size_t i = 0; i < 21; ++i) lambda.physicalLambda[i] = 0.0025 * static_cast<double>(i * i);
  lambda.setCurrentBin(3);
  const std::string onTheGrid = std::format("lambda: {: g}", 0.0225);
  const std::string uniform = std::format("lambda: {: g}", 3.0 * lambda.delta);
  ASSERT_NE(onTheGrid, uniform);
  const std::string report = system.writeInitializationStatusReport(0, 10);
  EXPECT_NE(report.find(onTheGrid), std::string::npos) << report;
  EXPECT_EQ(report.find(uniform), std::string::npos) << report;
}

// The denominator of the Toth coverage, x (1 + x^-t)^(1/t), is beyond the range of a double for a small exponent
// and a large x while x is not: the coverage was x over an infinity, nought (or, in a build that multiplies by the
// reciprocal of the power, nought once that reciprocal was below the range).
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, the_toth_coverage_next_to_the_largest_numbers_is_not_nought)
{
  NitrogenBETPreIsothermFit fit;
  fit.model = NitrogenBETIsothermModel::Toth;
  fit.saturationLoadingPerCell = 2.0;
  fit.affinity = 1.0;
  for (const auto& [x, exponent] : {std::pair{1.7e308, 0.01}, std::pair{1.7e308, 0.005}, std::pair{1.0e300, 0.002},
                                    std::pair{1.0e150, 0.001}})
  {
    fit.exponent = exponent;
    const double expected = 2.0 * std::exp(-std::log1p(std::pow(x, -exponent)) / exponent);
    ASSERT_GT(expected, 1.0e-250) << x << " " << exponent;
    EXPECT_NEAR(nitrogenBETPreIsothermLoadingPerCell(fit, x) / expected, 1.0, 1.0e-9) << x << " " << exponent;
  }
  // an ordinary point is what it was
  fit.affinity = 2.0;
  fit.exponent = 0.7;
  {
    const double x = 6.0;
    const double expected = 2.0 * x / std::pow(1.0 + std::pow(x, 0.7), 1.0 / 0.7);
    EXPECT_NEAR(nitrogenBETPreIsothermLoadingPerCell(fit, 3.0), expected, 1.0e-13);
  }
  // an affinity times a pressure beyond the range of a double: saturated
  fit.affinity = 1.0e200;
  EXPECT_DOUBLE_EQ(nitrogenBETPreIsothermLoadingPerCell(fit, 1.0e200), 2.0);
}

// The collection matrix and the local one take and drop the same records. The local one compared an acceptance and
// wrote its stay anew before the guard looked at it, so that a record with a stay that is no number was dropped by
// the one and counted by the other.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, the_local_collection_matrix_drops_what_the_collection_matrix_drops)
{
  const double notANumber = fromBits(0x7FF8000000000000ull);
  const double infinity = fromBits(0x7FF0000000000000ull);

  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.minMacrostate = 2;
  matrix.maxMacrostate = 4;
  matrix.initialize();
  ASSERT_EQ(matrix.cmatrix.size(), 3uz);
  matrix.localCMatrix.assign(matrix.cmatrix.size(), double3(0.0, 0.0, 0.0));
  matrix.localFugacityRatio.assign(matrix.cmatrix.size() + 1uz, 0.5);

  // an ordinary insertion: the local matrix takes it with its own ratio
  matrix.updateMatrix(double3(0.0, 0.25, 0.75), 3);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].y, 0.25);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].z, 0.75);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].y, 0.625);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].z, 0.375);

  // records that are no numbers: dropped by both
  matrix.updateMatrix(double3(0.0, notANumber, 0.5), 3);
  matrix.updateMatrix(double3(0.5, notANumber, 0.0), 3);
  matrix.updateMatrix(double3(0.0, 0.5, notANumber), 3);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].x, 0.0);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].y, 0.25);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].z, 0.75);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].x, 0.0);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].y, 0.625);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].z, 0.375);

  // an acceptance that overflowed is an accepted proposal in both, whatever the ratio
  matrix.updateMatrix(double3(0.0, 0.0, infinity), 3);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].z, 1.75);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].y, 0.25);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].z, 1.375);
  EXPECT_DOUBLE_EQ(matrix.localCMatrix[1].y, 0.625);
}

// A Metropolis ratio can reach exp(700) = 1e304. The local matrix multiplies it by the fugacity ratio of its window
// before it clamps it, and with a small ratio that is an ordinary acceptance below one. The guard that the two
// matrices share took every entry from 1e300 on for an overflow, and such a proposal was recorded as accepted.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, a_large_finite_ratio_is_rescaled_by_the_local_matrix_before_it_is_clamped)
{
  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.minMacrostate = 2;
  matrix.maxMacrostate = 4;
  matrix.initialize();
  ASSERT_EQ(matrix.cmatrix.size(), 3uz);
  matrix.localCMatrix.assign(matrix.cmatrix.size(), double3(0.0, 0.0, 0.0));
  matrix.localFugacityRatio.assign(matrix.cmatrix.size() + 1uz, 1.0e-302);

  // an insertion: 1e301 times 1e-302 in the local matrix, an accepted proposal in the collection matrix
  matrix.updateMatrix(double3(0.0, 1.0 - 1.0e301, 1.0e301), 3);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].z, 1.0);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].y, 0.0);
  EXPECT_NEAR(matrix.localCMatrix[1].z, 0.1, 1.0e-14);
  EXPECT_NEAR(matrix.localCMatrix[1].y, 0.9, 1.0e-14);

  // a deletion: the ratio is divided by that of the link below
  matrix.localFugacityRatio.assign(matrix.cmatrix.size() + 1uz, 1.0e302);
  matrix.updateMatrix(double3(1.0e301, 1.0 - 1.0e301, 0.0), 3);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].x, 1.0);
  EXPECT_NEAR(matrix.localCMatrix[1].x, 0.1, 1.0e-14);
  EXPECT_NEAR(matrix.localCMatrix[1].y, 1.8, 1.0e-14);
}

// A pressure, an affinity or an exponent that is no number is not known to fail 'x > 0' in this build: it passed
// the guard of the Sips and of the Toth coverage and came out of the finite test behind it as a coverage of one.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, the_coverage_of_an_argument_that_is_no_number_is_nought)
{
  const double notANumber = fromBits(0x7FF8000000000000ull);
  for (const NitrogenBETIsothermModel model : {NitrogenBETIsothermModel::Toth,
                                               NitrogenBETIsothermModel::LangmuirFreundlich,
                                               NitrogenBETIsothermModel::Langmuir})
  {
    NitrogenBETPreIsothermFit fit;
    fit.model = model;
    fit.saturationLoadingPerCell = 2.0;
    fit.affinity = 1.5;
    fit.exponent = 0.8;
    EXPECT_EQ(nitrogenBETPreIsothermLoadingPerCell(fit, notANumber), 0.0);
    fit.affinity = notANumber;
    EXPECT_EQ(nitrogenBETPreIsothermLoadingPerCell(fit, 3.0), 0.0);
    fit.affinity = 1.5;
    if (model != NitrogenBETIsothermModel::Langmuir)
    {
      fit.exponent = notANumber;
      EXPECT_EQ(nitrogenBETPreIsothermLoadingPerCell(fit, 3.0), 0.0);
    }
  }
}

// The energy-bias settings in the input of a continued run replace those of the checkpoint. For a driver that runs
// replicas of the one system of its input they went to the first replica only: the others kept the settings of the
// checkpoint, and the replicas of one run proposed their insertions in different ways.
TEST(ENERGY_BIAS_GRIDS_AND_BIAS_RANGE_FIXES, the_energy_bias_of_a_continued_run_goes_to_every_replica)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  const Component co2 = Component::makeCO2(forceField, 0, true);
  const System fromCheckpoint(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {co2}, {}, {0}, 5);
  ASSERT_FALSE(fromCheckpoint.energyBiasSettings.enabled);
  ASSERT_EQ(fromCheckpoint.componentEnergyBiasEnabled.size(), 1uz);

  EnergyBiasRestartOverride input;
  input.settings.enabled = true;
  input.settings.gridSize = uint3(6, 6, 6);
  input.specified = true;
  input.componentEnabled = {std::optional<bool>{true}};

  // the replicas of one input: all of them
  {
    std::vector<System> replicas(3, fromCheckpoint);
    applyEnergyBiasRestartOverrides(replicas, std::array{input}, true);
    for (const System& replica : replicas)
    {
      EXPECT_TRUE(replica.energyBiasSettings == input.settings);
      EXPECT_TRUE(replica.energyBiasInputSpecified);
      EXPECT_EQ(replica.componentEnergyBiasEnabled[0], std::optional<bool>{true});
    }
  }
  // the systems of an input with one system each: the one of the same index, as before
  {
    std::vector<System> systems(3, fromCheckpoint);
    applyEnergyBiasRestartOverrides(systems, std::array{input}, false);
    EXPECT_TRUE(systems[0].energyBiasSettings == input.settings);
    for (std::size_t id = 1; id < systems.size(); ++id)
    {
      EXPECT_FALSE(systems[id].energyBiasSettings.enabled) << id;
      EXPECT_FALSE(systems[id].energyBiasInputSpecified) << id;
      EXPECT_FALSE(systems[id].componentEnergyBiasEnabled[0].has_value()) << id;
    }
  }
  // an input that has a system for every replica is taken system by system
  {
    EnergyBiasRestartOverride untouched;
    std::vector<System> replicas(2, fromCheckpoint);
    applyEnergyBiasRestartOverrides(replicas, std::array{untouched, input}, true);
    EXPECT_FALSE(replicas[0].energyBiasSettings.enabled);
    EXPECT_FALSE(replicas[0].energyBiasInputSpecified);
    EXPECT_TRUE(replicas[1].energyBiasSettings == input.settings);
  }
  // an input without a key leaves the settings of the checkpoint, and a component without a choice its choice
  {
    System kept = fromCheckpoint;
    kept.energyBiasSettings.enabled = true;
    kept.componentEnergyBiasEnabled[0] = false;
    std::vector<System> replicas(2, kept);
    EnergyBiasRestartOverride silent;
    silent.componentEnabled = {std::nullopt};
    applyEnergyBiasRestartOverrides(replicas, std::array{silent}, true);
    for (const System& replica : replicas)
    {
      EXPECT_TRUE(replica.energyBiasSettings.enabled);
      EXPECT_EQ(replica.componentEnergyBiasEnabled[0], std::optional<bool>{false});
    }
  }
}
