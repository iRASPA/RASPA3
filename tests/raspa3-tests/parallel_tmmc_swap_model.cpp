#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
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
import molecule;
import parallel_tmmc;
import randomnumbers;
import simulationbox;
import system;
import transition_matrix;

// The complete TMMC driver on a model of its insertions and deletions, instead of atoms and energies. ln Pi(N) and the
// isotherm of the model are known exactly, and a run that takes hours for a framework takes seconds.
//
// The input is an isotherm, as the logarithm of the fugacity that belongs to every loading. That fixes the increments
// ln Pi(N+1) - ln Pi(N) = ln(f0 / f(N + 1/2)), and with it the spread of N: its variance is the derivative of the
// loading with respect to ln f. How often a swap is accepted does not follow from the isotherm. A fraction of the
// insertions overlaps and has no weight. The logarithm of the weight of the others has a Gaussian distribution. The
// deletions then have a Gaussian of the same width, shifted by its square, so that every pair of insertion and deletion
// obeys detailed balance.
//
// The model has no memory: it does not show the slow relaxation of a packing at fixed loading.

namespace
{
class ScopedDirectory
{
 public:
  explicit ScopedDirectory(std::string_view name)
      : original(std::filesystem::current_path()),
        scratch(std::filesystem::temp_directory_path() /
                std::format("raspa3_test_{}_{}", test_support::uniqueSuffix(), name))
  {
    std::filesystem::create_directories(scratch);
    std::filesystem::current_path(scratch);
  }
  ~ScopedDirectory()
  {
    std::error_code ignored;
    std::filesystem::current_path(original, ignored);
    std::filesystem::remove_all(scratch, ignored);
  }

 private:
  std::filesystem::path original, scratch;
};

struct SwapModel
{
  std::vector<double> increment;   ///< ln Pi(N+1) - ln Pi(N) at the reference fugacity.
  std::vector<double> accessible;  ///< Fraction of the insertions into N molecules without an overlap.
  std::vector<double> width;       ///< Width of the Gaussian for the logarithm of the insertion weight.

  std::size_t maximum() const { return increment.size(); }

  // The logarithm of the unbounded acceptance of an insertion into N molecules, or none for an overlap.
  std::optional<double> insertion(std::size_t N, RandomNumber& random) const
  {
    if (random.uniform() >= accessible[N]) return std::nullopt;
    return increment[N] - std::log(accessible[N]) - 0.5 * width[N] * width[N] + width[N] * random.Gaussian();
  }
  // The same for the deletion that brings N + 1 molecules back to N.
  double deletion(std::size_t N, RandomNumber& random) const
  {
    return -(increment[N] - std::log(accessible[N]) + 0.5 * width[N] * width[N] + width[N] * random.Gaussian());
  }

  // One swap attempt, recorded as the moves do: with the unbiased acceptance, also outside the window.
  bool operator()(System& system, RandomNumber& random) const
  {
    TransitionMatrix& matrix = system.tmmc;
    const std::size_t N = system.numberOfIntegerMoleculesPerComponent[0];
    if (random.uniform() < 0.5)
    {
      const auto weight = N < maximum() ? insertion(N, random) : std::nullopt;
      const double acceptance = weight ? std::exp(*weight) : 0.0;
      matrix.updateMatrix(double3(0.0, 1.0 - acceptance, acceptance), N);
      if (N >= matrix.maxMacrostate || !weight) return true;
      if (random.uniform() >= acceptance * system.tmmcIntegerSwapBiasFactor(0, N + 1, N)) return true;
      const double length = system.simulationBox.cell.ax;
      Atom atom({length * random.uniform(), length * random.uniform(), length * random.uniform()}, 0.0, 1.0,
                static_cast<std::uint32_t>(system.numberOfMolecules()), 0, 0, false, false);
      system.insertMolecule(0, Molecule(atom.position, {}, 16.0, 0, 1), {atom});
      return true;
    }
    const double acceptance = N ? std::exp(deletion(N - 1, random)) : 0.0;
    matrix.updateMatrix(double3(acceptance, 1.0 - acceptance, 0.0), N);
    if (N <= matrix.minMacrostate || random.uniform() >= acceptance * system.tmmcIntegerSwapBiasFactor(0, N - 1, N))
      return true;
    const auto selected = std::min(N - 1, static_cast<std::size_t>(random.uniform() * static_cast<double>(N)));
    system.deleteMolecule(0, selected, system.spanOfMolecule(0, selected));
    return true;
  }

  // The mean loading and its variance at a fugacity, relative to the reference.
  std::pair<double, double> loading(double logFugacityRatio) const
  {
    std::vector<double> logPi(maximum() + 1);
    for (std::size_t N = 0; N < maximum(); ++N) logPi[N + 1] = logPi[N] + increment[N] + logFugacityRatio;
    const double largest = std::ranges::max(logPi);
    double sum = 0.0, first = 0.0, second = 0.0;
    for (std::size_t N = 0; N < logPi.size(); ++N)
    {
      const double p = std::exp(logPi[N] - largest);
      sum += p;
      first += p * static_cast<double>(N);
      second += p * static_cast<double>(N * N);
    }
    return {first / sum, second / sum - first * first / (sum * sum)};
  }
};

// The acceptances resemble those of argon in a zeolite at 87 K: from 0.4 in the empty pores to about 0.003 near
// saturation, with a width of 3 to 5.5.
SwapModel makeModel(std::size_t maximum, const std::function<double(double)>& logFugacity)
{
  SwapModel model;
  for (std::size_t N = 0; N < maximum; ++N)
  {
    const double occupancy = (static_cast<double>(N) + 0.5) / static_cast<double>(maximum);
    // Full pores resist: above 85 % the fugacity rises steeply, so that the top of the range is empty at the reference.
    const double packing = 80.0 * std::max(0.0, occupancy - 0.85);
    model.increment.push_back(-logFugacity(occupancy) - packing);
    model.accessible.push_back(0.4 * std::exp(-5.0 * occupancy));
    model.width.push_back(3.0 + 2.5 * occupancy);
  }
  return model;
}

double logit(double x) { return std::log(x / (1.0 - x)); }

// The logarithm of the fugacity, relative to the reference, at which an isotherm has a given occupancy.
double langmuir(double occupancy) { return logit(occupancy) - 8.0; }
// Two kinds of sites, with a plateau at half filling.
double twoSites(double occupancy)
{
  double low = -40.0, high = 40.0;
  while (high - low > 1e-10)
  {
    const double middle = 0.5 * (low + high);
    const double value = 0.5 / (1.0 + std::exp(-middle - 12.0)) + 0.5 / (1.0 + std::exp(-middle - 3.0));
    (value < occupancy ? low : high) = middle;
  }
  return low;
}
// Attraction between the molecules: a steep step for a strength of 3, two coexisting loadings above 4.
double cooperative(double occupancy, double strength)
{
  return logit(occupancy) - strength * (occupancy - 0.5) - 5.0;
}

System makeSystem(std::size_t maximum)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 6, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  const Component component(forceField, "X", 190.564, 4599200, 0.01142,
                            {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                            std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 87.302, 101325.0, 1.0, {}, {component}, {}, {0}, 5);
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = maximum;
  return system;
}

ParallelTMMCParameters makeParameters(std::size_t windows)
{
  ParallelTMMCParameters p;
  p.numberOfInitializationCycles = 1000;
  p.numberOfEquilibrationCycles = 400000;
  // The production goes on until every step is measured and the loading is as precise as asked.
  p.numberOfProductionCycles = 400000;
  p.automaticProduction = true;
  p.numberOfWindows = windows;
  p.numberOfThreads = 4;
  p.randomSeed = 7;
  p.swapEvery = 500;
  p.reweightingPressureRange = {1e-3, 101325.0};
  p.automaticWindows = p.automaticEquilibration = p.adaptiveWalkers = true;
  p.sharedBias = p.hybridTM = p.localFugacity = p.localFugacityRefinement = true;
  return p;
}

struct IsothermPoint
{
  double fugacity{}, loading{}, error{};
};

// The isotherm of the final report, and the reference fugacity of the driver.
std::pair<std::vector<IsothermPoint>, double> readIsotherm()
{
  std::vector<IsothermPoint> points;
  std::ifstream isotherm("tmmc/equilibrium_isotherm_87.302.parallel_tmmc.txt");
  for (std::string line; std::getline(isotherm, line);)
  {
    std::istringstream fields(line);
    if (IsothermPoint point; fields >> point.fugacity >> point.loading >> point.error) points.push_back(point);
  }
  double reference = 0.0;
  std::ifstream logPi("tmmc/lnpi_87.302.parallel_tmmc.txt");
  const std::string_view label = "at the reference fugacity ";
  for (std::string line; std::getline(logPi, line);)
    if (const auto at = line.find(label); at != std::string::npos)
      reference = std::stod(line.substr(at + label.size()));
  return {points, reference};
}
}  // namespace

// The model itself: its loading follows the isotherm that it was made from, the variance of N is the derivative of
// that isotherm, and its insertions and deletions give the increments that it was made with.
TEST(TMMC_SWAP_MODEL, follows_its_isotherm_and_obeys_detailed_balance)
{
  const std::size_t maximum = 100;
  const auto model = makeModel(maximum, langmuir);
  for (const double occupancy : {0.1, 0.3, 0.5, 0.7})
  {
    const double logFugacity = langmuir(occupancy);
    const auto [mean, variance] = model.loading(logFugacity);
    EXPECT_NEAR(mean, occupancy * static_cast<double>(maximum), 0.5);
    const double delta = 1e-4;
    const double derivative =
        (model.loading(logFugacity + delta).first - model.loading(logFugacity - delta).first) / (2.0 * delta);
    EXPECT_NEAR(variance, derivative, 1e-4 * variance);
    EXPECT_NEAR(variance, static_cast<double>(maximum) * occupancy * (1.0 - occupancy), 0.05 * variance);
  }

  // At a fugacity at which both directions are accepted equally often in the long run.
  RandomNumber random(3);
  for (const std::size_t N : {5uz, 50uz, 95uz})
  {
    double up = 0.0, down = 0.0, upSquares = 0.0, downSquares = 0.0;
    const std::size_t trials = 2000000;
    for (std::size_t i = 0; i < trials; ++i)
    {
      const auto weight = model.insertion(N, random);
      const double a = weight ? std::min(1.0, std::exp(*weight - model.increment[N])) : 0.0;
      const double b = std::min(1.0, std::exp(model.deletion(N, random) + model.increment[N]));
      up += a;
      down += b;
      upSquares += a * a;
      downSquares += b * b;
    }
    const double error = std::sqrt(upSquares / (up * up) + downSquares / (down * down));
    EXPECT_NEAR(std::log(up / down), 0.0, 4.0 * error) << N;
    EXPECT_LT(error, 0.1) << N;
  }
}

namespace
{
// Compares the isotherm of the final report of a run with the exact one.
void expectExactIsotherm(const ParallelTMMC& driver, const SwapModel& model)
{
  for (const auto& test : driver.windowTravelTests) EXPECT_TRUE(test.passed);
  EXPECT_TRUE(driver.productionConverged);
  EXPECT_EQ(driver.outputJson["output"]["tmmc"]["productionEstimator"], "local");
  const auto [points, reference] = readIsotherm();
  ASSERT_EQ(points.size(), 100uz);
  ASSERT_GT(reference, 0.0);
  for (const auto& [fugacity, loading, error] : points)
  {
    // The error is that of 95 % confidence from five blocks, which is sometimes several times too small: allow another
    // 0.5 % of the range. In 96 shorter runs with other seeds the largest difference beyond four errors was below
    // 0.1 %.
    const auto [exact, variance] = model.loading(std::log(fugacity / reference));
    const double range = static_cast<double>(model.maximum());
    EXPECT_NEAR(loading, exact, 4.0 * error + 0.005 * range) << "fugacity " << fugacity << ", error " << error;
    // An error of ln f moves the loading by its derivative, the variance of N, which is large at a step.
    EXPECT_LT(error, 0.02 * range + 0.5 * variance) << "fugacity " << fugacity;
  }
}
}  // namespace

class TMMC_SWAP_MODEL_ISOTHERM : public testing::TestWithParam<std::size_t>
{
};

// The driver finds its windows, bias and references, passes its own tests, and reports the exact isotherm within its
// own error bars.
TEST_P(TMMC_SWAP_MODEL_ISOTHERM, the_driver_reports_the_exact_isotherm)
{
  // (at a step a small error of the fugacity is a large one of the loading: ask for less precision there)
  struct Case
  {
    const char* name;
    std::function<double(double)> isotherm;
    double target;
  };
  const std::array<Case, 4> cases{{{"Langmuir", langmuir, 0.02},
                                   {"two sites", twoSites, 0.02},
                                   {"steep step", [](double x) { return cooperative(x, 3.0); }, 0.1},
                                   {"two coexisting loadings", [](double x) { return cooperative(x, 5.0); }, 0.3}}};
  const auto& [name, isotherm, target] = cases[GetParam()];
  SCOPED_TRACE(name);
  ScopedDirectory scratch(std::format("tmmc_swap_model_{}", GetParam()));
  const auto model = makeModel(100, isotherm);
  auto parameters = makeParameters(8);
  parameters.targetRelativeLoadingError = target;
  ParallelTMMC driver(makeSystem(100), {87.302}, parameters);
  driver.swapModel = model;
  driver.run();
  expectExactIsotherm(driver, model);
}

INSTANTIATE_TEST_SUITE_P(isotherms, TMMC_SWAP_MODEL_ISOTHERM, testing::Range(0uz, 4uz));

// The walkers of a large range have sampled a small part of it when it is divided. The rest used to stay in one window:
// for CBMC of argon in MWF one of 19 windows held 286 of 605 increments, and the equilibration did not end.
TEST(TMMC_SWAP_MODEL, a_large_range_is_divided_over_all_windows)
{
  ScopedDirectory scratch("tmmc_swap_model_large");
  const std::size_t maximum = 400, windows = 13;
  auto parameters = makeParameters(windows);
  // Long enough for all divisions, too short for the crossing tests that follow.
  parameters.numberOfEquilibrationCycles = 21000;
  ParallelTMMC driver(makeSystem(maximum), {87.302}, parameters);
  driver.swapModel = makeModel(maximum, [](double x) { return langmuir(x) - 4.0; });
  EXPECT_THROW(driver.run(), std::runtime_error);
  std::size_t widest = 0;
  std::string bounds;
  for (const auto& system : driver.systems)
  {
    const auto& matrix = system.tmmc;
    widest = std::max(widest, matrix.maxMacrostate - matrix.minMacrostate);
    bounds += std::format(" [{}, {}]", matrix.minMacrostate, matrix.maxMacrostate);
  }
  // An even division gives about 33 increments to each window.
  EXPECT_LE(widest, 3uz * (maximum / windows)) << bounds;
}

namespace
{
// Sets a driver up with a range that can move, as the scouts of a BET run leave it behind: they start at 'start' and
// have visited 'peak' molecules. The box holds at most as many as the model has.
void setScouts(ParallelTMMC& driver, const SwapModel& model, std::size_t start, std::size_t peak)
{
  driver.swapModel = model;
  driver.setup();
  driver.nitrogenBETFillingCeiling = NitrogenBETFillingCeiling{
      .maxMacrostate = start, .meanOccupancy = static_cast<double>(peak) - 4.0, .standardDeviation = 1.5,
      .peakOccupancy = peak, .cycles = 5000, .converged = true, .gurvichCap = model.maximum(),
      .saturationPressure = 101325.0};
  driver.nitrogenBETPressurePlan = NitrogenBETPressurePlan{
      .lowestPressure = 1e-3, .highestPressure = 101325.0, .samplingPressures = {1.0, 100.0, 101325.0}};
  driver.adaptiveCeiling = driver.denseScoutDone = true;
  driver.ceilingFloor = std::min(start, peak + 3);
  driver.ceilingLimit = model.maximum();
  driver.outputJson["output"]["tmmc"]["denseCeilingScout"] = {{"agreement", true}};
}

void equilibrate(ParallelTMMC& driver)
{
  driver.runStage(ParallelTMMC::SimulationStage::PreInitialization, 0);
  driver.runStage(ParallelTMMC::SimulationStage::Initialization, driver.numberOfInitializationCycles);
  driver.runStage(ParallelTMMC::SimulationStage::Equilibration, driver.numberOfEquilibrationCycles);
}
}  // namespace

// The scout from the empty pores can end far below the loading at saturation: for argon in MWF at 598 atoms, where WHAM
// has up to 616. The range has to reach the end of the isotherm in a few extensions, because each of them waits for a
// stable bias. With seeds 1 to 12 this took 191,000 to 272,000 cycles. With extensions of four loadings at most, eleven
// of these twelve runs had not finished after 400,000.
TEST(TMMC_SWAP_MODEL, a_range_that_starts_far_too_low_reaches_its_end_in_a_few_extensions)
{
  ScopedDirectory scratch("tmmc_swap_model_top");
  // ln Pi is a parabola at the reference fugacity, with a mean of 80 molecules and a variance of 20.
  const std::size_t start = 62, limit = 140;
  SwapModel model;
  for (std::size_t N = 0; N < limit; ++N)
  {
    const double loading = static_cast<double>(N) + 0.5;
    model.increment.push_back((80.0 - loading) / 20.0);
    model.accessible.push_back(0.4 * std::exp(-4.0 * std::min(1.0, loading / 80.0)));
    model.width.push_back(3.0 + 2.0 * std::min(1.0, loading / 80.0));
  }
  ParallelTMMC driver(makeSystem(start), {87.302}, makeParameters(5));
  setScouts(driver, model, start, 58);
  equilibrate(driver);
  for (const auto& test : driver.windowTravelTests) EXPECT_TRUE(test.passed);
  // The loading at saturation that the range gives, and the exact one.
  auto mean = [&](std::size_t top)
  {
    double logPi = 0.0, sum = 1.0, moment = 0.0;
    for (std::size_t N = 0; N < top; ++N)
    {
      logPi += model.increment[N];
      sum += std::exp(logPi - 160.0);
      moment += static_cast<double>(N + 1) * std::exp(logPi - 160.0);
    }
    return moment / sum;
  };
  EXPECT_NEAR(mean(driver.maxMacrostate), mean(limit), 5e-4 * mean(limit)) << driver.maxMacrostate;
  EXPECT_LE(driver.maxMacrostate, 110uz);
  const auto& updates = driver.outputJson["output"]["tmmc"]["ceilingUpdates"];
  EXPECT_LE(updates.size(), 6uz) << updates.dump();
}

namespace
{
// ln Pi is a parabola at the reference fugacity, with a mean of 80 molecules and a variance of 20. Its range is held at
// 84 molecules, as a range that was shortened too far in equilibration is: the loading at saturation is 2.3 % too low.
constexpr std::size_t shortRange = 84;
SwapModel gaussianModel()
{
  SwapModel model;
  for (std::size_t N = 0; N < 140; ++N)
  {
    const double loading = static_cast<double>(N) + 0.5;
    model.increment.push_back((80.0 - loading) / 20.0);
    model.accessible.push_back(0.4 * std::exp(-4.0 * std::min(1.0, loading / 80.0)));
    model.width.push_back(3.0 + 2.0 * std::min(1.0, loading / 80.0));
  }
  return model;
}
void holdShortRange(ParallelTMMC& driver, const SwapModel& model)
{
  setScouts(driver, model, shortRange, 78);
  driver.ceilingFloor = driver.ceilingLimit = shortRange;
  driver.outputJson["output"]["tmmc"]["neededCeiling"] = {{"final", shortRange}};
}
std::string readReport(ParallelTMMC& driver)
{
  std::flush(driver.stream);
  std::ifstream report("output/output.parallel_tmmc.txt");
  return {std::istreambuf_iterator<char>(report), {}};
}
}  // namespace

// Production finds that the loadings above the range are needed. The run stopped there, with the request to repeat the
// equilibration, and without an isotherm up to saturation: CFCMC of nitrogen in MFI did so after 19 hours. Now the
// range grows and the run goes back to equilibration, in which the windows that did not change are not tested again.
TEST(TMMC_SWAP_MODEL, a_range_that_production_finds_too_low_is_extended)
{
  ScopedDirectory scratch("tmmc_swap_model_return");
  const auto model = gaussianModel();
  auto parameters = makeParameters(8);
  parameters.targetRelativeLoadingError = 0.02;
  ParallelTMMC driver(makeSystem(shortRange), {87.302}, parameters);
  holdShortRange(driver, model);
  driver.stream.close();  // (the run opens it)
  driver.run();

  const auto& stats = driver.outputJson["output"]["tmmc"];
  ASSERT_TRUE(stats.contains("insufficientRanges"));
  const auto& returned = stats.at("insufficientRanges");
  EXPECT_EQ(returned.size(), 1uz) << returned.dump();
  EXPECT_EQ(returned.at(0).at("maximum"), shortRange);
  EXPECT_GT(returned.at(0).at("check").at("maxMissingLoading").get<double>(), 1e-3);
  EXPECT_GT(driver.maxMacrostate, shortRange);
  EXPECT_FALSE(driver.productionRangeInsufficient);
  // The equilibration went on, and did not start again.
  EXPECT_GT(driver.numberOfEquilibrationCycles, returned.at(0).at("equilibrationCycles").get<std::size_t>());
  EXPECT_EQ(stats.at("productionWindows").size(), driver.systems.size());
  const auto report = readReport(driver);
  EXPECT_TRUE(report.contains("the range of 84 molecules is too low"));
  EXPECT_TRUE(report.contains("Equilibration stage: continued at cycle"));
  EXPECT_FALSE(report.contains("Frozen ceiling is too low"));
  EXPECT_FALSE(report.contains("Increase the upper bound"));
  expectExactIsotherm(driver, model);
  const auto [points, reference] = readIsotherm();
  const auto exact = model.loading(std::log(points.back().fugacity / reference)).first;
  EXPECT_NEAR(points.back().loading, exact, 0.01 * exact);
}

// The windows below the extension keep the test that they passed and the bias of it, a restart file of the returned run
// continues it, and without time for an extension the run stops with the message as before.
TEST(TMMC_SWAP_MODEL, a_return_to_equilibration_keeps_the_windows_below_and_continues_from_a_restart_file)
{
  ScopedDirectory scratch("tmmc_swap_model_return_restart");
  const auto model = gaussianModel();
  const auto parameters = makeParameters(8);
  for (const bool time : {false, true})
  {
    SCOPED_TRACE(time);
    ParallelTMMC driver(makeSystem(shortRange), {87.302}, parameters);
    holdShortRange(driver, model);
    equilibrate(driver);
    const auto completed = driver.numberOfEquilibrationCycles;
    ASSERT_LT(completed, parameters.numberOfEquilibrationCycles);
    if (!time) driver.outputJson["output"]["tmmc"]["equilibrationCycleLimit"] = completed + 1uz;
    driver.runStage(ParallelTMMC::SimulationStage::Production, driver.numberOfProductionCycles);
    if (!time)
    {
      EXPECT_EQ(driver.simulationStage, ParallelTMMC::SimulationStage::Production);
      EXPECT_TRUE(driver.productionRangeInsufficient);
      EXPECT_EQ(driver.maxMacrostate, shortRange);
      EXPECT_EQ(driver.numberOfEquilibrationCycles, completed);
      EXPECT_TRUE(readReport(driver).contains("Frozen ceiling is too low"));
      driver.output();  // (the results up to there are reported)
      continue;
    }
    ASSERT_EQ(driver.simulationStage, ParallelTMMC::SimulationStage::Equilibration);
    EXPECT_EQ(driver.cyclesCompletedThisStage, completed);
    EXPECT_EQ(driver.numberOfEquilibrationCycles, parameters.numberOfEquilibrationCycles);
    EXPECT_EQ(driver.numberOfProductionCycles, parameters.numberOfProductionCycles);
    EXPECT_GT(driver.maxMacrostate, shortRange);
    EXPECT_FALSE(driver.equilibrationHasConverged());
    const auto passed = std::ranges::count_if(driver.windowTravelTests, &WindowTravelTest::passed);
    EXPECT_GE(passed, 2);
    EXPECT_LT(passed, std::ssize(driver.windowTravelTests));

    ParallelTMMC restored(makeSystem(shortRange), {87.302}, parameters);
    {
      std::ofstream stream("returned.bin", std::ios::binary);
      Archive<std::ofstream> archive(stream);
      archive << driver;
    }
    {
      std::ifstream stream("returned.bin", std::ios::binary);
      Archive<std::ifstream> archive(stream);
      archive >> restored;
    }
    restored.swapModel = model;
    restored.setup();
    for (auto* run : {&driver, &restored})
    {
      // (a limit close by, which ends this stage with its windows still open)
      run->runStage(ParallelTMMC::SimulationStage::Equilibration, completed + 10000uz);
      EXPECT_EQ(run->cyclesCompletedThisStage, completed + 10000uz);
    }
    for (std::size_t id = 0; id < driver.systems.size(); ++id)
    {
      EXPECT_EQ(driver.systems[id].tmmc.bias, restored.systems[id].tmmc.bias) << id;
      EXPECT_EQ(driver.systems[id].tmmc.maxMacrostate, restored.systems[id].tmmc.maxMacrostate) << id;
    }
  }
}

// A range that grows by a large part is divided over as many windows as it takes, and not over the last six. The last
// window got the whole extension when a neighbour was in the middle of its test. For a model multilayer it was 61
// loadings wide then, and it was not crossed in 1,500,000 cycles.
TEST(TMMC_SWAP_MODEL, a_long_extension_is_divided_over_all_windows)
{
  const std::size_t start = 120, end = 200, windows = 20;
  for (const bool testing : {false, true})
  {
    SCOPED_TRACE(testing);
    ScopedDirectory scratch(std::format("tmmc_swap_model_extension_{}", testing));
    ParallelTMMC driver(makeSystem(start), {87.302}, makeParameters(windows));
    setScouts(driver, makeModel(end, [](double x) { return langmuir(x); }), start, start - 3uz);
    driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
    driver.ceilingFinalized = true;
    driver.windowTravelTests.resize(windows);
    ASSERT_EQ(driver.systems.size(), windows);
    for (std::size_t i = 0; i < windows; ++i)
    {
      auto& matrix = driver.systems[i].tmmc;
      matrix.minMacrostate = 6uz * i;
      matrix.maxMacrostate = i + 1uz < windows ? 6uz * i + 8uz : start;
      matrix.initialize();
      auto& test = driver.windowTravelTests[i];
      test.passed = i + 1uz < windows;
      test.biasHeld = test.passed;
    }
    driver.windowTravelTests[windows - 2uz].passed = !testing;
    driver.resizeCeiling(end, 50000);
    ASSERT_EQ(driver.maxMacrostate, end);
    std::size_t widest = 0;
    for (std::size_t i = 0; i < windows; ++i)
    {
      const auto& matrix = driver.systems[i].tmmc;
      widest = std::max(widest, matrix.maxMacrostate - matrix.minMacrostate);
      if (i) EXPECT_EQ(matrix.minMacrostate + 2uz, driver.systems[i - 1uz].tmmc.maxMacrostate);
      // (the walkers of this test are empty, and get molecules with the new bounds of their window)
      if (matrix.minMacrostate == 6uz * i && matrix.maxMacrostate == 6uz * i + 8uz) continue;
      const auto loading = driver.systems[i].numberOfIntegerMoleculesPerComponent.front();
      EXPECT_GE(loading, matrix.minMacrostate);
      EXPECT_LE(loading, matrix.maxMacrostate);
    }
    EXPECT_EQ(driver.systems.back().tmmc.maxMacrostate, end);
    // (the last six windows alone would hold 21 or 22 increments each, and the last one 86)
    EXPECT_LE(widest, 15uz);
  }
}

namespace
{
// Sites of one kind: their number, the logarithm of the fugacity that fills half of them, relative to that of
// saturation, and the attraction between their molecules, which makes the filling a steep step from about 3 on.
struct Sites
{
  double number, position, attraction;
};

// Pores with several kinds of sites. Their partition function is the convolution of those of the kinds. The last kind,
// far above saturation, stands for the molecules that can still be forced into full pores.
SwapModel makeModel(std::span<const Sites> kinds)
{
  std::vector<double> logQ{0.0};
  double volume = 0.0;
  for (const auto& [number, position, attraction] : kinds)
  {
    if (position <= 5.0) volume += number;
    std::vector<double> next(logQ.size() + static_cast<std::size_t>(number), -std::numeric_limits<double>::max());
    for (std::size_t n = 0; n < next.size(); ++n)
      for (std::size_t k = n - std::min(n, logQ.size() - 1); k <= std::min(n, next.size() - logQ.size()); ++k)
      {
        const double m = static_cast<double>(k);
        const double term = logQ[n - k] + std::lgamma(number + 1.0) - std::lgamma(m + 1.0) -
                            std::lgamma(number - m + 1.0) - m * position + 0.5 * attraction * m * (m / number - 1.0);
        const auto [low, high] = std::minmax(next[n], term);
        next[n] = high + std::log1p(std::exp(std::max(-700.0, low - high)));
      }
    logQ = std::move(next);
  }
  SwapModel model;
  for (std::size_t N = 0; N + 1 < logQ.size(); ++N)
  {
    const double filled = std::min(1.1, (static_cast<double>(N) + 0.5) / volume);
    model.increment.push_back(logQ[N + 1] - logQ[N]);
    model.accessible.push_back(0.4 * std::exp(-5.0 * filled));
    model.width.push_back(3.0 + 2.5 * filled);
  }
  return model;
}
}  // namespace

class TMMC_SWAP_MODEL_PORES : public testing::TestWithParam<std::size_t>
{
};

// Pores that fill far below the saturation pressure and are full there. Every insertion below the end of the isotherm
// is then favourable by up to twenty log units at the saturation fugacity, at which the walkers count their trials,
// and the insertion beyond it is not possible or as unfavourable. The driver has to find that end from below and from
// above, and to cover all loadings below it. Before the exploration and the checks of the range counted at a local
// fugacity as well, none of these runs gave the right isotherm: a range that started one to four molecules too low
// ended there, with a loading at saturation that was too low by as much, and the others did not finish equilibration.
TEST_P(TMMC_SWAP_MODEL_PORES, the_range_ends_where_the_pores_are_full)
{
  struct Case
  {
    const char* name;
    std::vector<Sites> sites;
    std::size_t start, peak;
  };
  const std::array<Case, 4> cases{
      {{"small cages, from below", {{16, -9, 0}, {8, 9, 0}}, 15, 11},
       {"three kinds, from below", {{20, -16.4, 0.3}, {27, -13.3, 2.3}, {10, -2.7, 1.4}, {9, 18.6, 0}}, 54, 50},
       {"three kinds, from above", {{12, -11.4, 0.3}, {10, -14.7, 0.5}, {5, -4.5, 0.3}, {5, 19.6, 0}}, 30, 27},
       {"strong adsorption, from below", {{30, -18.6, 2.4}, {15, -17, 4.5}, {8, 18, 0}}, 43, 39}}};
  const auto& [name, sites, start, peak] = cases[GetParam()];
  SCOPED_TRACE(name);
  ScopedDirectory scratch(std::format("tmmc_swap_model_pores_{}", GetParam()));
  const auto model = makeModel(sites);
  auto parameters = makeParameters(3);
  parameters.numberOfEquilibrationCycles = 2000000;
  parameters.targetRelativeLoadingError = 0.05;
  ParallelTMMC driver(makeSystem(start), {87.302}, parameters);
  setScouts(driver, model, start, peak);
  equilibrate(driver);
  // Windows that have passed do not end the equilibration before the present end of the range has been checked. The
  // small cages passed at 15 molecules, where 16 fit, and after an extension to 19 a few thousand cycles too early.
  const auto& stats = driver.outputJson["output"]["tmmc"];
  const auto present = [&](const char* record)
  { return stats.contains(record) && stats.at(record).value("maximum", 0uz) >= driver.maxMacrostate; };
  EXPECT_TRUE(present("missingLoading") || present("closedCeiling"));
  driver.runStage(ParallelTMMC::SimulationStage::Production, driver.numberOfProductionCycles);
  driver.output();
  expectExactIsotherm(driver, model);
}

INSTANTIATE_TEST_SUITE_P(pores, TMMC_SWAP_MODEL_PORES, testing::Range(0uz, 4uz));

// The local counts of an exploration live in the counts that a restart file has for every step. A run that continues
// from the file takes the same steps as one that was not interrupted.
TEST(TMMC_SWAP_MODEL, an_exploration_with_local_counts_continues_from_the_restart_file)
{
  ScopedDirectory scratch("tmmc_swap_model_restart");
  const auto model = makeModel(std::array<Sites, 3>{{{30, -18.6, 2.4}, {15, -17, 4.5}, {8, 18, 0}}});
  auto parameters = makeParameters(3);
  parameters.numberOfEquilibrationCycles = 20000;
  ParallelTMMC driver(makeSystem(45), {87.302}, parameters);
  setScouts(driver, model, 45, 41);
  equilibrate(driver);
  const auto explores = [](const WindowTravelTest& test) { return !test.refining && !test.biasHeld && !test.passed; };
  ASSERT_TRUE(std::ranges::any_of(driver.windowTravelTests, explores));
  // The exploring windows have counted at a fugacity far below that of saturation, and hold none between two barriers.
  ASSERT_FALSE(driver.retainedLinks.empty());
  const auto measured = [](const auto& retained)
  { return retained.counts.support() > 16.0 && retained.counts.fugacityRatio < 1e-3; };
  EXPECT_TRUE(std::ranges::any_of(driver.retainedLinks.front(), measured));
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
    if (explores(driver.windowTravelTests[id])) EXPECT_TRUE(driver.systems[id].tmmc.localCMatrix.empty());

  ParallelTMMC restored(makeSystem(45), {87.302}, parameters);
  {
    std::ofstream stream("exploring.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << driver;
  }
  {
    std::ifstream stream("exploring.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  restored.swapModel = model;
  restored.setup();
  for (auto* run : {&driver, &restored})
  {
    run->extendEquilibration(30000);
    ASSERT_EQ(run->numberOfEquilibrationCycles, 30000uz);
    run->runStage(ParallelTMMC::SimulationStage::Equilibration, 30000);
    EXPECT_EQ(run->cyclesCompletedThisStage, 30000uz);
  }
  ASSERT_EQ(driver.systems.size(), restored.systems.size());
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
  {
    EXPECT_EQ(driver.systems[id].tmmc.bias, restored.systems[id].tmmc.bias);
    EXPECT_EQ(driver.systems[id].tmmc.minMacrostate, restored.systems[id].tmmc.minMacrostate);
  }
  ASSERT_EQ(driver.retainedLinks.front().size(), restored.retainedLinks.front().size());
  for (std::size_t k = 0; k < driver.retainedLinks.front().size(); ++k)
    EXPECT_EQ(driver.retainedLinks.front()[k].counts.up, restored.retainedLinks.front()[k].counts.up);
}

// Full pores of which the scout has not settled, with the numbers of CBMC of argon in LAU: 83 molecules at the end, 96
// at most, and a range of 152 with the margin of an unsettled scout. The pores of the model hold 98. The range was
// locked at 152, and LAU did not start a test in 710,000 cycles. The model has no slow packing and is less severe:
// with the old rule 9 of 12 such runs had found the end after 175,000 cycles, and two had not after 400,000. From the
// loadings that the scouts saw all twelve took 115,000 to 220,000.
TEST(TMMC_SWAP_MODEL, a_scout_that_did_not_settle_leads_to_the_end_of_the_pores)
{
  ScopedDirectory scratch("tmmc_swap_model_first_range");
  const std::size_t full = 98;
  auto model = makeModel(std::array<Sites, 3>{{{64, -12, 0.3}, {34, -5, 1.0}, {60, 18, 0}}});
  // Every molecule beyond full pores is harder to insert, and less favourable, than the one before.
  for (std::size_t N = full; N < model.maximum(); ++N)
  {
    model.accessible[N] *= std::exp(-1.5 * static_cast<double>(N + 1 - full));
    model.increment[N] -= 1.5 * static_cast<double>(N + 1 - full);
  }
  ParallelTMMC driver(makeSystem(152), {87.302}, makeParameters(5));
  driver.nitrogenBETFillingCeiling = NitrogenBETFillingCeiling{
      .maxMacrostate = 152, .meanOccupancy = 82.77, .standardDeviation = 1.4, .peakOccupancy = 96, .cycles = 50000,
      .converged = false, .gurvichCap = model.maximum(), .saturationPressure = 101325.0};
  driver.nitrogenBETPressurePlan = NitrogenBETPressurePlan{
      .lowestPressure = 1e-3, .highestPressure = 101325.0, .samplingPressures = {1.0, 100.0, 101325.0}};
  NitrogenBETScoutPoint middle, high;
  middle.meanOccupancy = 40.0;
  high.meanOccupancy = 90.0;
  high.standardDeviation = 1.0;
  high.peakOccupancy = 92;
  driver.applyCeilingScouts(middle, high);
  EXPECT_EQ(driver.maxMacrostate, 109uz);
  // (the scout from full pores is one of atoms and energies)
  driver.denseScoutDone = true;
  driver.outputJson["output"]["tmmc"]["denseCeilingScout"] = {{"agreement", true}};
  driver.swapModel = model;
  driver.setup();
  equilibrate(driver);
  for (const auto& test : driver.windowTravelTests) EXPECT_TRUE(test.passed);
  EXPECT_GE(driver.maxMacrostate, full);
  EXPECT_LE(driver.maxMacrostate, full + 2);
}

namespace
{
// The end of a run for the BET area of a model isotherm with a range that is known.
struct ProductionEnd
{
  std::string reason, report;
  bool converged{};
  std::size_t cycles{};
};
ProductionEnd endOfBETProduction(std::string_view name, const SwapModel& model, std::size_t maximum)
{
  ScopedDirectory scratch(name);
  System system = makeSystem(maximum);
  Component component = system.components[0];
  component.fugacityCoefficient = 1.0;
  component.fugacityCoefficientGiven = true;
  component.saturationPressure = 101325.0;
  component.crossSection = 14.2;
  component.liquidVolume = 47.5;
  const Framework framework(system.forceField, "box", SimulationBox(30.0, 30.0, 30.0), 1,
                            {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, true)}, int3(1, 1, 1));
  System pores(system.forceField, std::nullopt, false, 87.302, 101325.0, 1.0, {framework}, {component}, {}, {0}, 5);
  pores.tmmc.minMacrostate = 0;
  pores.tmmc.maxMacrostate = maximum;
  auto parameters = makeParameters(16);
  parameters.computeBET = true;
  parameters.targetRelativeBETAreaError = 0.01;
  parameters.reweightingPressureRange = {1.0, 101325.0};
  parameters.reweightingNumberOfPressures = 400;
  ParallelTMMC driver(std::move(pores), {87.302}, parameters);
  driver.swapModel = model;
  driver.run();
  std::flush(driver.stream);
  std::ifstream report("output/output.parallel_tmmc.txt");
  return {driver.outputJson.at("output").at("tmmc").value("terminationReason", ""),
          {std::istreambuf_iterator<char>(report), {}},
          driver.productionConverged,
          driver.numberOfProductionCycles};
}
}  // namespace

// Attraction between the molecules turns the isotherm into a step at a tenth of the saturation pressure, as in
// IRMOF-10, and there is no valid BET window. The production ends when that holds within the error. It does not wait
// for every block to have all the steps by itself, or for loadings that no window depends on. With a limit on the
// errors of the loadings, and all blocks connected, this run took 210,000 cycles.
TEST(TMMC_SWAP_MODEL, the_production_ends_when_the_isotherm_has_no_bet_window_within_its_error)
{
  const auto model =
      makeModel(200, [](double occupancy) { return logit(occupancy) - 3.6 * (occupancy - 0.5) + std::log(0.1); });
  const auto end = endOfBETProduction("tmmc_swap_model_no_window", model, 200);
  EXPECT_EQ(end.reason, "NoValidBETWindow");
  EXPECT_FALSE(end.converged);
  EXPECT_LE(end.cycles, 60000uz);
}

// As in IRMOF-16: strong sites and a weak surface in pores that fill at a fifth of the saturation pressure, before the
// surface holds a monolayer. Thousands of windows meet the criteria and none of them has the monolayer point. That
// there is no BET area is the result of the run. It was reported with a warning, and with "NoValidBETWindow".
TEST(TMMC_SWAP_MODEL, an_isotherm_without_a_monolayer_point_is_reported_as_a_result)
{
  const auto model = makeModel(130,
                               [](double occupancy)
                               {
                                 double low = 0.0, high = 0.2;
                                 while (high - low > 1e-12)
                                 {
                                   const double x = 0.5 * (low + high);
                                   const double loading =
                                       133.0 * (0.3 * 55.0 * x / (1.0 + 55.0 * x) + 0.7 * x / (1.0 - x));
                                   (loading < 130.0 * occupancy ? low : high) = x;
                                 }
                                 return std::log(high);
                               });
  const auto end = endOfBETProduction("tmmc_swap_model_no_monolayer", model, 130);
  EXPECT_EQ(end.reason, "NoMonolayerPoint");
  EXPECT_FALSE(end.converged);
  EXPECT_TRUE(end.report.contains("the isotherm has no BET area (NoMonolayerPoint)"));
  EXPECT_FALSE(end.report.contains("NoValidBETWindow"));
  EXPECT_FALSE(end.report.contains("WARNING: TMMC"));
}
