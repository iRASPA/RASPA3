#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import atom;
import component;
import double3;
import forcefield;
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
// Runs the driver on a model and compares the isotherm of its final report with the exact one.
void expectExactIsotherm(ParallelTMMC& driver, const SwapModel& model)
{
  driver.swapModel = model;
  driver.run();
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
  driver.swapModel = model;
  driver.setup();
  // What the scouts of a BET run leave behind.
  driver.nitrogenBETFillingCeiling =
      NitrogenBETFillingCeiling{.maxMacrostate = start, .meanOccupancy = 54.0, .standardDeviation = 1.5,
                                .peakOccupancy = 58, .cycles = 5000, .converged = true, .gurvichCap = limit,
                                .saturationPressure = 101325.0};
  driver.nitrogenBETPressurePlan = NitrogenBETPressurePlan{
      .lowestPressure = 1e-3, .highestPressure = 101325.0, .samplingPressures = {1.0, 100.0, 101325.0}};
  driver.adaptiveCeiling = driver.denseScoutDone = true;
  driver.ceilingFloor = 61;
  driver.ceilingLimit = limit;
  driver.runStage(ParallelTMMC::SimulationStage::PreInitialization, 0);
  driver.runStage(ParallelTMMC::SimulationStage::Initialization, driver.numberOfInitializationCycles);
  driver.runStage(ParallelTMMC::SimulationStage::Equilibration, driver.numberOfEquilibrationCycles);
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
