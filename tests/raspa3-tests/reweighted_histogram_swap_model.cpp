#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import atom;
import energy_shared_bet_surface_area;
import component;
import double3;
import forcefield;
import framework;
import input_reader;
import int3;
import isotherm_bet;
import json;
import mc_moves_move_types;
import mc_moves_probabilities;
import molecule;
import randomnumbers;
import reweighted_histogram;
import simulationbox;
import system;

// The complete WHAM driver on a model of its insertions and deletions, as 'parallel_tmmc_swap_model.cpp' has it for
// TMMC: the isotherm, and with it the BET area, is known exactly, and a run takes seconds.
//
// The model of the TMMC tests has no memory. Here it can have a second packing, which holds more molecules, and which
// the system goes to and comes back from only rarely. The replica at the highest pressure then stays at one loading
// for a long time and goes on to another, as it does in MRT. Which of the two packings a configuration has is kept
// in the positions of its molecules, on the left or the right of the box, so that it travels with a replica swap.

namespace
{
constexpr double saturationPressure = 101325.0;
constexpr double boxLength = 30.0;
constexpr double temperature = 87.302;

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

struct PackingModel
{
  std::array<std::vector<double>, 2> logPi;  ///< ln Pi(N) at the saturation pressure, for each packing.
  std::vector<double> accessible;            ///< Fraction of the insertions into N molecules without an overlap.
  std::vector<double> width;                 ///< Width of the Gaussian for the logarithm of the insertion weight.
  double switchRate{};                       ///< Attempts per step to change the packing.

  std::size_t maximum() const { return logPi[0].size() - 1uz; }

  static std::size_t packing(const System& system)
  {
    return system.numberOfIntegerMoleculesPerComponent[0] &&
           system.spanOfMolecule(0, 0)[0].position.x > 0.5 * boxLength;
  }
  static double3 position(std::size_t packing, RandomNumber& random)
  {
    return double3(0.5 * boxLength * (static_cast<double>(packing) + 0.1 + 0.8 * random.uniform()),
                   boxLength * random.uniform(), boxLength * random.uniform());
  }

  void operator()(System& system, RandomNumber& random) const
  {
    const std::size_t N = system.numberOfIntegerMoleculesPerComponent[0];
    const std::size_t p = packing(system);
    const double logPressure = std::log(system.input_pressure / saturationPressure);
    if (switchRate > 0.0 && N && random.uniform() < switchRate)
    {
      if (random.uniform() < std::exp(std::min(0.0, logPi[1uz - p][N] - logPi[p][N])))
        for (std::size_t m = 0; m < N; ++m) system.spanOfMolecule(0, m)[0].position = position(1uz - p, random);
      return;
    }
    if (random.uniform() < 0.5)
    {
      if (N >= maximum() || random.uniform() >= accessible[N]) return;
      const double weight = logPi[p][N + 1uz] - logPi[p][N] + logPressure - std::log(accessible[N]) -
                            0.5 * width[N] * width[N] + width[N] * random.Gaussian();
      if (std::log(random.uniform()) >= weight) return;
      const Atom atom(position(p, random), 0.0, 1.0, static_cast<std::uint32_t>(system.numberOfMolecules()), 0, 0,
                      false, false);
      system.insertMolecule(0, Molecule(atom.position, {}, 16.0, 0, 1), {atom});
      return;
    }
    // (the second packing is not one of the empty box)
    if (!N || (p && N == 1uz)) return;
    const std::size_t n = N - 1uz;
    const double weight = -(logPi[p][N] - logPi[p][n] + logPressure - std::log(accessible[n]) +
                            0.5 * width[n] * width[n] + width[n] * random.Gaussian());
    if (std::log(random.uniform()) >= weight) return;
    const auto selected = std::min(n, static_cast<std::size_t>(random.uniform() * static_cast<double>(N)));
    system.deleteMolecule(0, selected, system.spanOfMolecule(0, selected));
  }

  double loading(double pressure) const
  {
    std::vector<double> values;
    std::vector<double> loadings;
    for (std::size_t p = 0; p < (switchRate > 0.0 ? 2uz : 1uz); ++p)
      for (std::size_t N = p; N <= maximum(); ++N)
      {
        values.push_back(logPi[p][N] + static_cast<double>(N) * std::log(pressure / saturationPressure));
        loadings.push_back(static_cast<double>(N));
      }
    const double largest = std::ranges::max(values);
    double sum = 0.0, first = 0.0;
    for (std::size_t k = 0; k < values.size(); ++k)
    {
      const double probability = std::exp(values[k] - largest);
      sum += probability;
      first += probability * loadings[k];
    }
    return first / sum;
  }
};

double logit(double x) { return std::log(x / (1.0 - x)); }

// The logarithm of P / P0 at a given occupancy, for a fraction of strong sites and the others weak.
double twoSites(double occupancy, double strong, double logStrong, double logWeak)
{
  double low = -60.0, high = 60.0;
  while (high - low > 1e-10)
  {
    const double middle = 0.5 * (low + high);
    const double value =
        strong / (1.0 + std::exp(-middle - logStrong)) + (1.0 - strong) / (1.0 + std::exp(-middle - logWeak));
    (value < occupancy ? low : high) = middle;
  }
  return low;
}

// The logarithm of P / P0 at a loading, for strong sites and a weak surface in pores that fill at x = 0.2, before the
// surface holds a monolayer: n(1 - x)^2 rises up to the step. There are thousands of windows below it that meet the
// criteria, as there are hundreds in IRMOF-16, and the maximum after the step is in none of them.
double filledBeforeTheMonolayer(double loading)
{
  double low = 0.0, high = 0.2;
  while (high - low > 1e-12)
  {
    const double x = 0.5 * (low + high);
    (133.0 * (0.3 * 55.0 * x / (1.0 + 55.0 * x) + 0.7 * x / (1.0 - x)) < loading ? low : high) = x;
  }
  return std::log(high);
}

// The acceptances of the TMMC model. Above an occupancy of 'limit' the pores resist; the second packing does so later,
// and has a free energy of 'cost' to begin with.
PackingModel makeModel(std::size_t maximum, const std::function<double(double)>& logFugacity, double switchRate = 0.0,
                       double cost = 6.0)
{
  PackingModel model;
  model.switchRate = switchRate;
  for (const auto [p, limit] : {std::pair{0uz, 0.85}, std::pair{1uz, 0.91}})
  {
    model.logPi[p].push_back(p ? -cost : 0.0);
    for (std::size_t N = 0; N < maximum; ++N)
    {
      const double occupancy = (static_cast<double>(N) + 0.5) / static_cast<double>(maximum);
      model.logPi[p].push_back(model.logPi[p].back() - logFugacity(occupancy) -
                               80.0 * std::max(0.0, occupancy - limit));
    }
  }
  for (std::size_t N = 0; N < maximum; ++N)
  {
    const double occupancy = (static_cast<double>(N) + 0.5) / static_cast<double>(maximum);
    model.accessible.push_back(0.4 * std::exp(-5.0 * occupancy));
    model.width.push_back(3.0 + 2.5 * occupancy);
  }
  return model;
}

struct Outcome
{
  double area{}, error{}, exact{}, monolayerPressure{};
  bool converged{};
  std::string termination{}, report{};
  std::string exactStatus{};
  std::size_t equilibration{}, production{};
  std::vector<double> pressures;
  nlohmann::json refinements;
};

struct Settings
{
  std::size_t replicas{24}, seed{1};
  bool adaptive{true};
  double target{0.01};
  std::size_t maximumProduction{300000};
  double lowestPressure{1e-3};  ///< Of the reweighted isotherm, over the saturation pressure.
};

Outcome runModel(const PackingModel& model, const Settings& settings)
{
  ScopedDirectory directory("wham_swap_model");
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 6, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  Component component(forceField, "X", 190.564, 4599200, 0.01142, {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)},
                      {}, {}, 5, 21, probabilities, std::nullopt, false);
  component.fugacityCoefficient = 1.0;
  component.fugacityCoefficientGiven = true;
  component.saturationPressure = saturationPressure;
  component.crossSection = 14.2;
  component.liquidVolume = 47.5;
  const Framework framework(forceField, "box", SimulationBox(boxLength, boxLength, boxLength), 1,
                            {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, true)}, int3(1, 1, 1));
  System system(forceField, std::nullopt, false, temperature, saturationPressure, 1.0, {framework}, {component}, {},
                {0}, 5);
  system.tmmc.maxMacrostate = model.maximum();

  ReweightedHistogramParameters parameters;
  parameters.numberOfInitializationCycles = 2000;
  parameters.numberOfEquilibrationCycles = 1000000;
  parameters.automaticEquilibration = true;
  parameters.numberOfProductionCycles = settings.maximumProduction;
  parameters.computeBET = true;
  parameters.randomSeed = settings.seed;
  parameters.reweightingNumberOfPressures = 400;
  parameters.reweightingPressureRange = {settings.lowestPressure * saturationPressure, saturationPressure};
  parameters.printEvery = 1000000;
  parameters.wham.threads = 4;
  parameters.wham.automaticProduction = true;
  parameters.wham.targetRelativeBETAreaError = settings.target;
  parameters.wham.adaptiveLadder = settings.adaptive;

  // from an occupancy of 2 % up to the saturation pressure
  double low = std::log(1e-9 * saturationPressure), high = std::log(saturationPressure);
  while (high - low > 1e-6)
  {
    const double middle = 0.5 * (low + high);
    (model.loading(std::exp(middle)) < 0.02 * static_cast<double>(model.maximum()) ? low : high) = middle;
  }
  std::vector<double> pressures;
  for (std::size_t i = 0; i < settings.replicas; ++i)
    pressures.push_back(std::exp(std::lerp(low, std::log(saturationPressure),
                                           static_cast<double>(i) / static_cast<double>(settings.replicas - 1uz))));
  pressures.back() = saturationPressure;

  ReweightedHistogram driver(std::move(system), {temperature}, pressures, parameters);
  driver.autoExternalPressures = true;
  driver.swapModel = [&model](System& replica, RandomNumber& random) { model(replica, random); };
  driver.run();

  Outcome outcome;
  const auto& output = driver.outputJson.at("output");
  outcome.pressures = driver.pressures;
  outcome.refinements = driver.outputJson.at("initialization").value("ladderRefinements", nlohmann::json::array());
  outcome.converged = output.value("productionConverged", false);
  outcome.termination = output.value("terminationReason", "");
  outcome.equilibration = driver.numberOfEquilibrationCycles;
  outcome.production = driver.numberOfProductionCycles;
  std::flush(driver.stream);
  std::ifstream report("output/output.reweighted_histogram.txt");
  outcome.report.assign(std::istreambuf_iterator<char>(report), {});
  const auto& check = output.at("productionChecks").back();
  outcome.area = check.value("betArea", 0.0);
  outcome.error = outcome.area * check.value("betPooledRelativeAreaError", 0.0);

  // the area of the exact isotherm, at the pressures of the reweighted one
  std::vector<SimulatedIsothermPoint> exact;
  const double first = std::log(parameters.reweightingPressureRange->first);
  for (std::size_t i = 0; i < parameters.reweightingNumberOfPressures; ++i)
  {
    const double pressure = std::exp(first + (std::log(saturationPressure) - first) * static_cast<double>(i) /
                                                 static_cast<double>(parameters.reweightingNumberOfPressures - 1uz));
    exact.push_back({pressure, model.loading(pressure)});
  }
  const System& front = driver.systems.front();
  const auto bet = fitNitrogenBET(exact, front.framework->unitCellMass, front.simulationBox.volume,
                                  requireBETProbeProperties(front.components[0]));
  outcome.exact = bet.gravimetricArea;
  outcome.exactStatus = bet.betStatus();
  if (bet.monolayerPoint) outcome.monolayerPressure = bet.monolayerPoint->relativePressure * saturationPressure;
  return outcome;
}

std::ptrdiff_t rungsNear(const std::vector<double>& pressures, double pressure)
{
  return std::ranges::count_if(pressures, [&](double p) { return p > pressure / 2.0 && p < 2.0 * pressure; });
}
}  // namespace

// Micropores that fill far below the monolayer point, and weak sites after them: the loading hardly changes where the
// BET area is determined, and a ladder of equal overlap has three rungs within a factor two of that pressure. The
// driver places its ladder once, ends the equilibration and the production by itself, and finds the area of the exact
// isotherm.
TEST(WHAM_SWAP_MODEL, finds_the_bet_area_of_a_microporous_isotherm_with_the_ladder_it_places)
{
  const auto model = makeModel(100, [](double occupancy) { return twoSites(occupancy, 0.6, 9.0, 1.5); });
  const Outcome outcome = runModel(model, {.replicas = 24, .seed = 1});

  ASSERT_GT(outcome.exact, 0.0);
  EXPECT_TRUE(outcome.converged);
  EXPECT_LE(outcome.error, 0.01 * outcome.area);
  // (the quoted error is a 95 % interval)
  EXPECT_NEAR(outcome.area, outcome.exact, 2.0 * outcome.error);
  EXPECT_EQ(std::ranges::count_if(outcome.refinements, [](const auto& move) { return move.contains("betPlacement"); }),
            1);
  EXPECT_GE(rungsNear(outcome.pressures, outcome.monolayerPressure), 7);
  // it does not wait for the loadings of the ladder that it replaces
  EXPECT_LE(outcome.refinements.back().at("cycle").template get<std::size_t>(), 15000uz);
}

// The pores fill above the BET region, at x = 0.22 as in COF-5, and n(1 - x)^2 is larger after that step than at the
// monolayer point, x = 0.13. With the ladder placed for the larger maximum, two runs with a target of 1 % needed
// 240,000 and more than 300,000 cycles, and 100,000 and 60,000 with the ladder placed for the monolayer point.
TEST(WHAM_SWAP_MODEL, finds_the_bet_area_below_a_step_with_a_higher_maximum_after_it)
{
  const auto model = makeModel(130,
                               [](double occupancy)
                               {
                                 double low = 0.0, high = 0.22;
                                 while (high - low > 1e-12)
                                 {
                                   const double x = 0.5 * (low + high);
                                   const double loading = 50.0 * 50.0 * x / ((1.0 - x) * (1.0 + 49.0 * x));
                                   (loading < 130.0 * occupancy ? low : high) = x;
                                 }
                                 return std::log(high);
                               });
  const Outcome outcome = runModel(model, {.replicas = 24, .seed = 1, .target = 0.02});

  ASSERT_NEAR(outcome.monolayerPressure / saturationPressure, 0.13, 0.01);
  EXPECT_TRUE(outcome.converged);
  EXPECT_NEAR(outcome.area, outcome.exact, 2.0 * outcome.error);
  // (the ladder placed for the larger maximum has two here)
  EXPECT_GE(std::ranges::count_if(outcome.pressures, [](double p)
                                  { return p > 0.08 * saturationPressure && p < 0.20 * saturationPressure; }),
            10);
}

// The same driver where the highest pressures go on to a second packing long after the ladder was placed: the placement
// survives the gap that this opens, and the area is that of the two packings together.
TEST(WHAM_SWAP_MODEL, keeps_the_placed_ladder_when_a_slow_packing_opens_a_gap_in_it)
{
  const auto model = makeModel(160, [](double occupancy) { return logit(occupancy) - 5.0; }, 1.0e-5);
  const Outcome outcome = runModel(model, {.replicas = 24, .seed = 1});

  ASSERT_GT(outcome.exact, 0.0);
  EXPECT_TRUE(outcome.converged);
  EXPECT_NEAR(outcome.area, outcome.exact, 2.0 * outcome.error);
  const auto placed =
      std::ranges::find_if(outcome.refinements, [](const auto& move) { return move.contains("betPlacement"); });
  ASSERT_NE(placed, outcome.refinements.end());
  EXPECT_GE(std::distance(placed, outcome.refinements.end()), 2) << "no gap: the model does not test the repair";
  EXPECT_TRUE(
      std::all_of(placed, outcome.refinements.end(), [](const auto& move) { return move.contains("betPlacement"); }));
  EXPECT_GE(rungsNear(outcome.pressures, outcome.monolayerPressure), 7);
}

// Attraction between the molecules turns the isotherm into a step at a tenth of the saturation pressure, as in
// IRMOF-10, and there is no valid BET window. The ladder goes to that step, and few replicas are left where there is
// less than one molecule in the box. The errors there do not keep a run going that has long shown that the window is
// missing: with a limit on them this one went on to its last cycle, 300,000.
TEST(WHAM_SWAP_MODEL, stops_when_the_isotherm_has_no_bet_window_within_its_error)
{
  const auto model = makeModel(
      100, [](double occupancy) { return logit(occupancy) - 3.6 * (occupancy - 0.5) + std::log(0.1); });
  const Outcome outcome = runModel(model, {.replicas = 24, .seed = 1, .lowestPressure = 1e-5});

  ASSERT_EQ(outcome.monolayerPressure, 0.0) << "the model has a window";
  EXPECT_FALSE(outcome.converged);
  EXPECT_EQ(outcome.termination, "NoValidBETWindow");
  EXPECT_LE(outcome.production, 50000uz);
}

// Windows that meet the criteria are no reason to go on when none of them has the monolayer point, as in IRMOF-16. The
// run ended with "NoValidBETWindow" then, next to a BET status "NoMonolayerPoint", and with a warning, although that
// there is no BET area is its result.
TEST(WHAM_SWAP_MODEL, reports_an_isotherm_without_a_monolayer_point_as_a_result)
{
  const auto model =
      makeModel(130, [](double occupancy) { return filledBeforeTheMonolayer(130.0 * occupancy); });
  const Outcome outcome = runModel(model, {.replicas = 24, .seed = 1});

  ASSERT_EQ(outcome.exactStatus, "NoMonolayerPoint");
  EXPECT_FALSE(outcome.converged);
  EXPECT_EQ(outcome.termination, "NoMonolayerPoint");
  // (it ends by itself: eight seeds took 50,000 to 120,000 cycles until this held within the error)
  EXPECT_LT(outcome.production, 300000uz);
  EXPECT_TRUE(outcome.report.contains("the isotherm has no BET area (NoMonolayerPoint)"));
  EXPECT_FALSE(outcome.report.contains("NoValidBETWindow"));
  EXPECT_FALSE(outcome.report.contains("WARNING: WHAM"));
}
