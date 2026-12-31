#include <gtest/gtest.h>

#include <csignal>

import std;

import finite_value;
import graceful_shutdown;
import double3;
import randomnumbers;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import mc_moves_move_types;
import mc_moves_probabilities;
import simulation_schedule;
import monte_carlo_transition_matrix;
import transition_matrix;
import transition_matrix_nd;
import isotherm_bet;

namespace
{

// (through a volatile copy: the tests are compiled with -ffast-math, which takes such values not to occur)
double fromBits(std::uint64_t bits)
{
  volatile std::uint64_t stored = bits;
  return std::bit_cast<double>(std::uint64_t{stored});
}

bool strictlyIncreasing(const std::vector<double>& pressures)
{
  for (std::size_t i = 1; i < pressures.size(); ++i)
  {
    if (!(pressures[i] > pressures[i - 1])) return false;
  }
  return true;
}

double sipsCoverage(double pressure, double affinity, double exponent)
{
  const double x = std::pow(affinity * pressure, exponent);
  return x / (1.0 + x);
}

// The Fisher coordinate of a Langmuir or Sips isotherm, in which the ladder takes equal steps.
double sipsFisherCoordinate(double pressure, double affinity, double exponent)
{
  return std::asin(std::sqrt(sipsCoverage(pressure, affinity, exponent)));
}

ForceField makeForceField()
{
  return ForceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
}

// Two adsorbates in an empty box, with a joint window over the numbers of both.
System makeJointSystem()
{
  const ForceField forceField = makeForceField();
  MCMoveProbabilities moves;
  moves.setProbability(Move::Types::Translation, 1.0);
  moves.setProbability(Move::Types::Swap, 1.0);
  auto adsorbate = [&](const std::string& name)
  {
    return Component(forceField, name, 190.564, 4599200, 0.01142, {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)},
                     {}, {}, 5, 21, moves, std::nullopt, false);
  };
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.0e4, 1.0, {},
                {adsorbate("first"), adsorbate("second")}, {}, {1, 1}, 5);
  system.tmmc.doTMMC = true;
  system.tmmc.joint.emplace(std::vector<std::size_t>{0, 0}, std::vector<std::size_t>{3, 3},
                            std::vector<std::size_t>{0, 1}, 1, 1, true);
  return system;
}

enum class JointOption
{
  None,
  StepsPerCycle,
  CenterBias,
  TrackCrossings,
  AxisBias
};

constexpr int refusedWithoutFile = 42;

// What a run does at the end of a cycle after a termination signal, in a process of its own (the signal stays
// set, and the driver leaves through std::exit): the exit status is 'refusedWithoutFile' when the checkpoint was
// refused with an exception and no restart file was written, and that of the driver otherwise.
[[noreturn]] void checkpointAfterATerminationSignal(const std::filesystem::path& directory, JointOption option)
{
  std::filesystem::current_path(directory);
  std::vector<System> systems{makeJointSystem()};
  TransitionMatrixMultidimensional& matrix = *systems[0].tmmc.joint;
  if (option == JointOption::CenterBias) matrix.centerBias = true;
  if (option == JointOption::TrackCrossings) matrix.trackCrossings = true;
  if (option == JointOption::AxisBias)
  {
    matrix.learningRounds = 4;
    matrix.frozenRounds = 1;
  }
  RandomNumber random(79);
  // (no periodic restart file: the input reader allows the joint options with none only)
  SimulationSchedule schedule{20, 0, 0, 20, 1000, 0, 5000, 5000};
  MonteCarloTransitionMatrix driver(schedule, systems, random, 5);
  if (option == JointOption::StepsPerCycle) driver.jointTMMCStepsPerCycle = 7;

  GracefulShutdown::install();
  std::raise(SIGTERM);
  try
  {
    driver.checkpointIfDue(0uz);
  }
  catch (const std::exception& exception)
  {
    std::fputs(exception.what(), stderr);
    std::_Exit(std::filesystem::exists("restart_data.bin") ? 3 : refusedWithoutFile);
  }
  std::fputs("the checkpoint returned\n", stderr);
  std::_Exit(4);
}

// A directory below the working directory for the files of one test, removed with it.
struct ScratchDirectory
{
  std::filesystem::path path;
  explicit ScratchDirectory(const std::string& name) : path(std::filesystem::current_path() / name)
  {
    std::filesystem::remove_all(path);
    std::filesystem::create_directories(path);
  }
  ~ScratchDirectory()
  {
    std::error_code ignored;
    std::filesystem::remove_all(path, ignored);
  }
};

}  // namespace

// The Hill plot compares the slopes between the three lowest probes. Two probes at one pressure have no slope
// between them: it was taken all the same, a division by nought, and the slopes came out as infinities.
// Three probes at fewer than three pressures are reported as fewer than three probes are.
TEST(pre_isotherm_and_joint_tmmc_fixes, probes_at_fewer_than_three_pressures_have_no_hill_slopes)
{
  const double nSat = 23.0;
  const double henry = 600.0;
  const double low = langmuirPressureAtCoverage(0.1, henry / nSat);
  const double high = langmuirPressureAtCoverage(0.9, henry / nSat);
  const std::vector<std::vector<SimulatedIsothermPoint>> cases{
      {{low, 4.0}, {low, 9.0}, {low, 14.0}},    // one pressure
      {{low, 4.0}, {low, 9.0}, {high, 14.0}},   // the lower two at one pressure
      {{low, 4.0}, {high, 9.0}, {high, 14.0}},  // the upper two at one pressure
  };
  for (const std::vector<SimulatedIsothermPoint>& probes : cases)
  {
    const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 0.0, probes);
    EXPECT_TRUE(fit.hillPlotFlat);
    EXPECT_EQ(fit.hillExponentLow, 1.0);
    EXPECT_EQ(fit.hillExponentHigh, 1.0);
    EXPECT_NE(fit.model, NitrogenBETIsothermModel::Toth);
  }

  // three pressures: the slopes between neighbours, here those of a Sips isotherm with m = 0.7
  const double m = 0.7;
  std::vector<SimulatedIsothermPoint> probes;
  for (const double coverage : nitrogenBETLangmuirProbeCoverages)
  {
    const double pressure = langmuirPressureAtCoverage(coverage, henry / nSat);
    probes.push_back({pressure, nSat * sipsCoverage(pressure, henry / nSat, m)});
  }
  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 0.0, probes);
  EXPECT_TRUE(fit.hillPlotFlat);
  EXPECT_NEAR(fit.hillExponentLow, m, 1.0e-9);
  EXPECT_NEAR(fit.hillExponentHigh, m, 1.0e-9);
}

// No line goes through probes at one pressure. The determinant of the fit is then nought but for its rounding,
// which three probes left above the fixed bound: a slope was computed, one rounding remainder over another, and
// reported with an r^2 below nought.
TEST(pre_isotherm_and_joint_tmmc_fixes, probes_at_one_pressure_are_not_fitted_with_a_line)
{
  const double nSat = 23.0;
  const double henry = 600.0;
  for (const double pressure : {0.0273, 3.7e-3, 1.0, 1.0e5})
  {
    const std::vector<SimulatedIsothermPoint> probes{{pressure, 6.0}, {pressure, 9.0}, {pressure, 12.0}};
    const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 0.0, probes);
    EXPECT_EQ(fit.rSquared, 0.0) << "pressure " << pressure;
    EXPECT_FALSE(fit.langmuirRejected);
    EXPECT_EQ(fit.model, NitrogenBETIsothermModel::Langmuir);
    EXPECT_EQ(fit.exponent, 1.0);
    EXPECT_DOUBLE_EQ(fit.affinity, henry / nSat);
    EXPECT_DOUBLE_EQ(fit.saturationLoadingPerCell, nSat);
  }

  // pressures a part in ten thousand apart are far above the rounding: the line through them is fitted as before
  const double m = 0.7;
  const double affinity = henry / nSat;
  std::vector<SimulatedIsothermPoint> probes;
  for (const double factor : {1.0 - 1.0e-4, 1.0, 1.0 + 1.0e-4})
  {
    const double pressure = factor / affinity;
    probes.push_back({pressure, nSat * sipsCoverage(pressure, affinity, m)});
  }
  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(henry, nSat, 0.0, probes);
  EXPECT_EQ(fit.model, NitrogenBETIsothermModel::LangmuirFreundlich);
  // (the determinant of these three is 6e-8, known to a part in a million)
  EXPECT_NEAR(fit.exponent, m, 1.0e-4);
  EXPECT_NEAR(fit.rSquared, 1.0, 1.0e-6);
}

// The scan over n_sat starts above the given n_sat when a probe lies above it, and the fit at the given n_sat is
// there for a scan in which nothing could be fitted. A fit that failed on probes at one pressure kept the count of
// its points, was taken for the best of the scan, and the fit at the given n_sat was never made.
//
// Here the scan is at n_sat = 20.298 (a probe at 19.9), where the two probes at 1 Pa are the only ones in the
// window of 5 to 95 percent: no line. At the given n_sat = 20 the probe at 1.01 is in the window as well, and the
// line through it and the middle of the other two has a slope of 0.6, which rejects the Langmuir exponent.
TEST(pre_isotherm_and_joint_tmmc_fixes, a_scan_without_a_fitted_line_falls_back_on_the_given_saturation_loading)
{
  const double nSat = 20.0;
  const double m = 0.6;
  auto logit = [&](double loading) { return std::log(loading / (nSat - loading)); };
  // the pressure at which a line of slope m through the middle of the two probes at 1 Pa (a logit of nought)
  // passes through the lowest probe
  const double lowPressure = std::exp(logit(1.01) / m);
  const std::vector<SimulatedIsothermPoint> probes{{lowPressure, 1.01}, {1.0, 8.0}, {1.0, 12.0}, {100.0, 19.9}};

  const NitrogenBETPreIsothermFit fit = fitNitrogenBETPreIsotherm(600.0, nSat, 0.0, probes);
  EXPECT_EQ(fit.model, NitrogenBETIsothermModel::LangmuirFreundlich);
  EXPECT_TRUE(fit.langmuirRejected);
  EXPECT_NEAR(fit.exponent, m, 1.0e-9);
  EXPECT_DOUBLE_EQ(fit.saturationLoadingPerCell, nSat);
  // the affinity of the line: a logit of nought at 1 Pa
  EXPECT_NEAR(fit.affinity, 1.0, 1.0e-9);
  EXPECT_GT(fit.rSquared, 0.9);
  EXPECT_LT(fit.langmuirRSquared, fit.rSquared);
  // (the two probes at one pressure leave the Hill plot without its upper slope)
  EXPECT_TRUE(fit.hillPlotFlat);
}

// The ladder takes equal steps of the Fisher coordinate within an interval of its skeleton, by the inverse of the
// isotherm. A coverage below 1e-15 is inverted as 1e-15: for this isotherm (a coverage of 1.5e-12 at the top) that
// is 8696 Pa, above the upper end of three of the intervals that get extra rungs. Those rungs were each moved to
// the double below that end: two pairs of equal pressures, and three more pairs one double apart.
TEST(pre_isotherm_and_joint_tmmc_fixes, a_ladder_is_strictly_increasing_where_the_coverage_cannot_be_inverted)
{
  NitrogenBETPreIsothermFit fit;
  fit.model = NitrogenBETIsothermModel::LangmuirFreundlich;
  fit.saturationLoadingPerCell = 23.0;
  fit.affinity = 1.15e-9;
  fit.exponent = 3.0;
  const double lo = 1.0e-4;
  const double hi = 1.0e5;

  const std::vector<double> placed = placePressuresByPreIsothermFisher(lo, hi, 16uz, fit);
  ASSERT_EQ(placed.size(), 16uz);
  EXPECT_EQ(placed.front(), lo);
  EXPECT_EQ(placed.back(), hi);
  EXPECT_TRUE(strictlyIncreasing(placed));

  // the skeleton: eight equal steps of the logarithm
  const std::array<std::size_t, 9> skeleton{0, 1, 2, 3, 4, 6, 9, 12, 15};
  for (std::size_t i = 0; i < skeleton.size(); ++i)
  {
    const double expected = lo * std::pow(hi / lo, static_cast<double>(i) / 8.0);
    EXPECT_NEAR(placed[skeleton[i]] / expected, 1.0, 1.0e-12) << "skeleton rung " << i;
  }
  // the intervals without an inverse are divided as those without a rise of the coordinate: in the logarithm
  auto logFraction = [&](std::size_t rung, std::size_t from, std::size_t to)
  { return std::log(placed[rung] / placed[from]) / std::log(placed[to] / placed[from]); };
  EXPECT_NEAR(logFraction(5, 4, 6), 1.0 / 2.0, 1.0e-12);
  EXPECT_NEAR(logFraction(7, 6, 9), 1.0 / 3.0, 1.0e-12);
  EXPECT_NEAR(logFraction(8, 6, 9), 2.0 / 3.0, 1.0e-12);
  EXPECT_NEAR(logFraction(10, 9, 12), 1.0 / 3.0, 1.0e-12);
  EXPECT_NEAR(logFraction(11, 9, 12), 2.0 / 3.0, 1.0e-12);
  // the top interval, which can be inverted, keeps its equal steps of the Fisher coordinate
  auto coordinate = [&](std::size_t rung) { return sipsFisherCoordinate(placed[rung], fit.affinity, fit.exponent); };
  const double rise = coordinate(15) - coordinate(12);
  EXPECT_NEAR((coordinate(13) - coordinate(12)) / rise, 1.0 / 3.0, 1.0e-9);
  EXPECT_NEAR((coordinate(14) - coordinate(12)) / rise, 2.0 / 3.0, 1.0e-9);
}

// A ladder that the inverse places in order is the ladder of before: every extra rung at an equal step of the
// Fisher coordinate between the two rungs of the skeleton around it.
TEST(pre_isotherm_and_joint_tmmc_fixes, an_ordered_ladder_keeps_its_equal_steps_of_the_fisher_coordinate)
{
  const double affinity = 600.0 / 23.0;
  const double lo = 1.0e-4;
  const double hi = 1.0e5;
  const std::vector<double> placed = placePressuresByLangmuirEqualOccupancy(lo, hi, 16uz, 600.0, 23.0);
  ASSERT_EQ(placed.size(), 16uz);
  ASSERT_TRUE(strictlyIncreasing(placed));

  // the rungs of the skeleton among the sixteen
  std::vector<std::size_t> skeleton;
  for (std::size_t i = 0; i <= 8uz; ++i)
  {
    const double expected = lo * std::pow(hi / lo, static_cast<double>(i) / 8.0);
    const auto found =
        std::ranges::find_if(placed, [&](double pressure) { return std::abs(pressure / expected - 1.0) < 1.0e-12; });
    ASSERT_NE(found, placed.end()) << "skeleton rung " << i;
    skeleton.push_back(static_cast<std::size_t>(found - placed.begin()));
  }
  std::size_t extras = 0;
  for (std::size_t i = 0; i + 1 < skeleton.size(); ++i)
  {
    const std::size_t from = skeleton[i];
    const std::size_t to = skeleton[i + 1];
    const std::size_t k = to - from - 1uz;
    ASSERT_LE(k, nitrogenBETMaxGradientExtrasPerInterval);
    const double start = sipsFisherCoordinate(placed[from], affinity, 1.0);
    const double rise = sipsFisherCoordinate(placed[to], affinity, 1.0) - start;
    for (std::size_t j = 1; j <= k; ++j)
    {
      const double step = (sipsFisherCoordinate(placed[from + j], affinity, 1.0) - start) / rise;
      EXPECT_NEAR(step, static_cast<double>(j) / static_cast<double>(k + 1uz), 1.0e-9) << "rung " << from + j;
      ++extras;
    }
  }
  EXPECT_EQ(extras, 7uz);
}

// The same over isotherms of the three models from far below the first molecule to far beyond saturation: the
// rungs increase strictly, and no two neighbours are farther apart than the skeleton allows.
TEST(pre_isotherm_and_joint_tmmc_fixes, the_ladders_of_a_grid_of_isotherms_are_strictly_increasing)
{
  const double lo = 1.0e-4;
  const double hi = 1.0e5;
  for (const NitrogenBETIsothermModel model :
       {NitrogenBETIsothermModel::Langmuir, NitrogenBETIsothermModel::LangmuirFreundlich,
        NitrogenBETIsothermModel::Toth})
  {
    for (int decade = -14; decade <= 14; ++decade)
    {
      for (const double exponent : {0.2, 0.5, 1.0, 1.5, 2.0, 3.0})
      {
        if (model == NitrogenBETIsothermModel::Langmuir && exponent != 1.0) continue;
        if (model == NitrogenBETIsothermModel::Toth && exponent > 2.0) continue;
        for (const std::size_t rungs : {2uz, 3uz, 8uz, 16uz, 24uz})
        {
          NitrogenBETPreIsothermFit fit;
          fit.model = model;
          fit.saturationLoadingPerCell = 23.0;
          fit.affinity = std::pow(10.0, static_cast<double>(decade));
          fit.exponent = exponent;
          const std::vector<double> placed = placePressuresByPreIsothermFisher(lo, hi, rungs, fit);
          const std::string label = std::format("model {} affinity 1e{} exponent {} rungs {}",
                                                std::to_underlying(model), decade, exponent, rungs);
          ASSERT_EQ(placed.size(), rungs) << label;
          EXPECT_EQ(placed.front(), lo) << label;
          EXPECT_EQ(placed.back(), hi) << label;
          EXPECT_TRUE(strictlyIncreasing(placed)) << label;
          const double maxLogGap =
              nitrogenBETMaxLogSpacingMultiplier * std::log(hi / lo) / static_cast<double>(rungs - 1uz);
          for (std::size_t i = 1; i < placed.size(); ++i)
          {
            EXPECT_LE(std::log(placed[i] / placed[i - 1]), maxLogGap * (1.0 + 1.0e-9)) << label;
          }
        }
      }
    }
  }
}

// Between two rungs of the skeleton that are a few doubles apart, the rungs in between take the doubles next above
// the lower one: the steps of the logarithm fall on one another there by their rounding. (It takes an isotherm
// that fills within those few doubles to get there, here a Sips exponent of 1e16; anything less steep on such a
// range has no rise of the coverage, and its ladder is the plain logarithmic one.) A rung past the upper end was
// moved to the double below it whether or not another rung was there already.
TEST(pre_isotherm_and_joint_tmmc_fixes, a_ladder_on_a_few_doubles_takes_them_in_order)
{
  struct Case
  {
    double lowest;
    std::size_t doubles;
    std::size_t rungs;
  };
  for (const Case& c : {Case{0.001, 8, 5}, Case{37.0, 12, 9}, Case{37.0, 32, 16}, Case{0.001, 64, 16}})
  {
    double highest = c.lowest;
    for (std::size_t i = 0; i < c.doubles; ++i) highest = std::nextafter(highest, 2.0 * c.lowest);
    NitrogenBETPreIsothermFit fit;
    fit.model = NitrogenBETIsothermModel::LangmuirFreundlich;
    fit.saturationLoadingPerCell = 20.0;
    fit.exponent = 1.0e16;
    fit.affinity = 1.0 / (0.5 * (c.lowest + highest));

    const std::vector<double> placed = placePressuresByPreIsothermFisher(c.lowest, highest, c.rungs, fit);
    const std::string label = std::format("{} rungs on {} doubles above {}", c.rungs, c.doubles, c.lowest);
    ASSERT_EQ(placed.size(), c.rungs) << label;
    EXPECT_EQ(placed.front(), c.lowest) << label;
    EXPECT_EQ(placed.back(), highest) << label;
    EXPECT_TRUE(strictlyIncreasing(placed)) << label;
  }
}

// A record with an entry that is no number is dropped whatever its other entries are, as in the matrix of one
// particle number. An overflowed deletion or insertion next to a stay that is no number was recorded as an accepted
// proposal.
TEST(pre_isotherm_and_joint_tmmc_fixes, a_joint_record_with_an_entry_that_is_no_number_is_dropped)
{
  const double notANumber = fromBits(0x7FF8000000000000ull);
  const double infinity = fromBits(0x7FF0000000000000ull);

  TransitionMatrixMultidimensional matrix({0, 0}, {3, 3}, {0, 1}, 1, 1, true);
  const std::size_t row = matrix.collectionRow({1, 2});
  matrix.updateMatrix(double3(infinity, notANumber, 0.0), row, 0);
  matrix.updateMatrix(double3(1.0e301, notANumber, 0.0), row, 0);
  matrix.updateMatrix(double3(0.0, notANumber, infinity), row, 1);
  matrix.updateMatrix(double3(notANumber, 0.0, infinity), row, 1);
  matrix.updateMatrix(double3(infinity, 0.0, notANumber), row, 0);
  EXPECT_EQ(matrix.numberOfUpdates, 0uz);
  EXPECT_TRUE(std::ranges::all_of(matrix.cmatrix, [](double entry) { return entry == 0.0; }));

  // an acceptance that overflowed, without an entry that is no number, is an accepted proposal as before
  matrix.updateMatrix(double3(infinity, 0.0, 0.0), row, 0);
  matrix.updateMatrix(double3(0.0, 0.0, 1.0e301), row, 1);
  EXPECT_EQ(matrix.numberOfUpdates, 2uz);
  EXPECT_EQ(matrix.cmatrix[5 * row], 0.0);
  EXPECT_EQ(matrix.cmatrix[5 * row + 1], 1.0);
  EXPECT_EQ(matrix.cmatrix[5 * row + 4], 1.0);
}

// The bias factor of a joint matrix is held to exp(-500) .. exp(500), as that of one particle number: beyond what
// exp() takes it was an infinity, and below it zero, which is the sign of a move that is refused.
TEST(pre_isotherm_and_joint_tmmc_fixes, the_joint_bias_factor_is_neither_zero_nor_infinite)
{
  TransitionMatrixMultidimensional matrix({0, 0}, {3, 3}, {0, 1}, 1, 1, true);
  const std::vector<std::size_t> counts{1, 2};
  const std::size_t row = matrix.collectionRow(counts);
  const std::size_t inserted = row + matrix.strides[0];
  const std::size_t deleted = row - matrix.strides[0];

  // an ordinary difference is not touched
  matrix.bias[inserted] = std::log(3.0);
  EXPECT_DOUBLE_EQ(matrix.biasFactor(counts, 0, true), 3.0);
  matrix.bias[inserted] = 30.0;
  EXPECT_DOUBLE_EQ(matrix.biasFactor(counts, 0, true), std::exp(30.0));

  matrix.bias[inserted] = 2000.0;
  const double up = matrix.biasFactor(counts, 0, true);
  EXPECT_TRUE(isFiniteValue(up));
  EXPECT_DOUBLE_EQ(up, std::exp(500.0));

  matrix.bias[deleted] = -2000.0;
  const double down = matrix.biasFactor(counts, 0, false);
  EXPECT_GT(down, 0.0);
  EXPECT_DOUBLE_EQ(down, std::exp(-500.0));

  // a step out of the window is refused as before
  EXPECT_EQ(matrix.biasFactor({3, 2}, 0, true), 0.0);
  EXPECT_EQ(matrix.biasFactor({0, 2}, 0, false), 0.0);
}

// A termination signal ends a run with a binary restart file to resume from. The fixed number of steps of a cycle
// and the centred bias, the crossing diagnostics and the axis bias of a joint matrix are not in that file (the
// input reader allows them without a periodic restart file only): it was written all the same, and the run that
// resumed from it went on without them. Such a run now ends with an error that says so, and writes no file.
TEST(pre_isotherm_and_joint_tmmc_fixes_death, a_joint_run_with_options_outside_the_restart_file_is_not_checkpointed)
{
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const ScratchDirectory scratch("pre_isotherm_and_joint_tmmc_fixes_refused_checkpoint");
  for (const JointOption option :
       {JointOption::StepsPerCycle, JointOption::CenterBias, JointOption::TrackCrossings, JointOption::AxisBias})
  {
    EXPECT_EXIT(checkpointAfterATerminationSignal(scratch.path, option), ::testing::ExitedWithCode(refusedWithoutFile),
                "no binary restart file is written")
        << "option " << std::to_underlying(option);
    EXPECT_FALSE(std::filesystem::exists(scratch.path / "restart_data.bin"));
  }
}

// Without those options the joint run is checkpointed as before.
TEST(pre_isotherm_and_joint_tmmc_fixes_death, a_joint_run_without_such_options_is_checkpointed_at_a_termination_signal)
{
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const ScratchDirectory scratch("pre_isotherm_and_joint_tmmc_fixes_written_checkpoint");
  EXPECT_EXIT(checkpointAfterATerminationSignal(scratch.path, JointOption::None), ::testing::ExitedWithCode(0),
              "binary restart file written");
  EXPECT_TRUE(std::filesystem::exists(scratch.path / "restart_data.bin"));
}
