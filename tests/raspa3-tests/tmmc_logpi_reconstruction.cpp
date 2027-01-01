#include <gtest/gtest.h>

import std;

import double3;
import parallel_tmmc;

// ln Pi from a pooled collection matrix: the detailed-balance recursion over the longest run of links that were
// accepted in both directions. Nothing stands in for a link the matrix does not support.

namespace
{

constexpr double logZero = -1e300;
constexpr double logZeroThreshold = -1e299;

bool sampled(double value) { return value > logZeroThreshold; }

// A row with the given accepted-up and accepted-down probability sums out of 'attempts' attempts each way.
double3 row(double down, double up, double attempts = 10.0) { return double3(down, 2.0 * attempts - down - up, up); }

// The collection-matrix increment of the link i -> i+1.
double linkIncrement(const std::vector<double3>& matrix, std::size_t i)
{
  const double forwardTotal = matrix[i].x + matrix[i].y + matrix[i].z;
  const double reverseTotal = matrix[i + 1].x + matrix[i + 1].y + matrix[i + 1].z;
  return std::log(matrix[i].z) - std::log(forwardTotal) - std::log(matrix[i + 1].x) + std::log(reverseTotal);
}

}  // namespace

TEST(TMMC_LOGPI_RECONSTRUCTION, the_chain_is_the_detailed_balance_recursion)
{
  const std::vector<double3> matrix = {row(0.0, 4.0), row(1.0, 3.0), row(2.0, 2.0), row(3.0, 1.0), row(4.0, 0.0)};
  const std::vector<double> logPi =
      tmmcReconstructLogPi(matrix, 5, 1, logZero, logZeroThreshold);

  ASSERT_EQ(logPi.size(), 5uz);
  EXPECT_DOUBLE_EQ(logPi[0], 0.0);
  for (std::size_t i = 0; i + 1 < 5; ++i)
  {
    EXPECT_NEAR(logPi[i + 1] - logPi[i], linkIncrement(matrix, i), 1e-12) << "link " << i;
  }
}

TEST(TMMC_LOGPI_RECONSTRUCTION, an_unsupported_link_truncates_the_chain)
{
  // no accepted deletion out of N = 3: the link 2 -> 3 has no reverse rate, and nothing ties the gauge across it
  const std::vector<double3> matrix = {row(0.0, 4.0), row(1.0, 3.0), row(2.0, 2.0), row(0.0, 1.0), row(4.0, 0.0)};
  const std::vector<double> logPi =
      tmmcReconstructLogPi(matrix, 5, 1, logZero, logZeroThreshold);

  EXPECT_TRUE(sampled(logPi[0]));
  EXPECT_TRUE(sampled(logPi[1]));
  EXPECT_TRUE(sampled(logPi[2]));
  EXPECT_FALSE(sampled(logPi[3]));
  EXPECT_FALSE(sampled(logPi[4]));
}

// The chain is the longest run of supported links, wherever it starts. The recursion started at the lowest
// visited macrostate and stopped at the first unsupported link: a lowest state that was visited without a
// transition back into it left every macrostate above it without an estimate.
TEST(TMMC_LOGPI_RECONSTRUCTION, an_unsupported_link_at_the_lowest_visited_state_does_not_discard_the_chain_above)
{
  // N = 1 was visited, and left upward, but no deletion out of N = 2 was accepted: the link 1 -> 2 is unsupported
  const std::vector<double3> matrix = {double3(0.0, 0.0, 0.0), row(0.0, 3.0), row(0.0, 2.5),
                                       row(2.0, 2.0),          row(3.0, 1.0), row(4.0, 0.0)};
  const std::vector<double> logPi =
      tmmcReconstructLogPi(matrix, 6, 1, logZero, logZeroThreshold);

  ASSERT_EQ(logPi.size(), 6uz);
  EXPECT_FALSE(sampled(logPi[0]));
  EXPECT_FALSE(sampled(logPi[1]));
  EXPECT_DOUBLE_EQ(logPi[2], 0.0);
  for (std::size_t i = 2; i + 1 < 6; ++i)
  {
    EXPECT_NEAR(logPi[i + 1] - logPi[i], linkIncrement(matrix, i), 1e-12) << "link " << i;
  }

  // without any supported link the lowest visited macrostate is all there is
  const std::vector<double3> single = {double3(0.0, 0.0, 0.0), row(0.0, 0.0), double3(0.0, 0.0, 0.0)};
  const std::vector<double> logPiSingle =
      tmmcReconstructLogPi(single, 3, 1, logZero, logZeroThreshold);
  EXPECT_FALSE(sampled(logPiSingle[0]));
  EXPECT_DOUBLE_EQ(logPiSingle[1], 0.0);
  EXPECT_FALSE(sampled(logPiSingle[2]));
}

// The strongly binding adsorbent: not one deletion accepted out of N = 1 or N = 2. The two links are reported as
// missing, not filled in from another estimator, and the chain above them stands.
TEST(TMMC_LOGPI_RECONSTRUCTION, unsupported_low_N_links_are_left_out_and_the_chain_above_is_kept)
{
  const std::vector<double3> matrix = {row(0.0, 4.0), row(0.0, 3.0), row(0.0, 2.5), row(2.0, 2.0),
                                       row(3.0, 1.0), row(3.5, 0.5), row(4.0, 0.0)};
  const std::vector<double> logPi = tmmcReconstructLogPi(matrix, 7, 1, logZero, logZeroThreshold);

  ASSERT_EQ(logPi.size(), 7uz);
  EXPECT_FALSE(sampled(logPi[0]));
  EXPECT_FALSE(sampled(logPi[1]));
  EXPECT_DOUBLE_EQ(logPi[2], 0.0);
  for (std::size_t i = 2; i + 1 < 7; ++i)
  {
    EXPECT_NEAR(logPi[i + 1] - logPi[i], linkIncrement(matrix, i), 1e-12) << "link " << i;
  }
}

TEST(TMMC_LOGPI_RECONSTRUCTION, an_N_lambda_chain_sums_its_lambda_links_and_a_starved_hop_cuts_it)
{
  // two λ bins per macrostate, three macrostates; the hop (1, 1) -> (2, 0) was never accepted downward
  const std::vector<double3> matrix = {row(0.0, 4.0), row(1.0, 3.0), row(1.5, 2.5),
                                       row(2.0, 2.0), row(0.0, 1.5), row(3.0, 0.0)};
  const std::vector<double> logPi = tmmcReconstructLogPi(matrix, 3, 2, logZero, logZeroThreshold);
  ASSERT_EQ(logPi.size(), 3uz);
  EXPECT_NEAR(logPi[1] - logPi[0], linkIncrement(matrix, 0) + linkIncrement(matrix, 1), 1e-12);
  EXPECT_FALSE(sampled(logPi[2]));
}

TEST(TMMC_LOGPI_RECONSTRUCTION, nothing_sampled_leaves_every_state_at_the_sentinel)
{
  const std::vector<double3> matrix(4, double3(0.0, 0.0, 0.0));
  const std::vector<double> logPi =
      tmmcReconstructLogPi(matrix, 4, 1, logZero, logZeroThreshold);
  for (double value : logPi) EXPECT_FALSE(sampled(value));
}

// Of several runs of one length the one with the most moves out of its integer states is taken: a single visit
// of N = 0 on the way into a basin that was then sampled for the whole run won from that basin (the first run
// was taken), and the loading was reported as zero.
TEST(TMMC_LOGPI_RECONSTRUCTION, equal_runs_are_decided_by_their_visits)
{
  // no supported link at all: one move out of N = 0, a thousand out of N = 3
  std::vector<double3> matrix(5, double3(0.0, 0.0, 0.0));
  matrix[0] = double3(0.0, 0.0, 1.0);
  matrix[3] = double3(0.0, 1000.0, 0.0);
  const std::vector<double> single =
      tmmcReconstructLogPi(matrix, 5, 1, logZero, logZeroThreshold);
  EXPECT_FALSE(sampled(single[0]));
  EXPECT_DOUBLE_EQ(single[3], 0.0);

  // two runs of one link each, 0-1 with few moves and 3-4 with many
  std::vector<double3> runs = {row(0.0, 1.0, 1.0), row(1.0, 0.0, 1.0), double3(0.0, 0.0, 0.0), row(0.0, 5.0, 500.0),
                               row(5.0, 0.0, 500.0)};
  const std::vector<double> logPi =
      tmmcReconstructLogPi(runs, 5, 1, logZero, logZeroThreshold);
  EXPECT_FALSE(sampled(logPi[0]));
  EXPECT_FALSE(sampled(logPi[1]));
  EXPECT_DOUBLE_EQ(logPi[3], 0.0);
  EXPECT_NEAR(logPi[4], linkIncrement(runs, 3), 1e-12);
}

// On an (N, lambda) chain a macrostate is its integer state (N, 0): with only fractional states (N, k > 0)
// visited and no supported step, no loading is reported at that N (it was, at a count that was never sampled).
TEST(TMMC_LOGPI_RECONSTRUCTION, a_macrostate_without_its_integer_state_is_not_reported)
{
  // nLambda = 2: chain states (0,0) (0,1) (1,0) (1,1) (2,0); only (0,1) and (1,0) have moves, without a link
  std::vector<double3> matrix(5, double3(0.0, 0.0, 0.0));
  matrix[1] = double3(0.0, 50.0, 0.0);
  matrix[2] = double3(0.0, 3.0, 0.0);
  const std::vector<double> logPi =
      tmmcReconstructLogPi(matrix, 3, 2, logZero, logZeroThreshold);
  EXPECT_FALSE(sampled(logPi[0]));
  EXPECT_DOUBLE_EQ(logPi[1], 0.0);
  EXPECT_FALSE(sampled(logPi[2]));
}

TEST(TMMC_CEILING, geometric_tail_requires_two_supported_estimates)
{
  const std::vector<double> slope(12, -std::log(10.0));
  const auto estimate = tmmcEstimateCeiling(250, 251, 300, slope, slope);
  ASSERT_TRUE(estimate);
  EXPECT_EQ(estimate->proposal, 255uz);
  EXPECT_NEAR(estimate->boundaryProbability, 9.0e-13, 1.e-20);
  EXPECT_NEAR(estimate->mean, 250.0 + 1.0 / 9.0, 1.e-10);
  EXPECT_LT(estimate->tailEstimate, 1.e-5);
  EXPECT_EQ(tmmcEstimateCeiling(250, 258, 300, slope, slope)->proposal, 258uz);

  auto other = slope;
  other.back() = 0.1; // possible second peak
  EXPECT_EQ(tmmcEstimateCeiling(250, 251, 300, slope, other)->proposal, 262uz);
  other[7] = logZero;
  EXPECT_FALSE(tmmcEstimateCeiling(250, 251, 300, slope, other));
  other[7] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_FALSE(tmmcEstimateCeiling(250, 251, 300, slope, other));
  EXPECT_FALSE(tmmcEstimateCeiling(250, 251, 300, slope, {}));
}

TEST(TMMC_CEILING, significant_boundary_grows_only_with_agreement_and_within_packing)
{
  const std::vector<double> flat(12, 0.0), falling(12, -2.0);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, flat, flat)->proposal, 16uz);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 14, flat, flat)->proposal, 14uz);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 12, flat, flat)->proposal, 12uz);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, flat, falling)->proposal, 12uz);
}

// The range grows when an extension would change the mean loading by more than 1e-4 of it, and by as few loadings as
// leave less than that to the next extension. Where each loading is ten times less probable than the one before, an
// edge of 6e-3 misses 2.5e-4 of the loading and one more loading is enough. Four at once is right for a tail that
// hardly declines. The flatter of the last two steps counts: a single step that came out too steep must not leave the
// range too short.
TEST(TMMC_CEILING, a_declining_tail_tells_how_many_loadings_to_add)
{
  std::vector<double> slopes(12, 1.0);
  slopes[10] = slopes[11] = -std::log(10.0);
  auto estimate = tmmcEstimateCeiling(0, 0, 30, slopes, slopes);
  ASSERT_TRUE(estimate);
  EXPECT_EQ(estimate->contractionStop, "growth");
  EXPECT_NEAR(estimate->boundaryProbability, 5.9e-3, 1.e-4);
  EXPECT_NEAR(estimate->missingLoading, 2.47e-4, 1.e-6);
  EXPECT_EQ(estimate->proposal, 13uz);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 12, slopes, slopes)->proposal, 12uz);
  // (a stricter precision of the loading asks for one more)
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, slopes, slopes, 1.e-5)->proposal, 14uz);

  // An edge that is ten times less probable misses too little of the loading with the same tail: the range stays.
  slopes[11] = -std::log(100.0);
  estimate = tmmcEstimateCeiling(0, 0, 30, slopes, slopes);
  EXPECT_NEAR(estimate->boundaryProbability, 5.9e-4, 1.e-5);
  EXPECT_NEAR(estimate->missingLoading, 2.5e-5, 1.e-6);
  EXPECT_NE(estimate->contractionStop, "growth");
  EXPECT_EQ(estimate->proposal, 12uz);

  slopes[10] = -0.5;
  estimate = tmmcEstimateCeiling(0, 0, 30, slopes, slopes);
  EXPECT_NEAR(estimate->boundaryProbability, 2.8e-3, 1.e-4);
  EXPECT_NEAR(estimate->missingLoading, 1.5e-3, 1.e-4);
  EXPECT_EQ(estimate->proposal, 16uz);
  // (the two lanes can differ: the flattest step of either counts)
  auto other = slopes;
  other[10] = -std::log(10.0);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, other, slopes)->proposal, 16uz);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, other, other)->proposal, 12uz);

  // Three loadings where each is 4.5 times less probable than the one before.
  slopes[10] = slopes[11] = -1.5;
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 30, slopes, slopes)->proposal, 15uz);
}

// An extension that may be longer than four loadings adds what the tail needs, and no more. For a Gaussian with a mean
// of 170 and a variance of 30, a range up to 187 molecules misses less than 1e-4 of the loading.
TEST(TMMC_CEILING, a_long_extension_ends_where_a_gaussian_tail_does)
{
  auto gaussian = [](std::size_t upper)
  {
    std::vector<double> slopes;
    for (std::size_t n = 140; n < upper; ++n) slopes.push_back((169.5 - static_cast<double>(n)) / 30.0);
    return slopes;
  };
  auto proposal = [&](std::size_t upper, std::size_t longest)
  {
    const auto slopes = gaussian(upper);
    return tmmcEstimateCeiling(140, 140, 300, slopes, slopes, 1.e-4, longest)->proposal;
  };
  // (below the mean nothing tells where the tail ends)
  EXPECT_EQ(proposal(162, 4), 166uz);
  EXPECT_EQ(proposal(162, 16), 178uz);
  EXPECT_EQ(proposal(178, 4), 182uz);
  // Just past the mean the extension goes too far rather than not far enough: the mean of the measured part lies below
  // that of the whole distribution, and its tail seems to steepen more slowly.
  for (const auto& [upper, highest] : {std::pair{174uz, 197uz}, std::pair{178uz, 193uz}, std::pair{182uz, 192uz}})
    for (const auto longest : {32uz, 64uz})
    {
      EXPECT_GE(proposal(upper, longest), 186uz) << upper;
      EXPECT_LE(proposal(upper, longest), highest) << upper;
    }
  // The tail of a full pore needs one loading, however long the extension may be.
  std::vector<double> full(12, 1.0);
  full[10] = full[11] = -std::log(10.0);
  EXPECT_EQ(tmmcEstimateCeiling(0, 0, 100, full, full, 1.e-4, 64)->proposal, 13uz);
}

// The loading on a multilayer spreads over dozens of molecules, here with a mean of 125 and a variance of 500, and a
// range needs 206 of them. The slope of its tail is as small as the error of a single step. From the last two steps
// alone the same range asked for 192 to 380 molecules, by the error of these steps.
TEST(TMMC_CEILING, the_end_of_a_wide_tail_does_not_follow_the_errors_of_its_last_steps)
{
  for (const auto upper : {160uz, 180uz, 190uz})
    for (const double error : {-0.2, -0.1, 0.0, 0.1, 0.2})
    {
      SCOPED_TRACE(std::format("{} molecules, error {}", upper, error));
      std::vector<double> slopes;
      for (std::size_t n = 0; n < upper; ++n) slopes.push_back((124.5 - static_cast<double>(n)) / 500.0);
      slopes[upper - 1uz] += error;
      slopes[upper - 2uz] += error;
      const auto estimate = tmmcEstimateCeiling(0, 0, 500, slopes, slopes, 1.e-4, 200);
      ASSERT_TRUE(estimate);
      EXPECT_GE(estimate->proposal, 206uz);
      EXPECT_LE(estimate->proposal, 230uz);
    }
}

// In optimized builds an infinity used as the initial running maximum
// could suppress every contraction on a steep but well-supported tail.
TEST(TMMC_CEILING, steep_nonuniform_tail_reaches_the_scout_floor)
{
  std::vector<double> a(33), b(33);
  for (std::size_t i = 0; i < a.size(); ++i)
  {
    a[i] = -3.6 - 0.1 * static_cast<double>(i);
    b[i] = -3.2 - 0.12 * static_cast<double>(i);
  }
  const auto estimate = tmmcEstimateCeiling(252, 268, 953, a, b);
  ASSERT_TRUE(estimate);
  EXPECT_EQ(estimate->proposal, 268uz);
  EXPECT_EQ(estimate->contractionStop, "floor");
  EXPECT_LT(estimate->boundaryProbability, 1.e-60);
}

TEST(TMMC_CEILING, tiny_wall_probability_alone_does_not_certify_the_next_lower_cut)
{
  std::vector<double> slopes(14, -2.0);
  auto check = [&](std::size_t floor, std::string_view reason)
  {
    const auto estimate = tmmcEstimateCeiling(258, floor, 300, slopes, slopes);
    ASSERT_TRUE(estimate);
    EXPECT_LT(estimate->boundaryProbability, 1.e-8);
    EXPECT_EQ(estimate->proposal, 272uz);
    EXPECT_EQ(estimate->contractionStop, reason);
  };
  check(272, "floor");
  slopes.back() = 0.1;
  check(261, "nonDecliningTail");
  slopes.back() = -1.e-8;
  check(261, "omittedMass");
  std::ranges::fill(slopes, -0.5);
  slopes.back() = -24.0;
  check(261, "edgeProbability");
}

// The windows of a joint grid are put together by WHAM, which was iterated on the probabilities themselves. The
// span of a window is limited when the grid is laid out; that of the grid is not, and here ln p falls by more
// than 1200 from one corner to the other, as it does for an adsorbate of a few hundred molecules. The states of
// low probability were zero after the normalization, the normalizer of a window that holds only such states with
// them, and the run ended with "Invalid window normalization" after all of its windows had been sampled.
TEST(TMMC_JOINT_WHAM, a_grid_whose_distribution_spans_more_than_a_double_is_put_together)
{
  constexpr std::size_t extent = 60;
  constexpr std::size_t tilesPerAxis = 4, tileWidth = 18, tileStep = 14;
  const auto logTarget = [](std::size_t n0, std::size_t n1)
  {
    const double x = static_cast<double>(n0), y = static_cast<double>(n1);
    return -15.0 * x - 9.0 * y + 0.05 * x * y;
  };
  ASSERT_LT(logTarget(extent - 1, extent - 1), -1200.0);

  // Every window samples its states almost flat (the bias takes the target out, but for a ripple and a constant
  // of its own, as the bias of a window is known up to one), with a billion visits to each: the rounding of the
  // counts is all that is off.
  const auto offsetOf = [](std::size_t window) { return 37.0 * static_cast<double>(window) - 200.0; };
  std::vector<JointWhamLink> links;
  std::vector<std::size_t> visits(tilesPerAxis * tilesPerAxis, 0uz);
  for (std::size_t i = 0; i < tilesPerAxis; ++i)
    for (std::size_t j = 0; j < tilesPerAxis; ++j)
    {
      const std::size_t window = i * tilesPerAxis + j;
      for (std::size_t n0 = i * tileStep; n0 < i * tileStep + tileWidth; ++n0)
        for (std::size_t n1 = j * tileStep; n1 < j * tileStep + tileWidth; ++n1)
        {
          const double ripple = 0.3 * std::sin(0.7 * static_cast<double>(n0) + 1.3 * static_cast<double>(n1 + window));
          const std::size_t sampled = static_cast<std::size_t>(std::llround(1.0e9 * std::exp(ripple)));
          links.push_back({window, n0 * extent + n1, -logTarget(n0, n1) + ripple + offsetOf(window), sampled});
          visits[window] += sampled;
        }
    }

  const JointWhamSolution solution = solveJointWham(links, visits.size(), extent * extent);
  ASSERT_TRUE(solution.converged);
  EXPECT_LE(solution.maxLogChange, 1.0e-10);
  ASSERT_EQ(solution.logProbability.size(), extent * extent);
  ASSERT_EQ(solution.logNormalizers.size(), visits.size());
  // The constants of the windows are 555 apart, and an iteration that starts from normalizers of one moves each
  // of them by less than one per step: the normalizers are chained through the shared states first.
  EXPECT_LT(solution.iterations, 200uz);

  // ln p against the target, both from the empty state, over the whole grid; and the normalization, which the
  // few states next to the empty one hold all of
  double total = 0.0;
  for (std::size_t n0 = 0; n0 < extent; ++n0)
    for (std::size_t n1 = 0; n1 < extent; ++n1)
    {
      const double value = solution.logProbability[n0 * extent + n1];
      EXPECT_NEAR(value - solution.logProbability[0], logTarget(n0, n1), 1.0e-6) << n0 << " " << n1;
      total += std::exp(value);
    }
  EXPECT_NEAR(total, 1.0, 1.0e-12);

  // ln Z_i = ln sum_s p(s) w_i(s), over a window the sum of exp(ripple + offset) and the normalization of p
  for (std::size_t window = 0; window < visits.size(); ++window)
  {
    EXPECT_NEAR(solution.logNormalizers[window] - offsetOf(window) - solution.logProbability[0],
                std::log(static_cast<double>(visits[window]) / 1.0e9), 1.0e-6)
        << window;
  }
}

TEST(TMMC_JOINT_WHAM, states_without_visits_are_left_out_and_what_can_not_be_solved_is_refused)
{
  // two windows over three states, the middle one shared; a fourth state that no one visited
  const std::vector<JointWhamLink> links{{0, 0, 0.0, 300}, {0, 1, 0.0, 300}, {0, 3, 5.0, 0}, {1, 1, 0.0, 200}, {1, 2, 0.0, 200}};
  const JointWhamSolution solution = solveJointWham(links, 2, 4);
  ASSERT_TRUE(solution.converged);
  EXPECT_EQ(solution.counts, (std::vector<std::size_t>{300, 500, 200, 0}));
  // p = c / sum_i n_i / Z_i with Z_0 = p_0 + p_1 and Z_1 = p_1 + p_2: both windows saw the shared state as often
  // as their own (300 : 300 and 200 : 200), so that p_0 : p_1 : p_2 = 1 : 1 : 1
  for (const std::size_t state : {0uz, 1uz, 2uz})
    EXPECT_NEAR(solution.logProbability[state], -std::log(3.0), 1.0e-9) << state;

  // a state that one window visited and the other, which holds it too, did not: the other still counts for it
  const std::vector<JointWhamLink> oneSided{{0, 0, 0.0, 400}, {0, 1, 0.0, 200}, {1, 0, 0.0, 0}, {1, 1, 0.0, 600}};
  const JointWhamSolution skewed = solveJointWham(oneSided, 2, 2);
  ASSERT_TRUE(skewed.converged);
  // both windows sample p itself here (weights of one over both states), so p is the pooled histogram
  EXPECT_NEAR(skewed.logProbability[0], std::log(400.0 / 1200.0), 1.0e-9);
  EXPECT_NEAR(skewed.logProbability[1], std::log(800.0 / 1200.0), 1.0e-9);

  std::vector<JointWhamLink> outside = links;
  outside.push_back({2, 0, 0.0, 1});
  EXPECT_THROW(solveJointWham(outside, 2, 4), std::invalid_argument);
  // a window that visited nothing has no normalizer
  EXPECT_THROW(solveJointWham(std::vector<JointWhamLink>{{0, 0, 0.0, 300}, {0, 1, 0.0, 500}}, 2, 2),
               std::runtime_error);
  // a weight that is not a number (made from its bits: the tests are compiled with -ffast-math as the kits are)
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  EXPECT_THROW(solveJointWham(std::vector<JointWhamLink>{{0, 0, infinite, 300}, {0, 1, 0.0, 500}}, 1, 2),
               std::runtime_error);
}
