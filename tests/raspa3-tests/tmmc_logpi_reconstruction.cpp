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
