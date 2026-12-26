#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import double3;
import transition_matrix;
import transition_matrix_nd;

TEST(TRANSITION_MATRIX, joint_production_preserves_bias_and_normalizes_only_visited_states)
{
  TransitionMatrixMultidimensional matrix({0, 0}, {1, 1}, {0, 1}, 4, 10, true);
  matrix.histogram = {2, 4, 8, 2};
  matrix.adjustBias(4);
  const auto bias = matrix.bias;
  EXPECT_NEAR(bias[0], -0.5 * std::log(2.0 / 16.0), 1e-12);
  EXPECT_NEAR(bias[2], -0.5 * std::log(8.0 / 16.0), 1e-12);

  matrix.startProduction();
  matrix.recomputeProductionLnPi();
  for (double value : matrix.lnpi) EXPECT_DOUBLE_EQ(std::exp(value), 0.0);
  matrix.updateHistogram({0, 0}, 0.0);
  matrix.updateHistogram({1, 0}, 0.0);
  matrix.adjustBias(8);
  matrix.recomputeProductionLnPi();
  EXPECT_EQ(matrix.numberOfComputes, 1uz);
  EXPECT_EQ(matrix.bias, bias);
  EXPECT_NEAR(std::exp(matrix.lnpi[0]), 1.0 / 3.0, 1e-12);
  EXPECT_DOUBLE_EQ(std::exp(matrix.lnpi[1]), 0.0);
  EXPECT_NEAR(std::exp(matrix.lnpi[2]), 2.0 / 3.0, 1e-12);
  EXPECT_DOUBLE_EQ(std::exp(matrix.lnpi[3]), 0.0);
}

TEST(TRANSITION_MATRIX, bounds_are_checked_before_indexing)
{
  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.useBias = true;
  matrix.useTMBias = true;
  matrix.rejectOutOfBound = true;
  matrix.minMacrostate = 2;
  matrix.maxMacrostate = 4;
  matrix.initialize();

  matrix.bias = {0.0, std::log(2.0), std::log(8.0)};

  EXPECT_DOUBLE_EQ(matrix.biasFactor(3, 2), 2.0);
  EXPECT_DOUBLE_EQ(matrix.biasFactor(1, 2), 0.0);
  EXPECT_DOUBLE_EQ(matrix.biasFactor(5, 4), 0.0);

  matrix.updateMatrix(double3(1.0, 0.0, 0.0), 1);
  matrix.updateMatrix(double3(0.0, 0.0, 1.0), 5);
  for (const double3& row : matrix.cmatrix)
  {
    EXPECT_DOUBLE_EQ(row.x, 0.0);
    EXPECT_DOUBLE_EQ(row.y, 0.0);
    EXPECT_DOUBLE_EQ(row.z, 0.0);
  }
}

TEST(TRANSITION_MATRIX, collection_probabilities_are_clamped_and_reset)
{
  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.rezeroAfterInitialization = true;
  matrix.minMacrostate = 0;
  matrix.maxMacrostate = 2;
  matrix.initialize();

  matrix.updateMatrix(double3(-1.0, 0.25, 2.0), 1);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].x, 0.0);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].y, 0.25);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[1].z, 1.0);

  matrix.updateHistogram(1);
  matrix.numberOfSteps = 7;
  matrix.clearCMatrix();

  EXPECT_EQ(matrix.numberOfSteps, 0);
  EXPECT_EQ(matrix.histogram, std::vector<std::size_t>({0, 0, 0}));
  for (const double3& row : matrix.cmatrix)
  {
    EXPECT_DOUBLE_EQ(row.x, 0.0);
    EXPECT_DOUBLE_EQ(row.y, 0.0);
    EXPECT_DOUBLE_EQ(row.z, 0.0);
  }
}

TEST(TRANSITION_MATRIX, rejects_an_inverted_macrostate_range)
{
  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.minMacrostate = 3;
  matrix.maxMacrostate = 2;

  EXPECT_THROW(matrix.initialize(), std::invalid_argument);
}

TEST(TRANSITION_MATRIX, lambda_chain_indexes_and_adjacent_bias)
{
  TransitionMatrix matrix;
  matrix.doTMMC = true;
  matrix.useBias = true;
  matrix.useTMBias = true;
  matrix.rejectOutOfBound = true;
  matrix.minMacrostate = 0;
  matrix.maxMacrostate = 2;
  matrix.numberOfLambdaBins = 3;
  matrix.initialize();

  // the chain runs from (0, 0) to (2, 0): both window bounds are integer states
  EXPECT_EQ(matrix.numberOfChainStates(), 7uz);
  EXPECT_EQ(matrix.chainIndex(1, 2), 5uz);
  EXPECT_EQ(matrix.chainIndex(2, 0), 6uz);
  EXPECT_EQ(matrix.chainIndex(2, 1), TransitionMatrix::outsideChain);
  EXPECT_EQ(matrix.lastLambdaBin(), 2uz);

  matrix.bias.assign(7, 0.0);
  matrix.bias[matrix.chainIndex(1, 0)] = std::log(4.0);
  EXPECT_DOUBLE_EQ(matrix.biasFactor(1, 0), 4.0);

  matrix.currentLambdaBin = 1;
  matrix.updateMatrix(double3(0.0, 0.25, 0.75), 1);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[matrix.chainIndex(1, 1)].z, 0.75);
  EXPECT_DOUBLE_EQ(matrix.cmatrix[matrix.chainIndex(1, 0)].z, 0.0);

  matrix.updateHistogram(1, 2);
  EXPECT_EQ(matrix.histogram[matrix.chainIndex(1, 2)], 1uz);
}

TEST(TRANSITION_MATRIX, lnpi_does_not_infer_a_ratio_from_a_one_sided_link)
{
  // (the statistics file is written with every rebuild, by default below the folder the tests are started from)
  const TemporaryDirectory workspace;
  TransitionMatrix matrix;
  matrix.statisticsFileName = (workspace.path() / "tmmc_statistics.txt").string();
  matrix.doTMMC = true;
  matrix.useBias = true;
  matrix.useTMBias = true;
  matrix.useWangLandau = false;
  matrix.minMacrostate = 0;
  matrix.maxMacrostate = 2;
  matrix.initialize();

  matrix.updateHistogram(0);
  matrix.updateHistogram(1);
  matrix.cmatrix[0] = double3(0.0, 0.5, 0.5);
  matrix.cmatrix[1] = double3(0.5, 0.5, 0.0);
  matrix.recomputeLnPiAndBias();
  EXPECT_NEAR(matrix.lnpi[1] - matrix.lnpi[0], 0.0, 1.0e-12);

  matrix.cmatrix[0] = double3(0.0, 1.0, 0.0);
  matrix.recomputeLnPiAndBias();

  EXPECT_NEAR(matrix.lnpi[1] - matrix.lnpi[0], 0.0, 1.0e-12);
}

// Clearing the collection matrix after initialization also clears the bias Wang-Landau built: its modification
// factor starts over with it (left annealed near zero, the cleared bias could not be rebuilt).
TEST(TRANSITION_MATRIX, clearing_the_bias_restarts_the_wang_landau_factor)
{
  TransitionMatrix tm{};
  tm.doTMMC = true;
  tm.rezeroAfterInitialization = true;
  tm.bias.assign(4, -3.0);
  tm.wangLandauHistogram.assign(4, 2.0);
  tm.wangLandauFactor = 1.0e-5;
  tm.clearCMatrix();
  EXPECT_DOUBLE_EQ(tm.wangLandauFactor, 1.0);
  for (double value : tm.bias) EXPECT_EQ(value, 0.0);
}
