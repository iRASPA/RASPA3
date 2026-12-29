#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import finite_value;
import minimization_options;
import minimization_baker;

// The shift of the rational function sits g^2 / |e| below a negative eigenvalue when there is little gradient g
// along that mode: 1.5e-20 here, far below the last digit of the eigenvalue. Sought in the shift itself, with the
// offset held at 1e-12, the component along the unstable mode came out eight orders of magnitude too small against
// the stable one. The offset is now solved for on its own.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, the_baker_shift_is_resolved_below_the_last_digit_of_the_eigenvalue)
{
  MinimizationOptions options{};
  options.maximumStepLength = 1.0e30;
  options.convergenceFactor = 0.0;
  // (tolerances far below the gradient along the unstable mode: it is a gradient, not rounding)
  options.rmsGradientTolerance = 1.0e-12;
  options.maxGradientTolerance = 1.0e-12;
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {1.0e-10, 1.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(step.negativeModes, 1u);
  // delta + 1 - g_0^2 / delta - g_1^2 / (delta + 3) = 0 gives delta = 1.5e-20 and the step -g_i / (delta + d_i)
  EXPECT_NEAR(step.displacement[0], -1.0e-10 / 1.5e-20, 1.0e-6 * (1.0e-10 / 1.5e-20));
  EXPECT_NEAR(step.displacement[1], -1.0 / 3.0, 1.0e-9);
  EXPECT_NEAR(step.unclampedStepNorm, 1.0e-10 / 1.5e-20, 1.0e-6 * (1.0e-10 / 1.5e-20));
}

// A gradient whose square is beyond a double: the norm overflowed, and so did the sum of the secular equation.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, the_baker_step_of_an_extreme_gradient_is_finite)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {1.0, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {1.0e200, -1.0e200};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  EXPECT_TRUE(isFiniteValue(step.rmsGradient));
  EXPECT_NEAR(step.rmsGradient / 1.0e200, 1.0, 1.0e-12);
  EXPECT_TRUE(isFiniteValue(step.shift));
  ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1]));
  // the shift is minus the norm of the gradient, and the step a unit step against the gradient
  EXPECT_NEAR(step.displacement[0], -std::sqrt(0.5), 1.0e-9);
  EXPECT_NEAR(step.displacement[1], std::sqrt(0.5), 1.0e-9);
  EXPECT_NEAR(step.stepNorm, 1.0, 1.0e-9);
}

// The equation of the shift was solved as it stood, with the order of its multiplications and divisions keeping a
// gradient beyond 1e154 in range. The build is free to change that order (the square of the gradient before the
// division, the root of the product of the two ends of the bracket for their geometric mean), and the sum at the
// eigenvalue itself was out of range in any order. It is solved in units of its largest number.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, the_baker_shift_of_gradients_of_very_different_size_is_found)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  {
    // one gradient of the size of the eigenvalues and one far beyond the root of the largest double: the shift is
    // minus the norm of the gradient, and the step g_i / (shift - e_i)
    const std::array<double, 4> hessian = {1.0, 0.0, 0.0, 2.0};
    const std::array<double, 2> gradient = {1.0, 1.0e250};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_TRUE(isFiniteValue(step.shift));
    EXPECT_NEAR(step.shift / -1.0e250, 1.0, 1.0e-12);
    ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1]));
    EXPECT_NEAR(step.displacement[0] / -1.0e-250, 1.0, 1.0e-9);
    EXPECT_NEAR(step.displacement[1], -1.0, 1.0e-12);
    EXPECT_NEAR(step.stepNorm, 1.0, 1.0e-12);
  }
  {
    // an unstable mode without a gradient under a stable one with a gradient of 1e200: the sum at the eigenvalue
    // is the square of that gradient
    const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 1.0};
    const std::array<double, 2> gradient = {0.0, 1.0e200};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 1u);
    ASSERT_TRUE(isFiniteValue(step.shift));
    EXPECT_NEAR(step.shift / -1.0e200, 1.0, 1.0e-12);
    EXPECT_EQ(step.displacement[0], 0.0);
    EXPECT_NEAR(step.displacement[1], -1.0, 1.0e-12);
  }
  {
    // the bracket of the root spans the whole range of a double: a gradient of 1e-150 along the lowest mode
    // (a root from 1e-300 on) next to one of 1e150
    const std::array<double, 4> hessian = {1.0, 0.0, 0.0, 2.0};
    const std::array<double, 2> gradient = {1.0e-150, 1.0e150};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    EXPECT_NEAR(step.shift / -1.0e150, 1.0, 1.0e-12);
    EXPECT_NEAR(step.displacement[1], -1.0, 1.0e-12);
  }
}

// The length of the step was the root of the sum of its squares. Along an unstable mode with little gradient the
// step is |e| / g long before it is held to the maximum: beyond 1e154 its square is no number of a double, the
// length came out infinite, and the step was scaled down to nothing.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, a_baker_step_beyond_the_root_of_the_largest_double_is_held_to_the_maximum)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.25;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1.0e-200;
  options.maxGradientTolerance = 1.0e-200;
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 2.0};
  // 1e-150: a step of 1e150, whose square is a number still; 1e-158: one of 1e158, with a shift 1e-316 below the
  // eigenvalue, a number without a reciprocal
  for (const double along : {1.0e-150, 1.0e-158, -1.0e-158})
  {
    const std::array<double, 2> gradient = {along, 0.0};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 1u) << along;
    ASSERT_TRUE(isFiniteValue(step.unclampedStepNorm)) << along;
    EXPECT_GT(step.unclampedStepNorm, 0.5 / std::abs(along)) << along;
    EXPECT_NEAR(step.stepNorm, 0.25, 1.0e-12) << along;
    EXPECT_NEAR(step.displacement[0], along > 0.0 ? -0.25 : 0.25, 1.0e-12) << along;
    EXPECT_NEAR(step.displacement[1], 0.0, 1.0e-12) << along;
  }

  // a gradient so small that the shift is below the smallest number under the eigenvalue: no step, and none that
  // is not a number (the escape of the driver goes by the length of the step, which is nought)
  const std::array<double, 2> smallest = {1.0e-170, 0.0};
  const BakerStep none = computeBakerStep(hessian, smallest, options);
  ASSERT_EQ(none.negativeModes, 1u);
  EXPECT_FALSE(none.converged);
  EXPECT_EQ(none.unclampedStepNorm, 0.0);
  EXPECT_EQ(none.displacement[0], 0.0);
  EXPECT_EQ(none.displacement[1], 0.0);
}

// An unstable mode whose gradient is rounding takes no step: the rational function gives one of |e| / g along it,
// which held to the maximum step left nothing for the mode that has a gradient.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, an_unstable_mode_without_a_gradient_does_not_take_the_step)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.25;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {1.0e-13, 1.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(step.negativeModes, 1u);
  EXPECT_FALSE(step.converged);
  EXPECT_EQ(step.displacement[0], 0.0);
  // the shift is at the unstable eigenvalue or below it: delta + 1 - 1 / (delta + 3) = 0 has no root above nought
  EXPECT_NEAR(step.shift, -1.0, 1.0e-12);
  EXPECT_NEAR(step.displacement[1], -0.25, 1.0e-12);
  EXPECT_NEAR(step.unclampedStepNorm, 1.0 / 3.0, 1.0e-9);
}

// A stiff mode next to an unstable one: the shift is that of the unstable mode and its gradient, whatever the
// stiffness of the other. Solved in units of the largest eigenvalue, the gradient was 1e-170 and its square nought,
// and there was no step along the unstable mode.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, a_stiff_mode_does_not_take_the_step_of_an_unstable_one)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  for (const double stiff : {2.0, 1.0e20, 1.0e170, 1.0e300})
  {
    const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, stiff};
    const std::array<double, 2> gradient = {1.0, 0.0};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 1u) << stiff;
    // delta^2 + delta - 1 = 0: delta = 0.618034, the shift -1 - delta, and the step -g / delta
    EXPECT_NEAR(step.shift, -1.6180339887498949, 1.0e-9) << stiff;
    EXPECT_NEAR(step.displacement[0], -1.6180339887498949, 1.0e-9) << stiff;
    EXPECT_NEAR(step.displacement[1], 0.0, 1.0e-12) << stiff;
  }
  // A stiff unstable mode with a gradient of one: the offset is g^2 / |e| = 1e-170, an ordinary number, and the
  // step along the mode |e| / g long before it is held to the maximum. In units of the eigenvalue the square of
  // the gradient was nought, and there was no step.
  {
    const std::array<double, 4> stiffSaddle = {-1.0e170, 0.0, 0.0, 1.0};
    const std::array<double, 2> slope = {1.0, 0.0};
    const BakerStep step = computeBakerStep(stiffSaddle, slope, options);
    ASSERT_EQ(step.negativeModes, 1u);
    EXPECT_NEAR(step.unclampedStepNorm / 1.0e170, 1.0, 1.0e-9);
    EXPECT_NEAR(step.displacement[0], -10.0, 1.0e-9);
    EXPECT_NEAR(step.displacement[1], 0.0, 1.0e-12);
  }
  // (with a gradient along the stiff mode too: a step of g / e along it, next to nothing)
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 1.0e170};
  const std::array<double, 2> gradient = {1.0, 1.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  EXPECT_NEAR(step.displacement[0], -1.6180339887498949, 1.0e-9);
  EXPECT_LT(std::abs(step.displacement[1]), 1.0e-100);
}

// A mode below the zero-mode threshold was left out of the step whatever the gradient along it: on a soft direction
// or at an inflection no step was taken, the gradient stayed, and the minimization stood still until its last
// iteration. A mode is left out only while its gradient is too small to hold up convergence.
TEST(POTENTIAL_MINIMIZER_AND_PHONON_FIXES, a_mode_without_curvature_but_with_a_gradient_is_followed)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.25;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {0.0, 0.0, 0.0, 2.0};

  // a gradient along the flat mode only: downhill along it (there was no step at all)
  const std::array<double, 2> slope = {0.5, 0.0};
  const BakerStep followed = computeBakerStep(hessian, slope, options);
  EXPECT_EQ(followed.zeroModes, 1u);
  EXPECT_FALSE(followed.converged);
  EXPECT_NEAR(followed.displacement[0], -0.25, 1.0e-12);
  EXPECT_NEAR(followed.displacement[1], 0.0, 1.0e-12);

  // a zero mode whose gradient is rounding stays out of the step
  const std::array<double, 2> rounding = {1.0e-12, 0.4};
  const BakerStep filtered = computeBakerStep(hessian, rounding, options);
  EXPECT_EQ(filtered.zeroModes, 1u);
  EXPECT_NEAR(filtered.displacement[0], 0.0, 1.0e-14);
  EXPECT_LT(filtered.displacement[1], 0.0);
}
