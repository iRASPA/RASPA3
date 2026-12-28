module;

module minimization_baker;

import std;

import finite_value;
import double3x3;

namespace
{
double solveLambdaMethod2(std::span<const double> eigenvalues, std::span<const double> projectedGradient)
{
  if (eigenvalues.empty())
  {
    return 0.0;
  }

  constexpr std::size_t maximumIterations = 10000;
  constexpr double convergenceTolerance = 1.0e-12;
  const double lowest = eigenvalues.front();
  double lambda = 0.0;

  auto secularSum = [&](double trial)
  {
    double sum = 0.0;
    for (std::size_t i = 0; i < eigenvalues.size(); ++i)
    {
      double denominator = trial - eigenvalues[i];
      if (std::abs(denominator) < 1.0e-12)
      {
        denominator = std::copysign(1.0e-12, denominator == 0.0 ? -1.0 : denominator);
      }
      sum += projectedGradient[i] * projectedGradient[i] / denominator;
    }
    return sum;
  };

  {
    // The residual sum_i g_i^2/(lambda - e_i) - lambda falls monotonically on (-inf, lowest), from +inf down to
    // -inf, whatever the sign of 'lowest': its root sits arbitrarily close below 'lowest' for a small gradient
    // along the lowest mode and far below it for a large one. Bracket the root before bisecting: shrink the upper
    // offset until the residual there is no longer positive, grow the lower offset until the residual there is no
    // longer negative. (For a positive lowest eigenvalue the plain fixed-point iteration lambda <- sum g^2/(lambda -
    // e) was used, which settles into a two-cycle on a soft mode, |g_1| / e_1 of a few thousand, and never
    // converges.)
    const double scale = std::max(1.0, std::abs(lowest));
    const double smallestOffset = 1.0e-12 * scale;
    double upperOffset = 1.0e-3 * scale;
    while (upperOffset > smallestOffset && secularSum(lowest - upperOffset) - (lowest - upperOffset) > 0.0)
    {
      upperOffset *= 0.5;
    }
    if (upperOffset <= smallestOffset)
    {
      // no gradient along the lowest mode: no root below the eigenvalue, the shift sits at the eigenvalue
      return lowest - upperOffset;
    }
    double lowerOffset = std::max(500.0 * scale, 2.0 * upperOffset);
    for (std::size_t doubling = 0; doubling < 1024 && secularSum(lowest - lowerOffset) - (lowest - lowerOffset) < 0.0;
         ++doubling)
    {
      lowerOffset *= 2.0;
    }
    double upper = lowest - upperOffset;
    double lower = lowest - lowerOffset;
    for (std::size_t iteration = 0; iteration < maximumIterations; ++iteration)
    {
      lambda = 0.5 * (lower + upper);
      const double residual = secularSum(lambda) - lambda;
      if (std::abs(residual) <= convergenceTolerance * std::max(1.0, std::abs(lambda)))
      {
        return lambda;
      }
      if (residual > 0.0)
      {
        lower = lambda;
      }
      else
      {
        upper = lambda;
      }
    }
    return lambda;
  }
}
}  // namespace

BakerStep computeBakerStep(std::span<const double> hessian, std::span<const double> gradient,
                           const MinimizationOptions &options)
{
  const std::size_t size = gradient.size();
  if (hessian.size() != size * size)
  {
    throw std::invalid_argument("computeBakerStep: Hessian and gradient extents do not match");
  }
  BakerStep result{};
  result.displacement.assign(size, 0.0);
  if (size == 0)
  {
    result.converged = true;
    result.convergenceReason = "no molecular degrees of freedom";
    return result;
  }
  for (double value : gradient)
  {
    if (!isFiniteValue(value))
    {
      throw std::runtime_error("computeBakerStep: non-finite gradient");
    }
  }

  double gradientNormSquared = 0.0;
  for (double value : gradient)
  {
    gradientNormSquared += value * value;
    result.maxGradient = std::max(result.maxGradient, std::abs(value));
  }
  // the root mean square, |g| / sqrt(N) (|g| / N was N^-1/2 of it and met the tolerance early on a large cell)
  result.rmsGradient = std::sqrt(gradientNormSquared / static_cast<double>(size));

  const SymmetricEigenSystem eigenSystem = diagonalizeSymmetric(hessian, size);
  result.eigenvalues = eigenSystem.eigenvalues;
  result.lowestEigenvalue = eigenSystem.eigenvalues.front();
  result.highestEigenvalue = eigenSystem.eigenvalues.back();
  result.lowestMode.resize(size);
  for (std::size_t row = 0; row < size; ++row)
  {
    result.lowestMode[row] = eigenSystem.eigenvector(row, 0);
  }

  std::vector<std::size_t> activeModes;
  std::vector<double> activeEigenvalues;
  std::vector<double> projectedGradient;
  for (std::size_t mode = 0; mode < size; ++mode)
  {
    const double eigenvalue = eigenSystem.eigenvalues[mode];
    if (eigenvalue < -options.minimumEigenvalue)
    {
      ++result.negativeModes;
    }
    if (std::abs(eigenvalue) < options.minimumEigenvalue)
    {
      ++result.zeroModes;
      continue;
    }
    double projection = 0.0;
    for (std::size_t row = 0; row < size; ++row)
    {
      projection += eigenSystem.eigenvector(row, mode) * gradient[row];
    }
    activeModes.push_back(mode);
    activeEigenvalues.push_back(eigenvalue);
    projectedGradient.push_back(projection);
  }

  result.converged = result.rmsGradient < options.rmsGradientTolerance &&
                     result.maxGradient < options.maxGradientTolerance && result.negativeModes == 0;
  if (result.converged)
  {
    result.convergenceReason = "gradient tolerances met with zero negative modes";
  }
  else if (result.negativeModes != 0)
  {
    result.convergenceReason = "negative Hessian modes remain";
  }
  else
  {
    result.convergenceReason = "gradient tolerances not met";
  }
  if (result.converged || activeModes.empty())
  {
    return result;
  }

  result.shift = solveLambdaMethod2(activeEigenvalues, projectedGradient);
  for (std::size_t active = 0; active < activeModes.size(); ++active)
  {
    // The shift lies strictly below the lowest active eigenvalue, so no denominator is nought. A small one is the
    // unstable mode near a saddle, where the shift settles within g^2/|e| of the eigenvalue: that component is the
    // escape and is kept (the step is limited to the trust radius below). Skipping every denominator up to
    // 'minimumEigenvalue', the zero-mode threshold, relaxed the step onto the saddle.
    const double denominator = result.shift - activeEigenvalues[active];
    if (denominator == 0.0)
    {
      continue;
    }
    const double scale = projectedGradient[active] / denominator;
    for (std::size_t row = 0; row < size; ++row)
    {
      result.displacement[row] += scale * eigenSystem.eigenvector(row, activeModes[active]);
    }
  }

  for (double value : result.displacement)
  {
    result.stepNorm += value * value;
  }
  result.stepNorm = std::sqrt(result.stepNorm);
  result.unclampedStepNorm = result.stepNorm;
  // The step is held to the rms gradient where the surface is convex, so that it shortens as the minimum comes near.
  // With a negative mode left it is not: near a saddle the gradient is small because of the saddle, and the hold
  // took the step off the hilltop down with it. At a symmetric saddle, where the gradient along the unstable mode
  // is rounding (1e-14), the rational function gives a step of 0.02 and the hold left 1e-15 of it, less than the
  // last digit of a coordinate. The escape along the mode did not take over, since it goes by the step before the
  // hold (useNegativeModeEscape), and the minimization stood still until its last iteration.
  const double adaptiveMaximum =
      result.negativeModes == 0
          ? std::min(options.maximumStepLength, std::pow(result.rmsGradient, options.convergenceFactor))
          : options.maximumStepLength;
  if (result.stepNorm > adaptiveMaximum && result.stepNorm > 0.0)
  {
    const double scale = adaptiveMaximum / result.stepNorm;
    for (double &value : result.displacement)
    {
      value *= scale;
    }
    result.stepNorm = adaptiveMaximum;
  }
  return result;
}

void clipCellStep(BakerStep& step, const MinimizationDofLayout& layout, const CellMinimizationLayout& cellLayout,
                  double maximumNorm)
{
  if (cellLayout.empty()) return;
  double3x3 strain{};
  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    strain += step.displacement[*layout.cellDof(a)] * cellLayout.bases[a];
  }
  double normSquared = 0.0;
  for (std::size_t column = 0; column < 3; ++column)
  {
    for (std::size_t row = 0; row < 3; ++row)
    {
      normSquared += strain.mm[column][row] * strain.mm[column][row];
    }
  }
  const double norm = std::sqrt(normSquared);
  if (norm <= maximumNorm || norm == 0.0) return;
  // The whole step is shortened, not the cell part alone: the position part of a rational-function step answers
  // the cell part (it takes back the affine deformation of the stiff bonds), and applied in full against a
  // fraction of the strain it stretched or compressed those bonds by the inverse of that fraction.
  const double scale = maximumNorm / norm;
  for (double& value : step.displacement) value *= scale;
  step.stepNorm =
      std::sqrt(std::inner_product(step.displacement.begin(), step.displacement.end(), step.displacement.begin(), 0.0));
}
