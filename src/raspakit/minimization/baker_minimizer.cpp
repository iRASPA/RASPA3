module;

module minimization_baker;

import std;

import finite_value;
import double3x3;

namespace
{
// g^2 / d for a positive d, from the mantissas and the exponents of the two. Written as g * (g / d) it is a
// product the build is free to work out as (g * g) / d, whose square is nought for a gradient below 1e-162 and an
// infinity for one beyond 1e154 while the quotient is an ordinary number. The mantissas are between a half and
// one, so that their product over the third is an ordinary number in any order, and the exponents are put
// together as integers: the result leaves the range of a double only where g^2 / d itself does.
double squareOver(double g, double d)
{
  if (g == 0.0 || !isFiniteValue(d)) return 0.0;
  int exponentOfG = 0;
  int exponentOfD = 0;
  const double mantissaOfG = std::frexp(g, &exponentOfG);
  const double mantissaOfD = std::frexp(d, &exponentOfD);
  return std::ldexp(mantissaOfG * mantissaOfG / mantissaOfD, 2 * exponentOfG - exponentOfD);
}

// The mean of the two ends of a bracket, as the sum of their halves: the sum of two ends near the largest double is
// beyond it. The halves are read back from volatile copies, as 'isFiniteValue' reads its bits: this file is compiled
// with -ffast-math, under which 0.5 * lower + 0.5 * upper is written as half the sum again. A bracket between 1.65e308
// and the largest double then had an infinite middle, the search ended at its first step, and the offset that was
// returned was infinite too: a shift of minus infinity, and no step at all.
double midpointOf(double lower, double upper)
{
  volatile double halfOfLower = 0.5 * lower;
  volatile double halfOfUpper = 0.5 * upper;
  const double a = halfOfLower;
  const double b = halfOfUpper;
  return a + b;
}

// The shift of the rational function, as its distance below the lowest eigenvalue: delta = e_min - lambda > 0, the
// root of
//   h(delta) = delta - e_min - sum_i g_i^2 / (delta + (e_i - e_min)),
// which rises monotonically to +inf, from -inf where there is a gradient along the lowest mode and from a finite
// value where there is none.
// The root used to be sought in lambda itself, by bisection between offsets below the lowest eigenvalue that were
// found by halving and doubling, with every denominator lambda - e_i held 1e-12 away from zero:
//  - near a saddle with little gradient along the unstable mode the root is g^2 / |e| below the eigenvalue, far
//    less than the smallest offset (1e-12 of the eigenvalue) and than the last digit of lambda. The shift was left
//    at the smallest offset, so that the component along the unstable mode, g / (lambda - e), came out orders of
//    magnitude too small against the other modes: the direction of the escape from a ridge was not that of the
//    rational function;
//  - the residual is steep at the pole, and a bracket that had closed to two neighbouring numbers still did not
//    meet a tolerance on the residual: the bisection ran its ten thousand iterations;
//  - the lower offset was doubled up to 1024 times, which for a gradient too large for the first offsets ran to
//    infinity, and the sum of g^2 overflowed for a gradient beyond 1e154.
// In delta every denominator is a sum of two numbers that are not negative, so nothing cancels and nothing needs to
// be held off zero, and the root is bracketed at once: with G the norm of the gradient and G_0 that of its part
// along the lowest mode(s), the positive roots of d^2 - e_min d - G_0^2 and of d^2 - e_min d - G^2 are below and
// above it. Returns nought where there is no gradient along the lowest mode and no root below it: the shift then
// sits at the eigenvalue.
double solveShiftBelowLowest(std::span<const double> eigenvalues, std::span<const double> projectedGradient)
{
  if (eigenvalues.empty())
  {
    return 0.0;
  }

  // The equation is solved as it stands, with every square of a gradient over a denominator from 'squareOver' and
  // every norm from std::hypot, so that nothing in between leaves the range of a double that the root itself does
  // not. It was first solved with g * (g / d) and with the square roots of the two ends of the bracket multiplied
  // for their geometric mean, the order of the operations being what kept a large gradient from overflowing: the
  // build does not keep that order. It was then solved in units of the largest number in it, which takes the
  // numbers that are far below that one out of the range instead: next to a stiff mode (an eigenvalue of 1e170
  // beside one of -1 with a gradient of one), below a stiff unstable one (an eigenvalue of -1e170 with a gradient
  // of one, whose root is 1e-170) or with a large gradient along another mode, the square of the gradient along
  // the lowest mode was nought in those units, and so was the root: no step along the unstable mode.
  const double lowest = eigenvalues.front();
  // (the distance of an eigenvalue above the lowest: nought for the lowest)
  std::vector<double> above(eigenvalues.size());
  double gradientNorm = 0.0;
  double lowestGradientNorm = 0.0;
  for (std::size_t i = 0; i < eigenvalues.size(); ++i)
  {
    above[i] = eigenvalues[i] - lowest;
    gradientNorm = std::hypot(gradientNorm, projectedGradient[i]);
    if (!(above[i] > 0.0))
    {
      lowestGradientNorm = std::hypot(lowestGradientNorm, projectedGradient[i]);
    }
  }
  if (!isFiniteValue(lowest) || !isFiniteValue(gradientNorm))
  {
    return 0.0;
  }

  const auto residual = [&](double delta)
  {
    double sum = delta - lowest;
    for (std::size_t i = 0; i < eigenvalues.size(); ++i)
    {
      const double denominator = delta + above[i];
      if (projectedGradient[i] == 0.0 || !(denominator > 0.0)) continue;
      sum -= squareOver(projectedGradient[i], denominator);
    }
    // (a term beyond the range of a double, of the sign of all the others: a large gradient over a small
    // denominator, or two eigenvalues a rounding apart and delta smaller still)
    return isFiniteValue(sum) ? sum : -std::numeric_limits<double>::max();
  };

  // The positive root of d^2 - e d - g^2: e / 2 + sqrt(e^2 / 4 + g^2), and for a negative e, where the two
  // cancel, g^2 over their difference.
  const auto positiveRoot = [](double e, double g)
  {
    const double half = 0.5 * e;
    const double root = std::hypot(half, g);
    if (e >= 0.0) return half + root;
    return squareOver(g, root - half);
  };

  double lower = positiveRoot(lowest, lowestGradientNorm);
  double upper = positiveRoot(lowest, gradientNorm);
  if (!isFiniteValue(upper)) upper = std::numeric_limits<double>::max();
  if (!(upper > lower))
  {
    return isFiniteValue(lower) ? lower : upper;  // one mode, or every gradient along the lowest: the root itself
  }
  if (!(lower > 0.0))
  {
    lower = 0.0;
    if (!(residual(0.0) < 0.0)) return 0.0;
  }

  for (std::size_t iteration = 0; iteration < 256; ++iteration)
  {
    // Halfway in the exponent while the bracket spans orders of magnitude: a root of 1e-20 under a bound of one
    // takes the arithmetic mean sixty-odd halvings to come near. The power of two of the mean of the two
    // exponents, which lies strictly between ends that are more than a factor of four apart, and not the
    // geometric mean from square roots: their product is the root of a product that is below the range of a
    // double for a lower end below 1e-308, which ended the search at its first step. (Half of each end before
    // they are added, see 'midpointOf': the sum of two ends near the largest double is beyond it.)
    double middle = midpointOf(lower, upper);
    if (lower > 0.0 && upper > 4.0 * lower)
    {
      middle = std::ldexp(1.0, (std::ilogb(lower) + std::ilogb(upper)) / 2);
    }
    if (!(middle > lower) || !(middle < upper)) break;
    if (residual(middle) < 0.0)
    {
      lower = middle;
    }
    else
    {
      upper = middle;
    }
  }
  return midpointOf(lower, upper);
}

// The length of a vector, from its components in units of the largest of them. The sum of the squares of the
// components themselves is beyond the range of a double from a component of 1e154 on: a gradient of two atoms on
// one point, or the step along an unstable mode with little gradient, |e| / g long before it is held to the
// maximum, whose length came out infinite and which was then scaled down to nothing. (The unit is a power of two,
// taken off the exponents, so that the components keep their digits.)
double lengthOf(std::span<const double> values)
{
  double largest = 0.0;
  for (double value : values)
  {
    largest = std::max(largest, std::abs(value));
  }
  if (!(largest > 0.0) || !isFiniteValue(largest))
  {
    return largest;
  }
  const int unit = std::ilogb(largest);
  double sum = 0.0;
  for (double value : values)
  {
    const double scaled = std::ldexp(value, -unit);
    sum += scaled * scaled;
  }
  return std::ldexp(std::sqrt(sum), unit);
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

  // (the norm without the squares of the components themselves, which overflow for a gradient beyond 1e154: two
  // atoms on one point)
  const double gradientNorm = lengthOf(gradient);
  for (double value : gradient)
  {
    result.maxGradient = std::max(result.maxGradient, std::abs(value));
  }
  // the root mean square, |g| / sqrt(N) (|g| / N was N^-1/2 of it and met the tolerance early on a large cell)
  result.rmsGradient = gradientNorm / std::sqrt(static_cast<double>(size));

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
  // A gradient along a mode that is too small to hold up convergence (a tenth of the smaller tolerance), or that
  // is rounding of the gradient as a whole.
  const double negligibleProjection =
      std::max(0.1 * std::min(options.rmsGradientTolerance, options.maxGradientTolerance),
               64.0 * std::numeric_limits<double>::epsilon() * gradientNorm);
  for (std::size_t mode = 0; mode < size; ++mode)
  {
    const double eigenvalue = eigenSystem.eigenvalues[mode];
    if (eigenvalue < -options.minimumEigenvalue)
    {
      ++result.negativeModes;
    }
    double projection = 0.0;
    for (std::size_t row = 0; row < size; ++row)
    {
      projection += eigenSystem.eigenvector(row, mode) * gradient[row];
    }
    if (std::abs(eigenvalue) < options.minimumEigenvalue)
    {
      ++result.zeroModes;
      // A zero mode is left out of the step where there is no gradient along it: a translation or a rotation of
      // the whole, whose projection is rounding, and which the shift below would turn into a drift. Every mode
      // below the threshold was left out, also one with a gradient along it: a soft direction of the surface or
      // an inflection on the way down (a pair at the distance where the curvature of its potential changes sign).
      // No step was then taken along that gradient, the tolerances on the gradient could never be met, and the
      // minimization stood still until its last iteration. A mode is now left out only while the gradient along
      // it is too small to hold up convergence, a tenth of the smaller tolerance; the rational function takes a
      // gradient along a mode of no curvature as it takes any other.
      if (std::abs(projection) <= negligibleProjection)
      {
        continue;
      }
    }
    else if (eigenvalue < 0.0 && std::abs(projection) <= negligibleProjection)
    {
      // An unstable mode with no gradient along it but rounding: two molecules that repel, in the directions
      // across the line between them, or a saddle of a symmetric start. The shift of the rational function then
      // sits g^2 / |e| below the eigenvalue, and the step along the mode, |e| / g, is as long as the rounding is
      // small: held to the maximum step it was all of the step, in a direction whose sign is that of the rounding,
      // and nothing was left for the modes that do have a gradient (a pair of methane molecules went round each
      // other for five hundred steps and never moved apart). Such a mode takes no step: the others take theirs
      // with the shift at or below its eigenvalue, and once their gradient is gone the driver leaves the saddle
      // along the mode ('useNegativeModeEscape').
      projection = 0.0;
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

  // (the eigenvalues ascend, so the first active one is the lowest)
  const double lowestActive = activeEigenvalues.front();
  const double offset = solveShiftBelowLowest(activeEigenvalues, projectedGradient);
  result.shift = lowestActive - offset;
  // The shift lies below the lowest active eigenvalue, so no denominator is nought but that of a lowest mode
  // without a gradient. A small one is the unstable mode near a saddle, where the shift settles within g^2/|e|
  // of the eigenvalue: that component is the escape and is kept (the step is limited to the trust radius below).
  // Skipping every denominator up to 'minimumEigenvalue', the zero-mode threshold, relaxed the step onto the
  // saddle. The denominator lambda - e_i is put together from the offset below the lowest eigenvalue: taken from
  // the shift itself, an offset smaller than the last digit of the eigenvalue was lost and the escape with it.
  // (A denominator of nought is also that of an unstable mode whose gradient is so small that the offset
  // g^2 / |e| is below the smallest number, from 1e-162 of the curvature down: there is no step along it then,
  // as for a gradient that is rounding, and the escape of the driver takes the mode on.)
  // (The distance of the eigenvalue above the lowest is read back from a volatile copy, as 'midpointOf' reads its
  // halves: under -ffast-math the build is free to add the three numbers as (offset + e_i) - e_min, in which a small
  // offset is lost.)
  const auto denominatorOf = [&](std::size_t active)
  {
    volatile double distanceAboveLowest = activeEigenvalues[active] - lowestActive;
    const double distance = distanceAboveLowest;
    return -(offset + distance);
  };
  // Whether the step is longer than a double can hold, see below.
  bool beyondRange = false;
  for (std::size_t active = 0; active < activeModes.size(); ++active)
  {
    const double denominator = denominatorOf(active);
    if (denominator == 0.0)
    {
      continue;
    }
    // (below the normal numbers the quotient is taken from the mantissas and the exponents: the build may divide
    // by multiplying with the reciprocal, which for such a denominator is beyond the range of a double while the
    // quotient, |e| / g along an unstable mode with a gradient of 1e-155, is not. The plain division is not made
    // for such a denominator at all.)
    double scale = 0.0;
    if (std::abs(denominator) < std::numeric_limits<double>::min())
    {
      int gradientExponent = 0;
      int denominatorExponent = 0;
      const double gradientMantissa = std::frexp(projectedGradient[active], &gradientExponent);
      const double denominatorMantissa = std::frexp(denominator, &denominatorExponent);
      scale = std::ldexp(gradientMantissa / denominatorMantissa, gradientExponent - denominatorExponent);
    }
    else
    {
      scale = projectedGradient[active] / denominator;
    }
    if (!isFiniteValue(scale))
    {
      beyondRange = true;
      break;
    }
    for (std::size_t row = 0; row < size; ++row)
    {
      result.displacement[row] += scale * eigenSystem.eigenvector(row, activeModes[active]);
    }
  }

  // (the length without the squares of the components themselves, see 'lengthOf')
  if (!beyondRange)
  {
    result.stepNorm = lengthOf(result.displacement);
    beyondRange = !isFiniteValue(result.stepNorm);
  }
  result.unclampedStepNorm = result.stepNorm;
  // The step is held to the rms gradient where the surface is convex, so that it shortens as the minimum comes near.
  // With a negative mode left it is not: near a saddle the gradient is small because of the saddle, and the hold
  // took the step off the hilltop down with it: with a gradient of 1e-6 along the unstable mode the rational
  // function gives a step of the maximum length and the hold left 1e-7 of it. The escape along the mode did not
  // take over, since it goes by the step before the hold (useNegativeModeEscape), and the minimization crept until
  // its last iteration. (At a symmetric saddle, where the gradient along the mode is rounding, there is no step
  // along it, see above, and the escape does take over.)
  const double adaptiveMaximum =
      result.negativeModes == 0
          ? std::min(options.maximumStepLength, std::pow(result.rmsGradient, options.convergenceFactor))
          : options.maximumStepLength;
  if (beyondRange)
  {
    // A stiff unstable mode with little gradient: the step along it, |e| / g, is beyond the largest double from a
    // curvature of 1e300 over a gradient of 1e-9 on (the offset g^2 / |e| is then a number still, 1e-318). The
    // quotient came out infinite, and the step with it: an infinity times the components of the mode, which is not
    // a number where a component is nought, and the hold to the maximum made nought times infinity of the rest.
    // Such a step is longer than any maximum, so only its direction is needed, and that is an ordinary vector in
    // units of its largest coefficient. Every coefficient is taken as a mantissa and an exponent, and the step is
    // put together in units of the power of two of the largest exponent, with two to spare: the largest coefficient
    // is then between two and eight, the length of the step in those units above one (the modes are orthonormal),
    // and the maximum over that length below the maximum. A coefficient that is nought in those units adds nothing
    // to the held step either. The length before the hold is reported as the largest double.
    std::vector<double> mantissas(activeModes.size(), 0.0);
    std::vector<int> exponents(activeModes.size(), 0);
    int largestExponent = std::numeric_limits<int>::min();
    for (std::size_t active = 0; active < activeModes.size(); ++active)
    {
      const double denominator = denominatorOf(active);
      if (denominator == 0.0 || projectedGradient[active] == 0.0 || !isFiniteValue(denominator))
      {
        continue;
      }
      int gradientExponent = 0;
      int denominatorExponent = 0;
      const double gradientMantissa = std::frexp(projectedGradient[active], &gradientExponent);
      const double denominatorMantissa = std::frexp(denominator, &denominatorExponent);
      mantissas[active] = gradientMantissa / denominatorMantissa;
      exponents[active] = gradientExponent - denominatorExponent;
      largestExponent = std::max(largestExponent, exponents[active]);
    }
    std::ranges::fill(result.displacement, 0.0);
    for (std::size_t active = 0; active < activeModes.size(); ++active)
    {
      if (mantissas[active] == 0.0)
      {
        continue;
      }
      const double coefficient = std::ldexp(mantissas[active], exponents[active] - largestExponent + 2);
      for (std::size_t row = 0; row < size; ++row)
      {
        result.displacement[row] += coefficient * eigenSystem.eigenvector(row, activeModes[active]);
      }
    }
    const double lengthInUnits = lengthOf(result.displacement);
    // (a maximum that is not finite holds nothing: the step is then as long as a double can be. The quotient is
    // read back from a volatile copy, so that it is this number, below the maximum, that the components are
    // multiplied with, and not the maximum before the division.)
    const double heldLength = isFiniteValue(adaptiveMaximum) ? adaptiveMaximum : std::numeric_limits<double>::max();
    volatile double heldOverLength = lengthInUnits > 0.0 ? heldLength / lengthInUnits : 0.0;
    const double scale = heldOverLength;
    for (double &value : result.displacement)
    {
      value *= scale;
    }
    result.unclampedStepNorm = std::numeric_limits<double>::max();
    result.stepNorm = lengthInUnits > 0.0 ? heldLength : 0.0;
    return result;
  }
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
  // A maximum that is not positive holds no step: the input reader refuses one ('MaximumCellStepLength'), and so
  // does this function for a caller that sets the options itself. The scale below was the maximum over the norm
  // whatever its sign: a negative maximum turned the whole step round, uphill, and nought took it away.
  if (isNotANumber(maximumNorm) || maximumNorm <= 0.0)
  {
    throw std::invalid_argument("clipCellStep: the maximum norm of the cell strain must be positive");
  }
  double3x3 strain{};
  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    strain += step.displacement[*layout.cellDof(a)] * cellLayout.bases[a];
  }
  // (the norms without the squares of the components themselves, see 'lengthOf')
  std::array<double, 9> strainComponents{};
  for (std::size_t column = 0; column < 3; ++column)
  {
    for (std::size_t row = 0; row < 3; ++row)
    {
      strainComponents[3 * column + row] = strain.mm[column][row];
    }
  }
  const double norm = lengthOf(strainComponents);
  if (norm <= maximumNorm || norm == 0.0) return;
  // The whole step is shortened, not the cell part alone: the position part of a rational-function step answers
  // the cell part (it takes back the affine deformation of the stiff bonds), and applied in full against a
  // fraction of the strain it stretched or compressed those bonds by the inverse of that fraction.
  const double scale = maximumNorm / norm;
  for (double& value : step.displacement) value *= scale;
  step.stepNorm = lengthOf(step.displacement);
}
