module;

module special_functions;

import std;
import finite_value;

// routine by Alexander Voigt
// https://arxiv.org/abs/2201.01678
// "Comparison of methods for the calculation of the real dilogarithm regarding instruction-level parallelism"
// https://arxiv.org/src/2201.01678v1/anc/Li2.c
double li2(double x)
{
  const double PI = 3.1415926535897932;
  const double P[] = {0.9999999999999999502e+0,  -2.6883926818565423430e+0, 2.6477222699473109692e+0,
                      -1.1538559607887416355e+0, 2.0886077795020607837e-1,  -1.0859777134152463084e-2};
  const double Q[] = {1.0000000000000000000e+0,  -2.9383926818565635485e+0, 3.2712093293018635389e+0,
                      -1.7076702173954289421e+0, 4.1596017228400603836e-1,  -3.9801343754084482956e-2,
                      8.2743668974466659035e-4};

  double y = 0.0, r = 0.0, s = 1.0;

  if (x < -1.0)
  {
    const double l = std::log(1.0 - x);
    y = 1.0 / (1.0 - x);
    r = -PI * PI / 6.0 + l * (0.5 * l - std::log(-x));
    s = 1;
  }
  else if (x == -1.0)
  {
    return -PI * PI / 12.0;
  }
  else if (x < 0.0)
  {
    const double l = std::log1p(-x);
    y = x / (x - 1);
    r = -0.5 * l * l;
    s = -1;
  }
  else if (x == 0.0)
  {
    return 0;
  }
  else if (x < 0.5)
  {
    y = x;
    r = 0.0;
    s = 1.0;
  }
  else if (x < 1.0)
  {
    y = 1.0 - x;
    r = PI * PI / 6.0 - std::log(x) * std::log(y);
    s = -1.0;
  }
  else if (x == 1.0)
  {
    return PI * PI / 6.0;
  }
  else if (x < 2.0)
  {
    const double l = std::log(x);
    y = 1.0 - 1.0 / x;
    r = PI * PI / 6.0 - l * (std::log(y) + 0.5 * l);
    s = 1.0;
  }
  else
  {
    const double l = std::log(x);
    y = 1.0 / x;
    r = PI * PI / 3.0 - 0.5 * l * l;
    s = -1.0;
  }

  const double y2 = y * y;
  const double y4 = y2 * y2;
  const double p = P[0] + y * P[1] + y2 * (P[2] + y * P[3]) + y4 * (P[4] + y * P[5]);
  const double q = Q[0] + y * Q[1] + y2 * (Q[2] + y * Q[3]) + y4 * (Q[4] + y * Q[5] + y2 * Q[6]);

  return r + s * y * p / q;
}

// A bound on the magnitude of the ratio of every pair of successive terms of the series from term n on,
// |z (a + m) (b + m) / ((c + m) (m + 1))| for m >= n. Each of (a + m) / (m + 1) and (b + m) / (c + m) goes to
// one from one side once its denominator is positive, so it stays below the larger of its present magnitude and
// one (and likewise with a and b exchanged: the smaller of the two bounds is taken). There is none, the largest
// double, while c + n is not positive.
// The series was taken to have converged where one ratio was below one and one term below the rounding. With a
// close to a negative integer the terms all but vanish there and come back: at the size of one where c + n comes
// close to zero further on (2F1(-2 + 2^-45, 1; -5 + 2^-50; 1/2) = 0.425 stopped at 1.225, with an error estimate
// of the rounding), or by ratios that are above one again for a large b.
double laterRatiosBound(double a, double b, double c, double z, double n)
{
  if (!(c + n > 0.0)) return std::numeric_limits<double>::max();
  const auto bounded = [](double numerator, double denominator)
  { return std::max(std::fabs(numerator) / denominator, 1.0); };
  return std::fabs(z) * std::min(bounded(a + n, n + 1.0) * bounded(b + n, c + n),
                                 bounded(b + n, n + 1.0) * bounded(a + n, c + n));
}

// The highest degree of a polynomial that is summed term by term, that of the product of 'chuVandermonde' and of
// the logarithmic forms. A polynomial was summed to its end whatever its degree, with a count kept in a double:
// for a degree of 1e10 that is ten thousand million terms, and from 2^53 on the count plus one is the count, so
// that the loop never ended (2F1(1/2, 2e16; 3/2; -10), whose Pfaff form is a polynomial of that degree). A
// polynomial beyond this degree is a sum that did not converge, unless its terms end it before; the
// representations that do not go term by term have it.
constexpr double longestPolynomial = 1.0e6;

// Note convergence restrictions: abs(x) < 1 and c not a negative integer or zero
// the direct series sum_n (a)_n (b)_n / (c)_n x^n / n!, which converges for |x| < 1 (and for a terminating series)
double hypergeometric(double a, double b, double c, double x)
{
  // (a polynomial is summed to its end: stopped after 2000 terms, 2F1(-10000, 1; 5500; -1) was 34000 times too
  // small; up to 'longestPolynomial')
  const auto degree = [](double parameter)
  { return parameter <= 0.0 && parameter == std::floor(parameter) ? std::min(-parameter, longestPolynomial) : 0.0; };
  const double terms = std::max({2000.0, degree(a) + 1.0, degree(b) + 1.0});
  // (a polynomial of a higher degree than is summed: it ends at the first of the two parameters that end it)
  const auto endOf = [](double parameter)
  {
    return parameter <= 0.0 && parameter == std::floor(parameter) ? -parameter : std::numeric_limits<double>::max();
  };
  const double end = std::min(endOf(a), endOf(b));
  const bool longPolynomial = end > longestPolynomial && end < std::numeric_limits<double>::max();
  double term = 1.0;
  double value = 1.0;
  bool ended = false;  // at its last term, or where the rest is below its last digit

  for (double n = 0.0; n < terms; n += 1.0)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0)
    {
      ended = true;
      break;
    }
    // the ratio of successive terms tends to x, but for large a or b the early terms grow before they decay
    const double ratio = (a + n) * (b + n) * x / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0)
    {
      ended = true;
      break;
    }
    value += term;
    // A sum that has left the range of a double is no value: the terms after it were still added, each an
    // infinity or not a number, to the end of the polynomial, and what came back was the infinity of the first
    // term beyond the range, with its sign, for a sum of terms of both signs that may be an ordinary number
    // (2F1(-1e16, 1; 2; 1/2) = 2e-16 came back as minus infinity).
    if (!isFiniteValue(value)) return std::numeric_limits<double>::quiet_NaN();
    // (the rest of the series is below term * bound / (1 - bound), see 'laterRatiosBound')
    const double bound = laterRatiosBound(a, b, c, x, n);
    if (bound < 1.0 &&
        std::fabs(term) * bound <= std::numeric_limits<double>::epsilon() * (1.0 - bound) * std::fabs(value))
    {
      ended = true;
      break;
    }
  }
  // (the first terms of a polynomial that goes on beyond them are not its value)
  if (!ended && longPolynomial) return std::numeric_limits<double>::quiet_NaN();

  return value;
}

int areClose(const double x1, const double x2, const double epsilon)
{
  int exponent;
  double delta, difference, maxXY;

  /* Find exponent of largest absolute value */
  maxXY = (std::fabs(x1) > std::fabs(x2)) ? x1 : x2;
  std::frexp(maxXY, &exponent);

  /* Form a neighborhood of size  2 * delta */
  delta = std::ldexp(epsilon, exponent);
  difference = x1 - x2;

  if (difference > delta) /* x1 > x2 */
    return 0;
  else if (difference < -delta) /* x1 < x2 */
    return 0;
  else        /* -delta <= difference <= delta */
    return 1; /* x1 ~=~ x2 */
}

int areEqual(double a, double b)
{
  if (a == b) return 1;

  if (areClose(a, b, std::numeric_limits<double>::epsilon())) return 1;

  return 0;
}

double maxNORM(double z)  // = maximum norm
{
  return std::fabs(z);
}

// abs(z) <= 1, actually only used for abs(z) < 1/2
double series_2F1(double a, double b, double c, double z)
{
  int n;
  int nMax;
  double r;
  double s;
  double sNew;
  double t;

  nMax = 2000;

  if (areEqual(a, 0.0) == 1 || areEqual(b, 0.0) == 1) return (1.0);
  if (areEqual(z, 0.0) == 1) return (1.0);

  n = 0;
  s = 1.0;
  t = 1.0;
  while (n < nMax)
  {
    n = n + 1;
    r = (a * b / c / static_cast<double>(n) * z);
    t = (t * r);
    sNew = (t + s);
    if (areEqual(sNew, s) == 1 && 3 < n && maxNORM(t) < std::numeric_limits<double>::epsilon())
      break;
    else
      s = (sNew);

    a = (a + 1.0);
    b = (b + 1.0);
    c = (c + 1.0);
  }

  return (s);
}

namespace
{
bool isNonPositiveInteger(double x) { return x <= 0.0 && x == std::floor(x); }

// 1 / Gamma(x), zero at the poles of Gamma
double reciprocalGamma(double x) { return isNonPositiveInteger(x) ? 0.0 : 1.0 / std::tgamma(x); }

// Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3)) * exp(logScale), zero at a denominator pole.
// Switch to logs well before the individual factors overflow. Even Gamma(100)^2 exceeds double range.
// 'logScale' is the logarithm of a power that multiplies the ratio, m ln w for w^m: taken into the exponent,
// because the two are of opposite extremes where the parameters are large (for 2F1(300, 300; 1000.5; 0.99999) the
// ratio of the second term of the connection formula is beyond the range of a double and w^m below it, an infinity
// times zero for a term that is itself 1e-1500 of the first).
double logGammaDifferenceOfLargeArguments(double y, double d);
bool gammaArgumentsAreClose(double y, double d);

// ln |Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3))|, and the largest in size of the terms it is the sum of,
// which is what its rounding is a unit of.
// The five logarithms were taken one by one. A gamma function above and one below with large arguments close to
// each other have logarithms of the size of y ln y and a difference of the size of d ln y, so that the digits of
// the first that are beyond those of the second were lost: with Gamma(1e10 - 1/2) / Gamma(1e10) in its ratio, the
// connection formula had 2F1(1/2, 1e10; 1; -10) to five digits. Such a pair is taken as one difference.
struct LogGammaQuotient
{
  double value{};
  double largest{};
};
LogGammaQuotient logGammaQuotient(const std::array<double, 2>& numerators, const std::array<double, 3>& denominators)
{
  LogGammaQuotient quotient;
  const auto add = [&](double term)
  {
    quotient.value += term;
    quotient.largest = std::max(quotient.largest, std::fabs(term));
  };
  std::array<bool, 3> taken{};
  for (const double numerator : numerators)
  {
    std::optional<std::size_t> partner;
    for (std::size_t j = 0; j < denominators.size(); ++j)
    {
      if (taken[j] || !gammaArgumentsAreClose(denominators[j], numerator - denominators[j])) continue;
      if (!partner || std::fabs(numerator - denominators[j]) < std::fabs(numerator - denominators[*partner]))
      {
        partner = j;
      }
    }
    if (partner)
    {
      taken[*partner] = true;
      add(logGammaDifferenceOfLargeArguments(denominators[*partner], numerator - denominators[*partner]));
    }
    else
    {
      add(std::lgamma(numerator));
    }
  }
  for (std::size_t j = 0; j < denominators.size(); ++j)
  {
    if (!taken[j]) add(-std::lgamma(denominators[j]));
  }
  return quotient;
}

double gammaRatio(double n1, double n2, double d1, double d2, double d3 = 1.0, double logScale = 0.0)
{
  if (isNonPositiveInteger(d1) || isNonPositiveInteger(d2) || isNonPositiveInteger(d3)) return 0.0;
  const double largest = std::max({std::fabs(n1), std::fabs(n2), std::fabs(d1), std::fabs(d2), std::fabs(d3)});
  if (largest < 80.0)
  {
    const double ratio =
        std::tgamma(n1) * std::tgamma(n2) * reciprocalGamma(d1) * reciprocalGamma(d2) * reciprocalGamma(d3);
    // (a pole in the numerator: the infinity, or what the library makes of it, as it is)
    if (isNonPositiveInteger(n1) || isNonPositiveInteger(n2)) return ratio;
    // The product as it is where it is an ordinary number, times the scale where that is one too. A product out
    // of range goes through the logarithms, with or without a scale: one of the two may bring the other back,
    // and so may a factor of the product itself (1 / Gamma(-79.5) is 1e117: with Gamma(79)^2 before it and a
    // small scale after it the value 2e130 came out as an infinity, which was taken for that of a pole).
    if (isFiniteValue(ratio) && std::fabs(ratio) >= std::numeric_limits<double>::min())
    {
      if (logScale == 0.0) return ratio;
      const double scale = std::exp(logScale);
      if (isFiniteValue(scale) && scale >= std::numeric_limits<double>::min())
      {
        // (two ordinary numbers whose product is not one go through the logarithms as well: that product was
        // returned as the infinity or the zero it came to)
        const double product = ratio * scale;
        if (isFiniteValue(product) && std::fabs(product) >= std::numeric_limits<double>::min()) return product;
      }
    }
  }
  // (the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ...)
  const auto sign = [](double x) { return (x < 0.0 && std::fmod(std::floor(x), 2.0) != 0.0) ? -1.0 : 1.0; };
  return sign(n1) * sign(n2) * sign(d1) * sign(d2) * sign(d3) *
         std::exp(logGammaQuotient({n1, n2}, {d1, d2, d3}).value + logScale);
}

// psi(x) = Gamma'(x) / Gamma(x): reflection for x <= 0, the recurrence up to x >= 10 and the asymptotic series
double digamma(double x)
{
  if (x <= 0.0)
  {
    // pi cot(pi x) from the distance of x to the nearest integer, which the subtraction gives exactly, and not from
    // pi x itself: the rounding of that product is an error in the phase of |x| rounding units, and next to a pole
    // the cotangent multiplies it by the square of the distance to the pole (at x = -1 + 1e-12 the difference
    // psi(x + 1) - psi(x) = 1 / x came out as -2.7e7).
    const double fraction = x - std::round(x);
    const double distance = std::fabs(fraction);
    double cotangent = 0.0;  // at the half-integers
    if (distance <= 0.25)
    {
      cotangent = 1.0 / std::tan(std::numbers::pi * fraction);
    }
    else if (distance < 0.5)
    {
      cotangent = std::copysign(std::tan(std::numbers::pi * (0.5 - distance)), fraction);
    }
    return digamma(1.0 - x) - std::numbers::pi * cotangent;
  }
  double result = 0.0;
  while (x < 10.0)
  {
    result -= 1.0 / x;
    x += 1.0;
  }
  const double f = 1.0 / (x * x);
  return result + std::log(x) - 0.5 / x -
         f * (1.0 / 12.0 - f * (1.0 / 120.0 - f * (1.0 / 252.0 - f * (1.0 / 240.0 - f / 132.0))));
}

// A value with an estimate of its absolute rounding error: the rounding unit times the sum of the magnitudes of
// the terms it was added up from. A failed series leaves the estimate invalid.
// 2F1 has several representations at every z, and which of them cancel depends on the parameters: the function
// below works out the ones that apply and keeps the one with the smallest estimate.
struct Estimate
{
  double value{};
  double error{};
  bool valid{false};

  Estimate() = default;
  Estimate(double v, double e) : value(v), error(e), valid(isFiniteValue(v) && isFiniteValue(e)) {}

  double relativeError() const
  {
    constexpr double worst = std::numeric_limits<double>::max();
    if (!valid) return worst;
    if (value == 0.0) return error == 0.0 ? 0.0 : worst;
    const double relative = error / std::fabs(value);
    return isFiniteValue(relative) ? relative : worst;
  }
};

constexpr double roundingUnit = 4.0 * std::numeric_limits<double>::epsilon();

struct SeriesSum
{
  double value;
  double magnitude;  // the sum of the magnitudes of the terms
  bool converged;
  double logScale{0.0};  // the sum is 'value' times exp(logScale), and its magnitude likewise
  double terms{0.0};     // the number of terms that were added
};

// the series sum_n (a)_n (b)_n / (c)_n z^n / n! for |z| < 1 (and a terminating one)
// With 'scaled' a sum beyond the range of a double is kept as a value times a power of two, 'logScale' the
// logarithm of that power: for the sums that are multiplied by a power which brings them back (see
// 'poweredSeriesEstimate'). Without it such a sum is one that did not converge, as before. 'mostTerms' is the
// number of terms after which a series that does not end is given up.
SeriesSum powerSeries(double a, double b, double c, double z, bool scaled = false, double mostTerms = 200000.0)
{
  // (a polynomial is summed to its end, up to 'longestPolynomial'; with 'scaled' its sum does not leave the range
  // of a double, so that nothing else ends a polynomial whose terms keep growing)
  const auto termsOfPolynomial = [](double parameter)
  { return isNonPositiveInteger(parameter) ? std::min(1.0 - parameter, longestPolynomial + 1.0) : 0.0; };
  const double maximumNumberOfTerms = std::max({mostTerms, termsOfPolynomial(a), termsOfPolynomial(b)});
  constexpr int step = 512;  // (of the exponent: a power of two takes no digit off the terms)
  double term = 1.0;
  double value = 1.0;
  double magnitude = 1.0;
  double logScale = 0.0;
  for (double n = 0.0; n < maximumNumberOfTerms; n += 1.0)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0) return {value, magnitude, true, logScale, n};
    const double ratio = (a + n) * (b + n) * z / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0) return {value, magnitude, true, logScale, n};
    value += term;
    magnitude += std::fabs(term);
    if (scaled && magnitude > 0x1p+900)
    {
      term = std::ldexp(term, -step);
      value = std::ldexp(value, -step);
      magnitude = std::ldexp(magnitude, -step);
      logScale += step * std::numbers::ln2;
    }
    if (!isFiniteValue(value)) return {value, magnitude, false, logScale, n};
    // the ratio of successive terms tends to z: the rest of the series is below term * bound / (1 - bound), with
    // the bound on every later ratio of 'laterRatiosBound' (the ratio of this term alone says nothing of them)
    const double bound = laterRatiosBound(a, b, c, z, n);
    if (bound < 1.0 &&
        std::fabs(term) <= std::numeric_limits<double>::epsilon() * (1.0 - bound) *
                               std::max(std::fabs(value), std::numeric_limits<double>::epsilon() * magnitude))
    {
      return {value, magnitude, true, logScale, n};
    }
  }
  return {value, magnitude, false, logScale, maximumNumberOfTerms};
}

// prefactor * 2F1(a, b; c; z) from the series
// (For a prefactor that is an ordinary number: one that is a power, which can leave the range of a double, goes
// through 'poweredSeriesEstimate' below. A prefactor of zero would give the value zero with an error of zero, the
// best estimate there is, for a function that is not zero.)
Estimate seriesEstimate(double prefactor, double a, double b, double c, double z)
{
  if (!(std::fabs(z) < 1.0) && !isNonPositiveInteger(a) && !isNonPositiveInteger(b)) return {};
  if (prefactor == 0.0) return {};
  const SeriesSum sum = powerSeries(a, b, c, z);
  const double value = prefactor * sum.value;
  if (!sum.converged) return {};
  return {value, roundingUnit * std::fabs(prefactor) * sum.magnitude};
}

// base^exponent times a value and its error.
// The power was worked out on its own and multiplied in. Where it is below the range of a double (and what it
// multiplies large, their product an ordinary number) it was zero, and so were the value and its error estimate:
// an estimate that looked exact, was taken before every other representation, and returned zero for a function
// that is not (in the denormal range it has lost its digits, with the same estimate of the rounding). Out of
// that range the two are now put together in the exponent, and the rounding of that exponent, a relative error
// of its size in rounding units, is added to the estimate. (A power beyond the range the other way gave an
// infinity, which was at least refused; it goes the same way.)
// A value of zero has no logarithm to put in the exponent: it stays zero, with the error that the power makes of
// the one it came with. A zero without an error times a power beyond the range is not known, though: the zero may
// be what was left of a value below the range of a double (gamma functions that underflowed), whose product with
// the power is an ordinary number, and an infinity times zero is no estimate. It was returned as a zero without
// an error, the best estimate there is, and taken before the representations that have the value:
// 2F1(-100.5, -0.25; 100000.5; -1e5) = -1.58e156 came out as 0.
// ('logFactor' is the logarithm of a further positive factor, the power of two a sum beyond the range of a double
// was kept with: it goes into the exponent with the power.)
Estimate timesPower(double base, double exponent, double value, double error, double logFactor = 0.0)
{
  const double power = std::pow(base, exponent);
  if (logFactor == 0.0 && isFiniteValue(power) && std::fabs(power) >= std::numeric_limits<double>::min())
  {
    return {value * power, error * std::fabs(power)};
  }
  if (base == 0.0) return {};
  // (a negative base has a real power for an integer exponent only)
  double sign = 1.0;
  if (base < 0.0)
  {
    if (exponent != std::floor(exponent)) return {};
    if (std::fmod(exponent, 2.0) != 0.0) sign = -1.0;
  }
  const double logPower = exponent * std::log(std::fabs(base)) + logFactor;
  const double scaledError = error > 0.0 ? std::exp(logPower + std::log(error)) : 0.0;
  if (value == 0.0)
  {
    if (error == 0.0 && !(logPower < 709.0)) return {};
    return {0.0, scaledError};
  }
  const double scaledValue = sign * std::copysign(std::exp(logPower + std::log(std::fabs(value))), value);
  return {scaledValue,
          scaledError + std::fabs(logPower) * std::numeric_limits<double>::epsilon() * std::fabs(scaledValue)};
}

// base^exponent * 2F1(a, b; c; z) from the series
// The sum may be beyond the range of a double where the power brings it back: it is kept with a power of two then
// ('powerSeries'), which goes into the exponent with the power. It was an infinity, a series that did not
// converge, and with it went the one representation that does not cancel for large positive parameters at a z far
// below -1: 2F1(100.5, 101.5; 100000.5; -1e4) = 1.09e-83 is (1e4)^-100.5 times a sum of positive terms of 1e319.
// 'mostTerms' as in 'powerSeries'. A sum of very many terms carries the rounding of each of them and of the
// recurrence that makes them, which grows as the root of their number: added to the estimate from a thousand on.
Estimate poweredSeriesEstimate(double base, double exponent, double a, double b, double c, double z,
                               double mostTerms = 200000.0)
{
  if (!(std::fabs(z) < 1.0) && !isNonPositiveInteger(a) && !isNonPositiveInteger(b)) return {};
  const SeriesSum sum = powerSeries(a, b, c, z, true, mostTerms);
  if (!sum.converged) return {};
  const double roundingOfTheTerms = 1.0 + std::sqrt(std::max(0.0, sum.terms - 1000.0));
  return timesPower(base, exponent, sum.value, roundingUnit * roundingOfTheTerms * sum.magnitude, sum.logScale);
}

// Pfaff's form of the polynomial 2F1(-m, q; c; z) = (1 - z)^m 2F1(-m, c - q; c; z / (z - 1)), with 'other' for
// c - q, as the sum it is of
//   t_n (-z)^n (1 - z)^(m - n),   t_n = (-m)_n (c - q)_n / ((c)_n n!),
// taken from its last term down.
// As a power of 1 - z times a series in z / (z - 1), which is how it was summed, it cannot be worked out next to
// z = 1: the power is below the range of a double and the terms of the series beyond it (for a degree of 60 from
// 1 - z = 1e-6 on), and their product, an ordinary number, was a zero times an infinity. What was left were the
// polynomial itself, which alternates there with terms far above its sum, and Euler's series, which does not
// converge in the number of terms it is given: 2F1(-60, 1/2; 5/2; 1 - 1e-10) = 0.169 came out of the rounding of
// terms of 1e17. Term by term nothing is out of range that is not out of range in the sum, and from the last term
// down the terms fall by (1 - z) / z for z above 1/2, the largest first.
// The error estimate follows the rounding of every factor a term is the product of, and that of c - q itself
// where it is next to a zero of c - q + n.
Estimate pfaffPolynomialFromItsEnd(double m, double other, double c, double z)
{
  constexpr double smallest = std::numeric_limits<double>::min();
  constexpr double epsilon = std::numeric_limits<double>::epsilon();
  // the degree in z / (z - 1): m, or lower where c - q ends the polynomial before -m does
  const double degree = (isNonPositiveInteger(other) && -other < m) ? -other : m;
  // (both loops below run over the degree, see 'longestPolynomial': 2F1(-1e300, 1e-16; 1; 1 - 2^-53) has terms
  // that stay in the range of a double all the way)
  if (!(degree <= longestPolynomial)) return {};

  // the last term (for the full degree t_m (-z)^m = z^m (c - q)_m / (c)_m, the binomial of the general term
  // being one there), and the rounding it has gathered, in rounding units
  double term = 1.0;
  double roundingUnits = 0.0;
  for (double k = 0.0; k < degree; k += 1.0)
  {
    term *= (degree == m) ? z * (other + k) / (c + k) : -z * (k - m) * (other + k) / ((c + k) * (k + 1.0));
    roundingUnits += 3.0 + 0.5 * std::fabs(other) / std::fabs(other + k);
    // (a product that has left the range has lost the term, whatever the factors after it bring back)
    if (!isFiniteValue(term) || std::fabs(term) < smallest) return {};
  }
  if (degree < m)
  {
    term *= std::pow(1.0 - z, m - degree);
    roundingUnits += 2.0;
    if (!isFiniteValue(term) || std::fabs(term) < smallest) return {};
  }

  double sum = term;
  double magnitude = std::fabs(term);
  double rounding = roundingUnits * std::fabs(term);
  // Terms below the range of a double are followed by their logarithm, for a bound on what is left out with them
  // (they are far below the sum where the terms fall all the way down, and need not be where they come back).
  bool underflowed = false;
  double logTerm = 0.0;
  double largestLostLogTerm = std::numeric_limits<double>::lowest();
  double numberOfLostTerms = 0.0;
  const double step = (1.0 - z) / -z;
  for (double n = degree; n >= 1.0; n -= 1.0)
  {
    // t_(n-1) / t_n times (1 - z) / (-z); no factor of it is zero for n <= degree
    const double ratio = (c + n - 1.0) * n / ((n - 1.0 - m) * (other + n - 1.0)) * step;
    roundingUnits += 4.0 + 0.5 * std::fabs(other) / std::fabs(other + n - 1.0);
    if (!underflowed)
    {
      const double next = term * ratio;
      if (std::fabs(next) >= smallest)
      {
        term = next;
        sum += term;
        magnitude += std::fabs(term);
        rounding += roundingUnits * std::fabs(term);
        continue;
      }
      underflowed = true;
      logTerm = std::log(std::fabs(term));
    }
    logTerm += std::log(std::fabs(ratio));
    largestLostLogTerm = std::max(largestLostLogTerm, logTerm);
    numberOfLostTerms += 1.0;
  }
  double error = roundingUnit * magnitude + epsilon * rounding;
  if (underflowed)
  {
    const double leftOut = numberOfLostTerms * std::exp(largestLostLogTerm);
    if (!isFiniteValue(leftOut) || !(leftOut <= epsilon * magnitude)) return {};
    error += leftOut;
  }
  return {sum, error};
}

// the logarithmic sum of Abramowitz & Stegun 15.3.10-12 in w = 1 - z,
//   sum_n (a + s)_n (b + s)_n / (n! (n + m)!) w^n [ln w - psi(n + 1) - psi(n + m + 1) + psi(a + s + n) + psi(b + s +
//   n)]
// 'prefactor' multiplies the sum and is taken into its terms: with 1 / m! it is their first coefficient, and where
// the gamma functions of the prefactor are beyond the range of a double (c above 171) the two are of opposite
// extremes while their product is not.
// (m as a double, as in the sum below: n + m as integers is beyond their range for a large m)
SeriesSum logarithmicSum(double a, double b, double m, double w, double prefactor)
{
  const double logW = std::log(w);
  double term = prefactor;
  double sum{};
  double magnitude{};
  for (int n = 0; n < 100000; ++n)
  {
    if (n > 0) term *= (a + n - 1) * (b + n - 1) / (static_cast<double>(n) * (static_cast<double>(n) + m)) * w;
    const double psi = digamma(a + n) + digamma(b + n);
    const double value = term * (logW - digamma(n + 1.0) - digamma(n + m + 1.0) + psi);
    sum += value;
    if (!isFiniteValue(sum)) return {sum, magnitude, false};
    // (the digamma functions of large arguments cancel among themselves as well)
    const double scale = std::fabs(term) * (std::fabs(logW) + std::fabs(digamma(n + 1.0)) +
                         std::fabs(digamma(n + m + 1.0)) + std::fabs(digamma(a + n)) + std::fabs(digamma(b + n)));
    magnitude += scale;
    // The signed bracket can vanish at an isolated index while the terms are still growing.
    const double ratio = std::fabs((a + n) * (b + n) * w / ((n + 1.0) * (n + m + 1.0)));
    constexpr double eps = std::numeric_limits<double>::epsilon();
    if (n > 3 && ratio < 1.0 && scale <= eps * (1.0 - ratio) * std::max(std::fabs(sum), eps * magnitude))
      return {sum, magnitude, true};
  }
  return {sum, magnitude, false};
}

// the finite sum sum_{n < m} (a)_n (b)_n / (n! (1 - m)_n) w^n of A&S 15.3.11-12
// 'scale' multiplies the sum and is taken into its terms, as the prefactor of the logarithmic sum is
SeriesSum finiteSum(double a, double b, double m, double w, double scale = 1.0)
{
  double term = scale;
  double sum{};
  double magnitude{};
  for (double n = 0.0; n < m; n += 1.0)
  {
    if (n > 0.0) term *= (a + n - 1.0) * (b + n - 1.0) / (n * (n - m)) * w;
    sum += term;
    magnitude += std::fabs(term);
  }
  return {sum, magnitude, true};
}

// the connection formula in w = 1 - z (A&S 15.3.6) for c - a - b not an integer
// 'logPrefactor' is the logarithm of a positive factor that multiplies the whole of it (the power of 1 - z of
// Pfaff's transformation), taken into the exponents of its gamma functions as the power of w is: see
// 'hypergeometric2F1NearOne'. The rounding of that exponent is added to the error.
double signOfGamma(double x);

// The connection formula with its two terms put together in the exponent, for where a gamma ratio is below the
// range of a double. Each term is the sign and the logarithm of its ratio, of the power that goes with it and of
// its series; both are taken off the larger of the two before the exponential, so that what comes out is the sum
// in units of that term, with the error of both, and is scaled back at the end. A term that is still nought then
// is below the last digit of the other. ('firstIsAPole' and 'secondIsAPole': a pole of a gamma function in the
// denominator, the term that is truly not there.)
// The series are summed with a power of two for a sum beyond the range of a double ('powerSeries' with 'scaled'),
// which goes into the exponent with the rest. The logarithm of that power was added to the exponent from the
// start, but the series were summed without it, so that it was always nought and a sum beyond the range a series
// that had not converged: the case this form is for as much as a ratio below the range, the two being of opposite
// extremes. 2F1(5.3, 1e9 + 500; 1e9; 0.99999) = 4.15e26 is a ratio of 1e-830 times a polynomial of 1e856, and was
// not a number.
// The rounding of the logarithms of the gamma functions, each a rounding unit of its own size, is part of the
// error: for a third parameter of 1e9 they are 2e10, and the sixth digit of the result is the last one they hold
// (as it is the last one that c - a and c - a - b, rounded where they were formed, leave of it). Two of them with
// large arguments close to each other are one term, of the size of their difference ('logGammaQuotient').
Estimate connectionFormulaInLogarithms(double a, double b, double c, double w, double logPrefactor, bool firstIsAPole,
                                       bool secondIsAPole)
{
  const double m = c - a - b;
  struct Term
  {
    double sign{};
    double logValue{};      // of the magnitude of the ratio, the power and the sum of the series
    double logMagnitude{};  // the same with the sum of the magnitudes of the terms of the series
    double largestLogGamma{};  // the largest of the terms that the logarithm of the ratio is the sum of
    bool present{false};
  };
  const auto termOf = [](double n1, double n2, double d1, double d2, double logScale, const SeriesSum& sum)
  {
    Term term;
    if (sum.value == 0.0 && sum.magnitude == 0.0) return term;
    const LogGammaQuotient quotient = logGammaQuotient({n1, n2}, {d1, d2, 1.0});
    const double logRatio = quotient.value + logScale + sum.logScale;
    term.largestLogGamma = quotient.largest;
    term.sign = signOfGamma(n1) * signOfGamma(n2) * signOfGamma(d1) * signOfGamma(d2) * (sum.value < 0.0 ? -1.0 : 1.0);
    term.logValue = sum.value == 0.0 ? 0.0 : logRatio + std::log(std::fabs(sum.value));
    if (sum.value == 0.0) term.sign = 0.0;
    term.logMagnitude = logRatio + std::log(sum.magnitude);
    term.present = true;
    return term;
  };
  std::array<Term, 2> terms{};
  if (!firstIsAPole)
  {
    const SeriesSum sum = powerSeries(a, b, 1.0 - m, w, true);
    if (!sum.converged) return {};
    terms[0] = termOf(c, m, c - a, c - b, logPrefactor, sum);
  }
  if (!secondIsAPole)
  {
    const SeriesSum sum = powerSeries(c - a, c - b, m + 1.0, w, true);
    if (!sum.converged) return {};
    terms[1] = termOf(c, -m, a, b, m * std::log(w) + logPrefactor, sum);
  }
  if (!terms[0].present && !terms[1].present) return {0.0, 0.0};
  double unit = terms[0].present ? terms[0].logMagnitude : terms[1].logMagnitude;
  if (terms[1].present) unit = std::max(unit, terms[1].logMagnitude);
  if (!isFiniteValue(unit)) return {};
  double value{};
  double error{};
  for (const Term& term : terms)
  {
    if (!term.present) continue;
    if (term.sign != 0.0) value += term.sign * std::exp(term.logValue - unit);
    // (the gamma functions are a few rounding units off themselves, and the exponent carries the rounding of its
    // size and of the logarithms it was added up from)
    error += std::exp(term.logMagnitude - unit) *
             (4.0 * roundingUnit + (std::fabs(logPrefactor) + std::fabs(unit) + term.largestLogGamma) *
                                       std::numeric_limits<double>::epsilon());
  }
  // Scaled back. The unit is the larger of the two terms, and where they cancel the sum is far below it: a unit
  // beyond the range of a double with a sum inside it. The exponential of the unit was taken on its own and was an
  // infinity then, which was refused, and with it the one representation that had the value:
  // 2F1(-50.5, -50.5 + 1e-5; 10.5; -1.8e6) = -3.8e305, two terms of 1e309 that leave 5e-5 of themselves, was not
  // a number. The value and the error go into the exponent with the unit there, as in 'timesPower'.
  const double scale = std::exp(unit);
  double scaledValue = value * scale;
  double scaledError = error * scale;
  if (!isFiniteValue(scale) || scale < std::numeric_limits<double>::min())
  {
    scaledValue = value == 0.0 ? 0.0 : std::copysign(std::exp(unit + std::log(std::fabs(value))), value);
    scaledError = error > 0.0 ? std::exp(unit + std::log(error)) : 0.0;
  }
  if (!isFiniteValue(scaledValue) || !isFiniteValue(scaledError)) return {};
  // Below the range of a double: a value that the terms hold is the zero it has come to; one that is what is left
  // of two terms that cancel is not known, and is no zero without an error.
  if (scaledError == 0.0 && !(std::fabs(value) > error)) return {};
  return {scaledValue, scaledError};
}

Estimate connectionFormula(double a, double b, double c, double w, double logPrefactor = 0.0)
{
  const double m = c - a - b;
  // (a term whose prefactor is zero is left out: its series can be an infinity times that zero)
  const double first = gammaRatio(c, m, c - a, c - b, 1.0, logPrefactor);
  const double second = gammaRatio(c, -m, a, b, 1.0, m * std::log(w) + logPrefactor);
  // That holds for the zero of a pole in the denominator. A ratio that is nought, or among the smallest numbers
  // where it has lost its digits, because it is below the range of a double is another matter: its series may be
  // as large as the ratio is small, and the term the size of the other one, which it cancels. It was left out
  // like the first kind, and what came out was the other term alone with the error of that term:
  // 2F1(-100.5, 100000.75; 100000.5; 300/301) = 7.4e-250 came out as -3.0e-203, and through Pfaff's
  // transformation 2F1(-100.5, -0.25; 100000.5; -300) = 0.914 as -3.8e46. The two terms are then put together in
  // the exponent, where neither is lost and the error is that of both.
  {
    const bool firstIsAPole = isNonPositiveInteger(c - a) || isNonPositiveInteger(c - b);
    const bool secondIsAPole = isNonPositiveInteger(a) || isNonPositiveInteger(b);
    const bool numeratorPole = isNonPositiveInteger(c) || isNonPositiveInteger(m) || isNonPositiveInteger(-m);
    // The same holds the other way round: a ratio beyond the range of a double with a series that brings it back,
    // and a ratio that is an ordinary number with a series beyond the range, which the ratio brings back. The
    // first was an infinity and the second a series that had not converged, and either way there was no estimate:
    // 2F1(5.3, 1e8 + 400; 1e8; 0.99999) = 4.65e27 is a ratio of 1e-303, an ordinary number, times a polynomial of
    // 1e330, and was not a number. (A series beyond the range is one that 'powerSeries' kept with a power of two.)
    const auto belowTheRange = [](double ratio) { return std::fabs(ratio) < std::numeric_limits<double>::min(); };
    const auto outOfRange = [&](double ratio) { return belowTheRange(ratio) || !isFiniteValue(ratio); };
    if (!numeratorPole && ((!firstIsAPole && outOfRange(first)) || (!secondIsAPole && outOfRange(second))))
    {
      return connectionFormulaInLogarithms(a, b, c, w, logPrefactor, firstIsAPole, secondIsAPole);
    }
    SeriesSum firstSum{};
    SeriesSum secondSum{};
    if (first != 0.0)
    {
      firstSum = powerSeries(a, b, 1.0 - m, w, true);
      if (!firstSum.converged) return {};
    }
    if (second != 0.0)
    {
      secondSum = powerSeries(c - a, c - b, m + 1.0, w, true);
      if (!secondSum.converged) return {};
    }
    if (firstSum.logScale != 0.0 || secondSum.logScale != 0.0)
    {
      // (with a pole in the numerator there is no logarithm to take, and no estimate as before)
      if (numeratorPole) return {};
      return connectionFormulaInLogarithms(a, b, c, w, logPrefactor, firstIsAPole, secondIsAPole);
    }
    // (the gamma functions are a few rounding units off themselves)
    const double value = first * firstSum.value + second * secondSum.value;
    const double error = std::fabs(first) * firstSum.magnitude + std::fabs(second) * secondSum.magnitude;
    return {value, (4.0 * roundingUnit + std::fabs(logPrefactor) * std::numeric_limits<double>::epsilon()) * error};
  }
}

// the logarithmic forms (A&S 15.3.10-12) of the connection formula, for c - a - b the integer 'integerM'
// Whether x - k, for an integer k, is the number the subtraction gives: x is an integer and a fraction, the integer
// less k is exact, and the fraction has to be a multiple of the spacing of the doubles at x - k. (Not as
// '(x - k) + k == x': the tests and the library are compiled with -ffast-math, which takes that for true.)
bool shiftIsExact(double x, double k)
{
  const double nearest = std::round(x);
  const double fraction = x - nearest;
  if (fraction == 0.0) return true;
  const double shifted = (nearest - k) + fraction;
  if (shifted == 0.0 || !isFiniteValue(shifted)) return false;
  return std::fmod(fraction, std::ldexp(1.0, std::ilogb(shifted) - 52)) == 0.0;
}

// ('logPrefactor' as in the connection formula)
//
// The two sums are multiplied by a ratio of gamma functions each, and a sum whose ratio is zero is left out: at a
// pole of a gamma function in its denominator the term is truly not there. A ratio that is zero, or among the
// smallest numbers where it has lost its digits, because it is below the range of a double is another matter, as
// it is in the connection formula: its sum may be as large as the ratio is small. It was left out like the first
// kind, and what came out was the other sum alone with the error of that sum:
// 2F1(-100.5, 100000.5; 100000; 0.9991) = -9.5e-308 is a finite sum of -5.7e-307, whose ratio is 1e-347, and a
// logarithmic sum of 4.8e-307, and came out as the second of them. With such a ratio, or one beyond the range the
// other way, the logarithm of the larger of the two is taken out of both ('rescaled' for the pass that does so) and
// the result is scaled back in the exponent. A ratio that is below the range even then is summed on its own and
// put together with its sum in the exponent: nought next to the other one, unless its sum is that large.
Estimate logarithmicFormula(double a, double b, double c, double w, double integerM, double logPrefactor = 0.0,
                            bool rescaled = false)
{
  // (c - a - b was converted to an int whatever its size, which is not defined beyond the range of one, and the
  // finite sum has that many terms: for more than a million of them this form is not taken, and the others are)
  if (!(std::fabs(integerM) <= 1.0e6)) return {};
  const double logW = std::log(w);
  const double k = std::fabs(integerM);
  const double signOfPower = std::fmod(k, 2.0) == 0.0 ? 1.0 : -1.0;  // (-1)^k

  // Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3)) exp(logScale) times 'sign', with the sign and the
  // logarithm of its magnitude next to it. (The gamma functions through 'gammaRatio', with the 1 / k! of the
  // logarithmic sum among them: taken one by one, Gamma(c) is an infinity from c = 172 on and the reciprocals of the
  // others zero.) Without a ratio, at a pole of its denominator, there is nothing to sum: up to a million terms of
  // zero were.
  struct Ratio
  {
    double value{};
    double sign{1.0};
    double logMagnitude{};
    bool pole{true};
  };
  const auto ratioOf = [](double n1, double n2, double d1, double d2, double d3, double logScale, double sign = 1.0)
  {
    Ratio ratio;
    ratio.pole = isNonPositiveInteger(d1) || isNonPositiveInteger(d2) || isNonPositiveInteger(d3);
    if (ratio.pole) return ratio;
    ratio.value = sign * gammaRatio(n1, n2, d1, d2, d3, logScale);
    ratio.sign = sign * signOfGamma(n1) * signOfGamma(n2) * signOfGamma(d1) * signOfGamma(d2) * signOfGamma(d3);
    ratio.logMagnitude = logGammaQuotient({n1, n2}, {d1, d2, d3}).value + logScale;
    return ratio;
  };

  // the ratio of the finite sum and that of the logarithmic sum, and the parameters the two sums are taken at
  Ratio finiteRatio{};
  Ratio logarithmicRatio{};
  double finiteShift = 0.0;
  double logarithmicShift = 0.0;
  if (integerM >= 0.0)
  {
    if (k > 0.0) finiteRatio = ratioOf(k, c, a + k, b + k, 1.0, logPrefactor);
    // (-w)^k is taken into the prefactor, as w^m is in the connection formula: for 2F1(250, 250; 1000; 0.99999)
    // the prefactor alone is beyond the range of a double and w^500 below it
    logarithmicRatio = ratioOf(c, 1.0, a, b, k + 1.0, k * logW + logPrefactor);
    logarithmicShift = k;
  }
  else
  {
    finiteRatio = ratioOf(k, c, a, b, 1.0, -k * logW + logPrefactor);
    finiteShift = -k;
    // Gamma(c) / (Gamma(a - k) Gamma(b - k) k!). Where a - k or b - k is not the number the subtraction gives (the
    // low bits of a parameter next to a non-positive integer, a = -5 + 2^-50, are lost at -25) the gamma function
    // is taken at the parameter itself, 1 / Gamma(x - k) = (x - 1) (x - 2) ... (x - k) / Gamma(x): the distance to
    // the pole is all of 1 / Gamma there, and at the rounded argument it was a pole, a prefactor of zero, and the
    // whole logarithmic series left out (2F1(-5 + 2^-50, 28; 3 + 2^-50; 0.7) = -186.11 came out as -6.9e-12 with
    // an error estimate of a few rounding units). The product as a sum of logarithms: (k!)^2 leaves the range of a
    // double from k = 86 on.
    if (shiftIsExact(a, k) && shiftIsExact(b, k))
    {
      logarithmicRatio = ratioOf(c, 1.0, a - k, b - k, k + 1.0, logPrefactor);
    }
    else
    {
      double logProduct = 0.0;
      double signOfProduct = 1.0;
      bool pole = false;
      for (double j = 1.0; j <= k && !pole; j += 1.0)
      {
        for (const double factor : {a - j, b - j})
        {
          // (the logarithm of zero is not taken: the infinity it gives is no number the compiler has to keep)
          if (factor == 0.0)
          {
            pole = true;
            break;
          }
          if (factor < 0.0) signOfProduct = -signOfProduct;
          logProduct += std::log(std::fabs(factor));
        }
      }
      if (!pole) logarithmicRatio = ratioOf(c, 1.0, a, b, k + 1.0, logProduct + logPrefactor, signOfProduct);
    }
  }

  // Both ratios at a pole of their denominators: a or b is a non-positive integer at or below -k (or any, for a
  // negative c - a - b), and then the digamma functions of the logarithmic sum are at their poles as well, in the
  // term where the Pochhammer symbol next to them first is nought. The product has a limit, which is not nought
  // and which this form does not work out; with both sums left out it gave nought with an error of nought, the
  // most certain of answers, and the forms that do have the value were not asked:
  // 2F1(1.5, 1.5; -999999.5; -10) = 1.0000225, which reaches here from the transformation z -> z / (z - 1) as a
  // polynomial of a degree above a million, came out as 0. No estimate.
  if (finiteRatio.pole && logarithmicRatio.pole) return {};

  const auto outOfRange = [](const Ratio& ratio)
  {
    return !ratio.pole &&
           (!isFiniteValue(ratio.value) || std::fabs(ratio.value) < std::numeric_limits<double>::min());
  };
  if (!rescaled && (outOfRange(finiteRatio) || outOfRange(logarithmicRatio)))
  {
    double unit = std::numeric_limits<double>::lowest();
    if (!finiteRatio.pole) unit = std::max(unit, finiteRatio.logMagnitude);
    if (!logarithmicRatio.pole) unit = std::max(unit, logarithmicRatio.logMagnitude);
    // (a pole of a gamma function in the numerator: no estimate, as before)
    if (!isFiniteValue(unit)) return {};
    const Estimate scaled = logarithmicFormula(a, b, c, w, integerM, logPrefactor - unit, true);
    if (!scaled.valid) return {};
    // (the pass has the rounding of its own exponent in its error; that of the unit is added by 'timesPower')
    return timesPower(1.0, 0.0, scaled.value, scaled.error, unit);
  }

  double value{};
  double error{};
  // 'sign' times the ratio times its sum, which 'sumWith' gives with the ratio taken into its terms
  const auto add = [&](const Ratio& ratio, double sign, const auto& sumWith)
  {
    if (ratio.pole) return true;
    if (!isFiniteValue(ratio.value)) return false;
    if (std::fabs(ratio.value) >= std::numeric_limits<double>::min())
    {
      const SeriesSum sum = sumWith(ratio.value);
      if (!sum.converged) return false;
      value += sign * sum.value;
      error += sum.magnitude;
      return true;
    }
    // (only in the rescaled pass: the sum with the sign alone, and the ratio in the exponent with it)
    const SeriesSum sum = sumWith(ratio.sign);
    if (!sum.converged || !isFiniteValue(sum.value) || !isFiniteValue(sum.magnitude)) return false;
    if (sum.value != 0.0)
      value += sign * std::copysign(std::exp(ratio.logMagnitude + std::log(std::fabs(sum.value))), sum.value);
    if (sum.magnitude > 0.0) error += std::exp(ratio.logMagnitude + std::log(sum.magnitude));
    return true;
  };
  if (!add(finiteRatio, 1.0,
           [&](double scale) { return finiteSum(a + finiteShift, b + finiteShift, k, w, scale); }))
    return {};
  if (!add(logarithmicRatio, -signOfPower, [&](double scale)
           { return logarithmicSum(a + logarithmicShift, b + logarithmicShift, k, w, scale); }))
    return {};
  if (!isFiniteValue(value) || !isFiniteValue(error)) return {};
  return {value, (4.0 * roundingUnit + std::fabs(logPrefactor) * std::numeric_limits<double>::epsilon()) * error};
}

Estimate better(const Estimate& first, const Estimate& second)
{
  if (!first.valid) return second;
  if (!second.valid) return first;
  return second.relativeError() < first.relativeError() ? second : first;
}

// 2F1(a, b; c; z) for 1/2 < z < 1 from the connection formula in 1 - z (A&S 15.3.6), and its logarithmic forms
// (15.3.10-12) when c - a - b is an integer. It takes w = 1 - z, which the caller forms without cancellation.
// Close to an integer the two terms of 15.3.6 cancel to the rounding of Gamma(c - a - b), while the logarithmic
// form taken at that integer is off by the distance to it: both are worked out there, each with its error.
// 'logPrefactor' is the logarithm of a positive factor the result is multiplied by. It goes into the exponents of
// the gamma functions of every term, where it meets the extremes it is there to cancel: with large parameters the
// gamma functions of a term are beyond the range of a double one way and the factor the other, while their
// product is an ordinary number.
Estimate hypergeometric2F1NearOne(double a, double b, double c, double w, double logPrefactor = 0.0)
{
  const double m = c - a - b;
  const double integerM = std::round(m);
  const double distance = std::fabs(m - integerM);
  if (distance == 0.0) return logarithmicFormula(a, b, c, w, integerM, logPrefactor);
  const Estimate connection = connectionFormula(a, b, c, w, logPrefactor);
  if (distance > 1.0e-6) return connection;
  Estimate logarithmic = logarithmicFormula(a, b, c, w, integerM, logPrefactor);
  if (!logarithmic.valid) return connection;
  // (the derivative of the function to c - a - b, by the size of its terms)
  logarithmic.error += distance *
                       (logarithmic.error /
                        (4.0 * roundingUnit + std::fabs(logPrefactor) * std::numeric_limits<double>::epsilon())) *
                       (1.0 + std::fabs(std::log(w)) + std::log1p(std::fabs(a) + std::fabs(b) + std::fabs(c)));
  return better(connection, {logarithmic.value, logarithmic.error});
}

// the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ...
double signOfGamma(double x) { return (x < 0.0 && std::fmod(std::floor(x), 2.0) != 0.0) ? -1.0 : 1.0; }

// ln Gamma(y + d) - ln Gamma(y) for y and y + d above a thousand, from Stirling's series with the part that
// cancels taken out of it: (y - 1/2) ln(1 + d / y) + d ln(y + d) - d and the difference of the corrections. The
// two logarithms of the gamma functions themselves are of the size of y ln y, and their difference of d ln y: for
// a y beyond 2^53 the two arguments are one number, and the difference was nought.
// It holds for a d of at most half of y in size ('gammaArgumentsAreClose'), which keeps y + d large as well; for
// a d near -y the sum is nought or negative and the logarithms have no value. (The reciprocals are cubed, not the
// arguments, whose cube is beyond the range of a double from 1e103 on.)
double logGammaDifferenceOfLargeArguments(double y, double d)
{
  const double shifted = y + d;
  const double inverse = 1.0 / y;
  const double inverseShifted = 1.0 / shifted;
  const double corrections = (inverseShifted - inverse) / 12.0 -
                             (inverseShifted * inverseShifted * inverseShifted - inverse * inverse * inverse) / 360.0;
  return ((y - 0.5) * std::log1p(d / y) - d) + d * std::log(shifted) + corrections;
}

// whether ln Gamma(y + d) - ln Gamma(y) is taken as one, by 'logGammaDifferenceOfLargeArguments'
bool gammaArgumentsAreClose(double y, double d) { return y > 1.0e3 && std::fabs(d) <= 0.5 * y; }

// Chu-Vandermonde: 2F1(-m, q; c; 1) = (c - q)_m / (c)_m for a degree m, with c no non-positive integer above -m.
// It was the product of the m quotients (c - q + k) / (c + k) as they come. The product leaves the range of a
// double on its way where the quotients are first above one in size and then below it, or the other way round,
// while the value is an ordinary number (2F1(-1600, 1500.25; 1/2; 1) = 6.9e-163 passes 1e451 after 750 factors,
// and 2F1(-1200, -800.25; -1000.5; 1) = 0.042 passes 1e-458), and from a degree of 2^53 on k + 1 is k and the loop
// did not end.
// The product is now kept as a mantissa and an exponent, and is taken up to a degree of a million. Beyond that the
// two Pochhammer symbols are written with gamma functions, each as its sign, the gamma function of the size of
// the degree and the rest: where c - q + m and c + m are both positive the two large ones are Gamma(c - q + m)
// and Gamma(c + m), whose quotient is taken as one ('logGammaDifferenceOfLargeArguments', they differ by -q), and
// likewise where both symbols are of negative factors only. (Where the two are of different kinds, c or q of the
// size of such a degree, the gamma functions are taken one by one, and the digits that the logarithm of the gamma
// function of the degree has are lost: a degree beyond 1e15 leaves none.)
// The rest of two symbols of positive factors only, Gamma(c) / Gamma(c - q), is taken as one in the same way where
// c is large: it was the difference of two logarithms of gamma functions, which for a c of 1e18 are one number,
// so that the q ln c of the rest was missing next to the -q ln(c + m) of the large part, and
// 2F1(-2e6, 1; 1e18; 1) = 1 - 2e-12 came out as 1e-18.
double chuVandermonde(double m, double q, double c)
{
  constexpr double longestProduct = 1.0e6;
  if (m <= longestProduct)
  {
    double mantissa = 1.0;
    long long exponent = 0;
    for (double k = 0.0; k < m; k += 1.0)
    {
      const double factor = c - q + k;
      if (factor == 0.0) return 0.0;
      mantissa *= factor / (c + k);
      if (!isFiniteValue(mantissa)) return mantissa;
      const double size = std::fabs(mantissa);
      if (size > 0x1p+500 || size < 0x1p-500)
      {
        int shift = 0;
        mantissa = std::frexp(mantissa, &shift);
        exponent += shift;
      }
    }
    return std::ldexp(mantissa, static_cast<int>(std::clamp(exponent, -100000LL, 100000LL)));
  }

  // (x)_m as its sign, the argument of its large gamma function (in the numerator) and the logarithm of the rest;
  // for a symbol of factors of one sign, the rest is one gamma function in the denominator, of argument 'below'
  struct Pochhammer
  {
    double sign{1.0};
    double large{};
    double rest{};
    double below{};
    bool zero{false};
    bool reflected{false};
    bool single{false};
  };
  const auto pochhammer = [m](double x)
  {
    Pochhammer symbol;
    if (x > 0.0)
    {
      symbol.large = x + m;
      symbol.below = x;
      symbol.rest = -std::lgamma(x);
      symbol.single = true;
    }
    else if (x + m <= 0.0)
    {
      // every factor is negative: (x)_m = (-1)^m (1 - x - m)_m = (-1)^m Gamma(1 - x) / Gamma(1 - x - m)
      symbol.sign = std::fmod(m, 2.0) != 0.0 ? -1.0 : 1.0;
      symbol.large = 1.0 - x;
      // 1 - x - m, with x + m taken first: that sum is of two numbers of opposite sign and of sizes within a
      // factor of two of each other wherever its size matters, and is exact there. As (1 - m) - x the one was lost
      // in 1 - m for a degree beyond 2^53 (1 - 1e16 is -1e16), and the gamma function below was taken one off its
      // argument: 2F1(-1e16, 2; -1e16 - 4; 1) = 3.33e30 came out as 5e30, and with c = -1e16 the argument was
      // nought, a pole. The sum is kept in a variable the compiler has to store, so that the fast-math flags
      // do not put the terms back in the other order.
      const volatile double sum = x + m;
      symbol.below = 1.0 - sum;
      symbol.rest = -std::lgamma(symbol.below);
      symbol.reflected = true;
      symbol.single = true;
    }
    else if (x == std::floor(x))
    {
      symbol.zero = true;  // (one of the factors is nought)
    }
    else
    {
      // j negative factors, then m - j positive ones: (x)_j = (-1)^j Gamma(1 - x) / Gamma(1 - x - j), and
      // (x + j)_(m - j) = Gamma(x + m) / Gamma(x + j)
      const double j = std::floor(-x) + 1.0;
      symbol.sign = std::fmod(j, 2.0) != 0.0 ? -1.0 : 1.0;
      symbol.large = x + m;
      // (1 - x - j is in (0, 1): the fraction of -x. As (1 - x) - j it is nought for an x between -2^-53 and 0,
      // where 1 - x is one: the logarithm of the gamma function is an infinity there, and the symbol nought. It
      // is taken as -x less its floor, one subtraction, which a build that is free to regroup a sum cannot turn
      // back into that.)
      const double fraction = -x - std::floor(-x);
      symbol.rest = std::lgamma(1.0 - x) - std::lgamma(fraction) - std::lgamma(x + j);
    }
    return symbol;
  };
  const Pochhammer numerator = pochhammer(c - q);
  const Pochhammer denominator = pochhammer(c);
  if (numerator.zero) return 0.0;
  // (the arguments of the two symbols differ by -q, and by q where both are of negative factors only)
  const bool together = numerator.reflected == denominator.reflected;
  const double difference = numerator.reflected ? q : -q;
  double logLarge{};
  if (together && gammaArgumentsAreClose(denominator.large, difference))
  {
    logLarge = logGammaDifferenceOfLargeArguments(denominator.large, difference);
  }
  else
  {
    logLarge = std::lgamma(numerator.large) - std::lgamma(denominator.large);
  }
  double logRest = numerator.rest - denominator.rest;
  if (together && numerator.single && denominator.single && gammaArgumentsAreClose(denominator.below, difference))
  {
    logRest = -logGammaDifferenceOfLargeArguments(denominator.below, difference);
  }
  return numerator.sign * denominator.sign * std::exp(logLarge + logRest);
}
}  // namespace

// 2F1(a, b; c; z) for real z <= 1: the power series for |z| <= 1/2 (and for a terminating series), Pfaff's
// transformation 2F1(a, b; c; z) = (1 - z)^(-a) 2F1(a, c - b; c; z / (z - 1)) for z < -1/2, and the connection
// formula in 1 - z for 1/2 < z < 1. (Gosper's recurrence, used before for |z| > 1/2, diverges for
// 2 sqrt(2) - 2 < z < 1 and z <= -4.)
// Each of these loses digits for some parameters (the connection formula for large ones, where its two terms are
// of the size of Gamma(c) and cancel: 2F1(1, 200; 205; 0.8) = 4.56 came out as 4.85e10; an alternating series
// where a parameter is negative and another large). Every representation is therefore summed along with the
// magnitudes of its terms, and where the one tried first has lost digits the others that hold at that z are worked
// out too -- the series itself, which converges for every |z| < 1, Euler's transformation
// (1 - z)^(c - a - b) 2F1(c - a, c - b; c; z), and Pfaff's with either parameter -- and the one that lost the
// fewest is returned.
double hypergeometric2F1(double a, double b, double c, double z)
{
  if (!isFiniteValue(a) || !isFiniteValue(b) || !isFiniteValue(c) || !isFiniteValue(z))
    return std::numeric_limits<double>::quiet_NaN();

  // a polynomial first, for every z: it ends before a pole of c at a non-positive integer below a or b, where the
  // series (taken first for |z| <= 1/2) divided 0 by 0, as for 2F1(-1, 2; -2; z)
  if (isNonPositiveInteger(a) || isNonPositiveInteger(b))
  {
    if (z == 0.0) return 1.0;
    // 'p' = -m the parameter that ends the series first, 'q' the other
    double p = a;
    double q = b;
    if (!isNonPositiveInteger(p) || (isNonPositiveInteger(q) && q > p)) std::swap(p, q);
    const double m = -p;
    // c a non-positive integer above -m: the function is not defined (the series is taken as it is, to the pole)
    if (isNonPositiveInteger(c) && -c < m) return hypergeometric(a, b, c, z);

    // The polynomial was summed as it stands, without a look at what it lost: its terms alternate for z > 0 and
    // are far larger than their sum for a high degree (2F1(-60, 60; 60; 1/2) = 8.7e-19 came out as -4.4e-7, and
    // 2F1(-60, 1; 1; 1) = 0 as 3.3). It is now one of the representations among which the one that lost the
    // fewest digits is taken, as for the function that does not end.
    if (z == 1.0)
    {
      // Chu-Vandermonde: 2F1(-m, q; c; 1) = (c - q)_m / (c)_m, a product without a sum
      return chuVandermonde(m, q, c);
    }
    Estimate best = seriesEstimate(1.0, p, q, c, z);
    if (best.relativeError() <= 1.0e3 * std::numeric_limits<double>::epsilon()) return best.value;
    // Pfaff: (1 - z)^m 2F1(-m, c - q; c; z / (z - 1)), a polynomial as well, of terms of one sign for z < 1
    // where c - q and c are positive
    // (the power through 'timesPower': on its own it leaves the range of a double for a high degree, see there)
    best = better(best, poweredSeriesEstimate(1.0 - z, m, p, c - q, c, z / (z - 1.0)));
    // (and for z above 1/2, where z / (z - 1) is beyond one, the same sum from its last term down)
    if (z > 0.5) best = better(best, pfaffPolynomialFromItsEnd(m, c - q, c, z));
    if (best.relativeError() <= 1.0e3 * std::numeric_limits<double>::epsilon()) return best.value;
    // Euler: (1 - z)^(c + m - q) 2F1(c + m, c - q; c; z), a series, for |z| < 1 (a polynomial too where c - q is
    // a non-positive integer)
    // Not for c a non-positive integer (at or below -m here). The polynomial and Pfaff's are finite sums of
    // rational terms in c with (c)_m in the denominator, which is not zero; Euler's series is not: c + m is a
    // non-positive integer too and ends it at -(c + m), before the pole of c, and what the terms beyond the pole
    // add up to in the limit is left out. 2F1(-40, -45; -42; 1/2) = 2.44e-13 came out as half of that, with an
    // error estimate of the rounding that took it over Pfaff's, which is right.
    if (!isNonPositiveInteger(c) && (std::fabs(z) < 1.0 || (z < 1.0 && isNonPositiveInteger(c - q))))
    {
      best = better(best, poweredSeriesEstimate(1.0 - z, c + m - q, c + m, c - q, c, z));
    }
    return best.valid ? best.value : hypergeometric(a, b, c, z);
  }

  const double mu = c - a - b;
  if (z == 1.0)
  {
    // the connection formula below takes log(1 - z); at z = 1 Gauss's theorem gives Gamma(c) Gamma(c-a-b) / (Gamma(c-a)
    // Gamma(c-b)) for c - a - b > 0 and the function is unbounded for c - a - b <= 0, with the sign of its prefactor
    // Gamma(c) Gamma(a+b-c) / (Gamma(a) Gamma(b)) (of -Gamma(c) log(1-z) / (Gamma(a) Gamma(b)) for c - a - b = 0)
    // (with the reciprocals of the gamma functions below, which are zero at their poles: for c - a or c - b a
    // non-positive integer the value is zero, where the division by the gamma function at its pole gave a NaN)
    if (mu > 0.0) return gammaRatio(c, mu, c - a, c - b);
    // (only the sign of that prefactor is used: the gamma functions themselves are infinities from 172 on, and
    // their quotient was not a number for a = b = 180, c = 200)
    const double sign = signOfGamma(c) * (mu < 0.0 ? signOfGamma(-mu) : 1.0) * signOfGamma(a) * signOfGamma(b);
    return std::copysign(std::numeric_limits<double>::infinity(), sign);
  }
  if (z > 1.0) return std::numeric_limits<double>::quiet_NaN();
  if (z == 0.0) return 1.0;

  // The representations that hold at this z, the one that converges fastest and is the best conditioned for
  // ordinary parameters first. One that has lost no more than three digits is taken as it is.
  const double acceptedRelativeError = 1.0e3 * std::numeric_limits<double>::epsilon();
  std::vector<std::function<Estimate()>> representations;
  const auto direct = [&] { return seriesEstimate(1.0, a, b, c, z); };
  // (the powers of 1 - z of the transformations below through 'timesPower': worked out on their own they are
  // zero where they are below the range of a double, and the estimate with them)
  const auto euler = [&] { return poweredSeriesEstimate(1.0 - z, mu, c - a, c - b, c, z); };
  // Pfaff with 'first': z' = z / (z - 1), and its distance from 1 is 1 / (1 - z), formed as that: as 1 - z' it lost
  // the digits of |z| and was exactly 1 (an infinity, at z' = 1) for z below -2^53, where the function decays as
  // (-z)^-min(a, b)
  const auto pfaff = [&](double first, double second)
  {
    const double zPfaff = z / (z - 1.0);
    // (the transformed series is a polynomial where c - 'second' is a non-positive integer, and is summed as one
    // where its degree allows: c - 'second' is such an integer for every 'second' beyond 2^53, and for a large one
    // that is an integer, parameters as ordinary as a = 1/2, b = 1e10, c = 1, whose polynomial of 1e10 terms was
    // summed where the form next to one has the value in three hundred)
    if (zPfaff <= 0.5 || (isNonPositiveInteger(c - second) && second - c <= longestPolynomial))
    {
      return poweredSeriesEstimate(1.0 - z, -first, first, c - second, c, zPfaff);
    }
    // The function next to one and the power of 1 - z, each on its own where the first is an ordinary number.
    // Where it is not (a gamma function of the connection formula beyond the range of a double, an infinity; or
    // all of them below it, a zero that is not one, or a sum that has lost digits to the smallest numbers) the
    // power may bring it back, and is taken into the exponents of those gamma functions:
    // 2F1(100.5, 101.5; 100000.5; -1e4) = 1.09e-83 is a factor beyond 1e340 times (1e4)^-100.5, and was not a
    // number; 2F1(-100.5, -0.25; 100000.5; -1e5) = -1.58e156 is terms below 1e-340 times (1e5)^100.5.
    // The two are taken apart only where the power is an ordinary number as well. With a power beyond the range
    // the function next to one was still worked out without it, and taken where it came out above the smallest
    // numbers: but one of the two terms of the connection formula may have a gamma ratio below the range, a zero
    // that is left out, while the other is an ordinary number. The power brings the term that was left out back
    // (its series is large), and the estimate of one term, put together with the power in the exponent, was a
    // finite number with a small error estimate and nothing of the function: 2F1(-130.5, -0.25; 100000.5; -300)
    // = 0.883 came out as -9.7e32. Such a power goes into the exponents of the gamma functions from the start.
    const double w = 1.0 / (1.0 - z);
    const double power = std::pow(1.0 - z, -first);
    if (isFiniteValue(power) && power >= std::numeric_limits<double>::min())
    {
      const Estimate estimate = hypergeometric2F1NearOne(first, c - second, c, w);
      constexpr double smallestWithEveryDigit =
          std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
      if (estimate.valid && std::fabs(estimate.value) >= smallestWithEveryDigit)
      {
        return timesPower(1.0 - z, -first, estimate.value, estimate.error);
      }
    }
    return hypergeometric2F1NearOne(first, c - second, c, w, -first * std::log(1.0 - z));
  };
  // (for z' beyond 1/2 also by its series, which converges slowly there but does not cancel for positive parameters)
  // It is the last one tried, and where the others have lost their digits (the forms next to one cancel for a
  // large c: 2F1(0.9, -23.8; 694539; -6509) = 1.249 came out of them as -4.9e11) it is given the terms it needs,
  // some 40 / (1 - z') of them: five million, which reaches z = -1e5.
  const auto pfaffSeries = [&](double first, double second)
  { return poweredSeriesEstimate(1.0 - z, -first, first, c - second, c, z / (z - 1.0), 5.0e6); };

  if (z > 0.5)
  {
    representations = {[&] { return hypergeometric2F1NearOne(a, b, c, 1.0 - z); }, direct, euler};
  }
  else if (z > 0.0)
  {
    representations = {direct, euler, [&] { return pfaff(a, b); }, [&] { return pfaff(b, a); }};
  }
  else
  {
    // For z < 0 the series alternates, and with large positive a and b its terms grow far beyond its sum before
    // they fall (2F1(60, 60; 65; -1/2) = 1.7e-10 from terms of 1e14: the sum came out as 0.025). Pfaff's
    // transformation turns it into a series of positive terms in z / (z - 1) where its parameters a, c - b and c
    // are positive. It is taken with the smaller of a and b first, so that (1 - z)^(-a) does not underflow while
    // w^(b - a) in the connection formula overflows (0 * inf) for a > b; with one of them negative and the other
    // positive with the positive one first, whose transformed series has terms of one sign from its second on
    // (2F1(-3/2, 100; -1/2; -0.4) = -900.16 came out of the direct series as -2064.9).
    double first = std::min(a, b);
    double second = std::max(a, b);
    if (first < 0.0 && second > 0.0) std::swap(first, second);
    representations = {[&, first, second] { return pfaff(first, second); },
                       [&, first, second] { return pfaff(second, first); }};
    if (z > -1.0)
    {
      representations.push_back(direct);
      representations.push_back(euler);
    }
    if (z < -1.0)
    {
      representations.push_back([&, first, second] { return pfaffSeries(first, second); });
      representations.push_back([&, first, second] { return pfaffSeries(second, first); });
    }
  }

  Estimate best{};
  for (const std::function<Estimate()>& representation : representations)
  {
    const Estimate estimate = representation();
    if (estimate.relativeError() <= acceptedRelativeError) return estimate.value;
    best = better(best, estimate);
  }
  return best.valid ? best.value : std::numeric_limits<double>::quiet_NaN();
}
