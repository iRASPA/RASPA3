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

// Note convergence restrictions: abs(x) < 1 and c not a negative integer or zero
// the direct series sum_n (a)_n (b)_n / (c)_n x^n / n!, which converges for |x| < 1 (and for a terminating series)
double hypergeometric(double a, double b, double c, double x)
{
  // (a polynomial is summed to its end: stopped after 2000 terms, 2F1(-10000, 1; 5500; -1) was 34000 times too
  // small)
  const auto degree = [](double parameter)
  { return parameter <= 0.0 && parameter == std::floor(parameter) ? -parameter : 0.0; };
  const double terms = std::max({2000.0, degree(a) + 1.0, degree(b) + 1.0});
  double term = 1.0;
  double value = 1.0;

  for (double n = 0.0; n < terms; n += 1.0)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0) break;
    // the ratio of successive terms tends to x, but for large a or b the early terms grow before they decay
    const double ratio = (a + n) * (b + n) * x / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0) break;
    value += term;
    // (the rest of the series is below term * bound / (1 - bound), see 'laterRatiosBound')
    const double bound = laterRatiosBound(a, b, c, x, n);
    if (bound < 1.0 &&
        std::fabs(term) * bound <= std::numeric_limits<double>::epsilon() * (1.0 - bound) * std::fabs(value))
      break;
  }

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
      if (isFiniteValue(scale) && scale >= std::numeric_limits<double>::min()) return ratio * scale;
    }
  }
  // (the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ...)
  const auto sign = [](double x) { return (x < 0.0 && std::fmod(std::floor(x), 2.0) != 0.0) ? -1.0 : 1.0; };
  return sign(n1) * sign(n2) * sign(d1) * sign(d2) * sign(d3) *
         std::exp(std::lgamma(n1) + std::lgamma(n2) - std::lgamma(d1) - std::lgamma(d2) - std::lgamma(d3) + logScale);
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
};

// the series sum_n (a)_n (b)_n / (c)_n z^n / n! for |z| < 1 (and a terminating one)
SeriesSum powerSeries(double a, double b, double c, double z)
{
  // (a polynomial is summed to its end, whatever its degree)
  const double maximumNumberOfTerms =
      std::max({200000.0, isNonPositiveInteger(a) ? 1.0 - a : 0.0, isNonPositiveInteger(b) ? 1.0 - b : 0.0});
  double term = 1.0;
  double value = 1.0;
  double magnitude = 1.0;
  for (double n = 0.0; n < maximumNumberOfTerms; n += 1.0)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0) return {value, magnitude, true};
    const double ratio = (a + n) * (b + n) * z / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0) return {value, magnitude, true};
    value += term;
    magnitude += std::fabs(term);
    if (!isFiniteValue(value)) return {value, magnitude, false};
    // the ratio of successive terms tends to z: the rest of the series is below term * bound / (1 - bound), with
    // the bound on every later ratio of 'laterRatiosBound' (the ratio of this term alone says nothing of them)
    const double bound = laterRatiosBound(a, b, c, z, n);
    if (bound < 1.0 &&
        std::fabs(term) <= std::numeric_limits<double>::epsilon() * (1.0 - bound) *
                               std::max(std::fabs(value), std::numeric_limits<double>::epsilon() * magnitude))
    {
      return {value, magnitude, true};
    }
  }
  return {value, magnitude, false};
}

// prefactor * 2F1(a, b; c; z) from the series
Estimate seriesEstimate(double prefactor, double a, double b, double c, double z)
{
  if (!(std::fabs(z) < 1.0) && !isNonPositiveInteger(a) && !isNonPositiveInteger(b)) return {};
  const SeriesSum sum = powerSeries(a, b, c, z);
  const double value = prefactor * sum.value;
  if (!sum.converged) return {};
  return {value, roundingUnit * std::fabs(prefactor) * sum.magnitude};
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
Estimate connectionFormula(double a, double b, double c, double w)
{
  const double m = c - a - b;
  // (a term whose prefactor is zero is left out: its series can be an infinity times that zero)
  const double first = gammaRatio(c, m, c - a, c - b);
  const double second = gammaRatio(c, -m, a, b, 1.0, m * std::log(w));
  double value{};
  double error{};
  if (first != 0.0)
  {
    const SeriesSum sum = powerSeries(a, b, 1.0 - m, w);
    if (!sum.converged) return {};
    value += first * sum.value;
    error += std::fabs(first) * sum.magnitude;
  }
  if (second != 0.0)
  {
    const SeriesSum sum = powerSeries(c - a, c - b, m + 1.0, w);
    if (!sum.converged) return {};
    value += second * sum.value;
    error += std::fabs(second) * sum.magnitude;
  }
  // (the gamma functions are a few rounding units off themselves)
  return {value, 4.0 * roundingUnit * error};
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

Estimate logarithmicFormula(double a, double b, double c, double w, double integerM)
{
  // (the gamma functions through 'gammaRatio', with the 1 / k! of the logarithmic sum among them: taken one by
  // one, Gamma(c) is an infinity from c = 172 on and the reciprocals of the others zero)
  double value{};
  double error{};
  // (c - a - b was converted to an int whatever its size, which is not defined beyond the range of one, and the
  // finite sum has that many terms: for more than a million of them this form is not taken, and the others are)
  if (!(std::fabs(integerM) <= 1.0e6)) return {};
  const double logW = std::log(w);
  const double k = std::fabs(integerM);
  const double signOfPower = std::fmod(k, 2.0) == 0.0 ? 1.0 : -1.0;  // (-1)^k
  if (integerM >= 0.0)
  {
    if (k > 0.0)
    {
      // (without the factor, at a pole of its denominator, there is nothing to sum: up to a million terms of
      // zero were)
      const double factor = gammaRatio(k, c, a + k, b + k);
      if (factor != 0.0)
      {
        const SeriesSum finite = finiteSum(a, b, k, w, factor);
        value += finite.value;
        error += finite.magnitude;
      }
    }
    // (-w)^k is taken into the prefactor, as w^m is in the connection formula: for 2F1(250, 250; 1000; 0.99999)
    // the prefactor alone is beyond the range of a double and w^500 below it
    const double prefactor = gammaRatio(c, 1.0, a, b, k + 1.0, k * logW);
    if (prefactor != 0.0)
    {
      const SeriesSum logarithmic = logarithmicSum(a + k, b + k, k, w, prefactor);
      if (!logarithmic.converged) return {};
      value -= signOfPower * logarithmic.value;
      error += logarithmic.magnitude;
    }
  }
  else
  {
    const double factor = gammaRatio(k, c, a, b, 1.0, -k * logW);
    if (factor != 0.0)
    {
      const SeriesSum finite = finiteSum(a - k, b - k, k, w, factor);
      value += finite.value;
      error += finite.magnitude;
    }
    // Gamma(c) / (Gamma(a - k) Gamma(b - k) k!). Where a - k or b - k is not the number the subtraction gives (the
    // low bits of a parameter next to a non-positive integer, a = -5 + 2^-50, are lost at -25) the gamma function
    // is taken at the parameter itself, 1 / Gamma(x - k) = (x - 1) (x - 2) ... (x - k) / Gamma(x): the distance to
    // the pole is all of 1 / Gamma there, and at the rounded argument it was a pole, a prefactor of zero, and the
    // whole logarithmic series left out (2F1(-5 + 2^-50, 28; 3 + 2^-50; 0.7) = -186.11 came out as -6.9e-12 with
    // an error estimate of a few rounding units). The product as a sum of logarithms: (k!)^2 leaves the range of a
    // double from k = 86 on.
    double prefactor{};
    if (shiftIsExact(a, k) && shiftIsExact(b, k))
    {
      prefactor = gammaRatio(c, 1.0, a - k, b - k, k + 1.0);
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
      prefactor = pole ? 0.0 : signOfProduct * gammaRatio(c, 1.0, a, b, k + 1.0, logProduct);
    }
    if (prefactor != 0.0)
    {
      const SeriesSum logarithmic = logarithmicSum(a, b, k, w, prefactor);
      if (!logarithmic.converged) return {};
      value -= signOfPower * logarithmic.value;
      error += logarithmic.magnitude;
    }
  }
  if (!isFiniteValue(value) || !isFiniteValue(error)) return {};
  return {value, 4.0 * roundingUnit * error};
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
Estimate hypergeometric2F1NearOne(double a, double b, double c, double w)
{
  const double m = c - a - b;
  const double integerM = std::round(m);
  const double distance = std::fabs(m - integerM);
  if (distance == 0.0) return logarithmicFormula(a, b, c, w, integerM);
  const Estimate connection = connectionFormula(a, b, c, w);
  if (distance > 1.0e-6) return connection;
  Estimate logarithmic = logarithmicFormula(a, b, c, w, integerM);
  if (!logarithmic.valid) return connection;
  // (the derivative of the function to c - a - b, by the size of its terms)
  logarithmic.error += distance * (logarithmic.error / (4.0 * roundingUnit)) *
                       (1.0 + std::fabs(std::log(w)) + std::log1p(std::fabs(a) + std::fabs(b) + std::fabs(c)));
  return better(connection, {logarithmic.value, logarithmic.error});
}

// the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ...
double signOfGamma(double x) { return (x < 0.0 && std::fmod(std::floor(x), 2.0) != 0.0) ? -1.0 : 1.0; }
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
      double value = 1.0;
      for (double k = 0.0; k < m; k += 1.0) value *= (c - q + k) / (c + k);
      return value;
    }
    Estimate best = seriesEstimate(1.0, p, q, c, z);
    if (best.relativeError() <= 1.0e3 * std::numeric_limits<double>::epsilon()) return best.value;
    // Pfaff: (1 - z)^m 2F1(-m, c - q; c; z / (z - 1)), a polynomial as well, of terms of one sign for z < 1
    // where c - q and c are positive
    best = better(best, seriesEstimate(std::pow(1.0 - z, m), p, c - q, c, z / (z - 1.0)));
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
      best = better(best, seriesEstimate(std::pow(1.0 - z, c + m - q), c + m, c - q, c, z));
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
  const auto euler = [&] { return seriesEstimate(std::pow(1.0 - z, mu), c - a, c - b, c, z); };
  // Pfaff with 'first': z' = z / (z - 1), and its distance from 1 is 1 / (1 - z), formed as that: as 1 - z' it lost
  // the digits of |z| and was exactly 1 (an infinity, at z' = 1) for z below -2^53, where the function decays as
  // (-z)^-min(a, b)
  const auto pfaff = [&](double first, double second)
  {
    const double zPfaff = z / (z - 1.0);
    const double prefactor = std::pow(1.0 - z, -first);
    if (zPfaff <= 0.5 || isNonPositiveInteger(c - second)) return seriesEstimate(prefactor, first, c - second, c, zPfaff);
    Estimate estimate = hypergeometric2F1NearOne(first, c - second, c, 1.0 / (1.0 - z));
    if (!estimate.valid) return estimate;
    return Estimate{estimate.value * prefactor, estimate.error * std::fabs(prefactor)};
  };
  // (for z' beyond 1/2 also by its series, which converges slowly there but does not cancel for positive parameters)
  const auto pfaffSeries = [&](double first, double second)
  { return seriesEstimate(std::pow(1.0 - z, -first), first, c - second, c, z / (z - 1.0)); };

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
