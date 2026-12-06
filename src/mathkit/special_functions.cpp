module;

module special_functions;

import std;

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

// Note convergence restrictions: abs(x) < 1 and c not a negative integer or zero
// the direct series sum_n (a)_n (b)_n / (c)_n x^n / n!, which converges for |x| < 1 (and for a terminating series)
double hypergeometric(double a, double b, double c, double x)
{
  const int nMax = 2000;
  double term = 1.0;
  double value = 1.0;

  for (int n = 0; n < nMax; ++n)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0) break;
    // the ratio of successive terms tends to x, but for large a or b the early terms grow before they decay
    const double ratio = (a + n) * (b + n) * x / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0) break;
    value += term;
    if (std::fabs(ratio) < 1.0 && std::fabs(term) <= std::numeric_limits<double>::epsilon() * std::fabs(value)) break;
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

// Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2)), zero at a pole of the denominator. The plain product, except
// where an argument is beyond the range of the gamma function (171.6): there Gamma(c) is an infinity and the
// reciprocal of Gamma(c - a) zero, and their product, which is of order one, came out as NaN; it is then formed
// from the logarithms.
// (with a third factor Gamma(d3) of the denominator where one is given)
double gammaRatio(double n1, double n2, double d1, double d2, double d3 = 1.0)
{
  if (isNonPositiveInteger(d1) || isNonPositiveInteger(d2) || isNonPositiveInteger(d3)) return 0.0;
  const double largest = std::max({std::fabs(n1), std::fabs(n2), std::fabs(d1), std::fabs(d2), std::fabs(d3)});
  if (largest < 170.0)
  {
    return std::tgamma(n1) * std::tgamma(n2) * reciprocalGamma(d1) * reciprocalGamma(d2) * reciprocalGamma(d3);
  }
  // (the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ...)
  const auto sign = [](double x) { return (x < 0.0 && std::fmod(std::floor(x), 2.0) != 0.0) ? -1.0 : 1.0; };
  return sign(n1) * sign(n2) * sign(d1) * sign(d2) * sign(d3) *
         std::exp(std::lgamma(n1) + std::lgamma(n2) - std::lgamma(d1) - std::lgamma(d2) - std::lgamma(d3));
}

// psi(x) = Gamma'(x) / Gamma(x): reflection for x <= 0, the recurrence up to x >= 10 and the asymptotic series
double digamma(double x)
{
  if (x <= 0.0) return digamma(1.0 - x) - std::numbers::pi / std::tan(std::numbers::pi * x);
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
// the terms it was added up from (an infinity where a series did not converge or the value is not a number).
// 2F1 has several representations at every z, and which of them cancel depends on the parameters: the function
// below works out the ones that apply and keeps the one with the smallest estimate.
struct Estimate
{
  double value{std::numeric_limits<double>::quiet_NaN()};
  double error{std::numeric_limits<double>::infinity()};

  double relativeError() const
  {
    if (!std::isfinite(value) || !std::isfinite(error)) return std::numeric_limits<double>::infinity();
    return value != 0.0 ? error / std::fabs(value) : (error == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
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
  const int maximumNumberOfTerms = 200000;
  double term = 1.0;
  double value = 1.0;
  double magnitude = 1.0;
  for (int n = 0; n < maximumNumberOfTerms; ++n)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    if (a + n == 0.0 || b + n == 0.0) return {value, magnitude, true};
    const double ratio = (a + n) * (b + n) * z / ((c + n) * (n + 1.0));
    term *= ratio;
    if (term == 0.0) return {value, magnitude, true};
    value += term;
    magnitude += std::fabs(term);
    if (!std::isfinite(value)) return {value, magnitude, false};
    // the ratio of successive terms tends to z: the rest of the series is about term * ratio / (1 - ratio)
    if (std::fabs(ratio) < 1.0 &&
        std::fabs(term) <= std::numeric_limits<double>::epsilon() * (1.0 - std::fabs(ratio)) *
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
  // (a value beyond the range of a double is kept as that, without an error estimate)
  if (!std::isfinite(value)) return {value, std::numeric_limits<double>::infinity()};
  return {value, roundingUnit * std::fabs(prefactor) * sum.magnitude};
}

// the logarithmic sum of Abramowitz & Stegun 15.3.10-12 in w = 1 - z,
//   sum_n (a + s)_n (b + s)_n / (n! (n + m)!) w^n [ln w - psi(n + 1) - psi(n + m + 1) + psi(a + s + n) + psi(b + s +
//   n)]
// 'prefactor' multiplies the sum and is taken into its terms: with 1 / m! it is their first coefficient, and where
// the gamma functions of the prefactor are beyond the range of a double (c above 171) the two are of opposite
// extremes while their product is not.
SeriesSum logarithmicSum(double a, double b, int m, double w, double prefactor)
{
  const double logW = std::log(w);
  double term = prefactor;
  double sum{};
  double magnitude{};
  for (int n = 0; n < 100000; ++n)
  {
    if (n > 0) term *= (a + n - 1) * (b + n - 1) / (static_cast<double>(n) * static_cast<double>(n + m)) * w;
    const double psi = digamma(a + n) + digamma(b + n);
    const double value = term * (logW - digamma(n + 1.0) - digamma(n + m + 1.0) + psi);
    sum += value;
    // (the digamma functions of large arguments cancel among themselves as well)
    magnitude += std::fabs(term) * (std::fabs(logW) + std::fabs(digamma(n + 1.0)) + std::fabs(digamma(n + m + 1.0)) +
                                    std::fabs(digamma(a + n)) + std::fabs(digamma(b + n)));
    if (n > 3 && std::fabs(value) <= std::numeric_limits<double>::epsilon() * std::fabs(sum))
      return {sum, magnitude, true};
  }
  return {sum, magnitude, false};
}

// the finite sum sum_{n < m} (a)_n (b)_n / (n! (1 - m)_n) w^n of A&S 15.3.11-12
SeriesSum finiteSum(double a, double b, int m, double w)
{
  double term = 1.0;
  double sum{};
  double magnitude{};
  for (int n = 0; n < m; ++n)
  {
    if (n > 0) term *= (a + n - 1) * (b + n - 1) / (static_cast<double>(n) * (1.0 - m + n - 1)) * w;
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
  const double second = gammaRatio(c, -m, a, b) * std::pow(w, m);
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
  if (!std::isfinite(value)) return {value, std::numeric_limits<double>::infinity()};
  // (the gamma functions are a few rounding units off themselves)
  return {value, 4.0 * roundingUnit * error};
}

// the logarithmic forms (A&S 15.3.10-12) of the connection formula, for c - a - b the integer 'integerM'
Estimate logarithmicFormula(double a, double b, double c, double w, double integerM)
{
  // (the gamma functions through 'gammaRatio', with the 1 / k! of the logarithmic sum among them: taken one by
  // one, Gamma(c) is an infinity from c = 172 on and the reciprocals of the others zero)
  double value{};
  double error{};
  if (integerM >= 0.0)
  {
    const int k = static_cast<int>(integerM);
    if (k > 0)
    {
      const double factor = gammaRatio(static_cast<double>(k), c, a + k, b + k);
      const SeriesSum finite = finiteSum(a, b, k, w);
      value += factor * finite.value;
      error += std::fabs(factor) * finite.magnitude;
    }
    const double prefactor = gammaRatio(c, 1.0, a, b, static_cast<double>(k) + 1.0);
    if (prefactor != 0.0)
    {
      const SeriesSum logarithmic = logarithmicSum(a + k, b + k, k, w, prefactor);
      if (!logarithmic.converged) return {};
      const double power = std::pow(-w, k);
      value -= power * logarithmic.value;
      error += std::fabs(power) * logarithmic.magnitude;
    }
  }
  else
  {
    const int k = static_cast<int>(-integerM);
    const double factor = gammaRatio(static_cast<double>(k), c, a, b) * std::pow(w, -k);
    const SeriesSum finite = finiteSum(a - k, b - k, k, w);
    value += factor * finite.value;
    error += std::fabs(factor) * finite.magnitude;
    const double prefactor = gammaRatio(c, 1.0, a - k, b - k, static_cast<double>(k) + 1.0);
    if (prefactor != 0.0)
    {
      const SeriesSum logarithmic = logarithmicSum(a, b, k, w, prefactor);
      if (!logarithmic.converged) return {};
      value -= (k % 2 == 0 ? 1.0 : -1.0) * logarithmic.value;
      error += logarithmic.magnitude;
    }
  }
  if (!std::isfinite(value)) return {value, std::numeric_limits<double>::infinity()};
  return {value, 4.0 * roundingUnit * error};
}

Estimate better(const Estimate& first, const Estimate& second)
{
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
  // (the derivative of the function to c - a - b, by the size of its terms)
  logarithmic.error += distance * (logarithmic.error / (4.0 * roundingUnit)) *
                       (1.0 + std::fabs(std::log(w)) + std::log1p(std::fabs(a) + std::fabs(b) + std::fabs(c)));
  return better(connection, logarithmic);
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
  // a polynomial first, for every z: it ends before a pole of c at a non-positive integer below a or b, where the
  // series (taken first for |z| <= 1/2) divided 0 by 0, as for 2F1(-1, 2; -2; z)
  if (isNonPositiveInteger(a) || isNonPositiveInteger(b))
  {
    return hypergeometric(a, b, c, z);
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
  if (z > 1.0 || std::isnan(z)) return std::numeric_limits<double>::quiet_NaN();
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
    estimate.value *= prefactor;
    estimate.error *= std::fabs(prefactor);
    if (!std::isfinite(estimate.value)) estimate.error = std::numeric_limits<double>::infinity();
    return estimate;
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
    // (the first one that has a value, when none has an error estimate: a zero, or an infinity)
    if (std::isnan(best.value) || estimate.relativeError() < best.relativeError()) best = estimate;
  }
  return best.value;
}
