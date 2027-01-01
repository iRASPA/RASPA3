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

namespace
{
bool restOfSeriesIsNought(double a, double b, double c, double z, double n, double logSize);
}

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
    if (std::fabs(term) < std::numeric_limits<double>::min())
    {
      // (the terms can come back, and are most of the value then, see there: from a term that has lost its digits)
      if (!restOfSeriesIsNought(a, b, c, x, n, std::log(std::fabs(value))))
        return std::numeric_limits<double>::quiet_NaN();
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

// A parameter that is not one of the given numbers but a difference of them, c - a or c - a - b, kept with what the
// subtraction rounds away: the parameter is 'value' + 'rest', and 'value' is the double nearest to it. (The error of
// a rounded sum of two doubles is a double itself.)
// The differences were formed as they are written and used as they came out, and next to a large c the rounding of
// c - a is of the size of a itself. For 2F1(0.3, 2; 1e16; -1e18) = 0.2273 Pfaff's transformation takes the form
// next to one at a' = 0.3, b' = 1e16 - 2, c' = 1e16: there c' - a' - b' = 1.7 came out as (1e16 - 0.3) - (1e16 - 2)
// = 2, an integer, and the logarithmic form for that integer returned 3.4e-6 with an error estimate of the rounding;
// and Gamma(c') / Gamma(c' - a') = (1e16)^0.3 was one, its two arguments being one double.
// With the rest the difference of two such parameters is what it is in exact arithmetic (a, for c and c - a). The
// distance of a parameter to the nearest integer, which is all that the sine in the reflection of its gamma
// function depends on, has the digits that the double of a large negative one has lost. And a parameter is an
// integer, a pole, where it is one and not where its double is.
struct Parameter
{
  double value;
  double rest;
  Parameter(double v = 0.0, double r = 0.0) : value(v), rest(r) {}  // (a given number has no rest)
};

double digamma(const Parameter& parameter);
double logGammaDifferenceOfLargeArguments(double y, double d);
bool gammaArgumentsAreClose(double y, double d);

// x + y with its rest. Every intermediate is kept in a variable the compiler has to store: the fast-math flags
// allow it to take the rest, which is nought in exact arithmetic, for nought.
Parameter exactSum(double x, double y)
{
  const volatile double sum = x + y;
  const volatile double partOfY = sum - x;
  const volatile double partOfX = sum - partOfY;
  const volatile double restOfY = y - partOfY;
  const volatile double restOfX = x - partOfX;
  const double rest = restOfX + restOfY;
  // (a sum beyond the range of a double has none)
  return {sum, isFiniteValue(sum) && isFiniteValue(rest) ? rest : 0.0};
}

Parameter operator+(const Parameter& x, double y)
{
  const Parameter sum = exactSum(x.value, y);
  return exactSum(sum.value, sum.rest + x.rest);
}

Parameter operator-(const Parameter& x) { return {-x.value, -x.rest}; }

// x - y for two parameters whose doubles are within a factor of two of each other, where the difference of the
// doubles is exact (again in stored variables: regrouped, the two rests are added to doubles that do not hold them)
double differenceOf(const Parameter& x, const Parameter& y)
{
  const volatile double ofValues = x.value - y.value;
  const volatile double ofRests = x.rest - y.rest;
  return ofValues + ofRests;
}

// x + n as one double, for the factors of the Pochhammer symbols: where x + n is next to nought the sum of the double
// and n is exact, and the rest is the digits that are missing from it
double shiftedBy(const Parameter& x, double n)
{
  const volatile double ofValue = x.value + n;
  return ofValue + x.rest;
}

// the distance of a parameter to the nearest integer, with its sign: that of its double, which the subtraction of
// the integer gives exactly, and the rest
double fractionOf(const Parameter& x)
{
  const volatile double ofValue = x.value - std::round(x.value);
  const double fraction = ofValue + x.rest;
  return fraction - std::round(fraction);
}

bool isNonPositiveInteger(const Parameter& x)
{
  return (x.value < 0.0 || (x.value == 0.0 && x.rest <= 0.0)) && fractionOf(x) == 0.0;
}

// the sign of Gamma(x): negative for x in (-1, 0), (-3, -2), ..., where the integer below x is odd
double signOfGamma(const Parameter& x)
{
  if (!(x.value < 0.0)) return 1.0;
  const double below = std::floor(x.value);
  bool odd = std::fmod(below, 2.0) != 0.0;
  // (a double that is an integer is the integer below the parameter for a rest above nought and one more than it
  // for a rest below nought; from 2^53 on it is even whatever the parameter is, and the rest has the last digit)
  if (x.value == below && std::fmod(std::floor(x.rest), 2.0) != 0.0) odd = !odd;
  return odd ? -1.0 : 1.0;
}

// Gamma(x). With a rest the gamma function of the double is corrected for it to first order, by psi(x) times the
// rest (for a parameter of 79 that is a relative 3e-14, the rounding of c - a times psi(79)), and below nought the
// function is taken by the reflection Gamma(x) Gamma(1 - x) = pi / sin(pi x), with the sine from the distance to the
// nearest integer.
double gammaOf(const Parameter& x)
{
  if (x.rest == 0.0) return std::tgamma(x.value);
  if (x.value > 0.0) return std::tgamma(x.value) * (1.0 + digamma(x.value) * x.rest);
  return signOfGamma(x) * std::numbers::pi /
         (std::fabs(std::sin(std::numbers::pi * fractionOf(x))) * gammaOf(-x + 1.0));
}

// 1 / Gamma(x), zero at the poles of Gamma
double reciprocalGamma(const Parameter& x) { return isNonPositiveInteger(x) ? 0.0 : 1.0 / gammaOf(x); }

// ln Gamma(x) of a positive argument
double logGammaOfPositive(const Parameter& x)
{
  return std::lgamma(x.value) + (x.rest != 0.0 ? digamma(x.value) * x.rest : 0.0);
}

// ln |Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3))|, and the largest in size of the terms it is the sum of,
// which is what its rounding is a unit of.
// The five logarithms were taken one by one. A gamma function above and one below with large arguments close to
// each other have logarithms of the size of y ln y and a difference of the size of d ln y, so that the digits of
// the first that are beyond those of the second were lost: with Gamma(1e10 - 1/2) / Gamma(1e10) in its ratio, the
// connection formula had 2F1(1/2, 1e10; 1; -10) to five digits. Such a pair is taken as one difference.
// That was done for positive arguments only. Two large negative ones lost the same digits (for c = -1e15 + 1/2 the
// logarithms of Gamma(c) and of Gamma(c - 1/4) are -3.4e16, known to four units, and their difference, 8.288, came
// out as 12, a factor of forty in a term of the connection formula with an error estimate of the rounding).
// And a large negative and a large positive one on the same side of the quotient lose them too, their logarithms
// being of opposite sign: Gamma(2e15 + 5/2) Gamma(-2e15 + 1/2) is of the size of 2e15^2, and in
// 2F1(-2e15, 2; -2e15 + 1/2; 1) = 5.33e30 it came out 2000 times too small.
// Every argument below nought is therefore taken to the other side first, by the reflection
// Gamma(x) = pi / (sin(pi x) Gamma(1 - x)), and leaves the logarithm of pi / |sin(pi x)| behind. What is left are
// gamma functions of positive arguments, and the pairs are all pairs of one above and one below. (An argument without
// a partner needs it too, also one without a rest: the logarithm of the library has the digits of the distance to the
// pole only as far as the product pi x has them. std::lgamma(-10 + 1e-9) is off by 8.7e-9 on the platform this was
// written on, and that was the relative error of 2F1(-10 + 1e-9, 500 - 1e-9; 470; 0.6) = 3.76e-5 from the logarithmic
// form, with an estimate of 7e-14.) At a pole of Gamma the logarithm is an infinity.
struct LogGammaQuotient
{
  double value{};
  double largest{};
};
LogGammaQuotient logGammaQuotient(const std::array<Parameter, 2>& numerators,
                                  const std::array<Parameter, 3>& denominators)
{
  LogGammaQuotient quotient;
  const auto add = [&](double term)
  {
    quotient.value += term;
    quotient.largest = std::max(quotient.largest, std::fabs(term));
  };

  // the positive arguments above and below, each side with room for all five
  struct Side
  {
    std::array<Parameter, 5> arguments{};
    std::size_t count{};
    void push(const Parameter& x) { arguments[count++] = x; }
  };
  Side above;
  Side below;
  const auto place = [&](const Parameter& x, Side& side, Side& otherSide, double sign)
  {
    if (x.value > 0.0)
    {
      side.push(x);
      return;
    }
    add(sign * std::log(std::numbers::pi / std::fabs(std::sin(std::numbers::pi * fractionOf(x)))));
    otherSide.push(-x + 1.0);
  };
  for (const Parameter& numerator : numerators) place(numerator, above, below, 1.0);
  for (const Parameter& denominator : denominators) place(denominator, below, above, -1.0);

  std::array<bool, 5> taken{};
  for (std::size_t i = 0; i < above.count; ++i)
  {
    const Parameter& numerator = above.arguments[i];
    std::optional<std::size_t> partner;
    for (std::size_t j = 0; j < below.count; ++j)
    {
      const double d = differenceOf(numerator, below.arguments[j]);
      if (taken[j] || !gammaArgumentsAreClose(below.arguments[j].value, d)) continue;
      if (!partner || std::fabs(d) < std::fabs(differenceOf(numerator, below.arguments[*partner]))) partner = j;
    }
    if (!partner)
    {
      add(logGammaOfPositive(numerator));
      continue;
    }
    taken[*partner] = true;
    const Parameter& denominator = below.arguments[*partner];
    add(logGammaDifferenceOfLargeArguments(denominator.value, differenceOf(numerator, denominator)));
  }
  for (std::size_t j = 0; j < below.count; ++j)
  {
    if (!taken[j]) add(-logGammaOfPositive(below.arguments[j]));
  }
  return quotient;
}

// Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3)) * exp(logScale): zero at a pole of a gamma function below,
// and no number at one of a gamma function above, with or without one below (the quotient of the two has a limit
// that depends on how the pole is come to, and it was nought, a term that is not there).
// Switch to logs well before the individual factors overflow. Even Gamma(100)^2 exceeds double range.
// 'logScale' is the logarithm of a power that multiplies the ratio, m ln w for w^m: taken into the exponent,
// because the two are of opposite extremes where the parameters are large (for 2F1(300, 300; 1000.5; 0.99999) the
// ratio of the second term of the connection formula is beyond the range of a double and w^m below it, an infinity
// times zero for a term that is itself 1e-1500 of the first).
// 'largestLogarithm' is given the largest in size of the terms of the exponent where the ratio is the exponential
// of a sum of logarithms, and the size of 'logScale' where it is a product of gamma functions: the ratio carries the
// rounding of that term, a relative error of its size in rounding units.
double gammaRatio(const Parameter& n1, const Parameter& n2, const Parameter& d1, const Parameter& d2,
                  const Parameter& d3 = 1.0, double logScale = 0.0, double* largestLogarithm = nullptr)
{
  if (largestLogarithm) *largestLogarithm = std::fabs(logScale);
  if (isNonPositiveInteger(n1) || isNonPositiveInteger(n2)) return std::numeric_limits<double>::quiet_NaN();
  if (isNonPositiveInteger(d1) || isNonPositiveInteger(d2) || isNonPositiveInteger(d3)) return 0.0;
  const double largest = std::max(
      {std::fabs(n1.value), std::fabs(n2.value), std::fabs(d1.value), std::fabs(d2.value), std::fabs(d3.value)});
  if (largest < 80.0)
  {
    // (As mantissas and a sum of exponents: a part of the product can lie among the smallest numbers, where it loses
    // its digits, and the factors after it bring it back into the range. In 2F1(2.5e-208, -5.25; -79.5; -1e50) =
    // -2.395e46 the product was one unit of the smallest number on its way, and the value came out as -3.419e46.)
    double mantissa = 1.0;
    int exponent = 0;
    for (const double factor :
         {gammaOf(n1), gammaOf(n2), reciprocalGamma(d1), reciprocalGamma(d2), reciprocalGamma(d3)})
    {
      int exponentOfFactor = 0;
      mantissa *= std::frexp(factor, &exponentOfFactor);
      exponent += exponentOfFactor;
    }
    const double ratio = std::ldexp(mantissa, exponent);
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
  const LogGammaQuotient quotient = logGammaQuotient({n1, n2}, {d1, d2, d3});
  if (largestLogarithm) *largestLogarithm = std::max(quotient.largest, std::fabs(logScale));
  return signOfGamma(n1) * signOfGamma(n2) * signOfGamma(d1) * signOfGamma(d2) * signOfGamma(d3) *
         std::exp(quotient.value + logScale);
}

// psi(x) = Gamma'(x) / Gamma(x): reflection for x <= 0, the recurrence up to x >= 10 and the asymptotic series
//   ln x - 1 / (2 x) - sum_k B_2k / (2 k x^(2 k)),
// taken up to B_14. The first term left out bounds what is missing: 3617 / (8160 x^16), 4e-17 at x = 10, a fifth
// of the rounding of psi(10) = 2.25. The series ended at B_10, and what was missing then, 691 / (32760 x^12), is
// 2e-14 at x = 10: every value at or below ten was that much too low, psi(1) = -0.5772 by 180 of its rounding
// units, and that in every term of the logarithmic sum below, whose error estimate takes the function to be
// rounded and no more.
// The rest of the parameter is part of the distance to the nearest pole, and that pole need not be at the integer
// next to the double: from 2^53 on the doubles are integers and the rest is up to half of the distance between them,
// one and more. The rest was added to the distance of the double and the sum used as it was, and where it came out at
// one half or more the cotangent was left at nought: for the parameter -1e16 + 0.999999 that is 36.8 for 1000036.8.
// (The sums below do not come to such a parameter: they are taken next to an integer c - a - b, where the fraction is
// that of a given number to within 1e-6.)
double digamma(const Parameter& parameter)
{
  double x = parameter.value;
  if (x <= 0.0)
  {
    // pi cot(pi x) from the distance of x to the nearest integer, which the subtraction gives exactly, and not from
    // pi x itself: the rounding of that product is an error in the phase of |x| rounding units, and next to a pole
    // the cotangent multiplies it by the square of the distance to the pole (at x = -1 + 1e-12 the difference
    // psi(x + 1) - psi(x) = 1 / x came out as -2.7e7).
    const double fraction = fractionOf(parameter);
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
  x += parameter.rest;
  double result = 0.0;
  while (x < 10.0)
  {
    result -= 1.0 / x;
    x += 1.0;
  }
  const double f = 1.0 / (x * x);
  return result + std::log(x) - 0.5 / x -
         f * (1.0 / 12.0 -
              f * (1.0 / 120.0 -
                   f * (1.0 / 252.0 - f * (1.0 / 240.0 - f * (1.0 / 132.0 - f * (691.0 / 32760.0 - f / 12.0))))));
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

  // The value, or no number where its error is as large as the value and as one, the first term of the series: nothing
  // is known of such a value. It was returned as any other when no form of the function had a better one:
  // 2F1(-173.9443, 172.1629; 3.39496; 0.56199) = 1.79e-7 came out as 2.8e68. (The error of a value next to a zero of
  // the function is as large as the value as well, and small beside one: 2F1(-1, 2; 1; 1/2) is 0 up to the rounding.)
  double valueIfKnown() const
  {
    if (valid && error < std::max(std::fabs(value), 1.0)) return value;
    return std::numeric_limits<double>::quiet_NaN();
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

// The error of a sum of terms in rounding units of its magnitude. A sum of very many terms carries the rounding of
// each of them and of the recurrence that makes them, which grows as the root of their number: added to the estimate
// from a thousand on.
double roundingOfTheTerms(const SeriesSum& sum) { return 1.0 + std::sqrt(std::max(0.0, sum.terms - 1000.0)); }

// ln |(x)_m|, for a symbol without a factor of nought
double logOfPochhammer(const Parameter& x, double m)
{
  const Parameter end = x + m;
  const Parameter one = 1.0;
  if (end.value <= 0.0) return logGammaQuotient({-x + 1.0, one}, {-end + 1.0, one, one}).value;
  return logGammaQuotient({end, one}, {x, one, one}).value;
}

// The real roots of p k^2 + q k + r = 0, without the cancellation of the usual formula (none, one or two of them).
// Nothing where a coefficient or a root is beyond the range of a double: that is not an equation without roots, which
// says that the terms of a series fall from the first one on.
std::optional<std::vector<double>> rootsOfQuadratic(double p, double q, double r)
{
  if (!isFiniteValue(p) || !isFiniteValue(q) || !isFiniteValue(r)) return std::nullopt;
  // (in units of the largest coefficient: the squares of parameters from 1e154 on are beyond the range of a double)
  const double unit = std::max({std::fabs(p), std::fabs(q), std::fabs(r)});
  std::vector<double> roots;
  if (unit == 0.0) return roots;
  const bool quadratic = p != 0.0;
  p /= unit;
  q /= unit;
  r /= unit;
  const double discriminant = q * q - 4.0 * p * r;
  if (discriminant < 0.0) return roots;
  const double s = -0.5 * (q + std::copysign(std::sqrt(discriminant), q));
  // (a first coefficient that is nought in these units puts a root beyond the range)
  if (quadratic && p == 0.0) return std::nullopt;
  if (quadratic) roots.push_back(s / p);
  if (s != 0.0) roots.push_back(r / s);
  if (!std::ranges::all_of(roots, [](double root) { return isFiniteValue(root); })) return std::nullopt;
  return roots;
}

// The larger of two logarithms, and an infinity once one of them is not known: a comparison leaves out what is not a
// number, and the largest term of a series was then one of the others.
double largerLogarithm(double x, double y)
{
  if (!isFiniteValue(x) || !isFiniteValue(y)) return std::numeric_limits<double>::infinity();
  return std::max(x, y);
}

// An upper bound of ln |(a)_k (b)_k / ((c)_k k!) z^k|, 'logOfZ' the logarithm of |z|: with the rounding of the
// logarithms it is the sum of. (Each term has its own: that of a term with k next to 1e16 is a thousand, and in a
// bound on the term next to n it was a factor that no rest is below.)
double logOfTermBound(const Parameter& a, const Parameter& b, const Parameter& c, double logOfZ, double k)
{
  double sum = 0.0;
  double magnitude = 0.0;
  for (const double logarithm : {logOfPochhammer(a, k), logOfPochhammer(b, k), -logOfPochhammer(c, k),
                                 -std::lgamma(k + 1.0), k * logOfZ})
  {
    sum += logarithm;
    magnitude += std::fabs(logarithm);
  }
  return sum + 4.0 * std::numeric_limits<double>::epsilon() * magnitude;
}

// An upper bound of ln 2F1(A, B; C; x) for A, B >= 0, C > 0 and 0 < x < 1, whose terms are all positive. The ratio of
// two successive terms is above one between the roots of (1 + k) (C + k) = x (A + k) (B + k) only: the largest term is
// the first one or the one after the larger root. Beyond the larger root for x / rho every ratio is below rho, for
// which the middle between x and one is taken, so that the sum is below the largest term times the number of terms up
// to there and 1 / (1 - rho). An infinity where one of these is beyond the range of a double.
double logOfPositiveSeriesBound(double A, double B, double C, double x)
{
  if (A == 0.0 || B == 0.0) return 0.0;
  const auto largerRoot = [&](double y) -> std::optional<double>
  {
    const auto roots = rootsOfQuadratic(1.0 - y, 1.0 + C - y * (A + B), C - y * A * B);
    if (!roots) return std::nullopt;
    double root = 0.0;
    for (const double k : *roots) root = std::max(root, k);
    return root;
  };
  const double rho = 0.5 * (1.0 + x);
  const auto top = largerRoot(x);
  const auto end = largerRoot(x / rho);
  if (!top || !end) return std::numeric_limits<double>::infinity();
  double logLargest = 0.0;
  const double last = std::ceil(*top);
  for (const double k : {last - 1.0, last, last + 1.0})
  {
    if (k > 0.0) logLargest = largerLogarithm(logLargest, logOfTermBound(A, B, C, std::log(x), k));
  }
  return logLargest + std::log(*end + 1.0 + 1.0 / (1.0 - rho));
}

// Whether what is left of the series 2F1(a, b; c; z) adds nothing to a sum of the logarithm 'logSize', from the term
// n + 1 on, which is at the lower end of the range of a double.
// For c + n > 0 the terms can grow before they fall: a term that is small because a parameter is grows by the ratios
// of the other one, and 2F1(1e-280, 1000; 1; 1/2) = 1.07e18 came out as one. The rest is below the largest term that is
// left times the number of terms up to where every ratio is below some rho < 1, and 1 / (1 - rho).
// Next to a large negative c the terms fall as well, by a ratio of about a b z / (c n), but they come back where c + n
// passes nought: that is where the denominator (c)_n stops growing. A term of nought was taken for the end of the
// series all the same: 2F1(-206.6, -201.5; -2785.75; 0.675) = -3e54 came out as 2.5e-5, and
// 2F1(0.9558, 6; -78306.3; 0.683), which is beyond the range of a double by far, as one, with error estimates of the
// rounding. (And in the connection formula the series of -m + 1 is such a one: what comes after its pole is what the
// other term cancels.)
// What is left is bounded in two parts. The terms up to M, the first n of c + n > 1, are below their number times the
// largest of them, which is at one of the two ends or where the ratio of two terms passes one, going down. Those from
// M on are t_M times
//   F = sum_k (a + M)_k (b + M)_k / ((c + M)_k (M + 1)_k) z^k,
// and with c + M > 1, (1)_k / (c + M)_k is the mean of u^k over 0 < u < 1 with a positive weight, (c + M - 1)
// (1 - u)^(c + M - 2). F is therefore the same mean of
//   2F1(a + M, b + M; M + 1; z u) = (1 - z u)^(1 - M - a - b) 2F1(1 - a, 1 - b; M + 1; z u),
// and is below the larger of one and (1 - z)^(1 - M - a - b) times the last function with every sign positive, and also
// below the first function with every sign positive.
// (What comes after the pole was taken for t_M (1 - z)^(1 - M - a - b) up to a factor of order one, with c + M between
// nought and one. It is that for a c just below an integer, where c + M is close to one. For one just above, c + M is
// close to nought, and the term after t_M, which is divided by it, is far larger: 2F1(5.5, 5.5; -1000 + 1e-13; 0.4758)
// = 2.63 came out as 0.986. And for a negative z the mean is mostly that of the u next to nought, about 1 / M, and not
// the power, which is far smaller.)
bool restOfSeriesIsNought(const Parameter& a, const Parameter& b, const Parameter& c, double z, double n,
                          double logSize)
{
  // (at nought every term after the first is nought, for every c: the logarithm of z below was an infinity, its
  // rounding another, and 2F1(1.5, 2; -10.5; 0) = 1 not a number)
  if (z == 0.0) return true;
  if (c.value + n > 0.0 && laterRatiosBound(a.value, b.value, c.value, z, n) < 1.0) return true;

  // The last term of a polynomial, or the last double before it: the end of a parameter with a rest need not be a
  // double from 2^53 on, and for -2864520136904368640 + 160 the term at the double alone is one after the end, which
  // is nought and has no logarithm.
  double degree = std::numeric_limits<double>::infinity();
  for (const Parameter* parameter : {&a, &b})
  {
    if (!isNonPositiveInteger(*parameter)) continue;
    double end = -parameter->value;
    if (shiftedBy(*parameter, end) > 0.0) end = std::nextafter(end, 0.0);
    degree = std::min(degree, end);
  }
  const double x = std::fabs(z);
  const auto logOfTerm = [&, logOfZ = std::log(x)](double k) { return logOfTermBound(a, b, c, logOfZ, k); };
  // where y |(a + k) (b + k)| = |(c + k) (k + 1)|, for the two signs of what is between the bars
  const auto crossings = [&](double y) -> std::optional<std::vector<double>>
  {
    std::vector<double> roots;
    for (const double sign : {-1.0, 1.0})
    {
      const auto some = rootsOfQuadratic(y - sign, y * (a.value + b.value) - sign * (c.value + 1.0),
                                         y * a.value * b.value - sign * c.value);
      if (!some) return std::nullopt;
      roots.append_range(*some);
    }
    return roots;
  };
  // the largest of the terms from n + 1 up to 'end': the first of them, or one where the ratio passes one (an infinity,
  // which nothing is below, where that is not known)
  const auto logOfLargest = [&](double end)
  {
    const auto roots = crossings(x);
    if (!roots) return std::numeric_limits<double>::infinity();
    double largest = logOfTerm(n + 1.0);
    for (const double root : *roots)
    {
      for (const double k : {std::floor(root) - 1.0, std::floor(root), std::floor(root) + 1.0, std::floor(root) + 2.0})
      {
        if (k > n && k <= end) largest = largerLogarithm(largest, logOfTerm(k));
      }
    }
    return largest;
  };
  const auto isNought = [&](double logRest)
  { return isFiniteValue(logRest) && logRest < logSize + std::log(std::numeric_limits<double>::epsilon()); };

  if (c.value + n > 0.0)
  {
    if (!(degree > n)) return true;
    if (isFiniteValue(degree))
      return isNought(largerLogarithm(logOfLargest(degree), logOfTerm(degree)) + std::log(degree - n));
    if (!(x < 1.0)) return false;
    const double rho = 0.5 * (1.0 + x);
    const auto roots = crossings(x / rho);
    if (!roots) return false;
    double end = n;
    for (const double root : *roots) end = std::max(end, root);
    return isNought(logOfLargest(std::numeric_limits<double>::max()) + std::log(end - n + 1.0 + 1.0 / (1.0 - rho)));
  }

  // M, with c + M > 1. (From 2^54 on two more than -c can be -c again, and c + M is then the rest of c, which can be
  // one or less, for which there is no mean over u. A later integer serves as well as the first: the next double.)
  double pole = std::floor(-c.value) + 2.0;
  if (!(shiftedBy(c, pole) > 1.0)) pole = std::nextafter(pole, std::numeric_limits<double>::max());
  // A polynomial that ends by the pole has nothing beyond it, but the terms up to its end can come back. (Also where it
  // ends between c + n = 0 and M: its terms at M are nought, and have no logarithm.)
  const bool endsByThePole = degree <= (isNonPositiveInteger(c) ? -c.value : pole);
  // (at a pole itself there is no value, and no such form for |z| >= 1)
  if (!endsByThePole && (isNonPositiveInteger(c) || !(std::fabs(z) < 1.0) || !(shiftedBy(c, pole) > 1.0))) return false;
  const double last = endsByThePole ? degree : pole;
  if (!(last > n)) return true;

  const double logOfLast = logOfTerm(last);
  double logRest = largerLogarithm(logOfLargest(last), logOfLast) + std::log(last - n);

  if (!endsByThePole)
  {
    // (with the rounding of the logarithm)
    const double power = (1.0 - pole - a.value - b.value) * std::log1p(-z);
    const double logOfPower = power + 4.0 * std::numeric_limits<double>::epsilon() * std::fabs(power);
    const double transformed =
        std::max(0.0, logOfPower) +
        logOfPositiveSeriesBound(std::fabs(1.0 - a.value), std::fabs(1.0 - b.value), pole + 1.0, x);
    const double direct =
        logOfPositiveSeriesBound(std::fabs(a.value + pole), std::fabs(b.value + pole), pole + 1.0, x);
    const double logOfTheTail = logOfLast + std::min(transformed, direct);
    logRest = largerLogarithm(logRest, logOfTheTail) + std::numbers::ln2;
  }
  return isNought(logRest);
}

bool restOfSeriesIsNought(double a, double b, double c, double z, double n, double logSize)
{
  return restOfSeriesIsNought(Parameter(a), Parameter(b), Parameter(c), z, n, logSize);
}

// the series sum_n (a)_n (b)_n / (c)_n z^n / n! for |z| < 1 (and a terminating one)
// With 'scaled' a sum beyond the range of a double is kept as a value times a power of two, 'logScale' the
// logarithm of that power: for the sums that are multiplied by a power which brings them back (see
// 'poweredSeriesEstimate'). Without it such a sum is one that did not converge, as before. 'mostTerms' is the
// number of terms after which a series that does not end is given up.
// Terms that are below the range and come back ('restOfSeriesIsNought') are followed in the same way: the term is
// kept with a power of two of its own while it is too small to be added.
SeriesSum powerSeries(const Parameter& a, const Parameter& b, const Parameter& c, double z, bool scaled = false,
                      double mostTerms = 200000.0)
{
  // (a polynomial is summed to its end, up to 'longestPolynomial'; with 'scaled' its sum does not leave the range
  // of a double, so that nothing else ends a polynomial whose terms keep growing)
  const auto termsOfPolynomial = [](const Parameter& parameter)
  { return isNonPositiveInteger(parameter) ? std::min(1.0 - parameter.value, longestPolynomial + 1.0) : 0.0; };
  const double maximumNumberOfTerms = std::max({mostTerms, termsOfPolynomial(a), termsOfPolynomial(b)});
  constexpr int step = 512;  // (of the exponent: a power of two takes no digit off the terms)
  double term = 1.0;
  double value = 1.0;
  double magnitude = 1.0;
  double steps = 0.0;  // (counted, for a logarithm that is rounded once and not at every step)
  double logScale = 0.0;
  double raised = 0.0;  // the number of steps the term is above what it stands for
  if (z == 0.0) return {1.0, 1.0, true};
  for (double n = 0.0; n < maximumNumberOfTerms; n += 1.0)
  {
    // a zero numerator ends the polynomial; checked first so that a = c = -m does not divide 0 by 0
    const double factorOfA = shiftedBy(a, n);
    const double factorOfB = shiftedBy(b, n);
    if (factorOfA == 0.0 || factorOfB == 0.0) return {value, magnitude, true, logScale, n};
    const double factorOfC = shiftedBy(c, n);
    const double previous = term;
    term *= factorOfA * factorOfB * z / (factorOfC * (n + 1.0));
    if (std::fabs(term) < 0x1p-900)
    {
      const double size = std::max(std::fabs(value), std::numeric_limits<double>::epsilon() * magnitude);
      if ((raised == 0.0 || c.value + n > 0.0) &&
          restOfSeriesIsNought(a, b, c, z, n, std::log(size) + logScale))
      {
        return {value, magnitude, true, logScale, n};
      }
      // (what comes back beyond the terms that are summed is not in the sum)
      if (-c.value > maximumNumberOfTerms) return {value, magnitude, false, logScale, n};
      // Made again from the exponents and the digits of its factors apart, since the product can be below the range
      // altogether: a term of nought ended the sum.
      int exponent = 0;
      const auto digits = [&exponent](double x, int sign)
      {
        int e = 0;
        const double m = std::frexp(x, &e);
        exponent += sign * e;
        return m;
      };
      term = digits(previous, 1) * digits(factorOfA, 1) * digits(factorOfB, 1) * digits(z, 1);
      term /= digits(factorOfC, -1) * digits(n + 1.0, -1);
      do
      {
        exponent += step;
        raised += 1.0;
      } while (exponent < -900);
      term = std::ldexp(term, exponent);
    }
    if (raised > 0.0)
    {
      if (std::fabs(term) < 1.0)
      {
        // (below 2^-512 of a sum of terms that is at least one, and so is everything after it where the terms go on
        // falling: such a sum went on to the last term it was allowed, and did not converge)
        if (laterRatiosBound(a.value, b.value, c.value, z, n) < 1.0) return {value, magnitude, true, logScale, n};
        continue;
      }
      term = std::ldexp(term, -step);
      raised -= 1.0;
      if (raised > 0.0) continue;
    }
    value += term;
    magnitude += std::fabs(term);
    if (scaled && magnitude > 0x1p+900)
    {
      term = std::ldexp(term, -step);
      value = std::ldexp(value, -step);
      magnitude = std::ldexp(magnitude, -step);
      steps += 1.0;
      logScale = steps * step * std::numbers::ln2;
    }
    if (!isFiniteValue(value)) return {value, magnitude, false, logScale, n};
    // the ratio of successive terms tends to z: the rest of the series is below term * bound / (1 - bound), with
    // the bound on every later ratio of 'laterRatiosBound' (the ratio of this term alone says nothing of them)
    const double bound = laterRatiosBound(a.value, b.value, c.value, z, n);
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
  return {value, roundingUnit * roundingOfTheTerms(sum) * std::fabs(prefactor) * sum.magnitude};
}

// 2F1(a, b; c; z) for z < 0 from the first terms of the series, whether or not it converges, for c > p > 0 with p one
// of a and b.
// Euler's integral is then the mean over 0 < t < 1, with a positive weight, of (1 - z t)^(-q), q the other of the
// two, and the series is that of this power, term by term. In Taylor's formula for (1 + x)^(-q) with x > 0 what is
// left out after N terms is below the first of them for q + N >= 0, however large x is, and so is its mean: the sum
// is off by less than the next term. For z < -1 the terms grow in the end, but next to a large c they fall by
// a ratio of about z / c a term first, and far below the last digit of the sum. Pfaff's forms have nothing to offer
// there: the variable of their series is next to one, and the two terms of the connection formula cancel, those of
// 2F1(0.0213, 1; 8.65e15; -5.16e13) = 0.99987 from 1e58.
// The sum that is given is the one with the least error, of the rounding and the next term together.
Estimate envelopedSeriesEstimate(double a, double b, double c, double z)
{
  if (!(z < 0.0)) return {};
  const bool overA = a > 0.0 && c > a;
  const bool overB = b > 0.0 && c > b;
  if (!overA && !overB) return {};
  const double q = overB ? a : b;

  Estimate best{};
  double term = 1.0;
  double value = 1.0;
  double magnitude = 1.0;
  constexpr double mostTerms = 200000.0;
  for (double n = 0.0; n < mostTerms; n += 1.0)
  {
    const double next = term * ((a + n) * (b + n) * z / ((c + n) * (n + 1.0)));
    const double rounding = roundingUnit * magnitude;
    if (!isFiniteValue(next) || !isFiniteValue(value) || (best.valid && rounding >= best.error)) break;
    if (q + n + 1.0 >= 0.0)
    {
      const Estimate estimate{value, rounding + std::fabs(next)};
      if (!best.valid || estimate.error < best.error) best = estimate;
      if (std::fabs(next) <= std::numeric_limits<double>::epsilon() * std::fabs(value)) break;
    }
    term = next;
    value += term;
    magnitude += std::fabs(term);
  }
  return best;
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
// was kept with: it goes into the exponent with the power. The two are of opposite sign, and what is left of them can
// be far smaller than either. The rounding is that of the two and not of their sum: with the sum in the estimate
// 2F1(-1005, 0.7; -1000.3; 1 - 1e-7) = 8.66e-12, an exponent of -16199 + 15615 + 558, was off by a relative 1.9e-11
// with an estimate of 1.3e-13, and was taken before a form that has it to 1.5e-14.)
// (An exponent that is a difference, c - a - b of Euler's transformation, comes with its rest: the power of the double
// alone is off by the rest times ln(base), a relative 1e-13 for a power next to the ends of the range, which was in
// no estimate.)
Estimate timesPower(double base, const Parameter& exponentWithRest, double value, double error, double logFactor = 0.0)
{
  const double exponent = exponentWithRest.value;
  if (exponentWithRest.rest != 0.0 && base > 0.0)
  {
    const double ofTheRest = std::exp(exponentWithRest.rest * std::log(base));
    value *= ofTheRest;
    error *= ofTheRest;
  }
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
  const double logOfPower = exponent * std::log(std::fabs(base));
  const double logPower = logOfPower + logFactor;
  const double scaledError = error > 0.0 ? std::exp(logPower + std::log(error)) : 0.0;
  if (value == 0.0)
  {
    if (error == 0.0 && !(logPower < 709.0)) return {};
    return {0.0, scaledError};
  }
  const double scaledValue = sign * std::copysign(std::exp(logPower + std::log(std::fabs(value))), value);
  return {scaledValue,
          scaledError + (std::fabs(logOfPower) + std::fabs(logFactor)) * std::numeric_limits<double>::epsilon() *
                            std::fabs(scaledValue)};
}

// base^exponent * 2F1(a, b; c; z) from the series
// The sum may be beyond the range of a double where the power brings it back: it is kept with a power of two then
// ('powerSeries'), which goes into the exponent with the power. It was an infinity, a series that did not
// converge, and with it went the one representation that does not cancel for large positive parameters at a z far
// below -1: 2F1(100.5, 101.5; 100000.5; -1e4) = 1.09e-83 is (1e4)^-100.5 times a sum of positive terms of 1e319.
// 'mostTerms' as in 'powerSeries'.
Estimate poweredSeriesEstimate(double base, const Parameter& exponent, const Parameter& a, const Parameter& b,
                               const Parameter& c, double z, double mostTerms = 200000.0)
{
  if (!(std::fabs(z) < 1.0) && !isNonPositiveInteger(a) && !isNonPositiveInteger(b)) return {};
  const SeriesSum sum = powerSeries(a, b, c, z, true, mostTerms);
  if (!sum.converged) return {};
  return timesPower(base, exponent, sum.value, roundingUnit * roundingOfTheTerms(sum) * sum.magnitude, sum.logScale);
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
// The error estimate follows the rounding of every factor a term is the product of.
// 'other' comes with its rest. It was the double next to c - q, and that can be an integer where c - q is not one:
// for 2F1(-1005, 0.7; -1000.3; 1 - 1e-7) = 8.66e-12, with c - q = -1001 + 4.6e-14, the polynomial ended at the degree
// 1001 and the four terms after it, which are all of the value, were left out: 1.6e-15, with an error estimate of
// 2e-27 that was taken before the right one. (Next to an integer that the double is not the rounding of c - q was a
// large part of the factor c - q + n, and the estimate had a term for it. The factor is now exact to its last digit.)
Estimate pfaffPolynomialFromItsEnd(double m, const Parameter& other, double c, double z)
{
  constexpr double smallest = std::numeric_limits<double>::min();
  constexpr double epsilon = std::numeric_limits<double>::epsilon();
  // the degree in z / (z - 1): m, or lower where c - q ends the polynomial before -m does
  const double degree = (isNonPositiveInteger(other) && -other.value < m) ? -other.value : m;
  // (both loops below run over the degree, see 'longestPolynomial': 2F1(-1e300, 1e-16; 1; 1 - 2^-53) has terms
  // that stay in the range of a double all the way)
  if (!(degree <= longestPolynomial)) return {};

  // the last term (for the full degree t_m (-z)^m = z^m (c - q)_m / (c)_m, the binomial of the general term
  // being one there), and the rounding it has gathered, in rounding units
  double term = 1.0;
  double roundingUnits = 0.0;
  for (double k = 0.0; k < degree; k += 1.0)
  {
    const double factor = shiftedBy(other, k);
    term *= (degree == m) ? z * factor / (c + k) : -z * (k - m) * factor / ((c + k) * (k + 1.0));
    roundingUnits += 3.5;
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
    const double ratio = (c + n - 1.0) * n / ((n - 1.0 - m) * shiftedBy(other, n - 1.0)) * step;
    roundingUnits += 4.5;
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
// 'psiA' and 'psiB' are the parameters a + s and b + s again, for the digamma functions: see 'logarithmicFormula'.
SeriesSum logarithmicSum(const Parameter& a, const Parameter& b, const Parameter& psiA, const Parameter& psiB, double m,
                         double w, double prefactor)
{
  const double logW = std::log(w);
  double term = prefactor;
  double sum{};
  double magnitude{};
  for (int n = 0; n < 100000; ++n)
  {
    if (n > 0)
      term *= shiftedBy(a, n - 1) * shiftedBy(b, n - 1) / (static_cast<double>(n) * (static_cast<double>(n) + m)) * w;
    const double psiOfA = digamma({psiA.value + n, psiA.rest});
    const double psiOfB = digamma({psiB.value + n, psiB.rest});
    const double value = term * (logW - digamma(n + 1.0) - digamma(n + m + 1.0) + (psiOfA + psiOfB));
    sum += value;
    if (!isFiniteValue(sum)) return {sum, magnitude, false};
    // (the digamma functions of large arguments cancel among themselves as well)
    const double scale = std::fabs(term) * (std::fabs(logW) + std::fabs(digamma(n + 1.0)) +
                         std::fabs(digamma(n + m + 1.0)) + std::fabs(psiOfA) + std::fabs(psiOfB));
    magnitude += scale;
    // The signed bracket can vanish at an isolated index while the terms are still growing.
    // The sum is ended on the ratio of this term to the next, and not on a bound on every later ratio as the power
    // series are ('laterRatiosBound'), although the ratios can be above one again further on: with a next to a
    // negative integer -N the coefficients all but vanish from N + 1 on, where the factor a + N comes in, and grow
    // again for a large b (a = -10 + 1e-9, b = 500, m = 20, w = 0.4 ends at n = 11, and the terms after it rise to 7e47
    // at n = 280). What they add up to is small all the same. A term is the derivative to n of its coefficient
    // Gamma(a + n) Gamma(b + n) w^n / (Gamma(n + 1) Gamma(n + m + 1)), and derivatives summed from some n on are, to
    // leading order (Euler-Maclaurin), minus the coefficient at that n, however large it becomes on its way to
    // nought. The rest is of the size of the term the sum is ended at (2e-18 of the sum in the example, in exact
    // arithmetic), and added up in doubles it would be the rounding of terms of 7e47.
    const double ratio = std::fabs(shiftedBy(a, n) * shiftedBy(b, n) * w / ((n + 1.0) * (n + m + 1.0)));
    constexpr double eps = std::numeric_limits<double>::epsilon();
    if (n > 3 && ratio < 1.0 && scale <= eps * (1.0 - ratio) * std::max(std::fabs(sum), eps * magnitude))
      return {sum, magnitude, true};
  }
  return {sum, magnitude, false};
}

// the finite sum sum_{n < m} (a)_n (b)_n / (n! (1 - m)_n) w^n of A&S 15.3.11-12
// 'scale' multiplies the sum and is taken into its terms, as the prefactor of the logarithmic sum is
SeriesSum finiteSum(const Parameter& a, const Parameter& b, double m, double w, double scale = 1.0)
{
  double term = scale;
  double sum{};
  double magnitude{};
  for (double n = 0.0; n < m; n += 1.0)
  {
    if (n > 0.0) term *= shiftedBy(a, n - 1.0) * shiftedBy(b, n - 1.0) / (n * (n - m)) * w;
    sum += term;
    magnitude += std::fabs(term);
  }
  return {sum, magnitude, true};
}

// The parameters of the form next to one: c - a, c - b and m = c - a - b, each with its rest. (b may have a rest
// itself: Pfaff's transformation takes this form at the difference c - b in the place of b.)
struct ConnectionParameters
{
  Parameter cMinusA;
  Parameter cMinusB;
  Parameter m;
};
ConnectionParameters connectionParameters(double a, const Parameter& b, double c)
{
  const Parameter cMinusB = -b + c;
  return {exactSum(c, -a), cMinusB, cMinusB + -a};
}

// the connection formula in w = 1 - z (A&S 15.3.6) for c - a - b not an integer
// 'logPrefactor' is the logarithm of a positive factor that multiplies the whole of it (the power of 1 - z of
// Pfaff's transformation), taken into the exponents of its gamma functions as the power of w is: see
// 'hypergeometric2F1NearOne'. The rounding of that exponent is added to the error.
//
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
// error: for a third parameter of 1e9 they are 2e10, and the sixth digit of the result is the last one they hold.
// Two of them with large arguments close to each other are one term, of the size of their difference
// ('logGammaQuotient').
Estimate connectionFormulaInLogarithms(double a, const Parameter& b, double c, double w, double logPrefactor,
                                       bool firstIsAPole, bool secondIsAPole)
{
  const auto [cMinusA, cMinusB, m] = connectionParameters(a, b, c);
  struct Term
  {
    double sign{};
    double logValue{};      // of the magnitude of the ratio, the power and the sum of the series
    double logMagnitude{};  // the same with the sum of the magnitudes of the terms of the series
    double largestLogarithm{};  // the largest of the terms that the logarithms of the ratio and the power are sums of
    bool present{false};
  };
  const auto termOf = [](const Parameter& n1, const Parameter& n2, const Parameter& d1, const Parameter& d2,
                         double logScale, const SeriesSum& sum)
  {
    Term term;
    if (sum.value == 0.0 && sum.magnitude == 0.0) return term;
    const LogGammaQuotient quotient = logGammaQuotient({n1, n2}, {d1, d2, 1.0});
    const double logRatio = quotient.value + logScale + sum.logScale;
    term.largestLogarithm = std::max({quotient.largest, std::fabs(logScale), std::fabs(sum.logScale)});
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
    const SeriesSum sum = powerSeries(a, b, -m + 1.0, w, true);
    if (!sum.converged) return {};
    terms[0] = termOf(c, m, cMinusA, cMinusB, logPrefactor, sum);
  }
  if (!secondIsAPole)
  {
    const SeriesSum sum = powerSeries(cMinusA, cMinusB, m + 1.0, w, true);
    if (!sum.converged) return {};
    terms[1] = termOf(c, -m, a, b, m.value * std::log(w) + logPrefactor, sum);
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
             (4.0 * roundingUnit + (std::fabs(logPrefactor) + std::fabs(unit) + term.largestLogarithm) *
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

Estimate connectionFormula(double a, const Parameter& b, double c, double w, double logPrefactor = 0.0)
{
  const auto [cMinusA, cMinusB, m] = connectionParameters(a, b, c);
  // (a term whose prefactor is zero is left out: its series can be an infinity times that zero)
  double firstLogarithm{};
  double secondLogarithm{};
  const double first = gammaRatio(c, m, cMinusA, cMinusB, 1.0, logPrefactor, &firstLogarithm);
  const double second = gammaRatio(c, -m, a, b, 1.0, m.value * std::log(w) + logPrefactor, &secondLogarithm);
  // That holds for the zero of a pole in the denominator. A ratio that is nought, or among the smallest numbers
  // where it has lost its digits, because it is below the range of a double is another matter: its series may be
  // as large as the ratio is small, and the term the size of the other one, which it cancels. It was left out
  // like the first kind, and what came out was the other term alone with the error of that term:
  // 2F1(-100.5, 100000.75; 100000.5; 300/301) = 7.4e-250 came out as -3.0e-203, and through Pfaff's
  // transformation 2F1(-100.5, -0.25; 100000.5; -300) = 0.914 as -3.8e46. The two terms are then put together in
  // the exponent, where neither is lost and the error is that of both.
  {
    const bool firstIsAPole = isNonPositiveInteger(cMinusA) || isNonPositiveInteger(cMinusB);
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
      firstSum = powerSeries(a, b, -m + 1.0, w, true);
      if (!firstSum.converged) return {};
    }
    if (second != 0.0)
    {
      secondSum = powerSeries(cMinusA, cMinusB, m + 1.0, w, true);
      if (!secondSum.converged) return {};
    }
    if (firstSum.logScale != 0.0 || secondSum.logScale != 0.0)
    {
      // (with a pole in the numerator there is no logarithm to take, and no estimate as before)
      if (numeratorPole) return {};
      return connectionFormulaInLogarithms(a, b, c, w, logPrefactor, firstIsAPole, secondIsAPole);
    }
    // (the gamma functions are a few rounding units off themselves, and a ratio that is the exponential of a sum of
    // logarithms carries the rounding of the largest of them)
    const auto errorOf = [&](double ratio, double largestLogarithm, const SeriesSum& sum)
    {
      const double largest = largestLogarithm + std::fabs(logPrefactor);
      return (4.0 * roundingUnit + largest * std::numeric_limits<double>::epsilon()) * std::fabs(ratio) * sum.magnitude;
    };
    return {first * firstSum.value + second * secondSum.value,
            errorOf(first, firstLogarithm, firstSum) + errorOf(second, secondLogarithm, secondSum)};
  }
}

// the logarithmic forms (A&S 15.3.10-12) of the connection formula, for c - a - b the integer 'integerM'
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
// 'distance' is what c - a - b is from the integer: it is part of the error.
Estimate logarithmicFormula(double a, const Parameter& b, double c, double w, double integerM, double distance,
                            double logPrefactor = 0.0, bool rescaled = false)
{
  // (c - a - b was converted to an int whatever its size, which is not defined beyond the range of one, and the
  // finite sum has that many terms: for more than a million of them this form is not taken, and the others are)
  if (!(std::fabs(integerM) <= 1.0e6)) return {};
  const double logW = std::log(w);
  const double k = std::fabs(integerM);
  const double signOfPower = std::fmod(k, 2.0) == 0.0 ? 1.0 : -1.0;  // (-1)^k

  // Gamma(n1) Gamma(n2) / (Gamma(d1) Gamma(d2) Gamma(d3)) exp(logScale), with its sign and the logarithm of its
  // magnitude next to it. (The gamma functions through 'gammaRatio', with the 1 / k! of the logarithmic sum among
  // them: taken one by one, Gamma(c) is an infinity from c = 172 on and the reciprocals of the others zero.) Without a
  // ratio, at a pole of its denominator, there is nothing to sum: up to a million terms of zero were.
  struct Ratio
  {
    double value{};
    double sign{1.0};
    double logMagnitude{};
    double largestLogarithm{};  // (see 'gammaRatio')
    bool pole{true};
  };
  const auto ratioOf = [](double n1, double n2, const Parameter& d1, const Parameter& d2, double d3, double logScale)
  {
    Ratio ratio;
    ratio.pole = isNonPositiveInteger(d1) || isNonPositiveInteger(d2) || isNonPositiveInteger(d3);
    if (ratio.pole) return ratio;
    ratio.value = gammaRatio(n1, n2, d1, d2, d3, logScale, &ratio.largestLogarithm);
    ratio.sign = signOfGamma(n1) * signOfGamma(n2) * signOfGamma(d1) * signOfGamma(d2) * signOfGamma(d3);
    ratio.logMagnitude = logGammaQuotient({n1, n2}, {d1, d2, d3}).value + logScale;
    return ratio;
  };

  // The two sums are of two pairs of parameters, a and b, and c - b and c - a, which are k apart: the finite sum is
  // taken at the lower pair and has the gamma functions of the upper one below it, and the logarithmic sum the other
  // way round. (For 2F1(250, 250; 1000; 0.99999) the prefactor of the logarithmic sum alone is beyond the range of a
  // double and w^500 below it: the power goes into the prefactor, as in the connection formula.)
  // The parameters have their rests: the low bits of one next to a non-positive integer, a = -5 + 2^-50, are not in the
  // double of a - 20, and the distance to the pole is all of 1 / Gamma there. (At the rounded parameter it was a pole,
  // a prefactor of zero, and the whole logarithmic series left out: 2F1(-5 + 2^-50, 28; 3 + 2^-50; 0.7) = -186.11
  // came out as -6.9e-12 with an error estimate of a few rounding units.)
  // Where c - a - b is not the integer but next to it, the two pairs are not k apart, and next to a pole that matters
  // as much as the distance to the integer is part of that to the pole. Both pairs are taken as they are then, and not
  // one of them as the other moved by k: 2F1(311 - 3.3e-11, -20 + 3.3e-11; 296; 0.999995) = -2.4700e-47 is
  // proportional to the distance of c - a to -15, which is not that of b + 5, and came out as -2.4689e-47. Only the
  // digamma functions are taken at the lower pair moved by k. Next to a pole they are one over the distance to it, and
  // the logarithmic sum has them times the 1 / Gamma of the lower pair, which is proportional to its distance: the
  // product does not depend on the distance, and that takes the same distance in both.
  const auto [cMinusA, cMinusB, m] = connectionParameters(a, b, c);
  const bool negative = integerM < 0.0;
  const Parameter lowerA = negative ? cMinusB : Parameter(a);
  const Parameter lowerB = negative ? cMinusA : b;
  const Parameter upperA = negative ? Parameter(a) : cMinusB;
  const Parameter upperB = negative ? b : cMinusA;
  const Parameter psiA = lowerA + k;
  const Parameter psiB = lowerB + k;
  Ratio finiteRatio{};
  if (k > 0.0) finiteRatio = ratioOf(k, c, upperA, upperB, 1.0, (negative ? -k * logW : 0.0) + logPrefactor);
  const Ratio logarithmicRatio = ratioOf(c, 1.0, lowerA, lowerB, k + 1.0, (negative ? 0.0 : k * logW) + logPrefactor);

  // The ratio of the logarithmic sum at a pole of its denominator, and the digamma functions of the sum at their poles
  // as well, in the terms before the one where the Pochhammer symbol next to them is nought: a or b is a non-positive
  // integer at or below -k (or any, for a negative c - a - b). The product has a limit, which is not nought and which
  // this form does not work out; with both sums left out it gave nought with an error of nought, the most certain of
  // answers, and the forms that do have the value were not asked:
  // 2F1(1.5, 1.5; -999999.5; -10) = 1.0000225, which reaches here from the transformation z -> z / (z - 1) as a
  // polynomial of a degree above a million, came out as 0. No estimate.
  if (logarithmicRatio.pole && (isNonPositiveInteger(psiA) || isNonPositiveInteger(psiB))) return {};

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
    const Estimate scaled = logarithmicFormula(a, b, c, w, integerM, distance, logPrefactor - unit, true);
    if (!scaled.valid) return {};
    // (the pass has the rounding of its own exponent in its error; that of the unit is added by 'timesPower')
    return timesPower(1.0, 0.0, scaled.value, scaled.error, unit);
  }

  double value{};
  double magnitude{};
  double error{};  // (of the gamma ratios; the rest is worked out from the magnitude at the end)
  // 'sign' times the ratio times its sum, which 'sumWith' gives with the ratio taken into its terms
  const auto add = [&](const Ratio& ratio, double sign, const auto& sumWith)
  {
    const auto addPart = [&](double part, double magnitudeOfPart)
    {
      value += sign * part;
      magnitude += magnitudeOfPart;
      error +=
          (ratio.largestLogarithm + std::fabs(logPrefactor)) * std::numeric_limits<double>::epsilon() * magnitudeOfPart;
    };
    if (ratio.pole) return true;
    if (!isFiniteValue(ratio.value)) return false;
    if (std::fabs(ratio.value) >= std::numeric_limits<double>::min())
    {
      const SeriesSum sum = sumWith(ratio.value);
      if (!sum.converged) return false;
      addPart(sum.value, sum.magnitude);
      return true;
    }
    // (only in the rescaled pass: the sum with the sign alone, and the ratio in the exponent with it)
    const SeriesSum sum = sumWith(ratio.sign);
    if (!sum.converged || !isFiniteValue(sum.value) || !isFiniteValue(sum.magnitude)) return false;
    const auto withRatio = [&](double x)
    { return x == 0.0 ? 0.0 : std::copysign(std::exp(ratio.logMagnitude + std::log(std::fabs(x))), x); };
    addPart(withRatio(sum.value), withRatio(sum.magnitude));
    return true;
  };
  if (!add(finiteRatio, 1.0, [&](double scale) { return finiteSum(lowerA, lowerB, k, w, scale); })) return {};
  if (!add(logarithmicRatio, -signOfPower,
           [&](double scale) { return logarithmicSum(upperA, upperB, psiA, psiB, k, w, scale); }))
    return {};
  if (!isFiniteValue(value) || !isFiniteValue(magnitude)) return {};
  // (the derivative of the function to c - a - b, by the size of its terms, times the distance)
  const double sensitivity = 1.0 + std::fabs(logW) + std::log1p(std::fabs(a) + std::fabs(b.value) + std::fabs(c));
  return {value, error + (4.0 * roundingUnit + distance * sensitivity) * magnitude};
}

Estimate better(const Estimate& first, const Estimate& second)
{
  if (!first.valid) return second;
  if (!second.valid) return first;
  // (by the errors themselves: relative to values of which none has a digit right, the larger wrong value would look
  // the better one)
  return second.error < first.error ? second : first;
}

// 2F1(a, b; c; z) for 1/2 < z < 1 from the connection formula in 1 - z (A&S 15.3.6), and its logarithmic forms
// (15.3.10-12) when c - a - b is an integer. It takes w = 1 - z, which the caller forms without cancellation.
// Close to an integer the two terms of 15.3.6 cancel to the rounding of Gamma(c - a - b), while the logarithmic
// form taken at that integer is off by the distance to it: both are worked out there, each with its error.
// 'logPrefactor' is the logarithm of a positive factor the result is multiplied by. It goes into the exponents of
// the gamma functions of every term, where it meets the extremes it is there to cancel: with large parameters the
// gamma functions of a term are beyond the range of a double one way and the factor the other, while their
// product is an ordinary number.
Estimate hypergeometric2F1NearOne(double a, const Parameter& b, double c, double w, double logPrefactor = 0.0)
{
  const Parameter m = connectionParameters(a, b, c).m;
  const double distance = std::fabs(fractionOf(m));
  const double integerM = std::round(m.value);
  if (distance == 0.0) return logarithmicFormula(a, b, c, w, integerM, 0.0, logPrefactor);
  const Estimate connection = connectionFormula(a, b, c, w, logPrefactor);
  if (distance > 1.0e-6) return connection;
  return better(connection, logarithmicFormula(a, b, c, w, integerM, distance, logPrefactor));
}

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
// two Pochhammer symbols are written with gamma functions, (x)_m = Gamma(x + m) / Gamma(x), and their quotient is the
// ratio of four of them, of which those that are large and close to each other are taken as one ('logGammaQuotient').
// Gamma(c - q + m) and Gamma(c + m) are such a pair, and Gamma(c) and Gamma(c - q) where c is large, of either sign:
// taken one by one they are the exponential of a difference of logarithms of the size of m ln m, and
// 2F1(-2e6, 1; 1e18; 1) = 1 - 2e-12 came out as 1e-18, 2F1(-2e15, 1; -1e15 - 1/2; 1) = -1 as -235.
// (With c and c - q on either side of -m one of the two symbols is turned round, below, and the other is not. The two
// large gamma functions are then on one side of the ratio, one of a positive and one of a negative argument, and are
// the pair that 'logGammaQuotient' makes of them.)
// The arguments are kept with their rests: for a degree beyond 2^53 the 1 of 1 - x - m is below the last digit of m
// (2F1(-1e16, 2; -1e16 - 4; 1) = 3.33e30 came out as 5e30 with an argument that was one off).
// (Where the large gamma functions are not close, c or q of the size of such a degree, they are taken one by one,
// and the digits that the logarithm of the gamma function of the degree has are lost: a degree beyond 1e15 leaves
// none.)
double chuVandermonde(double m, double q, double c)
{
  constexpr double longestProduct = 1.0e6;
  if (m <= longestProduct)
  {
    const Parameter cMinusQ = exactSum(c, -q);
    double mantissa = 1.0;
    long long exponent = 0;
    for (double k = 0.0; k < m; k += 1.0)
    {
      const double factor = shiftedBy(cMinusQ, k);
      if (factor == 0.0) return 0.0;
      // (each factor by its mantissa and its exponent: for a small c the first quotient alone can be beyond the
      // range, and 2F1(-1022, 511.5; 1e-306; 1) = 0.5685 came out as minus infinity)
      int exponentOfFactor = 0;
      int exponentOfDivisor = 0;
      int shift = 0;
      const double digits = std::frexp(factor, &exponentOfFactor) / std::frexp(c + k, &exponentOfDivisor);
      mantissa = std::frexp(mantissa * digits, &shift);
      exponent += shift + exponentOfFactor - exponentOfDivisor;
      if (!isFiniteValue(mantissa)) return mantissa;
    }
    return std::ldexp(mantissa, static_cast<int>(std::clamp(exponent, -100000LL, 100000LL)));
  }

  // (x)_m = sign Gamma(above) / Gamma(below)
  struct Pochhammer
  {
    double sign{1.0};
    Parameter above;
    Parameter below;
  };
  const auto pochhammer = [m](const Parameter& x) -> Pochhammer
  {
    const Parameter end = x + m;
    // Every factor is negative: (x)_m = (-1)^m (1 - x - m)_m. (The two gamma functions of (x)_m itself are both at a
    // pole there for an integer x.)
    if (end.value <= 0.0) return {std::fmod(m, 2.0) != 0.0 ? -1.0 : 1.0, -x + 1.0, -end + 1.0};
    return {1.0, end, x};
  };
  const Pochhammer numerator = pochhammer(exactSum(c, -q));
  const Pochhammer denominator = pochhammer(c);
  // (a factor c - q + k that is nought is a pole of the gamma function below, and the ratio is nought)
  return numerator.sign * denominator.sign *
         gammaRatio(numerator.above, denominator.below, numerator.below, denominator.above);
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
    const Parameter cMinusQ = exactSum(c, -q);
    best = better(best, poweredSeriesEstimate(1.0 - z, m, p, cMinusQ, c, z / (z - 1.0)));
    // (and for z above 1/2, where z / (z - 1) is beyond one, the same sum from its last term down)
    if (z > 0.5) best = better(best, pfaffPolynomialFromItsEnd(m, cMinusQ, c, z));
    if (best.relativeError() <= 1.0e3 * std::numeric_limits<double>::epsilon()) return best.value;
    // Euler: (1 - z)^(c + m - q) 2F1(c + m, c - q; c; z), a series, for |z| < 1 (a polynomial too where c - q is
    // a non-positive integer)
    // Not for c a non-positive integer (at or below -m here). The polynomial and Pfaff's are finite sums of
    // rational terms in c with (c)_m in the denominator, which is not zero; Euler's series is not: c + m is a
    // non-positive integer too and ends it at -(c + m), before the pole of c, and what the terms beyond the pole
    // add up to in the limit is left out. 2F1(-40, -45; -42; 1/2) = 2.44e-13 came out as half of that, with an
    // error estimate of the rounding that took it over Pfaff's, which is right.
    if (!isNonPositiveInteger(c) && (std::fabs(z) < 1.0 || (z < 1.0 && isNonPositiveInteger(cMinusQ))))
    {
      best = better(best, poweredSeriesEstimate(1.0 - z, cMinusQ + m, exactSum(c, m), cMinusQ, c, z));
    }
    return best.valid ? best.valueIfKnown() : hypergeometric(a, b, c, z);
  }

  const auto [cMinusA, cMinusB, mu] = connectionParameters(a, b, c);
  if (z == 1.0)
  {
    // For c a non-positive integer the function is not defined, and is not a number here as it is at every other z
    // where the series comes to that pole. (Gamma(c) is in the numerator of the formulas below, and what came out
    // was nought where c - a or c - b is such an integer as well, and an infinity in other cases.)
    if (isNonPositiveInteger(c)) return std::numeric_limits<double>::quiet_NaN();
    // the connection formula below takes log(1 - z); at z = 1 Gauss's theorem gives Gamma(c) Gamma(c-a-b) / (Gamma(c-a)
    // Gamma(c-b)) for c - a - b > 0 and the function is unbounded for c - a - b <= 0, with the sign of its prefactor
    // Gamma(c) Gamma(a+b-c) / (Gamma(a) Gamma(b)) (of -Gamma(c) log(1-z) / (Gamma(a) Gamma(b)) for c - a - b = 0)
    // (with the reciprocals of the gamma functions below, which are zero at their poles: for c - a or c - b a
    // non-positive integer the value is zero, where the division by the gamma function at its pole gave a NaN)
    if (mu.value > 0.0) return gammaRatio(c, mu, cMinusA, cMinusB);
    // (only the sign of that prefactor is used: the gamma functions themselves are infinities from 172 on, and
    // their quotient was not a number for a = b = 180, c = 200)
    const double sign = signOfGamma(c) * (mu.value < 0.0 ? signOfGamma(-mu) : 1.0) * signOfGamma(a) * signOfGamma(b);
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
  const auto euler = [&] { return poweredSeriesEstimate(1.0 - z, mu, cMinusA, cMinusB, c, z); };
  // Pfaff with 'first': z' = z / (z - 1), and its distance from 1 is 1 / (1 - z), formed as that: as 1 - z' it lost
  // the digits of |z| and was exactly 1 (an infinity, at z' = 1) for z below -2^53, where the function decays as
  // (-z)^-min(a, b)
  const auto pfaff = [&](double first, double second)
  {
    const double zPfaff = z / (z - 1.0);
    const Parameter cMinusSecond = exactSum(c, -second);
    // (the transformed series is a polynomial where c - 'second' is a non-positive integer, and is summed as one
    // where its degree allows: for parameters as ordinary as a = 1/2, b = 1e10, c = 1 it is a polynomial of 1e10
    // terms, which was summed where the form next to one has the value in three hundred)
    if (zPfaff <= 0.5 || (isNonPositiveInteger(cMinusSecond) && second - c <= longestPolynomial))
    {
      return poweredSeriesEstimate(1.0 - z, -first, first, cMinusSecond, c, zPfaff);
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
      const Estimate estimate = hypergeometric2F1NearOne(first, cMinusSecond, c, w);
      constexpr double smallestWithEveryDigit =
          std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
      if (estimate.valid && std::fabs(estimate.value) >= smallestWithEveryDigit)
      {
        return timesPower(1.0 - z, -first, estimate.value, estimate.error);
      }
    }
    return hypergeometric2F1NearOne(first, cMinusSecond, c, w, -first * std::log(1.0 - z));
  };
  // (for z' beyond 1/2 also by its series, which converges slowly there but does not cancel for positive parameters)
  // It is the last one tried, and where the others have lost their digits (the forms next to one cancel for a
  // large c: 2F1(0.9, -23.8; 694539; -6509) = 1.249 came out of them as -4.9e11) it is given the terms it needs,
  // some 40 / (1 - z') of them: five million, which reaches z = -1e5.
  const auto pfaffSeries = [&](double first, double second)
  { return poweredSeriesEstimate(1.0 - z, -first, first, exactSum(c, -second), c, z / (z - 1.0), 5.0e6); };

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
      representations.push_back([&] { return envelopedSeriesEstimate(a, b, c, z); });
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
  return best.valueIfKnown();
}
