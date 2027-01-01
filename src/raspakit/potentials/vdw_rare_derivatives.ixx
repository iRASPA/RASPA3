module;

export module potential_vdw_rare_derivatives;

import std;

import forcefield;
import vdwparameters;

namespace Potentials::Detail
{
export struct RareVDWDerivatives
{
  double energy;
  double dUdlambda;
  double radialFirstDerivative;
  double radialSecondDerivative;
};

namespace Internal
{
struct RadialJet
{
  double value;
  double first;
  double second;

  constexpr RadialJet(double value_, double first_ = 0.0, double second_ = 0.0)
      : value(value_), first(first_), second(second_)
  {
  }

  static constexpr RadialJet variable(double value) { return RadialJet(value, 1.0, 0.0); }
};

constexpr RadialJet operator+(const RadialJet& a, const RadialJet& b)
{
  return RadialJet(a.value + b.value, a.first + b.first, a.second + b.second);
}

constexpr RadialJet operator-(const RadialJet& a, const RadialJet& b)
{
  return RadialJet(a.value - b.value, a.first - b.first, a.second - b.second);
}

constexpr RadialJet operator-(const RadialJet& a)
{
  return RadialJet(-a.value, -a.first, -a.second);
}

constexpr RadialJet operator*(const RadialJet& a, const RadialJet& b)
{
  return RadialJet(a.value * b.value, a.first * b.value + a.value * b.first,
                   a.second * b.value + 2.0 * a.first * b.first + a.value * b.second);
}

// (By the logarithmic derivative a' / a, and not by the square and the cube of 1 / a: for a = r^12 at the smallest
// radius, 1e-10, the cube is 1e360 and beyond the range of a double, and the second derivative of r^-12, 1e142,
// was an infinity less an infinity.)
inline RadialJet inverse(const RadialJet& a)
{
  double inverseValue = 1.0 / a.value;
  double relativeFirst = a.first * inverseValue;
  return RadialJet(inverseValue, -relativeFirst * inverseValue,
                   (2.0 * relativeFirst * relativeFirst - a.second * inverseValue) * inverseValue);
}

inline RadialJet operator/(const RadialJet& a, const RadialJet& b)
{
  return a * inverse(b);
}

inline RadialJet exponential(const RadialJet& a)
{
  double value = std::exp(a.value);
  return RadialJet(value, value * a.first, value * (a.second + a.first * a.first));
}

inline RadialJet power(const RadialJet& a, double exponent)
{
  double value = std::pow(a.value, exponent);
  double factor = exponent * std::pow(a.value, exponent - 1.0);
  double curvature = exponent * (exponent - 1.0) * std::pow(a.value, exponent - 2.0);
  return RadialJet(value, factor * a.first, curvature * a.first * a.first + factor * a.second);
}

constexpr RadialJet compose(const RadialJet& outer, const RadialJet& inner)
{
  return RadialJet(outer.value, outer.first * inner.first,
                   outer.second * inner.first * inner.first + outer.first * inner.second);
}

inline RadialJet softenedRadius(const RadialJet& radius, double inverseScaling, double w6)
{
  return power(power(radius, 6.0) + 0.5 * inverseScaling * inverseScaling * w6, 1.0 / 6.0);
}

inline RareVDWDerivatives softCoreResult(const RadialJet& radialTerm, const RadialJet& softRadius,
                                         double scaling, double inverseScaling, double w6)
{
  RadialJet spatialTerm = compose(radialTerm, softRadius);
  double softRadius5 = std::pow(softRadius.value, 5);
  // (the second term is not there at full coupling: formed all the same, it is zero times the derivative of the
  // potential, which at an overlap can be beyond the range of a double, and not a number)
  double dUdlambda = radialTerm.value;
  if (inverseScaling != 0.0) dUdlambda -= scaling * inverseScaling * w6 * radialTerm.first / (6.0 * softRadius5);
  return RareVDWDerivatives{scaling * radialTerm.value, dUdlambda, scaling * spatialTerm.first,
                            scaling * spatialTerm.second};
}

inline RareVDWDerivatives linearScalingResult(const RadialJet& radialTerm, double scaling)
{
  return RareVDWDerivatives{scaling * radialTerm.value, radialTerm.value, scaling * radialTerm.first,
                            scaling * radialTerm.second};
}

// The damped dispersion term of Tang and Toennies, f_n(b r) / r^n with
//   f_n(x) = 1 - exp(-x) sum_{k = 0}^{n} x^k / k!.
// At short range f_n is of the order of x^(n + 1) / (n + 1)!, the difference of two numbers next to one: below
// b r = 0.03 it is the rounding of that difference, 1e-16 of either sign, in the value and in the derivatives,
// which the division by r^n makes 1e12 to 1e24. An overlap of two atoms then had an energy of -1e12 K and lower,
// which no overlap test refuses and every move accepts. There it is taken from the rest of the series of the
// exponential, whose terms are all positive and which has the division in it:
//   f_n(x) / r^n = b^n exp(-x) sum_{m >= 1} x^m / (n + m)!
inline RadialJet dampedDispersion(std::size_t order, double b, const RadialJet& r)
{
  const RadialJet br = b * r;
  if (br.value >= 6.0)
  {
    RadialJet sum(1.0);
    RadialJet term(1.0);
    for (std::size_t k = 1; k <= order; ++k)
    {
      term = term * br * (1.0 / static_cast<double>(k));
      sum = sum + term;
    }
    return (1.0 - exponential(-br) * sum) * power(r, -static_cast<double>(order));
  }

  // S(x) = sum_{m >= 1} x^m / (n + m)! with its first two derivatives
  const double x = br.value;
  double factorial = 1.0;
  for (std::size_t k = 2; k <= order; ++k) factorial *= static_cast<double>(k);
  double coefficient = 1.0 / factorial;  // 1 / (n + m)!
  double xPower = 1.0;                   // x^(m - 2)
  double value = 0.0, first = 0.0, second = 0.0;
  for (std::size_t m = 1; m <= 200; ++m)
  {
    coefficient /= static_cast<double>(order + m);
    const double dm = static_cast<double>(m);
    // (x^(m - 2) for m = 1 is not formed: its coefficient is zero)
    const double secondTerm = m >= 2 ? dm * (dm - 1.0) * coefficient * xPower : 0.0;
    const double firstTerm = m >= 2 ? dm * coefficient * xPower * x : coefficient;
    const double valueTerm = m >= 2 ? coefficient * xPower * x * x : coefficient * x;
    value += valueTerm;
    first += firstTerm;
    second += secondTerm;
    if (m >= 2)
    {
      xPower *= x;
      if (secondTerm <= std::numeric_limits<double>::epsilon() * second) break;
    }
  }
  const RadialJet series(value, first * br.first, second * br.first * br.first + first * br.second);
  return std::pow(b, static_cast<double>(order)) * (exponential(-br) * series);
}
}  // namespace Internal

// The energy and the derivatives in the distance at the squared distance 'rr', which is held off zero in place: the
// caller divides the derivatives by the distance they were taken at.
export [[clang::noinline]] [[clang::preserve_most]] inline RareVDWDerivatives evaluateRareVDWDerivatives(
    const VDWParameters& p, double scalingA, double scalingB, double& rr, VDWParameters::Type potentialType)
{
  using namespace Internal;

  // Held off zero as in the Lennard-Jones form (potentialVDW): at r = 0 the powers of the radius and the
  // soft-core quotients were 0 / 0 at full coupling, a NaN in the energy that no overlap test sees.
  rr = std::max(rr, 1.0e-20);
  if (potentialType == VDWParameters::Type::Mie)
  {
    // The powers of the other forms, r^-14 and less, are within the range of a double at 1e-10 Angstrom. Those of a
    // Mie pair, n of up to 36 for the SAFT force fields and any number in an input, are not: the distance is held where
    // C r^-(n + 4) is 1e260, with C the larger coefficient. That is the largest factor of a Hessian but for n (n + 2);
    // the other 48 decades are for that, for the 1 / r^5 of a soft core and for sums over pairs. It is 2e-6 Angstrom
    // for a bead of the size of SF6, n = 36 and C = 1e28. (The bound was on r^-(n + 2), without C and the two powers
    // the caller divides by: the factor was an infinity, which times a component of the separation that is zero is not
    // a number. 'VDWParameters::potentialEnergyAtFullCoupling' holds the same distance.)
    const double steepest = std::max({p.parameters.y, p.parameters.w, 1.0});
    const double largest = std::max({std::fabs(p.parameters.x), std::fabs(p.parameters.z), 1.0});
    const double shortest = std::pow(10.0, (std::log10(largest) - 260.0) / (steepest + 4.0));
    rr = std::max(rr, shortest * shortest);
  }
  double scaling = scalingA * scalingB;
  double inverseScaling = 1.0 - scaling;
  RadialJet radius = RadialJet::variable(std::sqrt(rr));

  if (potentialType == VDWParameters::Type::Morse)
  {
    RadialJet exponentialTerm = exponential(-p.parameters.y * (radius - p.parameters.z));
    RadialJet term = p.parameters.x * ((1.0 - exponentialTerm) * (1.0 - exponentialTerm) - 1.0) - p.shift;
    return linearScalingResult(term, scaling);
  }

  if (potentialType == VDWParameters::Type::MatsuokaClementiYoshimine)
  {
    RadialJet term = p.parameters.x * exponential(-p.parameters.y * radius) +
                     p.parameters.z * exponential(-p.parameters.w * radius) - p.shift;
    return linearScalingResult(term, scaling);
  }

  if (potentialType == VDWParameters::Type::RepulsiveHarmonic)
  {
    double range = p.parameters.y;
    if (radius.value >= range) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
    RadialJet displacement = 1.0 - radius / range;
    // finite at r = 0, so scaled linearly like the other forms without a soft core: U = s (u - shift), dU/ds = u - shift
    RadialJet term = 0.5 * p.parameters.x * displacement * displacement - p.shift;
    return linearScalingResult(term, scaling);
  }

  if (potentialType == VDWParameters::Type::WeeksChandlerAndersen)
  {
    double sigma2 = p.parameters.y * p.parameters.y;
    if (rr > std::cbrt(2.0) * sigma2) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};

    double sigma6 = sigma2 * sigma2 * sigma2;
    double eps4 = 4.0 * p.parameters.x;
    RadialJet softRadius = softenedRadius(radius, inverseScaling, sigma6);
    RadialJet radial = RadialJet::variable(softRadius.value);
    RadialJet u6 = sigma6 * power(radial, -6.0);
    double gcut = 1.0 / (2.0 + 0.5 * inverseScaling * inverseScaling);
    RadialJet term = eps4 * (u6 * u6 - u6) - eps4 * (gcut * gcut - gcut);
    RareVDWDerivatives result = softCoreResult(term, softRadius, scaling, inverseScaling, sigma6);
    result.dUdlambda -= scaling * eps4 * inverseScaling * (2.0 * gcut - 1.0) * gcut * gcut;
    return result;
  }

  // (the powers of the radius below are negative powers, and not quotients by positive ones: see 'inverse')
  double w6 = p.parameters2.w;
  RadialJet softRadius = softenedRadius(radius, inverseScaling, w6);
  RadialJet r = RadialJet::variable(softRadius.value);
  RadialJet term(0.0);

  switch (potentialType)
  {
    case VDWParameters::Type::BuckingHam:
      term = p.parameters.x * exponential(-p.parameters.y * r) - p.parameters.z * power(r, -6.0) - p.shift;
      break;
    case VDWParameters::Type::FeynmannHibbs:
    {
      double eps4 = 4.0 * p.parameters.x;
      RadialJet u6 = std::pow(p.parameters.y, 6) * power(r, -6.0);
      term = eps4 * (u6 * u6 - u6) +
             eps4 * p.parameters2.x * (132.0 * u6 * u6 - 30.0 * u6) * power(r, -2.0) - p.shift;
      break;
    }
    case VDWParameters::Type::MM3:
    {
      RadialJet ratio = p.parameters.y / r;
      if (ratio.value > 3.02)
      {
        term = p.parameters.x * 192.270 * ratio * ratio - p.shift;
      }
      else
      {
        term = p.parameters.x *
                   (1.84e5 * exponential(-12.0 * r / p.parameters.y) - 2.25 * power(ratio, 6.0)) -
               p.shift;
      }
      break;
    }
    case VDWParameters::Type::BornHugginsMeyer:
      term = p.parameters.x * exponential(p.parameters.y * (p.parameters.z - r)) -
             p.parameters.w * power(r, -6.0) - p.parameters2.x * power(r, -8.0) - p.shift;
      break;
    case VDWParameters::Type::LennardJonesShiftedForce:
    {
      double eps4 = 4.0 * p.parameters.x;
      double c6 = p.parameters2.x;
      double cutoff = p.parameters2.y;
      // (zero from where the softened distance reaches the cut-off, as the two switched forms below and the
      // gradient orders of 'potentialVDW': the term linear in r - rc goes on past it, and a scaled pair, whose
      // softened distance is beyond its own, had an energy that jumped where it left the pair loop)
      if (r.value >= cutoff) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
      double linearCoefficient = 12.0 * c6 * c6 - 6.0 * c6;
      RadialJet u6 = std::pow(p.parameters.y, 6) * power(r, -6.0);
      term = eps4 * (u6 * u6 - u6 - c6 * (c6 - 1.0) + linearCoefficient * (r - cutoff) / cutoff);
      break;
    }
    case VDWParameters::Type::LennardJonesSecondOrderTaylorShifted:
    {
      double eps4 = 4.0 * p.parameters.x;
      double c6 = p.parameters2.x;
      double cutoff = p.parameters2.y;
      // (zero from where the softened distance reaches the cut-off, as the shifted-force form above)
      if (r.value >= cutoff) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
      double linearCoefficient = 12.0 * c6 * c6 - 6.0 * c6;
      double quadraticCoefficient = 156.0 * c6 * c6 - 42.0 * c6;
      RadialJet displacement = (r - cutoff) / cutoff;
      RadialJet u6 = std::pow(p.parameters.y, 6) * power(r, -6.0);
      term = eps4 * (u6 * u6 - u6 - c6 * (c6 - 1.0) + linearCoefficient * displacement -
                     0.5 * quadraticCoefficient * displacement * displacement);
      break;
    }
    case VDWParameters::Type::LennardJonesSwitched:
    {
      double eps4 = 4.0 * p.parameters.x;
      double rc = p.parameters2.x;
      double rs = p.parameters2.y;
      if (r.value >= rc) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
      RadialJet u6 = std::pow(p.parameters.y, 6) * power(r, -6.0);
      term = eps4 * (u6 * u6 - u6);
      if (r.value > rs)
      {
        RadialJet x = (r - rs) * p.parameters2.z;
        RadialJet x3 = x * x * x;
        term = term * (1.0 + x3 * (-10.0 + x * (15.0 - 6.0 * x)));
      }
      break;
    }
    case VDWParameters::Type::LennardJonesForceSwitched:
    {
      double eps4 = 4.0 * p.parameters.x;
      double rc = p.parameters2.x;
      double rs = p.parameters2.y;
      double q = p.parameters2.z;
      if (r.value >= rc) return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
      double sigma6 = std::pow(p.parameters.y, 6);
      double c6 = eps4 * sigma6;
      double c12 = c6 * sigma6;
      double invRc3 = 1.0 / (rc * rc * rc);
      if (r.value <= rs)
      {
        double invRs3 = invRc3 / q;
        term = c12 * (1.0 * power(r, -12.0) - invRc3 * invRc3 * invRs3 * invRs3) -
               c6 * (1.0 * power(r, -6.0) - invRc3 * invRs3);
      }
      else
      {
        RadialJet d3 = power(r, -3.0) - invRc3;
        RadialJet d6 = power(r, -6.0) - invRc3 * invRc3;
        term = c12 * d6 * d6 / (1.0 - q * q) - c6 * d3 * d3 / (1.0 - q);
      }
      break;
    }
    case VDWParameters::Type::Potential12_6:
      term = p.parameters.x * power(r, -12.0) - p.parameters.y * power(r, -6.0) - p.shift;
      break;
    case VDWParameters::Type::Potential12_6_2_0:
      term = p.parameters.x * power(r, -12.0) + p.parameters.y * power(r, -6.0) +
             p.parameters.z * power(r, -2.0) + p.parameters.w - p.shift;
      break;
    case VDWParameters::Type::CFF9_6:
      term = p.parameters.x * power(r, -9.0) - p.parameters.y * power(r, -6.0) - p.shift;
      break;
    case VDWParameters::Type::CFFEpsilonSigma:
    {
      RadialJet ratio = p.parameters.y / r;
      term = p.parameters.x * (2.0 * power(ratio, 9.0) - 3.0 * power(ratio, 6.0)) - p.shift;
      break;
    }
    case VDWParameters::Type::Generic:
      term = p.parameters.x * exponential(-p.parameters.y * r) - p.parameters.z * power(r, -4.0) -
             p.parameters.w * power(r, -6.0) - p.parameters2.x * power(r, -8.0) -
             p.parameters2.y * power(r, -10.0) - p.shift;
      break;
    case VDWParameters::Type::PHAST:
    case VDWParameters::Type::PellenqNicholson:
    {
      RadialJet br = p.parameters.y * r;
      term = p.parameters.x * exponential(-br) - p.parameters.z * dampedDispersion(6, p.parameters.y, r) -
             p.parameters.w * dampedDispersion(8, p.parameters.y, r) -
             p.parameters2.x * dampedDispersion(10, p.parameters.y, r) - p.shift;
      break;
    }
    case VDWParameters::Type::HydratedIonWater:
      term = p.parameters.x * exponential(-p.parameters.y * r) - p.parameters.z * power(r, -4.0) -
             p.parameters.w * power(r, -6.0) - p.parameters2.x * power(r, -12.0) - p.shift;
      break;
    case VDWParameters::Type::Mie:
      term = p.parameters.x * power(r, -p.parameters.y) - p.parameters.z * power(r, -p.parameters.w) - p.shift;
      break;
    default:
      return RareVDWDerivatives{0.0, 0.0, 0.0, 0.0};
  }

  return softCoreResult(term, softRadius, scaling, inverseScaling, w6);
}
}  // namespace Potentials::Detail
