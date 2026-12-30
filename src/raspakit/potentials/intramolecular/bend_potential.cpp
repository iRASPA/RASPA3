module;

module bend_potential;

import std;

import archive;
import finite_value;
import randomnumbers;
import rejection_envelope;
import double3;
import units;
import bend_potential_gradient_hessian_strain;

BendPotential::BendPotential(std::array<std::size_t, 3> identifiers, BendType type,
                             std::vector<double> vector_parameters)
    : identifiers(identifiers), type(type)
{
  for (std::size_t i = 0; i < std::min(vector_parameters.size(), maximumNumberOfBendParameters); ++i)
  {
    parameters[i] = vector_parameters[i];
  }
  switch (type)
  {
    case BendType::Fixed:
    case BendType::Rigid:
      // the angle in degrees, as given (generateBendAngle and logBoltzmannConeNormalization take it in radians; a
      // Rigid bend used to keep the degrees, a cone at 109.47 rad and a normalization of log(sin(180 rad)) < 0: NaN)
      parameters[0] *= Units::DegreesToRadians;
      break;
    case BendType::Harmonic:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    case BendType::CoreShell:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    case BendType::Quartic:
      // (1/2)p_0*(theta-p_1)^2+(1/3)*p_2*(theta-p_1)^3+(1/4)*p_2*(theta-p_1)^4
      // ======================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      parameters[2] *= Units::KelvinToEnergy;
      parameters[3] *= Units::KelvinToEnergy;
      break;
    case BendType::CFF_Quartic:
      // p_0*(theta-p_1)^2+p_2*(theta-p_1)^3+p_3*(theta-p_1)^4
      // =====================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      parameters[2] *= Units::KelvinToEnergy;
      parameters[3] *= Units::KelvinToEnergy;
      break;
    case BendType::HarmonicCosine:
      // (1/2)*p_0*(cos(theta)-cos(p_1))^2
      // ===============================================
      // p_0/k_B [K]
      // p_1     [degrees]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] = std::cos(parameters[1] * Units::DegreesToRadians);
      break;
    case BendType::Cosine:
      // p_0*(1+cos(p_1*theta-p_2))
      // ===============================================
      // p_0/k_B [K]
      // p_1     [-]
      // p_2     [degrees]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[2] *= Units::DegreesToRadians;
      break;
    case BendType::Tafipolsky:
      // 0.5*p_0*(1+cos(theta))*(1+cos(2*theta))
      // ===============================================
      // p_0/k_B [K]
      parameters[0] *= Units::KelvinToEnergy;
      break;
    case BendType::MM3_inplane:
      // the in-plane angle is that of B projected onto the plane of A, C and the fourth atom D, and a bend holds
      // three atoms: every caller passed no D, and the term was evaluated as the ordinary MM3 bend
      throw std::runtime_error(
          "BendPotential: 'MM3_INPLANE' is not supported (the in-plane angle needs a fourth atom, which a bend does "
          "not carry); use 'MM3' or an inversion bend\n");
    case BendType::MM3:
      // p_0*(theta-p_1)^2(1-0.014*(theta-p_1)+5.6e-5*(theta-p_1)^2-7e-7*(theta-p_1)^3+2.2e-8(theta-p_1)^4)
      // =================================================================================================
      // p_0/k_B [mdyne A/rad^2]
      // p_1     [degrees]
      parameters[0] *= 0.021914 * Units::KCalPerMolToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    default:
      std::unreachable();
  }
}

void BendPotential::scaleEnergy(double factor)
{
  switch (type)
  {
    case BendType::Fixed:
    case BendType::Rigid:
      break;
    case BendType::Harmonic:
    case BendType::CoreShell:
    case BendType::HarmonicCosine:
    case BendType::Cosine:
    case BendType::Tafipolsky:
    case BendType::MM3:
    case BendType::MM3_inplane:
      parameters[0] *= factor;
      break;
    case BendType::Quartic:
    case BendType::CFF_Quartic:
      parameters[0] *= factor;
      parameters[2] *= factor;
      parameters[3] *= factor;
      break;
  }
}

std::string BendPotential::print() const
{
  switch (type)
  {
    case BendType::Fixed:
      return std::format("{} - {} - {} : FIXED\n", identifiers[0], identifiers[1], identifiers[2]);
    case BendType::Rigid:
      return std::format("{} - {} - {} : RIGID\n", identifiers[0], identifiers[1], identifiers[2]);
    case BendType::Harmonic:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      return std::format("{} - {} - {} : HARMONIC p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees]\n", identifiers[0],
                         identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
                         parameters[1] * Units::RadiansToDegrees);
    case BendType::CoreShell:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      return std::format("{} - {} - {} : CORE_SHELL p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees]\n", identifiers[0],
                         identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
                         parameters[1] * Units::RadiansToDegrees);
    case BendType::Quartic:
      // (1/2)p_0*(theta-p_1)^2+(1/3)*p_2*(theta-p_1)^3+(1/4)*p_2*(theta-p_1)^4
      // ======================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      return std::format(
          "{} - {} - {} : QUARTIC p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees], p_2/k_B={:g} [K/rad^3], p_3/k_B={:g} "
          "[K/rad^4]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
          parameters[1] * Units::RadiansToDegrees, parameters[2] * Units::EnergyToKelvin,
          parameters[3] * Units::EnergyToKelvin);
    case BendType::CFF_Quartic:
      // p_0*(theta-p_1)^2+p_2*(theta-p_1)^3+p_3*(theta-p_1)^4
      // =====================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      return std::format(
          "{} - {} - {} : CFF_QUARTIC p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees], p_2/k_B={:g} [K/rad^3], p_3/k_B={:g} "
          "[K/rad^4]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
          parameters[1] * Units::RadiansToDegrees, parameters[2] * Units::EnergyToKelvin,
          parameters[3] * Units::EnergyToKelvin);
    case BendType::HarmonicCosine:
      // (1/2)*p_0*(cos(theta)-cos(p_1))^2
      // ===============================================
      // p_0/k_B [K]
      // p_1     [degrees]
      return std::format("{} - {} - {} : HARMONIC_COSINE p_0/k_B={:g} [K], p_1={:g} [degrees]\n", identifiers[0],
                         identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
                         std::acos(parameters[1]) * Units::RadiansToDegrees);
    case BendType::Cosine:
      // p_0*(1+cos(p_1*theta-p_2))
      // ===============================================
      // p_0/k_B [K]
      // p_1     [-]
      // p_2     [degrees]
      return std::format("{} - {} - {} : COSINE p_0/k_B={:g} [K], p_1={:g} [-], p_2={:g} [degrees]\n", identifiers[0],
                         identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin, parameters[1],
                         parameters[2] * Units::RadiansToDegrees);
    case BendType::Tafipolsky:
      // 0.5*p_0*(1+cos(theta))*(1+cos(2*theta))
      // ===============================================
      // p_0/k_B [K]
      return std::format("{} - {} - {} : TAFIPOLSKY p_0/k_B={:g} [K]\n", identifiers[0], identifiers[1], identifiers[2],
                         parameters[0] * Units::EnergyToKelvin);
    case BendType::MM3:
      // p_0*(theta-p_1)^2(1-0.014*(theta-p_1)+5.6e-5*(theta-p_1)^2-7e-7*(theta-p_1)^3+2.2e-8(theta-p_1)^4)
      // =================================================================================================
      // p_0/k_B [mdyne A/rad^2]
      // p_1     [degrees]
      return std::format("{} - {} - {} : MM3 p_0/k_B={:g} [mdyne A/rad^2], p_1={:g} [degrees]\n", identifiers[0],
                         identifiers[1], identifiers[2], parameters[0] / (0.021914 * Units::KCalPerMolToEnergy),
                         parameters[1] * Units::RadiansToDegrees);
    case BendType::MM3_inplane:
      // p_0*(theta-p_1)^2(1-0.014*(theta-p_1)+5.6e-5*(theta-p_1)^2-7e-7*(theta-p_1)^3+2.2e-8(theta-p_1)^4)
      // =================================================================================================
      // p_0/k_B [mdyne A/rad^2]
      // p_1     [degrees]
      return std::format("{} - {} - {} : MM3_INPLANE p_0/k_B={:g} [mdyne A/rad^2], p_1={:g} [degrees]\n",
                         identifiers[0], identifiers[1], identifiers[2],
                         parameters[0] / (0.021914 * Units::KCalPerMolToEnergy),
                         parameters[1] * Units::RadiansToDegrees);
    default:
      std::unreachable();
  }
}


// Exact rejection sampling of the bend-angle density p(theta) ~ sin(theta) exp(-beta u(theta)) on
// [0, pi]: uniform proposals against a grid-estimated envelope (the 10% headroom covers the
// discretization error of the grid maximum for these smooth one-dimensional densities). Note the
// solid-angle Jacobian is a single power of sin(theta) -- a direction placed on the cone with a
// uniform azimuth -- where the former samplers accepted with sin^2(theta).
template <typename EnergyFunction>
static double sampleBendAngleRejection(const Potentials::PotentialTag &tag, RandomNumber &random, double beta,
                                       EnergyFunction energy)
{
  // the envelope depends on the potential and the temperature only: estimated once per thread
  // (as a logarithm, like the bond sampler: an attractive bend some seven hundred kT deep has a Boltzmann factor
  // at its minimum that a double does not hold, which made the envelope infinite, rejected every finite
  // proposal and accepted inf/inf)
  const double logEnvelope = Potentials::cachedEnvelope(
      tag, beta, 0.0, std::numbers::pi,
      [&]
      {
        constexpr std::size_t numberOfGridPoints = 1024;
        double maximum = -std::numeric_limits<double>::max();
        for (std::size_t i = 0; i != numberOfGridPoints; ++i)
        {
          double t = std::numbers::pi * (static_cast<double>(i) + 0.5) / static_cast<double>(numberOfGridPoints);
          maximum = std::max(maximum, std::log(std::sin(t)) - beta * energy(t));
        }
        return std::log(1.1) + maximum;
      });

  // the same draws as before: one uniform for the angle and one for the acceptance per trial
  double theta;
  for (;;)
  {
    theta = std::numbers::pi * random.uniform();
    const double sinTheta = std::sin(theta);
    const double uniform = random.uniform();
    if (!(sinTheta > 0.0)) continue;  // zero density at the pole
    // an angle of zero density (an infinite energy) is never accepted, also not by a uniform draw of exactly zero,
    // whose logarithm would compare equal to the logarithm of that density
    const double logDensity = std::log(sinTheta) - beta * energy(theta);
    if (isFiniteValue(logDensity) && uniform > 0.0 && std::log(uniform) <= logDensity - logEnvelope) break;
  }
  return theta;
}

double BendPotential::generateBendAngle(RandomNumber &random, double beta) const
{
  const Potentials::PotentialTag tag(2, static_cast<int>(type), parameters);
  double theta, sigma;

  switch (type)
  {
    case BendType::Fixed:
      return parameters[0];
    case BendType::Rigid:
      return parameters[0];
    case BendType::Harmonic:
    case BendType::CoreShell:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [radians]
      //
      // Stiff bends: Gaussian proposals (the exact Boltzmann factor of the harmonic bend) restricted
      // to (0, pi), accepted with the sin(theta) solid-angle Jacobian (a valid envelope: sin <= 1).
      // Soft or zero-strength bends (sigma not well below pi, where Gaussian proposals rarely land
      // inside the interval; for k = 0 never) use the generic grid-envelope sampler instead.
      // (a term of no strength has no width: taken through the soft branch on its strength, not on a
      // comparison with the infinity of 1/0, which the finite-math build may fold away)
      sigma = (parameters[0] > 0.0) ? std::sqrt(1.0 / (beta * parameters[0])) : 0.0;
      if (!(parameters[0] > 0.0) || !(sigma < 1.0))
      {
        return sampleBendAngleRejection(tag, random, beta,
            [&](double t) { return 0.5 * parameters[0] * (t - parameters[1]) * (t - parameters[1]); });
      }
      do theta = random.Gaussian(parameters[1], sigma);
      while ((theta <= 0.0) || (theta >= std::numbers::pi) || (random.uniform() > std::sin(theta)));
      return theta;
    case BendType::Quartic:
      // (1/2)p_0*(theta-p_1)^2+(1/3)*p_2*(theta-p_1)^3+(1/4)*p_2*(theta-p_1)^4
      // ======================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [radians]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      {
                                        return 0.5 * parameters[0] * std::pow(t - parameters[1], 2) +
                                               (1.0 / 3.0) * parameters[2] * std::pow(t - parameters[1], 3) +
                                               0.25 * parameters[3] * std::pow(t - parameters[1], 4);
                                      });
    case BendType::CFF_Quartic:
      // p_0*(theta-p_1)^2+p_2*(theta-p_1)^3+p_3*(theta-p_1)^4
      // =====================================================
      // p_0/k_B [K/rad^2]
      // p_1     [radians]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      {
                                        return parameters[0] * std::pow(t - parameters[1], 2) +
                                               parameters[2] * std::pow(t - parameters[1], 3) +
                                               parameters[3] * std::pow(t - parameters[1], 4);
                                      });
    case BendType::HarmonicCosine:
      // (1/2)*p_0*(cos(theta)-cos(p_1))^2
      // ===============================================
      // p_0/k_B [K]
      // p_1     [radians]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      { return 0.5 * parameters[0] * std::pow(std::cos(t) - parameters[1], 2); });
    case BendType::Cosine:
      // p_0*(1+cos(p_1*theta-p_2))
      // ===============================================
      // p_0/k_B [K]
      // p_1     [-]
      // p_2     [radians]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      { return parameters[0] * (1.0 + std::cos(parameters[1] * t - parameters[2])); });
    case BendType::Tafipolsky:
      // 0.5*p_0*(1+cos(theta))*(1+cos(2*theta))
      // ===============================================
      // p_0/k_B [K]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      { return 0.5 * parameters[0] * (1.0 + std::cos(t)) * (1.0 + std::cos(2.0 * t)); });
    case BendType::MM3:
    case BendType::MM3_inplane:
      // p_0*(theta-p_1)^2(1-0.014*(theta-p_1)+5.6e-5*(theta-p_1)^2-7e-7*(theta-p_1)^3+2.2e-8(theta-p_1)^4)
      // =================================================================================================
      // p_0/k_B [mdyne A/rad^2]
      // p_1     [radians]
      return sampleBendAngleRejection(tag, random, beta,
                                      [&](double t)
                                      {
                                        double temp = (t - parameters[1]) * Units::RadiansToDegrees;
                                        double temp2 = temp * temp;
                                        return parameters[0] * temp2 *
                                               (1.0 - 0.014 * temp + 5.6e-5 * temp2 - 7.0e-7 * temp * temp2 +
                                                2.2e-8 * temp2 * temp2);
                                      });
    default:
      std::unreachable();
  }
}

double BendPotential::logBoltzmannConeNormalization(double beta) const
{
  // Delta-distributed bend angles: the direction density is delta(theta - theta0) on the solid-angle
  // measure sin(theta) dtheta dphi, contributing 2 pi sin(theta0).
  switch (type)
  {
    case BendType::Fixed:
    case BendType::Rigid:
    {
      // a fixed angle of 0 or 180 degrees is a single direction, not a cone: no measure and no factor (the
      // logarithm of sin was minus infinity at 0, and -34.8, the rounding of sin(pi), for a linear bend)
      const double sine = std::sin(parameters[0]);
      if (!(sine > 1.0e-12)) return 0.0;
      return std::log(2.0 * std::numbers::pi * sine);
    }
    default:
      break;
  }

  using ParameterArray = std::remove_cvref_t<decltype(parameters)>;
  using CacheKey = std::tuple<BendType, ParameterArray, double>;
  thread_local std::map<CacheKey, double> cache{};
  const CacheKey key{type, parameters, beta};
  if (auto it = cache.find(key); it != cache.end()) return it->second;

  constexpr std::size_t numberOfGridPoints = 4096;
  const double3 posA{1.0, 0.0, 0.0};
  const double3 posB{0.0, 0.0, 0.0};
  const double h = std::numbers::pi / static_cast<double>(numberOfGridPoints);
  // summed with the largest exponent taken out (as for the bond): the Boltzmann factor at the bottom of a deep
  // well is beyond a double, and the logarithm of the integral is not
  std::vector<double> exponents(numberOfGridPoints);
  double largest = -std::numeric_limits<double>::max();
  for (std::size_t i = 0; i != numberOfGridPoints; ++i)
  {
    const double theta = (static_cast<double>(i) + 0.5) * h;
    const double3 posC{std::cos(theta), std::sin(theta), 0.0};
    exponents[i] = -beta * calculateEnergy(posA, posB, posC, std::nullopt);
    largest = std::max(largest, exponents[i]);
  }
  double integral = 0.0;
  for (std::size_t i = 0; i != numberOfGridPoints; ++i)
  {
    const double theta = (static_cast<double>(i) + 0.5) * h;
    integral += std::sin(theta) * std::exp(exponents[i] - largest);
  }
  const double result = std::log(2.0 * std::numbers::pi * integral * h) + largest;

  cache[key] = result;
  return result;
}

double BendPotential::calculateEnergy(const double3 &posA, const double3 &posB, const double3 &posC,
                                      const std::optional<const double3> &posD) const
{
  double cos_theta, theta;
  // the sine of the angle, from the cross product of the two arms (in the measure of 'cos_theta')
  double sin_theta;
  double temp, temp2;

  // For four atoms, compute the in-plane angle: project B onto the A-C-D plane
  if (posD.has_value())
  {
    double3 dr_ad = posA - posD.value();
    double3 dr_bd = posB - posD.value();
    double3 dr_cd = posC - posD.value();

    double3 t = double3::cross(dr_ad, dr_cd);
    double rt2 = double3::dot(t, t);
    // A, C and D on one line span no plane to project B onto, and an arm of no length has no angle (below): the
    // quotients were 0 / 0, a NaN for the energy. No angle, no energy, as the device kernel takes it ('bendTerm').
    if (!(rt2 > 0.0)) return 0.0;
    double delta = -double3::dot(t, dr_bd) / rt2;

    double3 ip = posB + delta * t;

    double3 ap = posA - ip;
    double rap2 = double3::dot(ap, ap);

    double3 cp = posC - ip;
    double rcp2 = double3::dot(cp, cp);
    if (!(rap2 > 0.0) || !(rcp2 > 0.0)) return 0.0;

    cos_theta = double3::dot(ap, cp) / std::sqrt(rap2 * rcp2);
    cos_theta = std::clamp(cos_theta, -1.0, 1.0);
    sin_theta = double3::cross(ap, cp).length() / std::sqrt(rap2 * rcp2);
  }
  else
  {
    double3 dr_ab = posA - posB;
    double r_ab = std::sqrt(double3::dot(dr_ab, dr_ab));

    double3 dr_cb = posC - posB;
    double r_cb = std::sqrt(double3::dot(dr_cb, dr_cb));
    // An arm of no length (two of the three atoms on one point) has no direction, and the bend no angle: the unit
    // vectors were 0 / 0 and the energy a NaN. No angle, no energy, as the device kernel takes it ('bendTerm') and
    // as the gradient does ('bendPotentialEnergyGradientHessianStrain').
    if (!(r_ab > 0.0) || !(r_cb > 0.0)) return 0.0;
    dr_ab /= r_ab;
    dr_cb /= r_cb;

    cos_theta = double3::dot(dr_ab, dr_cb);
    cos_theta = std::clamp(cos_theta, -1.0, 1.0);
    sin_theta = double3::cross(dr_ab, dr_cb).length();
  }

  // the angle itself only for the types written in the angle; the cosine forms use cos_theta
  // It is taken from the sine and the cosine together, as the gradient takes it: the arc cosine resolves an angle
  // near 0 or 180 degrees to about 1.5e-8 rad only, so that the energy there was that of another angle than the
  // one the gradient and the Hessian are of.
  switch (type)
  {
    case BendType::Harmonic:
    case BendType::CoreShell:
    case BendType::Quartic:
    case BendType::CFF_Quartic:
    case BendType::HarmonicCosine:
    case BendType::Cosine:
    case BendType::Tafipolsky:
    case BendType::MM3:
    case BendType::MM3_inplane:
      theta = std::atan2(sin_theta, cos_theta);
      break;
    default:
      theta = 0.0;
      break;
  }

  switch (type)
  {
    case BendType::Fixed:
      return 0.0;
    case BendType::Rigid:
      return 0.0;
    case BendType::Harmonic:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      return 0.5 * parameters[0] * (theta - parameters[1]) * (theta - parameters[1]);
    case BendType::CoreShell:
      // (1/2)p_0*(theta-p_1)^2
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      return 0.5 * parameters[0] * (theta - parameters[1]) * (theta - parameters[1]);
    case BendType::Quartic:
      // (1/2)p_0*(theta-p_1)^2+(1/3)*p_2*(theta-p_1)^3+(1/4)*p_2*(theta-p_1)^4
      // ======================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      temp = theta - parameters[1];
      temp2 = temp * temp;
      return 0.5 * parameters[0] * temp2 + (1.0 / 3.0) * parameters[2] * temp * temp2 +
             0.25 * parameters[3] * temp2 * temp2;
    case BendType::CFF_Quartic:
      // p_0*(theta-p_1)^2+p_2*(theta-p_1)^3+p_3*(theta-p_1)^4
      // =====================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2/k_B [K/rad^3]
      // p_3/k_B [K/rad^4]
      temp = theta - parameters[1];
      temp2 = temp * temp;
      return parameters[0] * temp2 + parameters[2] * temp * temp2 + parameters[3] * temp2 * temp2;
    case BendType::HarmonicCosine:
      // (1/2)*p_0*(cos(theta)-cos(p_1))^2
      // ===============================================
      // p_0/k_B [K]
      // p_1     [degrees]
      temp = cos_theta - parameters[1];
      temp2 = temp * temp;
      return 0.5 * parameters[0] * temp2;
    case BendType::Cosine:
      // p_0*(1+cos(p_1*theta-p_2))
      // ===============================================
      // p_0/k_B [K]
      // p_1     [-]
      // p_2     [degrees]
      temp = parameters[1] * theta - parameters[2];
      return parameters[0] * (1.0 + std::cos(temp));
    case BendType::Tafipolsky:
      // 0.5*p_0*(1+cos(theta))*(1+cos(2*theta))
      // ===============================================
      // p_0/k_B [K]
      return 0.5 * parameters[0] * (1.0 + std::cos(theta)) * (1.0 + std::cos(2.0 * theta));
    case BendType::MM3:
    case BendType::MM3_inplane:
      // p_0*(theta-p_1)^2(1-0.014*(theta-p_1)+5.6e-5*(theta-p_1)^2-7e-7*(theta-p_1)^3+2.2e-8(theta-p_1)^4)
      // =================================================================================================
      // p_0/k_B [mdyne A/rad^2]
      // p_1     [degrees]
      temp = (theta - parameters[1]) * Units::RadiansToDegrees;
      temp2 = temp * temp;
      return parameters[0] * temp2 *
             (1.0 - 0.014 * temp + 5.6e-5 * temp2 - 7.0e-7 * temp * temp2 + 2.2e-8 * temp2 * temp2);
    default:
      std::unreachable();
  }
}

std::tuple<double, std::array<double3, 3>, double3x3> BendPotential::potentialEnergyGradientStrain(
    const double3 &posA, const double3 &posB, const double3 &posC) const
{
  // One set of expressions for the energy, the gradient and the strain derivative, with or without the Hessian.
  // The copy that stood here bounded 1/sin(theta) at 1e8 whatever the form, which for a bend whose minimum is the
  // linear geometry scaled the gradient down within 1e-8 rad of the line; the shared routine takes the limit
  // there (see 'bendPotentialEnergyGradientHessianStrain').
  const auto [energy, gradient, strain_derivative, geometry] =
      Potentials::Internal::bendPotentialEnergyGradientHessianStrain(type, parameters, posA, posB, posC);
  return {energy, gradient, strain_derivative};
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BendPotential &b)
{
  archive << b.versionNumber;

  archive << b.type;
  archive << b.identifiers;
  archive << b.parameters;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BendPotential &b)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > b.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'BendPotential' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> b.type;
  archive >> b.identifiers;
  archive >> b.parameters;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("BendPotential: Error in binary restart\n"));
  }
#endif

  return archive;
}
