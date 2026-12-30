module;

module bond_bend_potential;

import std;

import archive;
import randomnumbers;
import double3;
import double3x3;
import units;

BondBendPotential::BondBendPotential(std::array<std::size_t, 3> identifiers, BondBendType type,
                                     std::vector<double> vector_parameters)
    : identifiers(identifiers), type(type)
{
  for (std::size_t i = 0; i < std::min(vector_parameters.size(), maximumNumberOfBondBendParameters); ++i)
  {
    parameters[i] = vector_parameters[i];
  }
  switch (type)
  {
    case BondBendType::CVFF:
    case BondBendType::CFF:
      // (Theta-p_0)*(p_1*(rab-p_2)+p_3*(rbc-p_4))
      // =========================================
      // p_0     [degrees]
      // p_1/k_B [K/A/rad]
      // p_2     [A]
      // p_3/k_B [K/A/rad]
      // p_4     [A]
      parameters[0] *= Units::DegreesToRadians;
      parameters[1] *= Units::KelvinToEnergy;
      parameters[3] *= Units::KelvinToEnergy;
      break;
    case BondBendType::MM3:
      // p_0*[(rab-p_1)+(rbc-p_2)]*(Theta-p_3)
      // =====================================
      // p_0     [mdyne/rad]
      // p_1     [A]
      // p_2     [A]
      // p_3     [degrees]
      parameters[0] *= 2.51118 * Units::KCalPerMolToEnergy;
      parameters[3] *= Units::DegreesToRadians;
      break;
    case BondBendType::TruncatedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(pow(rab,8)+pow(rbc,8))/pow(p_2,8))
      // ================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    case BondBendType::ScreenedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(rab/p_2+rbc/p_3))
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    case BondBendType::ScreenedVessal:
      // (p_0/(8.0*(Theta-PI)^2))*((p_1-PI)^2-(Theta-PI)^2)^2*exp(-(rab/p_2+rbc/p_3))
      // ============================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
    case BondBendType::TruncatedVessal:
      // p_0*[pow(theta,p_2)*(theta-p_1)^2*(theta+p_1-2.0*PI)^2-0.5*p_2*pow(PI,p_2-1.0)*(theta-p_1)^2*pow(PI-p_1,3)]
      //    *exp(-(pow(rab,8)+pow(rbc,8))/pow(p_3,8))
      // ============================================================================
      // p_0/k_B [K/rad^(4+p_2)]
      // p_1     [degrees]
      // p_2     [-]
      // p_3     [A]
      parameters[0] *= Units::KelvinToEnergy;
      parameters[1] *= Units::DegreesToRadians;
      break;
  }
}

void BondBendPotential::scaleEnergy(double factor)
{
  switch (type)
  {
    case BondBendType::CVFF:
    case BondBendType::CFF:
      parameters[1] *= factor;
      parameters[3] *= factor;
      break;
    case BondBendType::MM3:
    case BondBendType::TruncatedHarmonic:
    case BondBendType::ScreenedHarmonic:
    case BondBendType::ScreenedVessal:
    case BondBendType::TruncatedVessal:
      parameters[0] *= factor;
      break;
  }
}

std::string BondBendPotential::print() const
{
  switch (type)
  {
    case BondBendType::CVFF:
      // (Theta-p_0)*(p_1*(rab-p_2)+p_3*(rbc-p_4))
      // =========================================
      // p_0     [degrees]
      // p_1/k_B [K/A/rad]
      // p_2     [A]
      // p_3/k_B [K/A/rad]
      // p_4     [A]
      return std::format(
          "{} - {} - {} : CVFF p_0={:g} [degrees], p_1/k_B={:g} [K/A/rad], p_2={:g} [A], p_3/k_B={:g} [K/A/rad], "
          "p_4={:g} [A]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::RadiansToDegrees,
          parameters[1] * Units::EnergyToKelvin, parameters[2], parameters[3] * Units::EnergyToKelvin, parameters[4]);
    case BondBendType::CFF:
      // (Theta-p_0)*(p_1*(rab-p_2)+p_3*(rbc-p_4))
      // =========================================
      // p_0     [degrees]
      // p_1/k_B [K/A/rad]
      // p_2     [A]
      // p_3/k_B [K/A/rad]
      // p_4     [A]
      return std::format(
          "{} - {} - {} : CFF p_0={:g} [degrees], p_1/k_B={:g} [K/A/rad], p_2={:g} [A], p_3/k_B={:g} [K/A/rad], "
          "p_4={:g} [A]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::RadiansToDegrees,
          parameters[1] * Units::EnergyToKelvin, parameters[2], parameters[3] * Units::EnergyToKelvin, parameters[4]);
    case BondBendType::MM3:
      // p_0*[(rab-p_1)+(rbc-p_2)]*(Theta-p_3)
      // =====================================
      // p_0     [mdyne/rad]
      // p_1     [A]
      // p_2     [A]
      // p_3     [degrees]
      return std::format("{} - {} - {} : MM3 p_0={:g} [mdyne/rad], p_1={:g} [A], p_2={:g} [A], p_3={:g} [degrees]\n",
                         identifiers[0], identifiers[1], identifiers[2],
                         parameters[0] / (2.51118 * Units::KCalPerMolToEnergy), parameters[1], parameters[2],
                         parameters[3] * Units::RadiansToDegrees);
    case BondBendType::TruncatedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(pow(rab,8)+pow(rbc,8))/pow(p_2,8))
      // ================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      return std::format("{} - {} - {} : TRUNCATED_HARMONIC p_0/k_B={:g} [K/A/rad], p_2={:g} [degrees], p_3={:g} [A]\n",
                         identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
                         parameters[1] * Units::RadiansToDegrees, parameters[2]);
    case BondBendType::ScreenedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(rab/p_2+rbc/p_3))
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      return std::format(
          "{} - {} - {} : SCREENED_HARMONIC p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees], p_2={:g} [A], p_3={:g} [A]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
          parameters[1] * Units::RadiansToDegrees, parameters[2], parameters[3]);
      break;
    case BondBendType::ScreenedVessal:
      // (p_0/(8.0*(Theta-PI)^2))*((p_1-PI)^2-(Theta-PI)^2)^2*exp(-(rab/p_2+rbc/p_3))
      // ============================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      return std::format(
          "{} - {} - {} : SCREENED_VESSAL p_0/k_B={:g} [K/rad^2], p_1={:g} [degrees], p_2={:g} [A], p_3={:g} [A]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
          parameters[1] * Units::RadiansToDegrees, parameters[2], parameters[3]);
    case BondBendType::TruncatedVessal:
      // p_0*[pow(theta,p_2)*(theta-p_1)^2*(theta+p_1-2.0*PI)^2-0.5*p_2*pow(PI,p_2-1.0)*(theta-p_1)^2*pow(PI-p_1,3)]
      //    *exp(-(pow(rab,8)+pow(rbc,8))/pow(p_3,8))
      // ============================================================================
      // p_0/k_B [K/rad^(4+p_2)]
      // p_1     [degrees]
      // p_2     [-]
      // p_3     [A]
      return std::format(
          "{} - {} - {} : TRUNCATED_VESSAL p_0/k_B={:g} [K/rad^(4+p_2)], p_1={:g} [degrees], p_2={:g} [-], p_3={:g} "
          "[A]\n",
          identifiers[0], identifiers[1], identifiers[2], parameters[0] * Units::EnergyToKelvin,
          parameters[1] * Units::RadiansToDegrees, parameters[2], parameters[3]);
    default:
      std::unreachable();
  }
}

double BondBendPotential::calculateEnergy(const double3& posA, const double3& posB, const double3& posC) const
{
  double temp, temp2;

  double3 dr_ab = posA - posB;
  double r_ab = std::sqrt(double3::dot(dr_ab, dr_ab));

  double3 dr_cb = posC - posB;
  double r_cb = std::sqrt(double3::dot(dr_cb, dr_cb));
  // An arm of no length has no direction and the term no angle: the unit vectors were 0 / 0 and the energy a NaN.
  // No angle, no energy, as for the bend ('BendPotential::calculateEnergy').
  if (!(r_ab > 0.0) || !(r_cb > 0.0)) return 0.0;
  dr_ab /= r_ab;
  dr_cb /= r_cb;

  double cos_theta = std::clamp(double3::dot(dr_ab, dr_cb), -1.0, 1.0);
  // the angle from the sine and the cosine: the arc cosine resolves an angle near 0 or 180 degrees only to 1.5e-8 rad
  const double3 normal = double3::cross(dr_ab, dr_cb);
  double theta = std::atan2(std::sqrt(double3::dot(normal, normal)), cos_theta);

  switch (type)
  {
    case BondBendType::CVFF:
    case BondBendType::CFF:
      // (Theta-p_0)*(p_1*(rab-p_2)+p_3*(rbc-p_4))
      // =========================================
      // p_0     [degrees]
      // p_1/k_B [K/A/rad]
      // p_2     [A]
      // p_3/k_B [K/A/rad]
      // p_4     [A]
      return (theta - parameters[0]) * (parameters[1] * (r_ab - parameters[2]) + parameters[3] * (r_cb - parameters[4]));
    case BondBendType::MM3:
      // p_0*[(rab-p_1)+(rbc-p_2)]*(Theta-p_3)
      // =====================================
      // p_0     [mdyne/rad]
      // p_1     [A]
      // p_2     [A]
      // p_3     [degrees]
      return parameters[0] * ((r_ab - parameters[1]) + (r_cb - parameters[2])) * Units::RadiansToDegrees *
             (theta - parameters[3]);
    case BondBendType::TruncatedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(pow(rab,8)+pow(rbc,8))/pow(p_2,8))
      // ================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      temp = theta - parameters[1];
      return 0.5 * parameters[0] * temp * temp *
             std::exp(-(std::pow(r_ab, 8) + std::pow(r_cb, 8)) / std::pow(parameters[2], 8));
    case BondBendType::ScreenedHarmonic:
      // (1/2)*p_0*(Theta-p_1)^2*exp(-(rab/p_2+rbc/p_3))
      // ===============================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      temp = theta - parameters[1];
      return 0.5 * parameters[0] * temp * temp * std::exp(-(r_ab / parameters[2] + r_cb / parameters[3]));
    case BondBendType::ScreenedVessal:
      // (p_0/(8.0*(Theta-PI)^2))*((p_1-PI)^2-(Theta-PI)^2)^2*exp(-(rab/p_2+rbc/p_3))
      // ============================================================================
      // p_0/k_B [K/rad^2]
      // p_1     [degrees]
      // p_2     [A]
      // p_3     [A]
      temp2 = (theta - std::numbers::pi) * (theta - std::numbers::pi);
      // p_1 = 180 degrees: (t^2)^2 / t^2 = t^2, smooth through the straight angle (it was 0/0 = NaN there)
      if ((parameters[1] - std::numbers::pi) == 0.0)
      {
        return (parameters[0] / 8.0) * temp2 * std::exp(-(r_ab / parameters[2] + r_cb / parameters[3]));
      }
      temp = (parameters[1] - std::numbers::pi) * (parameters[1] - std::numbers::pi) - temp2;
      // (the wall of the form at the straight angle: held off the division by zero, a very large energy and a number)
      return (parameters[0] / (8.0 * std::max(temp2, 1.0e-16))) * temp * temp *
             std::exp(-(r_ab / parameters[2] + r_cb / parameters[3]));
    case BondBendType::TruncatedVessal:
      // p_0*[pow(theta,p_2)*(theta-p_1)^2*(theta+p_1-2.0*PI)^2-0.5*p_2*pow(PI,p_2-1.0)*(theta-p_1)^2*pow(PI-p_1,3)]
      //    *exp(-(pow(rab,8)+pow(rbc,8))/pow(p_3,8))
      // ============================================================================
      // p_0/k_B [K/rad^(4+p_2)]
      // p_1     [degrees]
      // p_2     [-]
      // p_3     [A]
      temp = theta - parameters[1];
      temp2 = theta + parameters[1] - 2.0 * std::numbers::pi;
      return parameters[0] *
                 (std::pow(theta, parameters[2]) * temp * temp * temp2 * temp2 -
                  0.5 * parameters[2] * std::pow(std::numbers::pi, parameters[2] - 1.0) * temp * temp *
                      std::pow(std::numbers::pi - parameters[1], 3.0)) *
             std::exp(-(std::pow(r_ab, 8) + std::pow(r_cb, 8)) / std::pow(parameters[3], 8));
    default:
      std::unreachable();
  }
}

// (theta - pi) / sin(theta), the factor in the gradient of a term that is even about the straight bend: -1 there. The
// quotient of the two is rounding close to it, and a sine that is held at a smallest value made the gradient too small.
static double straightBendRatio(double theta, double sine)
{
  constexpr double smallestSine = 1.0e-8;
  if (sine > smallestSine) return (theta - std::numbers::pi) / sine;
  return theta > 0.5 * std::numbers::pi ? -1.0 : (theta - std::numbers::pi) / smallestSine;
}

std::tuple<double, std::array<double3, 3>, double3x3> BondBendPotential::potentialEnergyGradientStrain(
    const double3 &posA, const double3 &posB, const double3 &posC) const
{
  double temp, temp2, exp_term, pow_rab8, pow_rbc8;
  double gamma, gamsa, gamsc, pterm;
  double3x3 strain_derivative{};

  double3 Rab_vec = posA - posB;
  double rab = std::sqrt(double3::dot(Rab_vec, Rab_vec));

  double3 Rbc_vec = posC - posB;
  double rbc = std::sqrt(double3::dot(Rbc_vec, Rbc_vec));
  // an arm of no length: no angle, no energy and no gradient (it was a NaN in each), as 'calculateEnergy' takes it
  if (!(rab > 0.0) || !(rbc > 0.0)) return {0.0, std::array<double3, 3>{}, double3x3{}};
  double3 Rab = Rab_vec / rab;
  double3 Rbc = Rbc_vec / rbc;

  double cos_theta = std::clamp(double3::dot(Rab, Rbc), -1.0, 1.0);
  // the sine from the cross product and the angle from the two together, as 'calculateEnergy' takes them
  const double3 normal = double3::cross(Rab, Rbc);
  const double sin_true = std::sqrt(double3::dot(normal, normal));
  double theta = std::atan2(sin_true, cos_theta);
  double sin_theta = std::max(1.0e-8, sin_true);
  // (theta - p_1) / sin(theta) of the harmonic terms: with p_1 = 180 degrees they are smooth at the straight bend
  const auto harmonicRatio = [&](double reference)
  {
    return reference == std::numbers::pi ? straightBendRatio(theta, sin_true) : (theta - reference) / sin_theta;
  };

  switch (type)
  {
    case BondBendType::CVFF:
    case BondBendType::CFF:
      pterm = (theta - parameters[0]) * (parameters[1] * (rab - parameters[2]) + parameters[3] * (rbc - parameters[4]));
      gamma = (parameters[1] * (rab - parameters[2]) + parameters[3] * (rbc - parameters[4])) / sin_theta;
      gamsa = -parameters[1] * (theta - parameters[0]);
      gamsc = -parameters[3] * (theta - parameters[0]);
      break;
    case BondBendType::MM3:
      pterm = parameters[0] * ((rab - parameters[1]) + (rbc - parameters[2])) * Units::RadiansToDegrees *
              (theta - parameters[3]);
      gamma = parameters[0] * Units::RadiansToDegrees * ((rab - parameters[1]) + (rbc - parameters[2])) / sin_theta;
      gamsa = -parameters[0] * Units::RadiansToDegrees * (theta - parameters[3]);
      gamsc = gamsa;
      break;
    case BondBendType::TruncatedHarmonic:
      temp = theta - parameters[1];
      exp_term = std::exp(-(std::pow(rab, 8) + std::pow(rbc, 8)) / std::pow(parameters[2], 8));
      pterm = 0.5 * parameters[0] * temp * temp * exp_term;
      gamma = parameters[0] * exp_term * harmonicRatio(parameters[1]);
      gamsa = (8.0 * pterm / std::pow(parameters[2], 8)) * std::pow(rab, 7);
      gamsc = (8.0 * pterm / std::pow(parameters[2], 8)) * std::pow(rbc, 7);
      break;
    case BondBendType::ScreenedHarmonic:
      temp = theta - parameters[1];
      exp_term = std::exp(-(rab / parameters[2] + rbc / parameters[3]));
      pterm = 0.5 * parameters[0] * temp * temp * exp_term;
      gamma = parameters[0] * exp_term * harmonicRatio(parameters[1]);
      gamsa = pterm / parameters[2];
      gamsc = pterm / parameters[3];
      break;
    case BondBendType::ScreenedVessal:
      exp_term = std::exp(-(rab / parameters[2] + rbc / parameters[3]));
      if ((parameters[1] - std::numbers::pi) == 0.0)
      {
        // p_1 = 180 degrees: U = p_0 t^2 / 8 exp(..), dU/dtheta = p_0 t / 4 exp(..), smooth through the straight
        // angle t = 0, where the general form below is 0/0 = NaN
        pterm = (parameters[0] / 8.0) * (theta - std::numbers::pi) * (theta - std::numbers::pi) * exp_term;
        gamma = (parameters[0] / 4.0) * exp_term * straightBendRatio(theta, sin_true);
        gamsa = pterm / parameters[2];
        gamsc = pterm / parameters[3];
        break;
      }
      if (std::abs(theta - std::numbers::pi) < 1.0e-8)
      {
        // Differentiate the same capped denominator used by calculateEnergy.
        const double t = theta - std::numbers::pi;
        temp = std::pow(parameters[1] - std::numbers::pi, 2) - t * t;
        pterm = parameters[0] * temp * temp * exp_term / (8.0e-16);
        gamma = -parameters[0] * temp * straightBendRatio(theta, sin_true) * exp_term / 2.0e-16;
        gamsa = pterm / parameters[2];
        gamsc = pterm / parameters[3];
        break;
      }
      temp = (parameters[1] - std::numbers::pi) * (parameters[1] - std::numbers::pi) -
             (theta - std::numbers::pi) * (theta - std::numbers::pi);
      pterm = (parameters[0] / (8.0 * (theta - std::numbers::pi) * (theta - std::numbers::pi))) * temp * temp *
              exp_term;
      // dU/dtheta with t = theta - pi, a = (p_1 - pi)^2:  U = p_0 (a - t^2)^2 / (8 t^2) exp(..)
      // => dU/dtheta = -p_0 (a - t^2)(a + t^2) / (4 t^3) exp(..)
      gamma = (-(parameters[0] / (4.0 * std::pow(theta - std::numbers::pi, 3))) * temp *
               ((parameters[1] - std::numbers::pi) * (parameters[1] - std::numbers::pi) +
                (theta - std::numbers::pi) * (theta - std::numbers::pi)) *
               exp_term) /
              sin_theta;
      gamsa = pterm / parameters[2];
      gamsc = pterm / parameters[3];
      break;
    case BondBendType::TruncatedVessal:
      temp = theta - parameters[1];
      temp2 = theta + parameters[1] - 2.0 * std::numbers::pi;
      pow_rab8 = std::pow(rab, 8);
      pow_rbc8 = std::pow(rbc, 8);
      exp_term = std::exp(-(pow_rab8 + pow_rbc8) / std::pow(parameters[3], 8));
      pterm = parameters[0] *
              (std::pow(theta, parameters[2]) * temp * temp * temp2 * temp2 -
               0.5 * parameters[2] * std::pow(std::numbers::pi, parameters[2] - 1.0) * temp * temp *
                   std::pow(std::numbers::pi - parameters[1], 3.0)) *
              exp_term;
      if (theta == 0.0 && parameters[2] < 1.0)
      {
        // The derivative is n theta^(n-1) A + theta^n A' less that of the second term, with A the product of the two
        // squares, and below it is written with theta^(n-1) taken out of the first two. At a bend of nought that
        // power is one over nought for an exponent n below one, times a bracket that is nought there for n = 0: not
        // a number, in the gradient and the strain derivative, for a form that is a quartic with an ordinary slope
        // then. Its first term is left out at that angle: it is nought for n = 0, and for an exponent between
        // nought and one the slope is not bounded there and the direction it acts along is none (the two arms lie
        // on each other), so that there is no force to give. (The expression below is not worked out at all then:
        // it was, before this one took its place, and the power of nought is an infinity that the compiler is
        // told does not occur.)
        const double n = parameters[2];
        const double slopeOfTheSquares = 2.0 * temp * temp2 * (temp + temp2);
        gamma = (parameters[0] *
                 ((n == 0.0 ? slopeOfTheSquares : 0.0) -
                  n * std::pow(std::numbers::pi, n - 1.0) * temp * std::pow(std::numbers::pi - parameters[1], 3.0)) *
                 exp_term) /
                sin_theta;
      }
      else
      {
        gamma = (parameters[0] *
                 (std::pow(theta, parameters[2] - 1.0) * (theta - parameters[1]) *
                      (theta + parameters[1] - 2.0 * std::numbers::pi) *
                      ((parameters[2] + 4.0) * theta * theta - 2.0 * std::numbers::pi * (parameters[2] + 2.0) * theta +
                       parameters[2] * parameters[1] * (2.0 * std::numbers::pi - parameters[1])) -
                  parameters[2] * std::pow(std::numbers::pi, parameters[2] - 1.0) * (theta - parameters[1]) *
                      std::pow(std::numbers::pi - parameters[1], 3.0)) *
                 exp_term) /
                sin_theta;
      }
      if (std::numbers::pi - theta < 1.0e-7)
      {
        // The form is smooth at the straight bend for every p_1, with dU/dtheta = 0 there. The two terms above cancel
        // to their rounding: the derivative is taken from the curvature.
        const double n = parameters[2];
        const double b = std::numbers::pi - parameters[1];
        const double curvature = n * (n - 1.0) * std::pow(std::numbers::pi, n - 2.0) * b * b * b * b -
                                 4.0 * std::pow(std::numbers::pi, n) * b * b -
                                 n * std::pow(std::numbers::pi, n - 1.0) * b * b * b;
        gamma = parameters[0] * exp_term * curvature * straightBendRatio(theta, sin_true);
      }
      gamsa = (8.0 * pterm / std::pow(parameters[3], 8)) * std::pow(rab, 7);
      gamsc = (8.0 * pterm / std::pow(parameters[3], 8)) * std::pow(rbc, 7);
      break;
    default:
      std::unreachable();
  }

  double3 du_da = {
      -(gamma * (Rbc.x - Rab.x * cos_theta) / rab + gamsa * Rab.x),
      -(gamma * (Rbc.y - Rab.y * cos_theta) / rab + gamsa * Rab.y),
      -(gamma * (Rbc.z - Rab.z * cos_theta) / rab + gamsa * Rab.z)};
  double3 du_dc = {
      -(gamma * (Rab.x - Rbc.x * cos_theta) / rbc + gamsc * Rbc.x),
      -(gamma * (Rab.y - Rbc.y * cos_theta) / rbc + gamsc * Rbc.y),
      -(gamma * (Rab.z - Rbc.z * cos_theta) / rbc + gamsc * Rbc.z)};
  double3 du_db = -(du_da + du_dc);

  // Rab_vec and Rbc_vec are the unnormalized bond vectors (r_ab * Rab, r_bc * Rbc).
  strain_derivative.ax = Rab_vec.x * du_da.x + Rbc_vec.x * du_dc.x;
  strain_derivative.bx = Rab_vec.y * du_da.x + Rbc_vec.y * du_dc.x;
  strain_derivative.cx = Rab_vec.z * du_da.x + Rbc_vec.z * du_dc.x;
  strain_derivative.ay = Rab_vec.x * du_da.y + Rbc_vec.x * du_dc.y;
  strain_derivative.by = Rab_vec.y * du_da.y + Rbc_vec.y * du_dc.y;
  strain_derivative.cy = Rab_vec.z * du_da.y + Rbc_vec.z * du_dc.y;
  strain_derivative.az = Rab_vec.x * du_da.z + Rbc_vec.x * du_dc.z;
  strain_derivative.bz = Rab_vec.y * du_da.z + Rbc_vec.y * du_dc.z;
  strain_derivative.cz = Rab_vec.z * du_da.z + Rbc_vec.z * du_dc.z;

  return {pterm, {du_da, du_db, du_dc}, strain_derivative};
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BondBendPotential &b)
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

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BondBendPotential &b)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > b.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'BondBendPotential' at line {} in file {}\n",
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
    throw std::runtime_error(std::format("BondBendPotential: Error in binary restart\n"));
  }
#endif

  return archive;
}
