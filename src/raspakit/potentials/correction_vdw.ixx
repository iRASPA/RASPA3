module;

export module potential_correction_vdw;

import std;

import vdwparameters;
import double4;

export namespace Potentials
{
/**
 * \brief The tail integral of an exponential term: strength * integral / decay^3.
 *
 * A term without strength contributes nothing, whatever its decay: a potential that leaves the term out is
 * commonly given as [0, 0], and 0 / 0^3 made the whole correction NaN. A term with strength needs a positive
 * decay: with b <= 0 the term does not decay and its tail does not converge.
 */
inline double exponentialTailTerm(double strength, double decay, double integral)
{
  if (strength == 0.0) return 0.0;
  if (!(decay > 0.0))
  {
    throw std::runtime_error(std::format(
        "The exponential term of a pair potential has a decay constant of {}: it should be positive (the term "
        "does not decay, and its tail correction does not converge)\n",
        decay));
  }
  return strength * integral / (decay * decay * decay);
}

/**
 * \brief Calculates the energy tail-correction integral for van der Waals (VDW) interactions.
 *
 * Returns Integrate[U[r]*r^2, {r, rc, Infinity}] for the fully-coupled, unshifted potential.
 * The result is multiplied elsewhere by 2 pi and the number densities of the two atom types.
 * Derived constants (e.g. the Feynmann-Hibbs pre-factor) must have been computed via
 * VDWParameters::computeDerivedParameters() before calling this function.
 *
 * \param parameters The van der Waals parameters of the pair interaction.
 * \param cutOffVDW The cutoff distance.
 *
 * \return The calculated VDW energy tail-correction integral.
 */
inline double potentialCorrectionVDW(const VDWParameters &parameters, double cutOffVDW)
{
  double rc = cutOffVDW;
  switch (parameters.type)
  {
    case VDWParameters::Type::LennardJones:
    {
      double arg1 = parameters.parameters.x;
      double arg2 = parameters.parameters.y;
      double term3 = (arg2 / rc) * (arg2 / rc) * (arg2 / rc);
      double term6 = term3 * term3;
      return (4.0 / 3.0) * arg1 * arg2 * arg2 * arg2 * ((1.0 / 3.0) * term6 * term3 - term3);
    }
    case VDWParameters::Type::FeynmannHibbs:
    {
      double arg1 = parameters.parameters.x;
      double arg2 = parameters.parameters.y;
      double fh = parameters.parameters2.x;
      double term3 = (arg2 / rc) * (arg2 / rc) * (arg2 / rc);
      double term9 = term3 * term3 * term3;
      double term6 = term3 * term3;
      double term12 = term6 * term6;
      return (4.0 / 3.0) * arg1 * arg2 * arg2 * arg2 * (term9 / 3.0 - term3) +
             fh * 24.0 * arg1 * rc * (2.0 * term12 - term6);
    }
    case VDWParameters::Type::BuckingHam:
    {
      double A = parameters.parameters.x;
      double b = parameters.parameters.y;
      double C6 = parameters.parameters.z;
      double br = b * rc;
      return exponentialTailTerm(A, b, std::exp(-br) * (2.0 + br * (2.0 + br))) - C6 / (3.0 * rc * rc * rc);
    }
    case VDWParameters::Type::Morse:
    {
      double D = parameters.parameters.x;
      double a = parameters.parameters.y;
      double r0 = parameters.parameters.z;
      double ar = a * rc;
      // exp(a (r0 - 2 rc)) exp(a r0) and exp(a (r0 - 2 rc)) exp(a rc) combined: the factors apart were 0 * inf
      // once a rc passed 709.78
      double decay = std::exp(a * (r0 - rc));
      return exponentialTailTerm(
          D, a, 0.25 * (decay * decay * (1.0 + 2.0 * ar * (1.0 + ar)) - 8.0 * decay * (2.0 + ar * (2.0 + ar))));
    }
    case VDWParameters::Type::MM3:
    {
      double epsilon = parameters.parameters.x;
      double sigma = parameters.parameters.y;
      double sigma2 = sigma * sigma;
      double sigma6 = sigma2 * sigma2 * sigma2;
      return (1.0 / 864.0) *
                 (epsilon * sigma * 1.84e5 * std::exp(-12.0 * rc / sigma) *
                  (sigma2 + 12.0 * sigma * rc + 72.0 * rc * rc)) -
             epsilon * 2.25 * sigma6 / (3.0 * rc * rc * rc);
    }
    case VDWParameters::Type::BornHugginsMeyer:
    {
      double A = parameters.parameters.x;
      double b = parameters.parameters.y;
      double sigma = parameters.parameters.z;
      double C6 = parameters.parameters.w;
      double C8 = parameters.parameters2.x;
      double br = b * rc;
      double rc2 = rc * rc;
      double rc5 = rc2 * rc2 * rc;
      return exponentialTailTerm(A, b, std::exp(b * (sigma - rc)) * (2.0 + br * (2.0 + br))) -
             (3.0 * C8 + 5.0 * C6 * rc2) / (15.0 * rc5);
    }
    case VDWParameters::Type::Potential12_6:
    {
      double p0 = parameters.parameters.x;
      double p1 = parameters.parameters.y;
      double rc3 = rc * rc * rc;
      double rc9 = rc3 * rc3 * rc3;
      return (p0 / rc9 - 3.0 * p1 / rc3) / 9.0;
    }
    case VDWParameters::Type::Potential12_6_2_0:
    {
      throw std::runtime_error("The 12-6-2-0 potential has no converging tail-correction.\n");
    }
    case VDWParameters::Type::CFF9_6:
    {
      double p0 = parameters.parameters.x;
      double p1 = parameters.parameters.y;
      double rc3 = rc * rc * rc;
      double rc6 = rc3 * rc3;
      return (p0 - 2.0 * p1 * rc3) / (6.0 * rc6);
    }
    case VDWParameters::Type::CFFEpsilonSigma:
    {
      double epsilon = parameters.parameters.x;
      double sigma = parameters.parameters.y;
      double sigma3 = sigma * sigma * sigma;
      double sigma6 = sigma3 * sigma3;
      double rc3 = rc * rc * rc;
      double rc6 = rc3 * rc3;
      return epsilon * sigma6 * (sigma3 - 3.0 * rc3) / (3.0 * rc6);
    }
    case VDWParameters::Type::MatsuokaClementiYoshimine:
    {
      double A = parameters.parameters.x;
      double a = parameters.parameters.y;
      double B = parameters.parameters.z;
      double b = parameters.parameters.w;
      double ar = a * rc;
      double br = b * rc;
      return exponentialTailTerm(A, a, std::exp(-ar) * (2.0 + ar * (2.0 + ar))) +
             exponentialTailTerm(B, b, std::exp(-br) * (2.0 + br * (2.0 + br)));
    }
    case VDWParameters::Type::Generic:
    {
      double A = parameters.parameters.x;
      double b = parameters.parameters.y;
      double C4 = parameters.parameters.z;
      double C6 = parameters.parameters.w;
      double C8 = parameters.parameters2.x;
      double C10 = parameters.parameters2.y;
      double br = b * rc;
      double rc3 = rc * rc * rc;
      double rc5 = rc3 * rc * rc;
      double rc7 = rc5 * rc * rc;
      return exponentialTailTerm(A, b, std::exp(-br) * (2.0 + br * (2.0 + br))) - C4 / rc - C6 / (3.0 * rc3) -
             C8 / (5.0 * rc5) - C10 / (7.0 * rc7);
    }
    case VDWParameters::Type::PHAST:
    case VDWParameters::Type::PellenqNicholson:
    {
      double A = parameters.parameters.x;
      double b = parameters.parameters.y;
      double C6 = parameters.parameters.z;
      double C8 = parameters.parameters.w;
      double C10 = parameters.parameters2.x;
      double br = b * rc;
      double rc3 = rc * rc * rc;
      double rc5 = rc3 * rc * rc;
      double rc7 = rc5 * rc * rc;
      // exp(-b rc) multiplied into the brackets of the damped dispersion terms: kept apart, exp(-b rc) exp(b rc)
      // was 0 * inf once b rc passed 709.78
      double expTerm = std::exp(-br);
      double term1 = exponentialTailTerm(A, b, expTerm * (2.0 + br * (2.0 + br)));
      double term2 = (C6 * (240.0 - expTerm * (240.0 + br * (240.0 + br * (120.0 + br * (38.0 + br * (8.0 + br))))))) /
                     (720.0 * rc3);
      double term3 =
          (C8 * (8064.0 - expTerm * (8064.0 + br * (8064.0 + br * (4032.0 + br * (1344.0 + br * (336.0 + br * (66.0 +
                                                                                     br * (10.0 + br))))))))) /
          (40320.0 * rc5);
      double term4 =
          (C10 *
           (518400.0 -
            expTerm *
                (518400.0 +
                 br * (518400.0 +
                       br * (259200.0 +
                             br * (86400.0 +
                                   br * (21600.0 + br * (4320.0 + br * (720.0 + br * (102.0 + br * (12.0 + br))))))))))) /
          (3.6288e6 * rc7);
      return term1 - (term2 + term3 + term4);
    }
    case VDWParameters::Type::HydratedIonWater:
    {
      double A = parameters.parameters.x;
      double b = parameters.parameters.y;
      double C4 = parameters.parameters.z;
      double C6 = parameters.parameters.w;
      double C12 = parameters.parameters2.x;
      double br = b * rc;
      double rc3 = rc * rc * rc;
      double rc9 = rc3 * rc3 * rc3;
      return exponentialTailTerm(A, b, std::exp(-br) * (2.0 + br * (2.0 + br))) - C4 / rc - C6 / (3.0 * rc3) -
             C12 / (9.0 * rc9);
    }
    case VDWParameters::Type::Mie:
    {
      double p0 = parameters.parameters.x;
      double n = parameters.parameters.y;
      double p2 = parameters.parameters.z;
      double m = parameters.parameters.w;
      // (a term of no strength adds nothing, whatever its exponent: 0 / 0 at an exponent of 3; an exponent of 3 or
      // less on a term with strength is refused by ForceField::preComputeTailCorrection)
      return (p0 != 0.0 ? p0 * std::pow(rc, 3.0 - n) / (n - 3.0) : 0.0) -
             (p2 != 0.0 ? p2 * std::pow(rc, 3.0 - m) / (m - 3.0) : 0.0);
    }
    case VDWParameters::Type::LennardJonesSwitched:
    case VDWParameters::Type::LennardJonesForceSwitched:
    {
      // the plain Lennard-Jones tail beyond the cutoff plus the part of the potential removed by the switching
      // function on [r_s, rc] (Simpson quadrature; the integrand is smooth)
      double arg1 = parameters.parameters.x;
      double arg2 = parameters.parameters.y;
      double term3 = (arg2 / rc) * (arg2 / rc) * (arg2 / rc);
      double term6 = term3 * term3;
      double tail = (4.0 / 3.0) * arg1 * arg2 * arg2 * arg2 * ((1.0 / 3.0) * term6 * term3 - term3);
      double rs = parameters.parameters2.y;
      if (!(rs < rc)) return tail;
      constexpr std::size_t intervals = 512;
      double h = (rc - rs) / static_cast<double>(intervals);
      auto removed = [&](double r)
      {
        double rr = r * r;
        return (parameters.lennardJonesEnergy(rr) - parameters.potentialEnergyAtFullCoupling(rr)) * rr;
      };
      double sum = removed(rs) + removed(rc);
      for (std::size_t i = 1; i < intervals; ++i)
      {
        sum += (i % 2 == 1 ? 4.0 : 2.0) * removed(rs + static_cast<double>(i) * h);
      }
      // Inside r_s the force-switched form is the plain potential plus a constant (the offset that makes the
      // energy continuous with the switching region), so its difference with Lennard-Jones is constant there and
      // integrates to (U_LJ - U)(r_s) r_s^3 / 3 (as the constant shift in the dispersion correction of GROMACS).
      // The potential-switched form equals Lennard-Jones inside r_s and adds nothing.
      double inner = removed(rs) * rs / 3.0;
      return tail + sum * h / 3.0 + inner;
    }
    case VDWParameters::Type::LennardJonesShiftedForce:
    case VDWParameters::Type::LennardJonesSecondOrderTaylorShifted:
    case VDWParameters::Type::WeeksChandlerAndersen:
      // zero at (and beyond) the cutoff by construction
      return 0.0;
    default:
      return 0.0;
  }
};
}  // namespace Potentials
