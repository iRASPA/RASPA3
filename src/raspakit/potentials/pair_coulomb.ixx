module;

export module potential_pair_coulomb;

import std;

import double4;

import units;
import forcefield;
import potential_pair_derivatives;
import potential_coulomb_real_space;
import potential_ewald_real_space_table;

namespace Potentials
{
/**
 * \brief Computes the Coulomb pair potential and its radial derivatives up to 'Order'.
 *
 * Single implementation for energy (Order 0), gradient (Order 1), and Hessian (Order 2)
 * evaluation, handling all supported charge methods: Ewald real-space, plain Coulomb, Wolf,
 * damped/modified shifted force, and zero-dipole summation. The Ewald real-space erfc terms
 * are computed inline (only up to the requested order); the remaining charge methods share
 * coulombRealSpaceFactors.
 *
 * For a fully coupled Ewald pair (scaling 1) at Order 0 or 1 the erfc(alpha r)/r term and its
 * derivative are read from the force field's cubic-Hermite table in r^2 (ForceField::ewaldRealSpaceTable),
 * which replaces erfc, exp, and two divisions per pair by an interpolation (relative error below
 * 1e-9 at r = 1 Angstrom, far smaller beyond). Pairs closer than the table's lower bound, pairs beyond
 * its range, and a table that is out of date with respect to the current alpha fall back to the exact
 * library functions. The Hessian orders (2 and 3) are closed-form throughout, so a routine that needs
 * a gradient consistent with its second derivatives to better than the table error should take both
 * from Order 2; a routine whose pair energy/gradient must match the Order 0/1 pair loops should take
 * them from Order 1 (see the fused polarization pressure paths).
 *
 * The scaling is linear: it first switches the VDW interaction on in the range 0-0.5 and
 * then the electrostatics from 0.5 to 1.0.
 *
 * See PairDerivatives for the field conventions of the returned struct.
 *
 * \param forcefield The force field parameters, including charge method and Ewald alpha.
 * \param scalingA Scaling factor for atom A.
 * \param scalingB Scaling factor for atom B.
 * \param r Distance between the two atoms.
 * \param chargeA Electric charge of atom A.
 * \param chargeB Electric charge of atom B.
 *
 * \return A PairDerivatives<Order> object with the energy and requested derivative factors.
 */
export template <std::size_t Order>
[[clang::always_inline]] inline PairDerivatives<Order> potentialCoulomb(const ForceField& forcefield,
                                                                        const double scalingA, const double scalingB,
                                                                        const double r, const double chargeA,
                                                                        const double chargeB)
{
  static_assert(Order <= 3, "potentialCoulomb supports derivative orders 0, 1, 2, and 3");

  double scaling = scalingA * scalingB;

  switch (forcefield.chargeMethod)
  {
    [[likely]] case ForceField::ChargeMethod::Ewald:
    {
      // Offset form of the scaled Ewald real-space term (Brick-CFCMC, SI Eqs. (S13) and (S19)-(S20)):
      // U = lambda_t * C q_A q_B * erfc(alpha s)/s with s = r + Q, Q = delta * (1 - lambda_t) and
      // lambda_t = scalingA * scalingB. For full interactions Q = 0 and plain Ewald is recovered; for
      // scaled (fractional) interactions the potential stays finite even at r = 0, so no divergence
      // and no 0 * inf = NaN for zero Coulomb scaling. Spatial derivatives are taken at fixed lambda
      // (Q constant), so d^n U/dr^n = lambda_t * C q q * phi^(n)(s) with phi(s) = erfc(alpha s)/s.
      double alpha = forcefield.EwaldAlpha;
      double prefactor = Units::CoulombicConversionFactor * chargeA * chargeB;

      if constexpr (Order <= 1)
      {
        // Fully coupled pair: Q = 0, s = r, and phi(r) = erfc(alpha r)/r is read from the table in r^2. The table
        // derivative is dphi/d(r^2) = phi'(r) / (2 r), so phi'(r) = 2 r dphi/d(r^2) and the gradient factor
        // phi'(r) / r = 2 dphi/d(r^2) needs no division. The Hessian orders stay closed-form throughout so that
        // their gradient and second derivative are derivatives of one and the same function.
        if (scaling == 1.0) [[likely]]
        {
          const EwaldRealSpaceTable& table = forcefield.ewaldRealSpaceTable;
          const double rr = r * r;
          if (table.covers(alpha, rr)) [[likely]]
          {
            double phi, dphidrr;
            table.interpolate(rr, phi, dphidrr);
            double phiPrime = 2.0 * r * dphidrr;
            double dUdlambda = prefactor * (phi - EwaldChargeOffsetDelta * phiPrime);
            if constexpr (Order == 0)
            {
              return {prefactor * phi, dUdlambda};
            }
            else
            {
              return {prefactor * phi, dUdlambda, 2.0 * prefactor * dphidrr};
            }
          }
        }
      }

      // (held off zero for a fully coupled pair on one point, as the neighbourhood kernels hold it: 1 / 0 there)
      double s = std::max(r + EwaldChargeOffsetDelta * (1.0 - scaling), 1.0e-10);
      double inverseS = 1.0 / s;
      double inverseSS = inverseS * inverseS;
      double erfcTerm = std::erfc(alpha * s);
      double gaussian = std::exp(-alpha * alpha * s * s) * std::numbers::inv_sqrtpi_v<double>;

      double phi = erfcTerm * inverseS;
      double phiPrime = -(erfcTerm * inverseSS + 2.0 * alpha * gaussian * inverseS);

      // dU/d(scalingA) = scalingB * dUdlambda with the chain rule through Q (Eq. (S19)):
      // dUdlambda = C q q [ phi(s) - lambda_t * delta * phi'(s) ].
      double dUdlambda = prefactor * (phi - scaling * EwaldChargeOffsetDelta * phiPrime);

      if constexpr (Order == 0)
      {
        return {scaling * prefactor * phi, dUdlambda};
      }
      else
      {
        // The offset form is finite at r = 0 for a scaled pair, so two atoms can sit on top of each other (a
        // fractional molecule on the molecule it was copied from). The derivative factors are per r: there 1 / r
        // is an infinity and the gradient factor * dr, with dr = 0, not a number. The gradient of a pair at zero
        // separation has no direction and is taken as zero, also for a fully coupled pair (the unit-scaled field
        // kernels of the polarization), whose phi'(0) is infinite: infinity * 0 is not a number either.
        // (The factors per r are taken at a separation no smaller than the one the potential itself is held at,
        // 1e-10 Angstrom: the derivatives of that separation over a smaller one and its powers, up to the fifth,
        // leave the range of a double, as the van der Waals factors did: 'vdwFromRareDerivatives'.)
        const bool separated = r > 0.0;
        double inverseR = separated ? 1.0 / std::max(r, 1.0e-10) : 0.0;
        double firstDerivativeFactor = separated ? scaling * prefactor * phiPrime * inverseR : 0.0;

        if constexpr (Order == 1)
        {
          return {scaling * prefactor * phi, dUdlambda, firstDerivativeFactor};
        }
        else
        {
          double alphaSquared = alpha * alpha;
          double phiSecond = 2.0 * erfcTerm * inverseSS * inverseS +
                             4.0 * alpha * gaussian * (inverseSS + alphaSquared);
          double secondDerivativeFactor =
              separated ? scaling * prefactor * (phiSecond - phiPrime * inverseR) * inverseR * inverseR : 0.0;

          if constexpr (Order == 2)
          {
            return {scaling * prefactor * phi, dUdlambda, firstDerivativeFactor, secondDerivativeFactor};
          }
          else
          {
            double phiThird = -6.0 * erfcTerm * inverseSS * inverseSS -
                              2.0 * alpha * gaussian *
                                  (4.0 * alphaSquared * alphaSquared * s + 4.0 * alphaSquared * inverseS +
                                   6.0 * inverseS * inverseSS);
            double thirdDerivativeFactor =
                separated ? scaling * prefactor *
                                (phiThird - 3.0 * phiSecond * inverseR + 3.0 * phiPrime * inverseR * inverseR) *
                                inverseR * inverseR * inverseR
                          : 0.0;

            return {scaling * prefactor * phi, dUdlambda, firstDerivativeFactor, secondDerivativeFactor,
                    thirdDerivativeFactor};
          }
        }
      }
    }
    case ForceField::ChargeMethod::Coulomb:
    case ForceField::ChargeMethod::Wolf:
    case ForceField::ChargeMethod::DampedShiftedForce:
    case ForceField::ChargeMethod::ModifiedShiftedForce:
    case ForceField::ChargeMethod::ZeroDipole:
    {
      // held off zero as the van der Waals pair is (rr >= 1e-20) and as the neighbourhood kernels hold it: two
      // sites on one point gave an infinite potential, and times a zero charge scaling (a fractional molecule on
      // the molecule it was copied from) not a number
      CoulombRealSpaceFactors factors = coulombRealSpaceFactors(forcefield, std::max(r, 1.0e-10));
      const double prefactor = Units::CoulombicConversionFactor * chargeA * chargeB;
      if constexpr (Order >= 1)
      {
        // a pair at zero separation (a fractional molecule on the one it was copied from): its factors per r are
        // infinite, and times dr = 0 (or a zero charge scaling) not a number; the gradient has no direction
        if (!(r > 0.0))
        {
          factors.firstDerivativeFactor = 0.0;
          factors.secondDerivativeFactor = 0.0;
          factors.thirdDerivativeFactor = 0.0;
        }
      }

      if constexpr (Order == 0)
      {
        return {scaling * prefactor * factors.potential, prefactor * factors.potential};
      }
      else if constexpr (Order == 1)
      {
        return {scaling * prefactor * factors.potential, prefactor * factors.potential,
                scaling * prefactor * factors.firstDerivativeFactor};
      }
      else if constexpr (Order == 2)
      {
        return {scaling * prefactor * factors.potential, prefactor * factors.potential,
                scaling * prefactor * factors.firstDerivativeFactor,
                scaling * prefactor * factors.secondDerivativeFactor};
      }
      else
      {
        return {scaling * prefactor * factors.potential, prefactor * factors.potential,
                scaling * prefactor * factors.firstDerivativeFactor,
                scaling * prefactor * factors.secondDerivativeFactor,
                scaling * prefactor * factors.thirdDerivativeFactor};
      }
    }
  }

  std::unreachable();
}
}  // namespace Potentials
