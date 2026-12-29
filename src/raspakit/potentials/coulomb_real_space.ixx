module;

export module potential_coulomb_real_space;

import std;

import forcefield;

export namespace Potentials
{
struct CoulombRealSpaceFactors
{
  double potential;
  double firstDerivativeFactor;
  double secondDerivativeFactor;
  double thirdDerivativeFactor;
};

// Distance offset used in the scaled (CFCMC fractional) Ewald real-space and exclusion terms:
// the pair separation r is replaced by r + Q with Q = delta * (1 - scalingA * scalingB) and
// delta = 0.01 Angstrom. For full interactions (scaling 1) the offset vanishes and plain Ewald is
// recovered; for scaled interactions the potential remains finite even at r = 0, removing the
// erfc(alpha r)/r divergence that otherwise produces 0 * inf = NaN for zero Coulomb scaling.
// See Hens et al., J. Chem. Inf. Model. 2020 (Brick-CFCMC), SI Eqs. (S13)-(S15) and (S19)-(S21).
inline constexpr double EwaldChargeOffsetDelta = 0.01;

/**
 * \brief Offset-form factors of the intramolecular Ewald exclusion term for scaled interactions.
 *
 * The exclusion energy of an intramolecular pair is U = -lambda_t * C q_A q_B * erf(alpha s)/s
 * with s = r + Q and Q = EwaldChargeOffsetDelta * (1 - lambda_t), lambda_t = scalingA * scalingB
 * (Eq. (S15) with erf = 1 - erfc). All fields are per Coulomb prefactor C q_A q_B:
 *   - potential: erf(alpha s)/s, so the exclusion energy is -lambda_t * C q_A q_B * potential.
 *   - dUdlambda: symmetric lambda-derivative factor, d(-U)/d(scalingA) = -scalingB * C q_A q_B * dUdlambda,
 *     including the chain-rule contribution of Q (Eq. (S21)).
 *   - firstDerivativeFactor: (1/r) d/dr [erf(alpha s)/s], so the gradient of U on atom A is
 *     -lambda_t * C q_A q_B * firstDerivativeFactor * dr with dr = posA - posB.
 *   - secondDerivativeFactor: (phi'' - phi'/r)/r^2 with phi(s) = erf(alpha s)/s, the RASPA Hessian
 *     factor of the (positive-erf) exclusion kernel; the Hessian factors of U carry a minus sign.
 */
struct EwaldExclusionFactors
{
  double potential;
  double dUdlambda;
  double firstDerivativeFactor;
  double secondDerivativeFactor;
};

[[clang::always_inline]] inline EwaldExclusionFactors ewaldExclusionFactors(double alpha, double scalingTotal,
                                                                            double r)
{
  const double offset = EwaldChargeOffsetDelta * (1.0 - scalingTotal);
  const double s = r + offset;
  const double x = alpha * s;
  const double twoOverSqrtPi = 2.0 * std::numbers::inv_sqrtpi_v<double>;

  // phi(s) = erf(alpha s)/s = alpha E(x) with E(x) = erf(x)/x, and phi'(s) = alpha^2 x (E'(x)/x), phi''(s) =
  // alpha^3 E''(x). For small x the closed forms cancel catastrophically (and are 0/0 at s = 0: a core and its shell
  // start on top of each other), so E, E'/x, E'' and (E'' - E'/x)/x^2 come from the series of erf(x)/x = (2/sqrt(pi))
  // (1 - x^2/3 + x^4/10 - x^6/42 + ...) there (x < 0.01: the omitted terms are below 1e-16 relative).
  double potential;
  double firstDerivative;
  double secondDerivative;
  double firstOverX{};      // E'(x)/x
  double curvatureTerm{};   // (E''(x) - E'(x)/x)/x^2
  const bool series = x < 1.0e-2;
  if (series)
  {
    const double x2 = x * x;
    potential = alpha * twoOverSqrtPi * (1.0 + x2 * (-1.0 / 3.0 + x2 * (0.1 + x2 * (-1.0 / 42.0))));
    firstOverX = twoOverSqrtPi * (-2.0 / 3.0 + x2 * (0.4 + x2 * (-1.0 / 7.0 + x2 * (1.0 / 27.0))));
    curvatureTerm = twoOverSqrtPi * (0.8 + x2 * (-4.0 / 7.0 + x2 * (2.0 / 9.0)));
    firstDerivative = alpha * alpha * x * firstOverX;
    secondDerivative = alpha * alpha * alpha * twoOverSqrtPi * (-2.0 / 3.0 + x2 * (1.2 + x2 * (-5.0 / 7.0 + x2 * (7.0 / 27.0))));
  }
  else
  {
    const double inverseS = 1.0 / s;
    potential = std::erf(x) * inverseS;
    const double gaussianTerm = alpha * twoOverSqrtPi * std::exp(-x * x);
    // phi'(s) and phi''(s) of phi(s) = erf(alpha s)/s
    firstDerivative = (gaussianTerm - potential) * inverseS;
    secondDerivative = -2.0 * alpha * alpha * gaussianTerm - 2.0 * (gaussianTerm - potential) * inverseS * inverseS;
  }
  const double dUdlambda = potential - scalingTotal * EwaldChargeOffsetDelta * firstDerivative;

  if (offset == 0.0)
  {
    // s = r: phi'(r)/r = alpha^3 E'/x and (phi'' - phi'/r)/r^2 = alpha^5 (E'' - E'/x)/x^2, finite at r = 0
    if (series)
    {
      const double alpha3 = alpha * alpha * alpha;
      return {potential, dUdlambda, alpha3 * firstOverX, alpha3 * alpha * alpha * curvatureTerm};
    }
  }
  else if (r == 0.0)
  {
    // the offset form has a cusp at r = 0 (s = r + Q): no direction, no gradient, and the pair vector is zero
    return {potential, dUdlambda, 0.0, 0.0};
  }
  // (The factors per r are taken at a separation no smaller than 1e-10 Angstrom, as the pair kernel holds its own
  // ('pair_coulomb.ixx'): with the offset of a scaled pair the derivative is finite at a separation next to zero,
  // and over that separation and its square it left the range of a double.)
  const double inverseR = 1.0 / std::max(r, 1.0e-10);
  return {potential, dUdlambda, firstDerivative * inverseR,
          (secondDerivative - firstDerivative * inverseR) * inverseR * inverseR};
}

inline double coulombSelfEnergyPrefactor(const ForceField& forceField)
{
  const double alpha = forceField.EwaldAlpha;
  const double cutoff = forceField.cutOffCoulomb;
  const double alphaCutoff = alpha * cutoff;
  const double exponential = std::exp(-alphaCutoff * alphaCutoff);
  const double erfc = std::erfc(alphaCutoff);
  const double inverseSqrtPi = std::numbers::inv_sqrtpi_v<double>;

  switch (forceField.chargeMethod)
  {
    case ForceField::ChargeMethod::Wolf:
      return -alpha * inverseSqrtPi - 0.5 * erfc / cutoff;
    case ForceField::ChargeMethod::DampedShiftedForce:
      return -erfc / cutoff - alpha * (1.0 + exponential) * inverseSqrtPi;
    case ForceField::ChargeMethod::ModifiedShiftedForce:
    {
      const double beta = forceField.modifiedShiftedForceBeta;
      const double shortRangePrime =
          -erfc / (cutoff * cutoff) - 2.0 * alpha * exponential * inverseSqrtPi / cutoff;
      // Half the limit of the pair term less 1/r at r = 0, as for the other methods: a charge and its opposite on
      // one point then have no energy, and beta -> 0 is the damped shifted force. The exponential term carried the
      // derivative of the long-range part (with the other sign) in the place of that of the short-range part; the
      // two differ by 1 / r_c^2, which left exp(-beta r_c) / (2 beta r_c^2): a pole in beta, and an energy for
      // coincident opposite charges.
      return -0.5 * (erfc / cutoff + 2.0 * alpha * inverseSqrtPi +
                     shortRangePrime * std::expm1(-beta * cutoff) / beta);
    }
    case ForceField::ChargeMethod::ZeroDipole:
      return (-alphaCutoff * (1.0 + 0.5 * exponential) * inverseSqrtPi - 0.75 * erfc) / cutoff;
    case ForceField::ChargeMethod::Ewald:
    case ForceField::ChargeMethod::Coulomb:
      return 0.0;
  }
  std::unreachable();
}

[[clang::always_inline]] inline CoulombRealSpaceFactors coulombRealSpaceFactors(const ForceField& forceField,
                                                                                double r)
{
  const double alpha = forceField.EwaldAlpha;
  const double alphaSquared = alpha * alpha;
  const double rr = r * r;
  const double inverseR = 1.0 / r;
  const double inverseRR = inverseR * inverseR;
  const double erfc = std::erfc(alpha * r);
  const double exponential = std::exp(-alphaSquared * rr);
  const double twoAlphaInvSqrtPi = 2.0 * alpha * std::numbers::inv_sqrtpi_v<double>;

  const double base = erfc * inverseR;
  const double basePrime = -erfc * inverseRR - twoAlphaInvSqrtPi * exponential * inverseR;
  const double baseSecond =
      2.0 * erfc * inverseRR * inverseR +
      2.0 * twoAlphaInvSqrtPi * exponential * (inverseRR + alphaSquared);
  const double baseThird =
      -6.0 * erfc * inverseRR * inverseRR -
      twoAlphaInvSqrtPi * exponential *
          (4.0 * alphaSquared * alphaSquared * r + 4.0 * alphaSquared * inverseR + 6.0 * inverseR * inverseRR);

  // Convert raw radial derivatives (B', B'', B''') into the RASPA factor convention:
  //   f1 = B'/r, f2 = (B'' - B'/r)/r^2, f3 = (B''' - 3 B''/r + 3 B'/r^2)/r^3.
  const auto factorsFrom = [&](double value, double firstDerivative, double secondDerivative, double thirdDerivative)
  {
    return CoulombRealSpaceFactors{
        value, firstDerivative * inverseR, (secondDerivative - firstDerivative * inverseR) * inverseRR,
        (thirdDerivative - 3.0 * secondDerivative * inverseR + 3.0 * firstDerivative * inverseRR) * inverseR *
            inverseRR};
  };

  if (forceField.chargeMethod == ForceField::ChargeMethod::Ewald)
  {
    return {base, basePrime * inverseR, (baseSecond - basePrime * inverseR) * inverseRR,
            (baseThird - 3.0 * baseSecond * inverseR + 3.0 * basePrime * inverseRR) * inverseR * inverseRR};
  }

  const double cutoff = forceField.cutOffCoulomb;
  const double inverseCutoff = 1.0 / cutoff;
  const double inverseCutoffSquared = inverseCutoff * inverseCutoff;
  const double alphaCutoff = alpha * cutoff;
  const double cutoffExponential = std::exp(-alphaCutoff * alphaCutoff);
  const double cutoffErfc = std::erfc(alphaCutoff);
  const double cutoffBase = cutoffErfc * inverseCutoff;
  const double cutoffPrime =
      -cutoffErfc * inverseCutoffSquared - twoAlphaInvSqrtPi * cutoffExponential * inverseCutoff;

  double potential = base;
  double firstDerivative = basePrime;
  double secondDerivative = baseSecond;
  double thirdDerivative = baseThird;

  switch (forceField.chargeMethod)
  {
    case ForceField::ChargeMethod::Wolf:
      potential -= cutoffBase;
      break;
    case ForceField::ChargeMethod::DampedShiftedForce:
      potential -= cutoffBase + cutoffPrime * (r - cutoff);
      firstDerivative -= cutoffPrime;
      break;
    case ForceField::ChargeMethod::ModifiedShiftedForce:
    {
      const double beta = forceField.modifiedShiftedForceBeta;
      const double switching = std::exp(beta * (r - cutoff));
      potential -= cutoffBase + cutoffPrime * (switching - 1.0) / beta;
      firstDerivative -= cutoffPrime * switching;
      secondDerivative -= cutoffPrime * beta * switching;
      thirdDerivative -= cutoffPrime * beta * beta * switching;
      break;
    }
    case ForceField::ChargeMethod::ZeroDipole:
    {
      const double correction =
          cutoffErfc + 2.0 * alphaCutoff * cutoffExponential * std::numbers::inv_sqrtpi_v<double>;
      const double inverseCutoffCubed = inverseCutoffSquared * inverseCutoff;
      potential += 0.5 * correction * inverseCutoff * (rr * inverseCutoffSquared - 1.0) - cutoffBase;
      firstDerivative += correction * r * inverseCutoffCubed;
      secondDerivative += correction * inverseCutoffCubed;
      break;
    }
    case ForceField::ChargeMethod::Coulomb:
      potential = inverseR;
      firstDerivative = -inverseRR;
      secondDerivative = 2.0 * inverseRR * inverseR;
      thirdDerivative = -6.0 * inverseRR * inverseRR;
      break;
    case ForceField::ChargeMethod::Ewald:
      std::unreachable();
  }

  return factorsFrom(potential, firstDerivative, secondDerivative, thirdDerivative);
}

/**
 * \brief The completion V(r) - 1/r of a shifted pair sum (Wolf, damped shifted force, modified shifted force,
 *        zero dipole), in the factor convention of coulombRealSpaceFactors, without the pole.
 *
 * An excluded pair takes q_i q_j (V(r) - 1/r). V(r) = erfc(alpha r)/r + C(r), so the pole cancels:
 * V(r) - 1/r = -erf(alpha r)/r + C(r), finite at r = 0 (-2 alpha / sqrt(pi) + C(0)). Taken as the difference of
 * the two poles it was inf - inf for two sites on one point (a core and its shell), lost every digit of the second
 * derivative at small r (3/r^5 against itself), and where r = 0 was passed by, the term jumped to zero there.
 * The erf part is the Ewald exclusion kernel, which takes its series at small r. The shift C(r) of the two
 * shifted-force forms is linear (or exponential) in r, a cusp at r = 0: no direction and no derivative factors
 * there, as for the offset form of the kernel.
 */
[[clang::always_inline]] inline CoulombRealSpaceFactors coulombRealSpaceCompletionFactors(const ForceField& forceField,
                                                                                          double r)
{
  if (!forceField.usesRealSpaceChargeCorrections()) return {0.0, 0.0, 0.0, 0.0};

  const double alpha = forceField.EwaldAlpha;
  const EwaldExclusionFactors kernel = ewaldExclusionFactors(alpha, 1.0, r);
  double potential = -kernel.potential;
  double firstDerivativeFactor = -kernel.firstDerivativeFactor;
  double secondDerivativeFactor = -kernel.secondDerivativeFactor;

  const double cutoff = forceField.cutOffCoulomb;
  const double inverseCutoff = 1.0 / cutoff;
  const double alphaCutoff = alpha * cutoff;
  const double cutoffExponential = std::exp(-alphaCutoff * alphaCutoff);
  const double cutoffErfc = std::erfc(alphaCutoff);
  const double cutoffBase = cutoffErfc * inverseCutoff;
  const double cutoffPrime = -cutoffErfc * inverseCutoff * inverseCutoff -
                             2.0 * alpha * std::numbers::inv_sqrtpi_v<double> * cutoffExponential * inverseCutoff;

  // C(r) with f1 = C'/r and f2 = (C'' - C'/r)/r^2
  // (the same separation as in 'ewaldExclusionFactors' in the divisions: the cube of a separation below 1e-108 is
  // nought, and the factor an infinity)
  const double heldR = std::max(r, 1.0e-10);
  switch (forceField.chargeMethod)
  {
    case ForceField::ChargeMethod::Wolf:
      potential -= cutoffBase;
      break;
    case ForceField::ChargeMethod::DampedShiftedForce:
      potential -= cutoffBase + cutoffPrime * (r - cutoff);
      if (r > 0.0)
      {
        firstDerivativeFactor -= cutoffPrime / heldR;
        secondDerivativeFactor += cutoffPrime / (heldR * heldR * heldR);
      }
      break;
    case ForceField::ChargeMethod::ModifiedShiftedForce:
    {
      const double beta = forceField.modifiedShiftedForceBeta;
      const double switching = std::exp(beta * (r - cutoff));
      potential -= cutoffBase + cutoffPrime * (switching - 1.0) / beta;
      if (r > 0.0)
      {
        firstDerivativeFactor -= cutoffPrime * switching / heldR;
        secondDerivativeFactor -= cutoffPrime * switching * (beta - 1.0 / heldR) / (heldR * heldR);
      }
      break;
    }
    case ForceField::ChargeMethod::ZeroDipole:
    {
      const double correction =
          cutoffErfc + 2.0 * alphaCutoff * cutoffExponential * std::numbers::inv_sqrtpi_v<double>;
      const double inverseCutoffCubed = inverseCutoff * inverseCutoff * inverseCutoff;
      potential += 0.5 * correction * inverseCutoff * (r * r * inverseCutoff * inverseCutoff - 1.0) - cutoffBase;
      firstDerivativeFactor += correction * inverseCutoffCubed;
      break;
    }
    case ForceField::ChargeMethod::Coulomb:
    case ForceField::ChargeMethod::Ewald:
      break;
  }
  return {potential, firstDerivativeFactor, secondDerivativeFactor, 0.0};
}
}  // namespace Potentials
