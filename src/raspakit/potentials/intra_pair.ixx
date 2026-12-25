module;

export module potential_intra_pair;

import std;

import units;
import forcefield;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;
import potential_coulomb_real_space;

export namespace Potentials
{
/**
 * \brief Van der Waals interaction of a non-excluded intramolecular pair.
 *
 * The pair interacts with the regular force-field pair potential (the same truncated / shifted potential and the
 * same cutoff 'cutOffMoleculeVDW' as a pair of two different molecules) times the pair scaling (one for ordinary
 * pairs, the 1-4 scaling for the 1-4 pairs). The intramolecular interactions of a fractional molecule are not
 * scaled with lambda (its internal structure is independent of the coupling), so dUdlambda is zero.
 *
 * \param forceField The force field.
 * \param pairScaling The scaling of the pair (zero disables the pair).
 * \param rr The squared distance between the atoms.
 * \param typeA The pseudo-atom type of atom A.
 * \param typeB The pseudo-atom type of atom B.
 * \param pair14 Whether the pair uses the 1-4 pair parameters of the force field (ForceField::pair14) instead of
 *               the regular pair table.
 */
template <std::size_t Order>
[[clang::always_inline]] inline PairDerivatives<Order> intraMolecularVDW(const ForceField &forceField,
                                                                         double pairScaling, double rr,
                                                                         std::size_t typeA, std::size_t typeB,
                                                                         bool pair14 = false)
{
  static_assert(Order <= 2, "intraMolecularVDW supports derivative orders 0, 1, and 2");

  if (pairScaling == 0.0 || rr >= forceField.cutOffMoleculeVDW * forceField.cutOffMoleculeVDW) return {};

  PairDerivatives<Order> derivatives = potentialVDW<Order>(forceField.pair(typeA, typeB, pair14), 1.0, 1.0, rr);
  derivatives.energy *= pairScaling;
  derivatives.dUdlambda = 0.0;
  if constexpr (Order >= 1) derivatives.firstDerivativeFactor *= pairScaling;
  if constexpr (Order >= 2) derivatives.secondDerivativeFactor *= pairScaling;
  return derivatives;
}

/**
 * \brief Coulomb interaction of a non-excluded intramolecular pair.
 *
 * Inside the Coulomb cutoff the pair energy is
 *
 *     U = f C q_A q_B / r + lambda_A lambda_B C q_A q_B K(r)
 *
 * with f the pair scaling (one, or the 1-4 Coulomb scaling) and K the exclusion kernel of the charge method: for
 * Ewald K(r) = -erf(alpha s)/s (the Fourier sum counted this pair with the scaled charges, so its long-range part
 * is removed and the pair is left with the unscaled bare Coulomb interaction f/r); for the finite-cutoff shifted
 * methods (Wolf, damped-shifted-force, ...) K(r) = V(r) - 1/r, the completion of the shifted pair sum. For a
 * fully coupled ordinary pair (f = 1, lambda = 1) this is exactly the regular real-space pair potential, so the
 * same pair can be evaluated by a pair loop that treats it like any other pair. For the charge methods without
 * corrections (plain truncated Coulomb, Ewald without the Fourier part) U = f times the regular pair potential.
 *
 * Only the kernel term depends on lambda; 'dUdlambda' is the symmetric factor X with dU/d(lambda_A) = lambda_B X
 * (the convention of RunningEnergy::addDudlambdaEwald). Beyond the cutoff the pair does not interact (the Fourier
 * sum then supplies lambda_A lambda_B C q_A q_B erf(alpha r)/r, the long-range Ewald estimate of the pair).
 *
 * \param forceField The force field.
 * \param pairScaling The pair scaling f.
 * \param scalingA The Coulomb scaling of atom A.
 * \param scalingB The Coulomb scaling of atom B.
 * \param r The distance between the atoms.
 * \param chargeA The charge of atom A.
 * \param chargeB The charge of atom B.
 */
template <std::size_t Order>
[[clang::always_inline]] inline PairDerivatives<Order> intraMolecularCoulomb(const ForceField &forceField,
                                                                             double pairScaling, double scalingA,
                                                                             double scalingB, double r,
                                                                             double chargeA, double chargeB)
{
  static_assert(Order <= 2, "intraMolecularCoulomb supports derivative orders 0, 1, and 2");

  if (r >= forceField.cutOffCoulomb) return {};
  const double prefactor = Units::CoulombicConversionFactor * chargeA * chargeB;
  if (prefactor == 0.0) return {};

  const double scalingTotal = scalingA * scalingB;
  // The bare pair f/r is taken only when it is there: a pair of zero scaling is carried for its exclusion term
  // alone and may sit at r = 0 (a shell on its core, a virtual site), where 0 * (1/r) is not zero.
  const double safeR = std::max(r, 1.e-10);
  const double rr = safeR * safeR;
  const double inverseR = pairScaling / safeR;
  const double inverseR3 = r > 0.0 ? inverseR / rr : 0.0;
  const double inverseR5 = pairScaling == 0.0 ? 0.0 : inverseR3 / rr;

  PairDerivatives<Order> result{};
  // Under 'omitInterInteractions' the Fourier sum holds no molecule charge pair (only the cross term with the
  // framework), and the self energies and the exclusions are left out: there is no Fourier part to remove and no
  // shifted pair sum to complete, and the pair is the bare scaled f C q_A q_B / r inside the cutoff, independent of
  // alpha and lambda (as the Ewald and shifted forms give it when the corrections are in place).
  if (forceField.omitInterInteractions &&
      (forceField.usesEwaldFourier() || forceField.usesRealSpaceChargeCorrections()))
  {
    if (pairScaling == 0.0) return {};
    result.energy = prefactor * inverseR;
    result.dUdlambda = 0.0;
    if constexpr (Order >= 1) result.firstDerivativeFactor = -prefactor * inverseR3;
    if constexpr (Order >= 2) result.secondDerivativeFactor = 3.0 * prefactor * inverseR5;
    return result;
  }
  if (forceField.usesEwaldFourier())
  {
    const EwaldExclusionFactors exclusion = ewaldExclusionFactors(forceField.EwaldAlpha, scalingTotal, r);
    result.energy = prefactor * (inverseR - scalingTotal * exclusion.potential);
    result.dUdlambda = -prefactor * exclusion.dUdlambda;
    if constexpr (Order >= 1)
    {
      result.firstDerivativeFactor = -prefactor * (inverseR3 + scalingTotal * exclusion.firstDerivativeFactor);
    }
    if constexpr (Order >= 2)
    {
      result.secondDerivativeFactor =
          prefactor * (3.0 * inverseR5 - scalingTotal * exclusion.secondDerivativeFactor);
    }
    return result;
  }

  if (forceField.usesRealSpaceChargeCorrections())
  {
    // the completion V(r) - 1/r in its pole-free form: finite at r = 0 and without the cancellation of 1/r
    const CoulombRealSpaceFactors completion = coulombRealSpaceCompletionFactors(forceField, r);
    result.energy = prefactor * (inverseR + scalingTotal * completion.potential);
    result.dUdlambda = prefactor * completion.potential;
    if constexpr (Order >= 1)
    {
      result.firstDerivativeFactor = prefactor * (-inverseR3 + scalingTotal * completion.firstDerivativeFactor);
    }
    if constexpr (Order >= 2)
    {
      result.secondDerivativeFactor = prefactor * (3.0 * inverseR5 + scalingTotal * completion.secondDerivativeFactor);
    }
    return result;
  }

  if (pairScaling == 0.0) return {};
  result = potentialCoulomb<Order>(forceField, 1.0, 1.0, r, chargeA, chargeB);
  result.energy *= pairScaling;
  result.dUdlambda = 0.0;
  if constexpr (Order >= 1) result.firstDerivativeFactor *= pairScaling;
  if constexpr (Order >= 2) result.secondDerivativeFactor *= pairScaling;
  return result;
}

/**
 * \brief The electrostatic potential at site A due to site B of an excluded pair: the exclusion term alone.
 *
 * The potential is the derivative of the energy with respect to the scaled charge s_A q_A of site A, the way the
 * Fourier part takes it (Interactions::computeEwaldFourierElectrostaticPotential): the exclusion energy
 * -s_A s_B C q_A q_B erf(alpha s)/s (Ewald, at the offset separation s of the product s_A s_B) gives
 * -s_B C q_B erf(alpha s)/s, the completion s_A s_B C q_A q_B (V(r) - 1/r) of a shifted pair sum gives
 * s_B C q_B (V(r) - 1/r). The scaling of A itself enters only through the offset. Zero under
 * 'omitInterInteractions' (no exclusion is taken) and for the plain cut-off method.
 */
inline double excludedPairCoulombPotential(const ForceField &forceField, double scalingA, double scalingB, double r,
                                           double chargeB)
{
  if (forceField.omitInterInteractions) return 0.0;
  const double prefactor = Units::CoulombicConversionFactor * scalingB * chargeB;
  if (prefactor == 0.0) return 0.0;
  if (forceField.usesEwaldFourier())
  {
    return -prefactor * ewaldExclusionFactors(forceField.EwaldAlpha, scalingA * scalingB, r).potential;
  }
  if (forceField.usesRealSpaceChargeCorrections() && r < forceField.cutOffCoulomb)
  {
    return prefactor * (coulombRealSpaceCompletionFactors(forceField, r).potential);
  }
  return 0.0;
}

/**
 * \brief The electrostatic potential at site A due to site B of a non-excluded intramolecular pair.
 *
 * The counterpart of intraMolecularCoulomb at a unit charge of A: the bare pair s C q_B / r (not scaled with lambda,
 * as the energy) and the exclusion term of the pair as excludedPairCoulombPotential gives it, with the scaling of B
 * and not the product of the scalings of the pair (taken as the energy at a unit charge, the exclusion part of the
 * potential at a fractional site was multiplied by the scaling of that site as well).
 */
inline double intraMolecularCoulombPotential(const ForceField &forceField, double pairScaling, double scalingA,
                                             double scalingB, double r, double chargeB)
{
  if (r >= forceField.cutOffCoulomb) return 0.0;
  const bool corrected = !forceField.omitInterInteractions &&
                         (forceField.usesEwaldFourier() || forceField.usesRealSpaceChargeCorrections());
  if (!corrected)
  {
    // the bare scaled pair: independent of the scalings of the sites
    return intraMolecularCoulomb<0>(forceField, pairScaling, scalingA, scalingB, r, 1.0, chargeB).energy;
  }
  if (chargeB == 0.0) return 0.0;
  const double bare = pairScaling == 0.0 ? 0.0 : Units::CoulombicConversionFactor * pairScaling * chargeB / std::max(r, 1.e-10);
  return bare + excludedPairCoulombPotential(forceField, scalingA, scalingB, r, chargeB);
}

// A scaled framework 1-4 pair is excluded separately from the Ewald sum at every distance.
// Its explicit minimum-image interaction must therefore remain s C qA qB / r even beyond the
// real-space cutoff. Switching back to erf(alpha r)/r there introduces a (1-s) jump.
// Real-space methods still use the ordinary cutoff and their separate completion term.
template <std::size_t Order>
[[clang::always_inline]] inline PairDerivatives<Order> frameworkScaledPairCoulomb(const ForceField &forceField,
                                                                                double pairScaling, double r,
                                                                                double chargeA, double chargeB)
{
  if (forceField.usesEwaldFourier() && !forceField.omitInterInteractions)
  {
    const double scaled = Units::CoulombicConversionFactor * chargeA * chargeB * pairScaling;
    if (scaled == 0.0) return {};
    PairDerivatives<Order> result{};
    const double safeR = std::max(r, 1.e-10);
    result.energy = scaled / safeR;
    if (!(r > 0.0)) return result;
    if constexpr (Order >= 1) result.firstDerivativeFactor = -result.energy / (safeR * safeR);
    if constexpr (Order >= 2) result.secondDerivativeFactor = -3.0 * result.firstDerivativeFactor / (safeR * safeR);
    return result;
  }

  PairDerivatives<Order> result = intraMolecularCoulomb<Order>(forceField, pairScaling, 1.0, 1.0, r, chargeA, chargeB);
  result.dUdlambda = 0.0;
  if (!forceField.omitInterInteractions && forceField.usesRealSpaceChargeCorrections() && r < forceField.cutOffCoulomb)
  {
    const double prefactor = Units::CoulombicConversionFactor * chargeA * chargeB;
    if (prefactor == 0.0) return result;
    const CoulombRealSpaceFactors factors = coulombRealSpaceCompletionFactors(forceField, r);
    result.energy -= prefactor * factors.potential;
    if constexpr (Order >= 1) result.firstDerivativeFactor -= prefactor * factors.firstDerivativeFactor;
    if constexpr (Order >= 2) result.secondDerivativeFactor -= prefactor * factors.secondDerivativeFactor;
  }
  return result;
}
}  // namespace Potentials
