module;

module interactions_hessian_ewald;

import std;
import framework_pairs;
import interactions_reciprocal_gram;

import ewald_structure_factor;

import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import molecule;
import component;
import coulomb_potential;
import forcefield;
import simulationbox;
import minimization_dof_layout;
import minimization_hessian_scatter;
import minimization_rigid_kinematics;
import minimization_cell_layout;
import potential_coulomb_real_space;
import interactions_ewald;
import interactions_ewald_kvector;
import interactions_bond_dipole;
import interactions_hessian_bond_dipole;

namespace
{
using Interactions::DipoleHessian::EwaldSite;

/** DOF index and phase projection P = d(k.r)/dtheta for one site, at most 3 position + 3 orientation. */
struct SiteProjection
{
  std::array<std::size_t, 6> dof{};
  std::array<double, 6> projection{};
  std::array<double3, 6> direction{};
  std::size_t count{};
  std::size_t orientationStart{};  // entries [orientationStart, count) are orientation DOFs
};

SiteProjection buildSiteProjection(const EwaldSite& site, const double3& rk)
{
  SiteProjection result{};
  if (site.positionBase)
  {
    result.dof[result.count] = *site.positionBase + 0;
    result.projection[result.count] = rk.x;
    result.direction[result.count++] = double3(1.0, 0.0, 0.0);
    result.dof[result.count] = *site.positionBase + 1;
    result.projection[result.count] = rk.y;
    result.direction[result.count++] = double3(0.0, 1.0, 0.0);
    result.dof[result.count] = *site.positionBase + 2;
    result.projection[result.count] = rk.z;
    result.direction[result.count++] = double3(0.0, 0.0, 1.0);
  }
  result.orientationStart = result.count;
  if (site.orientationBase && site.derivatives != nullptr)
  {
    const std::array<double3, 3> dVec = {site.derivatives->dVecX, site.derivatives->dVecY, site.derivatives->dVecZ};
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      result.dof[result.count] = *site.orientationBase + axis;
      result.projection[result.count] = double3::dot(rk, dVec[axis]);
      result.direction[result.count++] = dVec[axis];
    }
  }
  return result;
}

double realInner(const std::complex<double>& lhs, const std::complex<double>& rhs)
{
  return lhs.real() * rhs.real() + lhs.imag() * rhs.imag();
}

// Cell derivatives of an intramolecular exclusion / completion pair with mixed rigid-body /
// Cartesian sites. Under the molecular strain convention dr(epsilon) = exp(epsilon) * arm + const
// with the center-of-mass arm = dr - offsetI + offsetJ (offset = pos - body CoM, zero for flexible
// sites). The center-of-mass / Cartesian rows carry the geometric term B_a * g (position
// displacements are applied before the cell scaling); the orientation rows do not (rigid internal
// offsets do not scale with the cell).
void addExclusionPairCellDerivatives(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                     const CellMinimizationLayout& cellLayout, const EwaldSite& siteI,
                                     const EwaldSite& siteJ, double f1, double f2, const double3& dr,
                                     const double3& arm)
{
  const std::size_t numberOfCellDofs = layout.numberOfCellDofs();
  const double3 gradient = f1 * dr;
  for (std::size_t a = 0; a < numberOfCellDofs; ++a)
  {
    const std::size_t cellA = *layout.cellDof(a);
    const double3 displacementA = cellLayout.bases[a] * arm;
    const double3 curvature = f1 * displacementA + f2 * double3::dot(dr, displacementA) * dr;
    const double3 geometric = cellLayout.bases[a] * gradient;
    const auto scatterSite = [&](const EwaldSite& site, double sign)
    {
      if (site.positionBase)
      {
        const double3 mixed = curvature + geometric;
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
          hessian.add(*site.positionBase + axis, cellA, sign * (&mixed.x)[axis]);
          hessian.add(cellA, *site.positionBase + axis, sign * (&mixed.x)[axis]);
        }
      }
      if (site.orientationBase && site.derivatives != nullptr)
      {
        const std::array<double3, 3> dVec = {site.derivatives->dVecX, site.derivatives->dVecY, site.derivatives->dVecZ};
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
          const double value = sign * double3::dot(dVec[axis], curvature);
          hessian.add(*site.orientationBase + axis, cellA, value);
          hessian.add(cellA, *site.orientationBase + axis, value);
        }
      }
    };
    scatterSite(siteI, 1.0);
    scatterSite(siteJ, -1.0);

    for (std::size_t b = 0; b < numberOfCellDofs; ++b)
    {
      const double3 displacementB = cellLayout.bases[b] * arm;
      const double3 secondDisplacement = cellStrainSecondDerivative(cellLayout, a, b) * arm;
      const double value = f1 * double3::dot(displacementA, displacementB) +
                           f2 * double3::dot(dr, displacementA) * double3::dot(dr, displacementB) +
                           double3::dot(gradient, secondDisplacement);
      hessian.add(cellA, *layout.cellDof(b), value);
    }
  }
}

// Per-atom exclusion-pair site (rigid flag, DOF bases, orientation Jacobian) for one molecule.
EwaldSite makeExclusionSite(const MinimizationDofLayout& layout, const Minimization::RigidDerivativeCache& rigidCache,
                            std::size_t moleculeIndex, std::size_t localAtom)
{
  EwaldSite site{};
  site.moleculeIndex = moleculeIndex;
  site.localAtom = localAtom;
  site.rigid = layout.atomRigidComDof(moleculeIndex, localAtom).has_value();
  if (site.rigid)
  {
    site.positionBase = layout.atomRigidComDof(moleculeIndex, localAtom);
    site.orientationBase = layout.atomRigidOrientationDof(moleculeIndex, localAtom);
    site.derivatives = &rigidCache.atom(moleculeIndex, localAtom);
  }
  else
  {
    site.positionBase = layout.flexibleAtomDof(moleculeIndex, localAtom, MinimizationDofAxis::X);
  }
  return site;
}

// The same site of a (global) atom of a mixed framework; the offset of a rigid-group atom is relative to the group
// center of mass, a fixed atom has no degrees of freedom.
EwaldSite makeFrameworkExclusionSite(const MinimizationDofLayout& layout,
                                     const Minimization::RigidDerivativeCache& rigidCache,
                                     std::span<const Atom> frameworkAtoms, std::size_t atom)
{
  const Minimization::HessianSite hessianSite = Minimization::makeFrameworkHessianSite(layout, rigidCache, atom);
  EwaldSite site{};
  site.positionBase = hessianSite.positionBase;
  site.orientationBase = hessianSite.orientationBase;
  site.derivatives = hessianSite.derivatives;
  site.rigid = hessianSite.orientationBase.has_value();
  if (site.rigid) site.internalOffset = frameworkAtoms[atom].position - rigidCache.frameworkBodyCenterOfMass(atom);
  return site;
}

// The strain first derivative of a radial pair with gradient 'gradient' on its first atom and virial arm 'arm'.
double3x3 radialPairStrain(const double3& arm, const double3& gradient)
{
  double3x3 strain{};
  strain.ax = arm.x * gradient.x;
  strain.bx = arm.y * gradient.x;
  strain.cx = arm.z * gradient.x;
  strain.ay = arm.x * gradient.y;
  strain.by = arm.y * gradient.y;
  strain.cy = arm.z * gradient.y;
  strain.az = arm.x * gradient.z;
  strain.bz = arm.y * gradient.z;
  strain.cz = arm.z * gradient.z;
  return strain;
}

// Intra-molecular exclusion / completion Hessian for the finite-cutoff shifted charge methods (Wolf,
// damped-shifted-force, modified-shifted-force, zero-dipole). These have no reciprocal space, so this mirrors
// the erf-based Ewald exclusion block but uses the shifted real-space potential completion
// U(r) = q_i q_j (V(r) - 1/r). In RASPA's factor convention (f1 = U'/r, f2 = (U'' - U'/r)/r^2) the shifted
// potential contributes factors.firstDerivativeFactor / .secondDerivativeFactor, and the bare -1/r term adds
// +1/r^3 to f1 and -3/r^5 to f2. Only intra-molecular adsorbate pairs inside the Coulomb cutoff are treated,
// matching the energy/gradient/strain paths. Rigid molecules contribute energy only: the term is invariant
// under their center-of-mass and orientation degrees of freedom. The self-energy is position independent.
void addShiftedExclusionHessian(RunningEnergy& energySum, const ForceField& forceField,
                                const SimulationBox& simulationBox, const std::optional<Framework>& framework,
                                std::span<const Molecule> moleculeData, std::span<const Component> components,
                                const MinimizationDofLayout& layout, GeneralizedHessian& hessian,
                                std::span<const Atom> frameworkAtoms, std::span<const Atom> moleculeAtoms,
                                std::span<AtomDynamics> moleculeDynamics, std::span<AtomDynamics> frameworkDynamics,
                                const CellMinimizationLayout& cellLayout)
{
  if (forceField.omitInterInteractions) return;

  const bool mixed = framework.has_value() && framework->isMixed();
  const bool flexibleFramework = framework.has_value() && !framework->rigid && !mixed &&
                                 layout.numberOfFrameworkAtoms() == frameworkAtoms.size();
  const bool liveFramework =
      (flexibleFramework || mixed) && layout.numberOfFrameworkAtoms() == frameworkAtoms.size();
  if (moleculeAtoms.empty() && !liveFramework) return;

  // Per-atom self-energy (position and strain independent). For a flexible framework the framework charges also
  // carry a self term, mirroring the Ewald self loop over the combined framework + molecule atom list.
  const double selfPrefactor = Units::CoulombicConversionFactor * Potentials::coulombSelfEnergyPrefactor(forceField);
  for (const Atom& atom : moleculeAtoms)
  {
    const double scaledCharge = atom.scalingCoulomb * atom.charge;
    energySum.ewald_self += selfPrefactor * scaledCharge * scaledCharge;
  }
  if (liveFramework)
  {
    // the mobile framework atoms only: the lab-fixed ones are left out of the Ewald live atoms as well
    for (const Atom& atom : frameworkAtoms.subspan(framework->numberOfFixedAtoms()))
    {
      const double scaledCharge = atom.scalingCoulomb * atom.charge;
      energySum.ewald_self += selfPrefactor * scaledCharge * scaledCharge;
    }
  }

  const bool computeStrain = (hessian.numStrain() == 1);
  const std::size_t numberOfCellDofs = layout.numberOfCellDofs();
  const double cutOffSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;

  const auto addFlexiblePairCellDerivatives =
      [&](std::size_t baseI, std::size_t baseJ, double f1, double f2, const double3& dr)
  {
    for (std::size_t a = 0; a < numberOfCellDofs; ++a)
    {
      const double3 displacementA = cellLayout.bases[a] * dr;
      const double3 mixedA =
          f1 * displacementA + f2 * double3::dot(dr, displacementA) * dr + cellLayout.bases[a] * (f1 * dr);
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double value = (&mixedA.x)[axis];
        hessian.add(baseI + axis, *layout.cellDof(a), value);
        hessian.add(*layout.cellDof(a), baseI + axis, value);
        hessian.add(baseJ + axis, *layout.cellDof(a), -value);
        hessian.add(*layout.cellDof(a), baseJ + axis, -value);
      }
      for (std::size_t b = 0; b < numberOfCellDofs; ++b)
      {
        const double3 displacementB = cellLayout.bases[b] * dr;
        const double3 secondDisplacement = cellStrainSecondDerivative(cellLayout, a, b) * dr;
        const double value = f1 * double3::dot(displacementA, displacementB) +
                             f2 * double3::dot(dr, displacementA) * double3::dot(dr, displacementB) +
                             f1 * double3::dot(dr, secondDisplacement);
        hessian.add(*layout.cellDof(a), *layout.cellDof(b), value);
      }
    }
  };

  // The cache provides the rigid-group centers of mass and orientation Jacobians for
  // semi-flexible molecules (and mixed-framework rigid groups); whole rigid molecules
  // contribute energy only below.
  const Minimization::RigidDerivativeCache rigidCache = Minimization::RigidDerivativeCache::build(
      moleculeData, components, moleculeAtoms, mixed ? &*framework : nullptr, frameworkAtoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (molecule.numberOfAtoms < 2) continue;
    const bool wholeRigid = layout.molecules()[moleculeIndex].rigid;
    std::span<const Atom> span = moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    // (the gradients are added only where they are asked for, as 'addGradient' of the Fourier part does it: with
    // no span given, the part of an empty one was taken and written to)
    const bool withGradients = moleculeDynamics.size() == moleculeAtoms.size();
    std::span<AtomDynamics> dynamicsSpan =
        withGradients ? moleculeDynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms) : std::span<AtomDynamics>{};

    // the excluded pairs of the molecule (IntraMolecularExclusions); the other intramolecular pairs are regular
    // pairs evaluated by the intramolecular pair terms of the component
    for (const std::array<std::uint32_t, 2>& excludedPair :
         components[molecule.componentId].intraMolecularPotentials.exclusions.pairs)
    {
      const std::size_t i = excludedPair[0];
      const std::size_t j = excludedPair[1];
      {
        // the separation of the two atoms in the molecule, not the minimum image (see 'addChargeExclusionPairEnergy')
        double3 dr = span[i].position - span[j].position;
        const double rr = double3::dot(dr, dr);
        if (rr >= cutOffSquared) continue;
        const double r = std::sqrt(rr);

        const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceCompletionFactors(forceField, r);
        const double chargeProduct = Units::CoulombicConversionFactor * span[i].scalingCoulomb *
                                     span[j].scalingCoulomb * span[i].charge * span[j].charge;

        energySum.ewald_exclusion += chargeProduct * factors.potential;

        if (wholeRigid) continue;
        const EwaldSite siteI = makeExclusionSite(layout, rigidCache, moleculeIndex, i);
        const EwaldSite siteJ = makeExclusionSite(layout, rigidCache, moleculeIndex, j);
        if (siteI.rigid && siteJ.rigid && siteI.positionBase == siteJ.positionBase)
        {
          // Same rigid group: fixed separation, energy only.
          continue;
        }

        const double f1 = chargeProduct * factors.firstDerivativeFactor;
        const double f2 = chargeProduct * factors.secondDerivativeFactor;

        const double3 gradientA = f1 * dr;
        if (withGradients)
        {
          dynamicsSpan[i].gradient += gradientA;
          dynamicsSpan[j].gradient -= gradientA;
        }

        // Molecular strain convention: rigid-body atoms follow their body's center of mass, so the
        // virial arm is dr - offsetI + offsetJ with offset = pos - body CoM.
        const double3 comI = siteI.rigid ? rigidCache.bodyCenterOfMass(moleculeIndex, i) : span[i].position;
        const double3 comJ = siteJ.rigid ? rigidCache.bodyCenterOfMass(moleculeIndex, j) : span[j].position;
        const double3 arm = dr - (span[i].position - comI) + (span[j].position - comJ);

        double3x3 strain{};
        strain.ax = arm.x * gradientA.x;
        strain.bx = arm.y * gradientA.x;
        strain.cx = arm.z * gradientA.x;
        strain.ay = arm.x * gradientA.y;
        strain.by = arm.y * gradientA.y;
        strain.cy = arm.z * gradientA.y;
        strain.az = arm.x * gradientA.z;
        strain.bz = arm.y * gradientA.z;
        strain.cz = arm.z * gradientA.z;
        hessian.strainGradient() += strain;

        if (siteI.rigid || siteJ.rigid)
        {
          Minimization::scatterInteractionHessian(hessian, layout, rigidCache, moleculeIndex, i, siteI.rigid,
                                                  span[i].position, comI, moleculeIndex, j, siteJ.rigid,
                                                  span[j].position, comJ, f1, f2, dr);
        }
        else
        {
          Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, i, moleculeIndex, j, f1, f2, dr);
        }
        if (numberOfCellDofs != 0)
        {
          if (siteI.rigid || siteJ.rigid)
          {
            addExclusionPairCellDerivatives(hessian, layout, cellLayout, siteI, siteJ, f1, f2, dr, arm);
          }
          else
          {
            addFlexiblePairCellDerivatives(layout.flexibleAtomDofBase(moleculeIndex, i),
                                           layout.flexibleAtomDofBase(moleculeIndex, j), f1, f2, dr);
          }
        }
        if (computeStrain)
        {
          Minimization::scatterSitePositionStrainIsotropic(hessian, layout, rigidCache, moleculeIndex, i, siteI.rigid,
                                                           1.0, f1, f2, dr, arm);
          Minimization::scatterSitePositionStrainIsotropic(hessian, layout, rigidCache, moleculeIndex, j, siteJ.rigid,
                                                           -1.0, f1, f2, dr, arm);
          Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, span[i].position, comI,
                                                           span[j].position, comJ, siteI.rigid, siteJ.rigid);
        }
      }
    }
  }

  // Flexible-framework intra-molecular exclusion / completion (bonded 1-2, 1-3, 1-4 pairs excluded from the
  // real-space shifted pair sum). Only the framework atomic degrees of freedom couple; mirrors the erf-based
  // Ewald framework exclusion block but uses the shifted completion q_i q_j (V(r) - 1/r).
  if (liveFramework)
  {
    // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
    // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
    const double rangeSquared = simulationBox.minimumImageRangeSquared();
    for (const auto& pair : Interactions::frameworkChargePairs(*framework))
    {
      const std::size_t i = pair[0];
      const std::size_t j = pair[1];
      double3 dr =
          simulationBox.shortestImage(frameworkAtoms[i].position - frameworkAtoms[j].position, rangeSquared);
      const double rr = double3::dot(dr, dr);
      if (rr >= cutOffSquared) continue;
      const double r = std::sqrt(rr);

      const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceCompletionFactors(forceField, r);
      const double chargeProduct = Units::CoulombicConversionFactor * frameworkAtoms[i].scalingCoulomb *
                                   frameworkAtoms[j].scalingCoulomb * frameworkAtoms[i].charge *
                                   frameworkAtoms[j].charge;

      energySum.ewald_exclusion += chargeProduct * factors.potential;

      const double f1 = chargeProduct * factors.firstDerivativeFactor;
      const double f2 = chargeProduct * factors.secondDerivativeFactor;

      const double3 gradientI = f1 * dr;
      if (frameworkDynamics.size() == frameworkAtoms.size())
      {
        // a lab-fixed atom carries no gradient, as in the gradient routines
        if (!framework->isFixedAtom(i)) frameworkDynamics[i].gradient += gradientI;
        if (!framework->isFixedAtom(j)) frameworkDynamics[j].gradient -= gradientI;
      }

      if (mixed)
      {
        const EwaldSite siteI = makeFrameworkExclusionSite(layout, rigidCache, frameworkAtoms, i);
        const EwaldSite siteJ = makeFrameworkExclusionSite(layout, rigidCache, frameworkAtoms, j);
        // The same rigid group: fixed separation under the molecular strain as well, energy only.
        if (siteI.rigid && siteJ.rigid && siteI.positionBase == siteJ.positionBase) continue;
        const double3 arm = dr - siteI.internalOffset + siteJ.internalOffset;
        hessian.strainGradient() += radialPairStrain(arm, gradientI);
        Minimization::scatterRadialHessianSites(hessian,
                                                {Minimization::makeFrameworkHessianSite(layout, rigidCache, i),
                                                 Minimization::makeFrameworkHessianSite(layout, rigidCache, j)},
                                                {gradientI, -gradientI}, f1, f2, dr,
                                                {.cell = &cellLayout, .arm = {arm, double3{}}, .full = true});
        continue;
      }
      hessian.strainGradient() += radialPairStrain(dr, gradientI);
      Minimization::scatterAtomicPositionPositionByDof(hessian, *layout.frameworkAtomDof(i, MinimizationDofAxis::X),
                                                       *layout.frameworkAtomDof(j, MinimizationDofAxis::X), f1, f2, dr);
      if (numberOfCellDofs != 0)
      {
        addFlexiblePairCellDerivatives(*layout.frameworkAtomDof(i, MinimizationDofAxis::X),
                                       *layout.frameworkAtomDof(j, MinimizationDofAxis::X), f1, f2, dr);
      }
      if (computeStrain)
      {
        // the isotropic strain blocks, as the erf exclusion of the framework pairs (there were none): flexible
        // framework atoms scale with the cell, the pair couples as a flexible pair
        const double3 positionStrain = (f2 * rr) * dr + 2.0 * f1 * dr;
        const std::size_t baseI = *layout.frameworkAtomDof(i, MinimizationDofAxis::X);
        const std::size_t baseJ = *layout.frameworkAtomDof(j, MinimizationDofAxis::X);
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
          hessian.addPositionStrain(baseI + axis, 0, (&positionStrain.x)[axis]);
          hessian.addPositionStrain(baseJ + axis, 0, -(&positionStrain.x)[axis]);
        }
        Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, dr, dr, double3{}, double3{}, false,
                                                         false);
      }
    }
  }
}
}  // namespace

RunningEnergy Interactions::computeEwaldFourierHessian(
    const ForceField& forceField, const SimulationBox& simulationBox, const std::optional<Framework>& framework,
    const EwaldStructureFactor& fixedFrameworkStoredEik, double netChargeFramework,
    std::span<const Molecule> moleculeData, std::span<const Component> components, std::span<const Atom> frameworkAtoms,
    std::span<const Atom> moleculeAtoms, const MinimizationDofLayout& layout, GeneralizedHessian& hessian,
    std::span<AtomDynamics> moleculeDynamics, std::span<AtomDynamics> frameworkDynamics,
    const CellMinimizationLayout& cellLayout, bool includeRealDipoles)
{
  RunningEnergy energySum{};

  if (!forceField.useCharge) return energySum;
  // (before either branch reads the bases of the cell: the shifted charge methods return from theirs, which reads
  // them as well, ahead of the place this test was made, and with the layout left at its default and a cell that
  // varies they were read beyond their end)
  if (layout.numberOfCellDofs() != cellLayout.size())
  {
    throw std::invalid_argument("computeEwaldFourierHessian: cell layout does not match minimization DOFs");
  }
  if (!forceField.usesEwaldFourier())
  {
    // Finite-cutoff shifted methods (Wolf, DSF, mDSF, zero-dipole) have no reciprocal space. Add the
    // position-independent self-energy and the intra-molecular exclusion / completion Hessian so the
    // assembled second derivative is consistent with the gradient for multi-site molecules. Plain Coulomb
    // and the Ewald real-space-only debugging mode (omitted Fourier) require no such corrections.
    if (forceField.usesRealSpaceChargeCorrections())
    {
      addShiftedExclusionHessian(energySum, forceField, simulationBox, framework, moleculeData, components, layout,
                                 hessian, frameworkAtoms, moleculeAtoms, moleculeDynamics, frameworkDynamics,
                                 cellLayout);
    }
    return energySum;
  }

  // Live Fourier hosts: all framework atoms for a fully flexible framework, the mobile suffix
  // (rigid-group + flexible atoms) for a mixed framework; lab-fixed atoms contribute through
  // fixedFrameworkStoredEik, mirroring computeEwaldFourierGradient.
  const bool mixed = framework && framework->isMixed();
  const bool flexibleFramework =
      framework && !framework->rigid && !mixed && layout.numberOfFrameworkAtoms() == frameworkAtoms.size();
  const std::size_t fixedFrameworkAtomCount = mixed ? framework->numberOfFixedAtoms() : 0;
  const std::size_t frameworkOffset =
      flexibleFramework ? frameworkAtoms.size() : (mixed ? framework->numberOfMobileAtoms() : 0);
  const bool liveFramework = frameworkOffset > 0;
  // as in computeEwaldFourierEnergy: 'omitInterInteractions' would subtract the mobile framework atoms with the
  // molecules
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  // The Fourier sums run over the live framework and molecule atoms as one indexed array;
  // assemble that view locally so the spans need not be contiguous in memory.
  std::vector<Atom> combinedAtoms{};
  if (liveFramework)
  {
    combinedAtoms.reserve(frameworkOffset + moleculeAtoms.size());
    combinedAtoms.insert(combinedAtoms.end(),
                         frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                         frameworkAtoms.end());
    combinedAtoms.insert(combinedAtoms.end(), moleculeAtoms.begin(), moleculeAtoms.end());
  }
  std::span<const Atom> atoms = liveFramework ? std::span<const Atom>(combinedAtoms) : moleculeAtoms;
  const std::size_t numberOfAtoms = atoms.size();
  if (numberOfAtoms == 0) return energySum;
  // Lab-fixed charges enter the structure factor through the precomputed store: the whole
  // framework when it is rigid, the Fixed prefix when mixed.
  const bool useStoredEik = !flexibleFramework && (!mixed || fixedFrameworkAtomCount > 0);

  const double alpha = forceField.EwaldAlpha;
  const double alpha_squared = alpha * alpha;
  const std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  const double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  const bool omitInterInteractions = forceField.omitInterInteractions;
  const bool computeStrain = (hessian.numStrain() == 1);
  const std::size_t numberOfCellDofs = layout.numberOfCellDofs();
  if (numberOfCellDofs != cellLayout.size())
  {
    throw std::invalid_argument("computeEwaldFourierHessian: cell layout does not match minimization DOFs");
  }

  const double3x3 inv_box = simulationBox.inverseCell;
  const double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  const double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  const double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  // The cache reads molecule atom positions for the rigid-group centers of mass, so pass the
  // molecule span (not the combined framework + molecule view).
  const Minimization::RigidDerivativeCache rigidCache = Minimization::RigidDerivativeCache::build(
      moleculeData, components, moleculeAtoms, mixed ? &*framework : nullptr, frameworkAtoms);

  // Per-atom site metadata in global atom order. Rigid-body detection is per atom: it covers whole
  // rigid molecules and rigid groups of semi-flexible molecules alike; the internal offset is taken
  // relative to the driving body's center of mass (molecule or group).
  std::vector<EwaldSite> sites(numberOfAtoms);
  if (flexibleFramework)
  {
    for (std::size_t atom = 0; atom < frameworkOffset; ++atom)
    {
      sites[atom].positionBase = layout.frameworkAtomDof(atom, MinimizationDofAxis::X);
    }
  }
  else if (mixed)
  {
    // Live framework atom 'atom' is global framework atom 'fixedFrameworkAtomCount + atom'
    // (Fixed atoms form the array prefix). Flexible atoms carry Cartesian DOFs; rigid-group
    // atoms couple through the group's center-of-mass and orientation DOFs.
    for (std::size_t atom = 0; atom < frameworkOffset; ++atom)
    {
      const std::size_t globalAtom = fixedFrameworkAtomCount + atom;
      EwaldSite& site = sites[atom];
      if (const auto comBase = layout.frameworkAtomRigidComDof(globalAtom))
      {
        site.rigid = true;
        site.internalOffset =
            frameworkAtoms[globalAtom].position - rigidCache.frameworkBodyCenterOfMass(globalAtom);
        site.positionBase = comBase;
        site.orientationBase = *comBase + 3;
        site.derivatives = &rigidCache.frameworkAtom(globalAtom);
      }
      else
      {
        site.positionBase = layout.frameworkAtomDof(globalAtom, MinimizationDofAxis::X);
      }
    }
  }
  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      EwaldSite& site = sites[frameworkOffset + molecule.atomIndex + localAtom];
      site.moleculeIndex = moleculeIndex;
      site.localAtom = localAtom;
      const bool rigid = layout.atomRigidComDof(moleculeIndex, localAtom).has_value();
      site.rigid = rigid;
      if (rigid)
      {
        site.internalOffset = atoms[frameworkOffset + molecule.atomIndex + localAtom].position -
                              rigidCache.bodyCenterOfMass(moleculeIndex, localAtom);
        site.positionBase = layout.atomRigidComDof(moleculeIndex, localAtom);
        site.orientationBase = layout.atomRigidOrientationDof(moleculeIndex, localAtom);
        site.derivatives = &rigidCache.atom(moleculeIndex, localAtom);
      }
      else
      {
        site.positionBase = layout.flexibleAtomDof(moleculeIndex, localAtom, MinimizationDofAxis::X);
      }
    }
  }
  const auto addGradient = [&](std::size_t atom, const double3& gradient)
  {
    if (liveFramework && atom < frameworkOffset)
    {
      if (frameworkDynamics.size() == frameworkAtoms.size())
      {
        frameworkDynamics[fixedFrameworkAtomCount + atom].gradient += gradient;
      }
    }
    else
    {
      const std::size_t moleculeAtom = atom - frameworkOffset;
      if (moleculeDynamics.size() == moleculeAtoms.size())
      {
        moleculeDynamics[moleculeAtom].gradient += gradient;
      }
    }
  };
  const auto addFlexiblePairCellDerivatives =
      [&](std::size_t baseI, std::size_t baseJ, double f1, double f2, const double3& dr)
  {
    for (std::size_t a = 0; a < numberOfCellDofs; ++a)
    {
      const double3 displacementA = cellLayout.bases[a] * dr;
      const double3 mixedA =
          f1 * displacementA + f2 * double3::dot(dr, displacementA) * dr + cellLayout.bases[a] * (f1 * dr);
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double value = (&mixedA.x)[axis];
        hessian.add(baseI + axis, *layout.cellDof(a), value);
        hessian.add(*layout.cellDof(a), baseI + axis, value);
        hessian.add(baseJ + axis, *layout.cellDof(a), -value);
        hessian.add(*layout.cellDof(a), baseJ + axis, -value);
      }
      for (std::size_t b = 0; b < numberOfCellDofs; ++b)
      {
        const double3 displacementB = cellLayout.bases[b] * dr;
        const double3 secondDisplacement = cellStrainSecondDerivative(cellLayout, a, b) * dr;
        const double value = f1 * double3::dot(displacementA, displacementB) +
                             f2 * double3::dot(dr, displacementA) * double3::dot(dr, displacementB) +
                             f1 * double3::dot(dr, secondDisplacement);
        hessian.add(*layout.cellDof(a), *layout.cellDof(b), value);
      }
    }
  };

  const std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  const std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  const std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  const std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  const std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  const std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::vector<std::complex<double>> eik_x(numberOfAtoms * (kx_max_unsigned + 1));
  std::vector<std::complex<double>> eik_y(numberOfAtoms * (ky_max_unsigned + 1));
  std::vector<std::complex<double>> eik_z(numberOfAtoms * (kz_max_unsigned + 1));
  std::vector<std::complex<double>> eik_xy(numberOfAtoms);
  std::vector<std::complex<double>> eikr(numberOfAtoms);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  const std::size_t numDofs = layout.numDofs();
  BondDipoles::Fourier guest, host;
  if (BondDipoles::enabled(components)) BondDipoles::append(guest.sites, components, moleculeAtoms);
  if (framework) host.sites = framework->bondDipoles;
  const auto mobile = liveFramework ? BondDipoles::mobileSites(*framework, simulationBox, frameworkAtoms)
                                     : std::vector<BondDipoles::Site>{};
  const bool haveDipoles = !guest.sites.empty() || !host.sites.empty() || !mobile.empty();

  // The separate isotropic strain block can share the general cell derivative
  // calculation for dipoles. Retain the specialized charge-only shortcut.
  CellMinimizationLayout axes = cellLayout;
  if (computeStrain && haveDipoles) axes.bases.emplace_back(1.0, 1.0, 1.0);
  const bool chargeOnlyStrain = computeStrain && !haveDipoles;
  const std::size_t axisCount = axes.size();
  const DipoleHessian::Assembly dipoles{layout, axes, hessian, moleculeDynamics, frameworkDynamics};
  const auto guestMetadata = std::span<const EwaldSite>(sites).subspan(frameworkOffset);
  const auto n = layout.numberOfPositionDofs();
  auto guestSites = DipoleHessian::buildSites(guest.sites, false, moleculeAtoms, guestMetadata, axes, n);
  auto hostSites = DipoleHessian::buildSites(host.sites, true, {}, {}, axes, n);
  if (haveDipoles)
  {
    std::vector<EwaldSite> hostMetadata;
    if (liveFramework)
    {
      hostMetadata.resize(fixedFrameworkAtomCount);
      hostMetadata.insert(hostMetadata.end(), sites.begin(), sites.begin() + static_cast<std::ptrdiff_t>(frameworkOffset));
    }
    auto live = DipoleHessian::buildSites(mobile, false, frameworkAtoms, hostMetadata, axes, n, false, true);
    DipoleHessian::forEachPair(axes, n, energySum, forceField, simulationBox,
                                guestSites, hostSites, moleculeAtoms, frameworkAtoms, guestMetadata, includeRealDipoles,
                                [&](const auto& i, const auto& j, const auto& u, double3 r)
                                { dipoles.scatter(i, j, u, r); }, live, hostMetadata);
    guest.sites.insert(guest.sites.end(), mobile.begin(), mobile.end());
    guestSites.insert(guestSites.end(), std::make_move_iterator(live.begin()), std::make_move_iterator(live.end()));
    if (!guest.sites.empty()) guest.prepare(forceField, inv_box);
    if (!host.sites.empty()) host.prepare(forceField, inv_box);
    for (auto& site : guestSites) site.reciprocalFrame(axes, layout.numberOfPositionDofs());
    for (auto& site : hostSites) site.reciprocalFrame(axes, layout.numberOfPositionDofs());
  }

  ReciprocalGram gram(omitInterInteractions ? 0 : numDofs, false);
  std::vector<std::complex<double>> dofPhase(numDofs);  // V_a = sum_i P_i^a e_i
  std::vector<double> positionStrainScratch(chargeOnlyStrain ? numDofs : 0);
  std::vector<std::complex<double>> cellStructureFirst(axisCount);
  std::vector<std::complex<double>> cellDynamicFirst(axisCount);
  std::vector<std::complex<double>> cellStructureSecond(axisCount * axisCount);
  std::vector<std::complex<double>> cellDynamicSecond(axisCount * axisCount);
  std::vector<std::complex<double>> dofPhaseCell(axisCount * numDofs);
  std::vector<double> singleIonCellCell(numberOfCellDofs * numberOfCellDofs);

  std::size_t nvec = 0;
  double singleIonFourierSum = 0.0;
  double3x3 singleIonStrainGradient{};
  double singleIonStrainStrain = 0.0;
  const double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    const double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      const double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      if (!guestSites.empty()) guest.beginRow(kx, ky);
      if (!hostSites.empty()) host.beginRow(kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        const double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        const double3 rk = kvec_x + kvec_y + kvec_z;
        const double rksq = rk.length_squared();

        // Omit kvec==0
        const std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          std::complex<double> cksum(0.0, 0.0);
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            eikr[i] = atoms[i].scalingCoulomb * atoms[i].charge * (eik_xy[i] * eikz_temp);
            cksum += eikr[i];
          }

          if (!guestSites.empty()) cksum += guest.sum(kz);
          // A Cartesian phonon copy flattens the fixed atoms into the live charge
          // list, but retains their fixed dipoles without a precomputed spectrum.
          const auto rigidSF = useStoredEik && nvec < fixedFrameworkStoredEik.size()
                                   ? fixedFrameworkStoredEik.values()[nvec]
                                   : (hostSites.empty() ? std::complex<double>{} : host.sum(kz));

          std::complex<double> total = rigidSF + cksum;
          const std::complex<double> fullTotal = total;

          const double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          singleIonFourierSum += temp;

          const double rigidEnergy = temp * std::norm(rigidSF);
          double energyThisWaveVector = temp * std::norm(total) - rigidEnergy;
          if (omitInterInteractions)
          {
            energyThisWaveVector -= temp * std::norm(cksum);
            total -= cksum;
          }
          energySum.ewald_fourier += energyThisWaveVector;

          // Strain prefactor matrix Theta_ab = delta_ab - 2 k_a k_b lambda (RASPA2 convention).
          const double inverseLambdaSquared = 0.25 / alpha_squared + 1.0 / rksq;
          const double traceTheta = 1.0 - rksq / (2.0 * alpha_squared);
          double3x3 theta{};
          theta.ax = 1.0 - 2.0 * rk.x * rk.x * inverseLambdaSquared;
          theta.ay = -2.0 * rk.x * rk.y * inverseLambdaSquared;
          theta.az = -2.0 * rk.x * rk.z * inverseLambdaSquared;
          theta.bx = -2.0 * rk.y * rk.x * inverseLambdaSquared;
          theta.by = 1.0 - 2.0 * rk.y * rk.y * inverseLambdaSquared;
          theta.bz = -2.0 * rk.y * rk.z * inverseLambdaSquared;
          theta.cx = -2.0 * rk.z * rk.x * inverseLambdaSquared;
          theta.cy = -2.0 * rk.z * rk.y * inverseLambdaSquared;
          theta.cz = 1.0 - 2.0 * rk.z * rk.z * inverseLambdaSquared;

          hessian.strainGradient() -= energyThisWaveVector * theta;

          // uIon = alpha/sqrt(pi) - sum_k temp.  For a cell-strain component eta_ab,
          // d(temp)/deta_ab = -temp Theta_ab.  The isotropic exp(epsilon) curvature is
          // d2(temp)/dEpsilon2 = temp[(tr Theta)^2 - k^2/alpha^2].
          singleIonStrainGradient += temp * theta;
          singleIonStrainStrain -= temp * (traceTheta * traceTheta - rksq / alpha_squared);

          std::ranges::fill(dofPhase, std::complex<double>(0.0, 0.0));
          std::ranges::fill(cellStructureFirst, std::complex<double>(0.0, 0.0));
          std::ranges::fill(cellDynamicFirst, std::complex<double>(0.0, 0.0));
          std::ranges::fill(cellStructureSecond, std::complex<double>(0.0, 0.0));
          std::ranges::fill(cellDynamicSecond, std::complex<double>(0.0, 0.0));
          std::ranges::fill(dofPhaseCell, std::complex<double>(0.0, 0.0));
          if (chargeOnlyStrain)
          {
            std::ranges::fill(positionStrainScratch, 0.0);
          }

          std::complex<double> rigidPhaseSum(0.0, 0.0);  // W = sum_i (k.d_i) e_i, rigid sites only
          double strainStrainSites = 0.0;

          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            const EwaldSite& site = sites[i];
            const std::complex<double> e = eikr[i];

            // f1 = 2 factor Re[i e conj(S)]; f2 = -2 factor Re[e conj(S)].
            const double f1 = 2.0 * temp * (e.real() * total.imag() - e.imag() * total.real());
            const double f2 = -2.0 * temp * (e.real() * total.real() + e.imag() * total.imag());

            addGradient(i, f1 * rk);

            const SiteProjection proj = buildSiteProjection(site, rk);
            for (std::size_t a = 0; a < proj.count; ++a)
            {
              dofPhase[proj.dof[a]] += proj.projection[a] * e;
            }

            if (axisCount != 0)
            {
              std::array<double, 7> phaseFirst{};
              for (std::size_t a = 0; a < axisCount; ++a)
              {
                const double3 transformedWaveVector = axes.bases[a] * rk;
                phaseFirst[a] = site.rigid ? -double3::dot(transformedWaveVector, site.internalOffset) : 0.0;
                if (site.rigid)
                {
                  const std::complex<double> first = std::complex<double>(0.0, phaseFirst[a]) * e;
                  cellStructureFirst[a] += first;
                  cellDynamicFirst[a] += first;
                }

                for (std::size_t p = 0; p < proj.count; ++p)
                {
                  const double projectionFirst =
                      p < proj.orientationStart ? 0.0 : -double3::dot(transformedWaveVector, proj.direction[p]);
                  dofPhaseCell[a * numDofs + proj.dof[p]] +=
                      (std::complex<double>(0.0, projectionFirst) - proj.projection[p] * phaseFirst[a]) * e;
                }
              }
              if (site.rigid)
              {
                for (std::size_t a = 0; a < axisCount; ++a)
                {
                  for (std::size_t b = 0; b < axisCount; ++b)
                  {
                    const double phaseSecond =
                        double3::dot(cellStrainSecondDerivative(axes, a, b) * rk, site.internalOffset);
                    const std::complex<double> second =
                        (std::complex<double>(0.0, phaseSecond) - phaseFirst[a] * phaseFirst[b]) * e;
                    cellStructureSecond[a * axisCount + b] += second;
                    cellDynamicSecond[a * axisCount + b] += second;
                  }
                }
              }
            }

            // Same-site curvature: f2 P_a P_b, plus f1 (k . d2r/domega_a domega_b) for orientations.
            for (std::size_t a = 0; a < proj.count; ++a)
            {
              for (std::size_t b = 0; b < proj.count; ++b)
              {
                hessian.add(proj.dof[a], proj.dof[b], f2 * proj.projection[a] * proj.projection[b]);
              }
            }
            if (site.orientationBase && site.derivatives != nullptr)
            {
              const Minimization::RigidAtomDerivatives& derivatives = *site.derivatives;
              const std::array<std::array<double3, 3>, 3> ddVec = {
                  {{derivatives.ddVecAX, derivatives.ddVecAY, derivatives.ddVecAZ},
                   {derivatives.ddVecAY, derivatives.ddVecBY, derivatives.ddVecBZ},
                   {derivatives.ddVecAZ, derivatives.ddVecBZ, derivatives.ddVecCZ}}};
              for (std::size_t a = 0; a < 3; ++a)
              {
                for (std::size_t b = 0; b < 3; ++b)
                {
                  hessian.add(*site.orientationBase + a, *site.orientationBase + b, f1 * double3::dot(rk, ddVec[a][b]));
                }
              }
            }

            if (site.rigid)
            {
              // Rigid strain first derivative: -f1 sym(d (x) k) (second term of Eq. 41,
              // Dubbeldam, Krishna, Snurr 2009).
              const double3 d = site.internalOffset;
              double3x3 correction{};
              correction.ax = f1 * d.x * rk.x;
              correction.by = f1 * d.y * rk.y;
              correction.cz = f1 * d.z * rk.z;
              correction.ay = correction.bx = 0.5 * f1 * (d.x * rk.y + d.y * rk.x);
              correction.az = correction.cx = 0.5 * f1 * (d.x * rk.z + d.z * rk.x);
              correction.bz = correction.cy = 0.5 * f1 * (d.y * rk.z + d.z * rk.y);
              hessian.strainGradient() -= correction;
            }

            if (chargeOnlyStrain)
            {
              const double kd = site.rigid ? double3::dot(rk, site.internalOffset) : 0.0;
              if (kd != 0.0)
              {
                rigidPhaseSum += kd * e;
                strainStrainSites += (2.0 * traceTheta + 1.0) * kd * f1 + kd * kd * f2;
                for (std::size_t a = 0; a < proj.count; ++a)
                {
                  positionStrainScratch[proj.dof[a]] -= kd * f2 * proj.projection[a];
                }
              }
              // Orientation projections scale with exp(-epsilon): extra -f1 P term.
              for (std::size_t a = proj.orientationStart; a < proj.count; ++a)
              {
                positionStrainScratch[proj.dof[a]] -= f1 * proj.projection[a];
              }
            }
          }

          if (!guestSites.empty())
            dipoles.wave(guestSites, guest, kz, rk, temp, total, dofPhase, dofPhaseCell, cellStructureFirst,
                         cellStructureSecond, cellDynamicFirst, cellDynamicSecond);
          // The cached framework sum already contains its dipoles. Only its coupling
          // to the mobile sum contributes after subtraction of the framework energy.
          if (!hostSites.empty())
            dipoles.wave(hostSites, host, kz, rk, temp, cksum, dofPhase, dofPhaseCell, cellStructureFirst,
                         cellStructureSecond, cellDynamicFirst, cellDynamicSecond);

          // Pair term: 2 factor Re[dS/dtheta_a conj(dS/dtheta_b)] = 2 factor Re[V_a conj(V_b)].
          // It cancels against the subtracted |C|^2 channel when intermolecular interactions are omitted.
          if (gram) gram.append(dofPhase, 2.0 * temp);
          else if (!omitInterInteractions)
          {
            for (std::size_t a = 0; a < numDofs; ++a)
            {
              const std::complex<double> va = dofPhase[a];
              if (va.real() == 0.0 && va.imag() == 0.0)
              {
                continue;
              }
              for (std::size_t b = 0; b < numDofs; ++b)
              {
                const std::complex<double> vb = dofPhase[b];
                hessian.add(a, b, 2.0 * temp * (va.real() * vb.real() + va.imag() * vb.imag()));
              }
            }
          }

          if (axisCount != 0)
          {
            const double c = 0.25 / alpha_squared;
            std::array<double, 7> radiusFirst{};
            std::array<double, 7> logTempFirst{};
            std::array<double, 7> amplitudeFirst{};
            for (std::size_t a = 0; a < axisCount; ++a)
            {
              radiusFirst[a] = -2.0 * double3::dot(rk, axes.bases[a] * rk);
              logTempFirst[a] = -axes.bases[a].trace() + (-c - 1.0 / rksq) * radiusFirst[a];
              amplitudeFirst[a] = 2.0 * realInner(cellStructureFirst[a], fullTotal) -
                                  2.0 * realInner(cellStructureFirst[a] - cellDynamicFirst[a], rigidSF) -
                                  (omitInterInteractions ? 2.0 * realInner(cellDynamicFirst[a], cksum) : 0.0);
            }

            const double amplitude =
                std::norm(fullTotal) - std::norm(rigidSF) - (omitInterInteractions ? std::norm(cksum) : 0.0);
            for (std::size_t a = 0; a < axisCount; ++a)
            {
              for (std::size_t b = 0; b < axisCount; ++b)
              {
                const double3x3 secondBasis = cellStrainSecondDerivative(axes, a, b);
                const double radiusSecond = 4.0 * double3::dot(rk, secondBasis * rk);
                const double logTempSecond =
                    (-c - 1.0 / rksq) * radiusSecond + radiusFirst[a] * radiusFirst[b] / (rksq * rksq);
                const double tempFirstA = temp * logTempFirst[a];
                const double tempFirstB = temp * logTempFirst[b];
                const double tempSecond = temp * (logTempFirst[a] * logTempFirst[b] + logTempSecond);
                const std::size_t ab = a * axisCount + b;
                const double amplitudeSecond =
                    2.0 * realInner(cellStructureSecond[ab], fullTotal) +
                    2.0 * realInner(cellStructureFirst[a], cellStructureFirst[b]) -
                    2.0 * realInner(cellStructureSecond[ab] - cellDynamicSecond[ab], rigidSF) -
                    2.0 * realInner(cellStructureFirst[a] - cellDynamicFirst[a],
                                    cellStructureFirst[b] - cellDynamicFirst[b]) -
                    (omitInterInteractions ? 2.0 * realInner(cellDynamicSecond[ab], cksum) +
                                                 2.0 * realInner(cellDynamicFirst[a], cellDynamicFirst[b])
                                           : 0.0);
                const double cellCell = tempSecond * amplitude + tempFirstA * amplitudeFirst[b] +
                                        tempFirstB * amplitudeFirst[a] + temp * amplitudeSecond;
                if (a < numberOfCellDofs && b < numberOfCellDofs)
                {
                  hessian.add(*layout.cellDof(a), *layout.cellDof(b), cellCell);
                  singleIonCellCell[a * numberOfCellDofs + b] -= tempSecond;
                }
                else if (a == b) hessian.addStrainStrain(0, 0, cellCell);
              }
            }

            for (std::size_t p = 0; p < layout.numberOfPositionDofs(); ++p)
            {
              const std::complex<double> phasePosition = std::complex<double>(0.0, 1.0) * dofPhase[p];
              const double amplitudePosition = 2.0 * realInner(phasePosition, fullTotal) -
                                               (omitInterInteractions ? 2.0 * realInner(phasePosition, cksum) : 0.0);
              for (std::size_t a = 0; a < axisCount; ++a)
              {
                const std::complex<double> phasePositionCell = dofPhaseCell[a * numDofs + p];
                const double amplitudePositionCell =
                    2.0 * realInner(phasePositionCell, fullTotal) +
                    2.0 * realInner(phasePosition, cellStructureFirst[a]) -
                    (omitInterInteractions ? 2.0 * realInner(phasePositionCell, cksum) +
                                                 2.0 * realInner(phasePosition, cellDynamicFirst[a])
                                           : 0.0);
                const double mixedDerivative = temp * (logTempFirst[a] * amplitudePosition + amplitudePositionCell);
                if (a < numberOfCellDofs)
                {
                  hessian.add(p, *layout.cellDof(a), mixedDerivative);
                  hessian.add(*layout.cellDof(a), p, mixedDerivative);
                }
                else hessian.addPositionStrain(p, 0, mixedDerivative);
              }
            }
          }

          if (chargeOnlyStrain)
          {
            // Strain-strain: prefactor curvature + rigid-site corrections.
            double strainStrain = energyThisWaveVector * (traceTheta * traceTheta - rksq / alpha_squared);
            strainStrain += strainStrainSites;
            // (the pair term among the live sites, as in the position block above: it is the |C|^2 channel, which
            // cancels against the one subtracted when intermolecular interactions are left out)
            if (!omitInterInteractions) strainStrain += 2.0 * temp * std::norm(rigidPhaseSum);
            hessian.addStrainStrain(0, 0, strainStrain);

            // Position-strain: -traceTheta * gradient - pair coupling to rigid phases + site terms.
            for (std::size_t a = 0; a < numDofs; ++a)
            {
              const std::complex<double> va = dofPhase[a];
              const double gradientProjection = 2.0 * temp * (va.real() * total.imag() - va.imag() * total.real());
              const double rigidPairCoupling =
                  omitInterInteractions
                      ? 0.0
                      : 2.0 * temp * (va.real() * rigidPhaseSum.real() + va.imag() * rigidPhaseSum.imag());
              const double value = -traceTheta * gradientProjection - rigidPairCoupling + positionStrainScratch[a];
              if (value != 0.0)
              {
                hessian.addPositionStrain(a, 0, value);
              }
            }
          }

          ++nvec;
        }
      }
    }
  }

  if (gram)
    gram.finish([&](std::size_t i, std::size_t j, std::complex<double> value)
                {
                  hessian.add(i, j, value.real());
                  if (i != j) hessian.add(j, i, value.real());
                });

  if (!omitInterInteractions)
  {
    // Subtract self-energy (independent of all degrees of freedom since alpha is fixed).
    const double prefactor_self = Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi);
    for (std::size_t i = 0; i != numberOfAtoms; ++i)
    {
      const double scaledCharge = atoms[i].scalingCoulomb * atoms[i].charge;
      energySum.ewald_self -= prefactor_self * scaledCharge * scaledCharge;
    }

    // Subtract exclusion-energy U = -C q_i q_j erf(alpha r)/r within each molecule. For rigid
    // molecules -- and for pairs inside the same rigid group of a semi-flexible molecule -- the
    // internal distance is constant, so only the energy contributes. Pairs crossing a rigid-group
    // boundary couple to the mixed rigid-body / Cartesian degrees of freedom.
    for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
    {
      const Molecule& molecule = moleculeData[moleculeIndex];
      if (molecule.numberOfAtoms < 2)
      {
        continue;
      }
      const bool wholeRigid = layout.molecules()[moleculeIndex].rigid;
      std::span<const Atom> span = atoms.subspan(frameworkOffset + molecule.atomIndex, molecule.numberOfAtoms);
      // (as in 'addGradient' above: no gradients where no span for them was given)
      const bool withGradients = moleculeDynamics.size() == moleculeAtoms.size();
      std::span<AtomDynamics> dynamicsSpan = withGradients
                                                 ? moleculeDynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms)
                                                 : std::span<AtomDynamics>{};

      // the excluded pairs of the molecule (IntraMolecularExclusions); the other intramolecular pairs are regular
      // pairs evaluated by the intramolecular pair terms of the component
      for (const std::array<std::uint32_t, 2>& excludedPair :
           components[molecule.componentId].intraMolecularPotentials.exclusions.pairs)
      {
        const std::size_t i = excludedPair[0];
        const std::size_t j = excludedPair[1];
        {
          // the separation of the two atoms in the molecule, not the minimum image (see
          // 'addChargeExclusionPairEnergy')
          const double3 dr = span[i].position - span[j].position;
          const double rr = double3::dot(dr, dr);
          const double r = std::sqrt(rr);

          const double scalingTotal = span[i].scalingCoulomb * span[j].scalingCoulomb;
          const double chargeProduct =
              Units::CoulombicConversionFactor * scalingTotal * span[i].charge * span[j].charge;
          const Potentials::EwaldExclusionFactors exclusion =
              Potentials::ewaldExclusionFactors(alpha, scalingTotal, r);

          energySum.ewald_exclusion -= chargeProduct * exclusion.potential;

          if (wholeRigid)
          {
            continue;
          }
          const EwaldSite& siteI = sites[frameworkOffset + molecule.atomIndex + i];
          const EwaldSite& siteJ = sites[frameworkOffset + molecule.atomIndex + j];
          if (siteI.rigid && siteJ.rigid && siteI.positionBase == siteJ.positionBase)
          {
            // Same rigid group: fixed separation, energy only.
            continue;
          }

          // U(r) = -chargeProduct erf(alpha s)/s with s = r + Q (offset form);
          // RASPA convention f1 = U'/r, f2 = (U'' - U'/r)/r^2.
          const double f1 = -chargeProduct * exclusion.firstDerivativeFactor;
          const double f2 = -chargeProduct * exclusion.secondDerivativeFactor;

          const double3 gradientA = f1 * dr;
          if (withGradients)
          {
            dynamicsSpan[i].gradient += gradientA;
            dynamicsSpan[j].gradient -= gradientA;
          }

          // Molecular strain convention: rigid-body atoms follow their body's center of mass, so
          // the virial arm is dr - offsetI + offsetJ with offset = pos - body CoM.
          const double3 comI = siteI.rigid ? rigidCache.bodyCenterOfMass(moleculeIndex, i) : span[i].position;
          const double3 comJ = siteJ.rigid ? rigidCache.bodyCenterOfMass(moleculeIndex, j) : span[j].position;
          const double3 arm = dr - (span[i].position - comI) + (span[j].position - comJ);

          double3x3 strain{};
          strain.ax = arm.x * gradientA.x;
          strain.bx = arm.y * gradientA.x;
          strain.cx = arm.z * gradientA.x;
          strain.ay = arm.x * gradientA.y;
          strain.by = arm.y * gradientA.y;
          strain.cy = arm.z * gradientA.y;
          strain.az = arm.x * gradientA.z;
          strain.bz = arm.y * gradientA.z;
          strain.cz = arm.z * gradientA.z;
          hessian.strainGradient() += strain;

          if (siteI.rigid || siteJ.rigid)
          {
            Minimization::scatterInteractionHessian(hessian, layout, rigidCache, moleculeIndex, i, siteI.rigid,
                                                    span[i].position, comI, moleculeIndex, j, siteJ.rigid,
                                                    span[j].position, comJ, f1, f2, dr);
          }
          else
          {
            Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, i, moleculeIndex, j, f1, f2,
                                                        dr);
          }
          if (numberOfCellDofs != 0)
          {
            if (siteI.rigid || siteJ.rigid)
            {
              addExclusionPairCellDerivatives(hessian, layout, cellLayout, siteI, siteJ, f1, f2, dr, arm);
            }
            else
            {
              addFlexiblePairCellDerivatives(layout.flexibleAtomDofBase(moleculeIndex, i),
                                             layout.flexibleAtomDofBase(moleculeIndex, j), f1, f2, dr);
            }
          }
          if (computeStrain)
          {
            Minimization::scatterSitePositionStrainIsotropic(hessian, layout, rigidCache, moleculeIndex, i, siteI.rigid,
                                                             1.0, f1, f2, dr, arm);
            Minimization::scatterSitePositionStrainIsotropic(hessian, layout, rigidCache, moleculeIndex, j, siteJ.rigid,
                                                             -1.0, f1, f2, dr, arm);
            Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, span[i].position, comI,
                                                             span[j].position, comJ, siteI.rigid, siteJ.rigid);
          }
        }
      }
    }

    if (flexibleFramework || mixed)
    {
      // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
      // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
      const double rangeSquared = simulationBox.minimumImageRangeSquared();
      for (const auto& pair : Interactions::frameworkChargePairs(*framework))
      {
        const std::size_t i = pair[0];
        const std::size_t j = pair[1];
        double3 dr =
            simulationBox.shortestImage(frameworkAtoms[i].position - frameworkAtoms[j].position, rangeSquared);
        const double rr = double3::dot(dr, dr);
        const double r = std::sqrt(rr);
        const double chargeProduct = Units::CoulombicConversionFactor * frameworkAtoms[i].scalingCoulomb *
                                     frameworkAtoms[j].scalingCoulomb * frameworkAtoms[i].charge *
                                     frameworkAtoms[j].charge;
        // erf(alpha r)/r and its derivative factors from the kernel that takes the series at small r (the closed
        // forms are 0/0 for two sites on top of each other)
        const Potentials::EwaldExclusionFactors exclusion = Potentials::ewaldExclusionFactors(alpha, 1.0, r);
        energySum.ewald_exclusion -= chargeProduct * exclusion.potential;
        const double f1 = -chargeProduct * exclusion.firstDerivativeFactor;
        const double f2 = -chargeProduct * exclusion.secondDerivativeFactor;
        const double3 gradientI = f1 * dr;
        if (frameworkDynamics.size() == frameworkAtoms.size())
        {
          // a lab-fixed atom carries no gradient, as in the gradient routines
          if (!framework->isFixedAtom(i)) frameworkDynamics[i].gradient += gradientI;
          if (!framework->isFixedAtom(j)) frameworkDynamics[j].gradient -= gradientI;
        }
        if (mixed)
        {
          const EwaldSite siteI = makeFrameworkExclusionSite(layout, rigidCache, frameworkAtoms, i);
          const EwaldSite siteJ = makeFrameworkExclusionSite(layout, rigidCache, frameworkAtoms, j);
          // The same rigid group: fixed separation under the molecular strain as well, energy only.
          if (siteI.rigid && siteJ.rigid && siteI.positionBase == siteJ.positionBase) continue;
          const double3 arm = dr - siteI.internalOffset + siteJ.internalOffset;
          hessian.strainGradient() += radialPairStrain(arm, gradientI);
          Minimization::scatterRadialHessianSites(hessian,
                                                  {Minimization::makeFrameworkHessianSite(layout, rigidCache, i),
                                                   Minimization::makeFrameworkHessianSite(layout, rigidCache, j)},
                                                  {gradientI, -gradientI}, f1, f2, dr,
                                                  {.cell = &cellLayout, .arm = {arm, double3{}}, .full = true});
          continue;
        }
        hessian.strainGradient() += radialPairStrain(dr, gradientI);
        Minimization::scatterAtomicPositionPositionByDof(hessian, *layout.frameworkAtomDof(i, MinimizationDofAxis::X),
                                                         *layout.frameworkAtomDof(j, MinimizationDofAxis::X), f1, f2,
                                                         dr);
        if (numberOfCellDofs != 0)
        {
          addFlexiblePairCellDerivatives(*layout.frameworkAtomDof(i, MinimizationDofAxis::X),
                                         *layout.frameworkAtomDof(j, MinimizationDofAxis::X), f1, f2, dr);
        }
        if (computeStrain)
        {
          // flexible framework atoms scale with the cell: the pair couples as a flexible pair
          const double3 positionStrain = (f2 * rr) * dr + 2.0 * f1 * dr;
          const std::size_t baseI = *layout.frameworkAtomDof(i, MinimizationDofAxis::X);
          const std::size_t baseJ = *layout.frameworkAtomDof(j, MinimizationDofAxis::X);
          for (std::size_t axis = 0; axis < 3; ++axis)
          {
            hessian.addPositionStrain(baseI + axis, 0, (&positionStrain.x)[axis]);
            hessian.addPositionStrain(baseJ + axis, 0, -(&positionStrain.x)[axis]);
          }
          Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, dr, dr, double3{}, double3{}, false,
                                                           false);
        }
      }
    }
  }

  // Net-charge correction (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)). It is independent
  // of positions, so H_pp and H_pEpsilon vanish. Its cell dependence enters entirely through
  // uIon and contributes to the strain gradient and isotropic exp(epsilon) curvature.
  {
    double netChargeAdsorbates = 0.0;
    for (std::size_t i = 0; i != numberOfAtoms; ++i)
    {
      netChargeAdsorbates += atoms[i].scalingCoulomb * atoms[i].charge;
    }
    const double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
    double netChargeFactor = 0.0;
    // Only the lab-fixed charges (whole framework when rigid, Fixed prefix when mixed) sit outside
    // the live sum and enter through the net-charge cross term.
    double rigidFrameworkCharge = 0.0;
    if (!flexibleFramework)
    {
      if (mixed)
      {
        for (std::size_t i = 0; i < fixedFrameworkAtomCount; ++i)
        {
          rigidFrameworkCharge += frameworkAtoms[i].scalingCoulomb * frameworkAtoms[i].charge;
        }
      }
      else
      {
        rigidFrameworkCharge = netChargeFramework;
      }
    }
    if (omitInterInteractions)
    {
      netChargeFactor = 2.0 * rigidFrameworkCharge * netChargeAdsorbates;
    }
    else
    {
      netChargeFactor = (2.0 * rigidFrameworkCharge + netChargeAdsorbates) * netChargeAdsorbates;
    }
    energySum.ewald_fourier += uIon * netChargeFactor;
    hessian.strainGradient() += netChargeFactor * singleIonStrainGradient;
    for (std::size_t a = 0; a < numberOfCellDofs; ++a)
    {
      for (std::size_t b = 0; b < numberOfCellDofs; ++b)
      {
        hessian.add(*layout.cellDof(a), *layout.cellDof(b),
                    netChargeFactor * singleIonCellCell[a * numberOfCellDofs + b]);
      }
    }
    if (computeStrain)
    {
      hessian.addStrainStrain(0, 0, netChargeFactor * singleIonStrainStrain);
    }
  }

  return energySum;
}
