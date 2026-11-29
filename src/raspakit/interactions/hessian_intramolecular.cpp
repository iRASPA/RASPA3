module;

module interactions_hessian_intramolecular;

import std;

import double3;
import double3x3;
import int3;
import units;
import forcefield;
import framework;
import simulationbox;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import urey_bradley_potential;
import van_der_waals_potential;
import coulomb_potential;
import torsion_potential;
import component;
import bend_potential_gradient_hessian_strain;
import torsion_potential_gradient_hessian_strain;
import distance_potential_gradient_hessian_strain;
import minimization_hessian_scatter;
import minimization_rigid_kinematics;
import minimization_cell_layout;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;
import potential_intra_pair;

namespace
{
// UreyBradleyType enumerators are the BondType enumerators shifted by one (no 'None' entry).
BondType bondTypeFromUreyBradley(UreyBradleyType type)
{
  return static_cast<BondType>(static_cast<std::size_t>(type) + 1);
}

// Under the molecular (rigid-body) strain convention, atoms inside a rigid group move with the
// group's center of mass: their internal offset (position - group CoM) does not scale with the
// cell. The intramolecular kernels accumulate the atomic virial (arm = atom position), so for
// semi-flexible molecules the non-scaling offset contribution g_i (x) (pos_i - com_i) of every
// rigid-group atom of the term has to be removed from the strain gradient.
template <std::size_t N>
void removeRigidOffsetStrainGradient(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                     const Minimization::RigidDerivativeCache& rigidCache, std::size_t moleculeIndex,
                                     std::span<const Atom> moleculeAtoms, const std::array<std::size_t, N>& atomIds,
                                     const std::array<double3, N>& gradients)
{
  for (std::size_t i = 0; i < N; ++i)
  {
    const std::size_t localAtom = atomIds[i];
    if (!layout.atomRigidComDof(moleculeIndex, localAtom).has_value())
    {
      continue;
    }
    const double3 offset = moleculeAtoms[localAtom].position - rigidCache.bodyCenterOfMass(moleculeIndex, localAtom);
    const double3& gradient = gradients[i];
    hessian.strainGradient().ax -= offset.x * gradient.x;
    hessian.strainGradient().bx -= offset.y * gradient.x;
    hessian.strainGradient().cx -= offset.z * gradient.x;
    hessian.strainGradient().ay -= offset.x * gradient.y;
    hessian.strainGradient().by -= offset.y * gradient.y;
    hessian.strainGradient().cy -= offset.z * gradient.y;
    hessian.strainGradient().az -= offset.x * gradient.z;
    hessian.strainGradient().bz -= offset.y * gradient.z;
    hessian.strainGradient().cz -= offset.z * gradient.z;
  }
}

// The same for a framework term: rigid-group atoms of a mixed framework follow the center of mass of their group.
template <std::size_t N>
void removeFrameworkRigidOffsetStrainGradient(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                              const Minimization::RigidDerivativeCache& rigidCache,
                                              std::span<const Atom> frameworkAtoms,
                                              const std::array<std::size_t, N>& atomIds,
                                              const std::array<double3, N>& gradients)
{
  for (std::size_t i = 0; i < N; ++i)
  {
    const std::size_t atom = atomIds[i];
    if (!layout.frameworkAtomRigidComDof(atom).has_value()) continue;
    const double3 offset = frameworkAtoms[atom].position - rigidCache.frameworkBodyCenterOfMass(atom);
    const double3& gradient = gradients[i];
    hessian.strainGradient().ax -= offset.x * gradient.x;
    hessian.strainGradient().bx -= offset.y * gradient.x;
    hessian.strainGradient().cx -= offset.z * gradient.x;
    hessian.strainGradient().ay -= offset.x * gradient.y;
    hessian.strainGradient().by -= offset.y * gradient.y;
    hessian.strainGradient().cy -= offset.z * gradient.y;
    hessian.strainGradient().az -= offset.x * gradient.z;
    hessian.strainGradient().bz -= offset.y * gradient.z;
    hessian.strainGradient().cz -= offset.z * gradient.z;
  }
}

// The single isotropic strain (numStrain 1) of a term of a semi-flexible molecule. Under exp(epsilon) scaling an atom
// of a rigid group follows the group's center of mass and keeps its internal offset, so the strain direction of term
// site i is c_i = x_i - offset_i (c_i = x_i for a flexible atom, x_i the site position the term was evaluated at,
// periodic image included). With the term's Cartesian Hessian H and gradients g:
//
//   d2U/dEpsilon2         = sum_ij c_i.H_ij c_j + sum_i g_i.c_i
//   d2U/d(x_i, com) dEps  = sum_j H_ij c_j + g_i
//   d2U/d(omega) dEps     = dVec.(sum_j H_ij c_j)
template <std::size_t N>
void addSemiFlexibleIsotropicStrain(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                    const Minimization::RigidDerivativeCache& rigidCache, std::size_t moleculeIndex,
                                    std::span<const Atom> moleculeAtoms, const std::array<std::size_t, N>& atomIds,
                                    const std::array<double3, N>& positions, const std::array<double3, N>& gradients,
                                    const GeneralizedHessian& localHessian)
{
  if (hessian.numStrain() != 1) return;

  std::array<double3, N> directions = positions;
  for (std::size_t i = 0; i < N; ++i)
  {
    if (layout.atomRigidComDof(moleculeIndex, atomIds[i]).has_value())
    {
      directions[i] -= moleculeAtoms[atomIds[i]].position - rigidCache.bodyCenterOfMass(moleculeIndex, atomIds[i]);
    }
  }

  constexpr std::array<MinimizationDofAxis, 3> axes = {MinimizationDofAxis::X, MinimizationDofAxis::Y,
                                                       MinimizationDofAxis::Z};
  double strainStrain = 0.0;
  for (std::size_t i = 0; i < N; ++i)
  {
    double3 hessianTimesDirections{};
    for (std::size_t j = 0; j < N; ++j)
    {
      for (std::size_t a = 0; a < 3; ++a)
      {
        for (std::size_t b = 0; b < 3; ++b)
        {
          (&hessianTimesDirections.x)[a] += localHessian(3 * i + a, 3 * j + b) * (&directions[j].x)[b];
        }
      }
    }
    strainStrain += double3::dot(directions[i], hessianTimesDirections) + double3::dot(gradients[i], directions[i]);

    const double3 translational = hessianTimesDirections + gradients[i];
    if (const auto comBase = layout.atomRigidComDof(moleculeIndex, atomIds[i]))
    {
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        hessian.addPositionStrain(*comBase + axis, 0, (&translational.x)[axis]);
      }
      if (const auto orientationBase = layout.atomRigidOrientationDof(moleculeIndex, atomIds[i]))
      {
        const Minimization::RigidAtomDerivatives& derivatives = rigidCache.atom(moleculeIndex, atomIds[i]);
        const std::array<double3, 3> dVec = {derivatives.dVecX, derivatives.dVecY, derivatives.dVecZ};
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
          hessian.addPositionStrain(*orientationBase + axis, 0, double3::dot(dVec[axis], hessianTimesDirections));
        }
      }
      continue;
    }
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      if (const auto dof = layout.flexibleAtomDof(moleculeIndex, atomIds[i], axes[axis]))
      {
        hessian.addPositionStrain(*dof, 0, (&translational.x)[axis]);
      }
    }
  }
  hessian.addStrainStrain(0, 0, strainStrain);
}

// The radial form of the above for a pair with separation dr = x_A - x_B.
void addSemiFlexibleIsotropicPairStrain(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                        const Minimization::RigidDerivativeCache& rigidCache, std::size_t moleculeIndex,
                                        std::span<const Atom> moleculeAtoms, std::size_t A, std::size_t B, double f1,
                                        double f2, const double3& dr)
{
  if (hessian.numStrain() != 1) return;
  GeneralizedHessian localHessian(6, 0);
  Minimization::scatterAtomicPositionPositionByDof(localHessian, 0, 3, f1, f2, dr);
  const double3 positionA = moleculeAtoms[A].position;
  addSemiFlexibleIsotropicStrain<2>(hessian, layout, rigidCache, moleculeIndex, moleculeAtoms, {A, B},
                                    {positionA, positionA - dr}, {f1 * dr, -f1 * dr}, localHessian);
}

template <std::size_t N>
bool hasPeriodicShift(const std::array<int3, N>& shifts)
{
  return std::ranges::any_of(shifts, [](const int3& shift) { return shift.x != 0 || shift.y != 0 || shift.z != 0; });
}

template <std::size_t N>
void addPeriodicTermCellCorrection(GeneralizedHessian& hessian, const MinimizationDofLayout& layout,
                                   const CellMinimizationLayout& cellLayout, const std::array<std::size_t, N>& dofBases,
                                   const std::array<double3, N>& positions,
                                   const std::array<double3, N>& shiftedPositions,
                                   const std::array<double3, N>& gradients, const GeneralizedHessian& localHessian)
{
  if (cellLayout.empty()) return;
  std::array<double3, N> shift{};
  bool hasPeriodicShift = false;
  for (std::size_t i = 0; i < N; ++i)
  {
    shift[i] = shiftedPositions[i] - positions[i];
    hasPeriodicShift = hasPeriodicShift || double3::dot(shift[i], shift[i]) > 0.0;
  }
  if (!hasPeriodicShift) return;

  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    const std::size_t cellA = *layout.cellDof(a);
    std::array<double3, N> rawDirection{};
    std::array<double3, N> exactDirection{};
    std::array<double3, N> correctionDirection{};
    for (std::size_t i = 0; i < N; ++i)
    {
      rawDirection[i] = cellLayout.bases[a] * positions[i];
      exactDirection[i] = cellLayout.bases[a] * shiftedPositions[i];
      correctionDirection[i] = exactDirection[i] - rawDirection[i];
    }

    for (std::size_t i = 0; i < N; ++i)
    {
      const std::size_t globalBase = dofBases[i];
      for (std::size_t axisI = 0; axisI < 3; ++axisI)
      {
        double value = 0.0;
        const std::size_t localI = 3 * i + axisI;
        for (std::size_t j = 0; j < N; ++j)
        {
          for (std::size_t axisJ = 0; axisJ < 3; ++axisJ)
          {
            value += localHessian(localI, 3 * j + axisJ) * (&correctionDirection[j].x)[axisJ];
          }
        }
        hessian.add(globalBase + axisI, cellA, value);
        hessian.add(cellA, globalBase + axisI, value);
      }
    }

    for (std::size_t b = 0; b < cellLayout.size(); ++b)
    {
      double value = 0.0;
      for (std::size_t i = 0; i < N; ++i)
      {
        const double3 rawI = rawDirection[i];
        const double3 exactI = exactDirection[i];
        value += double3::dot(gradients[i], cellStrainSecondDerivative(cellLayout, a, b) * shift[i]);
        for (std::size_t j = 0; j < N; ++j)
        {
          const double3 rawJ = cellLayout.bases[b] * positions[j];
          const double3 exactJ = cellLayout.bases[b] * shiftedPositions[j];
          for (std::size_t axisI = 0; axisI < 3; ++axisI)
          {
            for (std::size_t axisJ = 0; axisJ < 3; ++axisJ)
            {
              value += ((&exactI.x)[axisI] * (&exactJ.x)[axisJ] - (&rawI.x)[axisI] * (&rawJ.x)[axisJ]) *
                       localHessian(3 * i + axisI, 3 * j + axisJ);
            }
          }
        }
      }
      hessian.add(cellA, *layout.cellDof(b), value);
    }
  }
}

// Whether a minimum-image separation differs from the stored one by a lattice vector. The difference is either a
// lattice vector or the round-off of the triclinic wrap (cell * (inverseCell * dr) returns dr only to a few ULP when
// no image is taken), so it is decided in lattice coordinates rather than by comparing to zero: an exact comparison
// reported every pair in a cell whose lengths are not powers of two as an image pair.
bool isPeriodicImageShift(const SimulationBox& simulationBox, const double3& difference)
{
  const double3 s = simulationBox.inverseCell * difference;
  return std::abs(s.x) > 0.5 || std::abs(s.y) > 0.5 || std::abs(s.z) > 0.5;
}
}  // namespace

RunningEnergy Interactions::computeFrameworkIntraMolecularHessian(
    const ForceField& forceField, const Framework& framework, const SimulationBox& simulationBox,
    std::span<const Atom> atoms, const MinimizationDofLayout& layout, GeneralizedHessian& hessian,
    std::span<AtomDynamics> dynamics, const CellMinimizationLayout& cellLayout)
{
  RunningEnergy energies{};
  if (framework.rigid) return energies;

  // Mixed frameworks (Fixed / Rigid / Flexible groups) scatter every term through generalized
  // HessianSites: fixed atoms carry no DOFs and drop out, rigid-group atoms project onto the
  // group's center-of-mass and orientation DOFs (terms entirely inside one rigid or fixed group
  // contribute energy but cancel exactly in the derivatives).
  const bool mixed = framework.isMixed();
  const Minimization::RigidDerivativeCache rigidCache =
      mixed ? Minimization::RigidDerivativeCache::build({}, {}, {}, &framework, atoms)
            : Minimization::RigidDerivativeCache{};
  const auto frameworkSite = [&](std::size_t atom)
  { return Minimization::makeFrameworkHessianSite(layout, rigidCache, atom); };

  const auto shiftedPosition = [&](std::size_t atom, const int3& shift)
  {
    return atoms[atom].position + simulationBox.cell * double3(static_cast<double>(shift.x),
                                                               static_cast<double>(shift.y),
                                                               static_cast<double>(shift.z));
  };
  const auto dofBase = [&](std::size_t atom) { return *layout.frameworkAtomDof(atom, MinimizationDofAxis::X); };
  // a lab-fixed atom carries no gradient, as in the gradient routine (computeFrameworkIntraMolecularGradient): the
  // gradients written here on fixed atoms disagreed with it
  const auto addMobileGradient = [&](std::size_t atom, const double3& gradient)
  {
    if (!framework.isFixedAtom(atom)) dynamics[atom].gradient += gradient;
  };
  // The single isotropic strain: every flexible framework atom and every periodic image scales with exp(epsilon),
  // so a radial term couples as a flexible pair (bends and torsions are scale invariant).
  const auto addRadialIsotropicStrain = [&](std::size_t A, std::size_t B, double f1, double f2, const double3& dr)
  {
    if (hessian.numStrain() != 1) return;
    const double3 positionStrain = (f2 * double3::dot(dr, dr)) * dr + 2.0 * f1 * dr;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      hessian.addPositionStrain(dofBase(A) + axis, 0, (&positionStrain.x)[axis]);
      hessian.addPositionStrain(dofBase(B) + axis, 0, -(&positionStrain.x)[axis]);
    }
    Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, dr, dr, double3{}, double3{}, false, false);
  };

  const auto accumulateRadial = [&](std::size_t A, std::size_t B, const std::array<int3, 2>& shifts, double energy,
                                    double f1, double f2, double& energyAccumulator)
  {
    const double3 positionA = shiftedPosition(A, shifts[0]);
    const double3 positionB = shiftedPosition(B, shifts[1]);
    const double3 dr = positionA - positionB;
    const double3 gradientA = f1 * dr;
    energyAccumulator += energy;
    addMobileGradient(A, gradientA);
    addMobileGradient(B, -gradientA);
    hessian.strainGradient().ax += dr.x * gradientA.x;
    hessian.strainGradient().bx += dr.y * gradientA.x;
    hessian.strainGradient().cx += dr.z * gradientA.x;
    hessian.strainGradient().ay += dr.x * gradientA.y;
    hessian.strainGradient().by += dr.y * gradientA.y;
    hessian.strainGradient().cy += dr.z * gradientA.y;
    hessian.strainGradient().az += dr.x * gradientA.z;
    hessian.strainGradient().bz += dr.y * gradientA.z;
    hessian.strainGradient().cz += dr.z * gradientA.z;
    if (mixed)
    {
      removeFrameworkRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, atoms, {A, B}, {gradientA, -gradientA});
      Minimization::scatterRadialHessianSites(hessian, {frameworkSite(A), frameworkSite(B)}, {gradientA, -gradientA},
                                              f1, f2, dr);
      return;
    }
    Minimization::scatterAtomicPositionPositionByDof(hessian, dofBase(A), dofBase(B), f1, f2, dr);
    addRadialIsotropicStrain(A, B, f1, f2, dr);
    if (!cellLayout.empty() && hasPeriodicShift(shifts))
    {
      GeneralizedHessian localHessian(6, 0);
      Minimization::scatterAtomicPositionPositionByDof(localHessian, 0, 3, f1, f2, dr);
      addPeriodicTermCellCorrection(hessian, layout, cellLayout, std::array<std::size_t, 2>{dofBase(A), dofBase(B)},
                                    std::array<double3, 2>{atoms[A].position, atoms[B].position},
                                    std::array<double3, 2>{positionA, positionB},
                                    std::array<double3, 2>{gradientA, -gradientA}, localHessian);
    }
  };

  const auto& potentials = framework.intraMolecularPotentials;
  const auto& images = framework.intraMolecularImageShifts;
  // a pair at its minimum image follows the atoms (a replicated list is evaluated as listed)
  const std::vector<std::array<int3, 2>> vanDerWaalsImages = framework.nonBondedPairImages(false, simulationBox, atoms);
  const std::vector<std::array<int3, 2>> coulombImages = framework.nonBondedPairImages(true, simulationBox, atoms);
  std::set<std::array<std::size_t, 2>> pairs12And13;
  std::set<std::array<std::size_t, 2>> pairs14;
  if (!framework.connectivityTable.table.empty())
  {
    for (const std::array<std::size_t, 2>& bond : framework.connectivityTable.findAllBonds())
    {
      pairs12And13.insert({std::min(bond[0], bond[1]), std::max(bond[0], bond[1])});
    }
    for (const std::array<std::size_t, 3>& bend : framework.connectivityTable.findAllBends())
    {
      pairs12And13.insert({std::min(bend[0], bend[2]), std::max(bend[0], bend[2])});
    }
    for (const std::array<std::size_t, 4>& torsion : framework.connectivityTable.findAllTorsions())
    {
      const std::array<std::size_t, 2> pair{std::min(torsion[0], torsion[3]), std::max(torsion[0], torsion[3])};
      if (!pairs12And13.contains(pair)) pairs14.insert(pair);
    }
  }
  for (std::size_t index = 0; index < potentials.bonds.size(); ++index)
  {
    const BondPotential& bond = potentials.bonds[index];
    const std::size_t A = bond.identifiers[0];
    const std::size_t B = bond.identifiers[1];
    const double3 positionA = shiftedPosition(A, images.bonds[index][0]);
    const double3 positionB = shiftedPosition(B, images.bonds[index][1]);
    auto [energy, gradient, strain, f1, f2] = bond.potentialEnergyGradientHessianStrain(positionA, positionB);
    energies.bond += energy;
    addMobileGradient(A, gradient[0]);
    addMobileGradient(B, gradient[1]);
    hessian.strainGradient() += strain;
    if (mixed)
    {
      removeFrameworkRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, atoms, {A, B},
                                                  {gradient[0], gradient[1]});
      Minimization::scatterRadialHessianSites(hessian, {frameworkSite(A), frameworkSite(B)},
                                              {gradient[0], gradient[1]}, f1, f2, positionA - positionB);
      continue;
    }
    Minimization::scatterAtomicPositionPositionByDof(hessian, dofBase(A), dofBase(B), f1, f2, positionA - positionB);
    addRadialIsotropicStrain(A, B, f1, f2, positionA - positionB);
    if (!cellLayout.empty() && hasPeriodicShift(images.bonds[index]))
    {
      GeneralizedHessian localHessian(6, 0);
      Minimization::scatterAtomicPositionPositionByDof(localHessian, 0, 3, f1, f2, positionA - positionB);
      addPeriodicTermCellCorrection(hessian, layout, cellLayout, std::array<std::size_t, 2>{dofBase(A), dofBase(B)},
                                    std::array<double3, 2>{atoms[A].position, atoms[B].position},
                                    std::array<double3, 2>{positionA, positionB}, gradient, localHessian);
    }
  }

  for (std::size_t index = 0; index < potentials.bends.size(); ++index)
  {
    const BendPotential& bend = potentials.bends[index];
    const auto& ids = bend.identifiers;
    const auto& shifts = images.bends[index];
    const std::array<double3, 3> shifted = {shiftedPosition(ids[0], shifts[0]), shiftedPosition(ids[1], shifts[1]),
                                            shiftedPosition(ids[2], shifts[2])};
    auto [energy, gradient, strain, geometry] = Potentials::Internal::bendPotentialEnergyGradientHessianStrain(
        bend.type, bend.parameters, shifted[0], shifted[1], shifted[2]);
    energies.bend += energy;
    for (std::size_t i = 0; i < 3; ++i) addMobileGradient(ids[i], gradient[i]);
    hessian.strainGradient() += strain;
    if (mixed)
    {
      removeFrameworkRigidOffsetStrainGradient<3>(hessian, layout, rigidCache, atoms, ids, gradient);
      Minimization::scatterBendHessianSites(hessian, {frameworkSite(ids[0]), frameworkSite(ids[1]),
                                                      frameworkSite(ids[2])},
                                            gradient, geometry);
      continue;
    }
    Minimization::scatterBendHessianByDof(hessian, {dofBase(ids[0]), dofBase(ids[1]), dofBase(ids[2])}, geometry);
    if (!cellLayout.empty() && hasPeriodicShift(shifts))
    {
      GeneralizedHessian localHessian(9, 0);
      Minimization::scatterBendHessianByDof(localHessian, {0, 3, 6}, geometry);
      addPeriodicTermCellCorrection(
          hessian, layout, cellLayout, std::array<std::size_t, 3>{dofBase(ids[0]), dofBase(ids[1]), dofBase(ids[2])},
          std::array<double3, 3>{atoms[ids[0]].position, atoms[ids[1]].position, atoms[ids[2]].position}, shifted,
          gradient, localHessian);
    }
  }

  const auto accumulateTorsions = [&](const std::vector<TorsionPotential>& torsions,
                                      const std::vector<std::array<int3, 4>>& termImages,
                                      double RunningEnergy::* energyMember)
  {
    for (std::size_t index = 0; index < torsions.size(); ++index)
    {
      const TorsionPotential& torsion = torsions[index];
      const auto& ids = torsion.identifiers;
      const auto& shifts = termImages[index];
      const std::array<double3, 4> shifted = {shiftedPosition(ids[0], shifts[0]), shiftedPosition(ids[1], shifts[1]),
                                              shiftedPosition(ids[2], shifts[2]), shiftedPosition(ids[3], shifts[3])};
      auto [energy, gradient, strain, geometry] = Potentials::Internal::torsionPotentialEnergyGradientHessianStrain(
          torsion.type, torsion.parameters, shifted[0], shifted[1], shifted[2], shifted[3]);
      energies.*energyMember += energy;
      for (std::size_t i = 0; i < 4; ++i) addMobileGradient(ids[i], gradient[i]);
      hessian.strainGradient() += strain;
      if (mixed)
      {
        removeFrameworkRigidOffsetStrainGradient<4>(hessian, layout, rigidCache, atoms, ids, gradient);
        Minimization::scatterTorsionHessianSites(hessian,
                                                 {frameworkSite(ids[0]), frameworkSite(ids[1]), frameworkSite(ids[2]),
                                                  frameworkSite(ids[3])},
                                                 gradient, geometry);
        continue;
      }
      Minimization::scatterTorsionHessianByDof(
          hessian, {dofBase(ids[0]), dofBase(ids[1]), dofBase(ids[2]), dofBase(ids[3])}, geometry);
      if (!cellLayout.empty() && hasPeriodicShift(shifts))
      {
        GeneralizedHessian localHessian(12, 0);
        Minimization::scatterTorsionHessianByDof(localHessian, {0, 3, 6, 9}, geometry);
        addPeriodicTermCellCorrection(
            hessian, layout, cellLayout,
            std::array<std::size_t, 4>{dofBase(ids[0]), dofBase(ids[1]), dofBase(ids[2]), dofBase(ids[3])},
            std::array<double3, 4>{atoms[ids[0]].position, atoms[ids[1]].position, atoms[ids[2]].position,
                                   atoms[ids[3]].position},
            shifted, gradient, localHessian);
      }
    }
  };
  accumulateTorsions(potentials.torsions, images.torsions, &RunningEnergy::torsion);
  accumulateTorsions(potentials.improperTorsions, images.improperTorsions, &RunningEnergy::improperTorsion);

  for (std::size_t index = 0; index < potentials.vanDerWaals.size(); ++index)
  {
    const VanDerWaalsPotential& potential = potentials.vanDerWaals[index];
    const std::size_t A = potential.identifiers[0];
    const std::size_t B = potential.identifiers[1];
    const double3 dr =
        shiftedPosition(A, vanDerWaalsImages[index][0]) - shiftedPosition(B, vanDerWaalsImages[index][1]);
    const double rr = double3::dot(dr, dr);
    // the 1-4 pair (at its bonded, minimum image; whatever its scaling) takes the 1-4 parameters of the force field,
    // and like every pair (and the 1-4 pairs of a molecule) it ends at the cutoff
    bool is14 = pairs14.contains({std::min(A, B), std::max(A, B)});
    if (is14)
    {
      const double3 minimumImage = simulationBox.applyPeriodicBoundaryConditions(dr);
      is14 = rr <= double3::dot(minimumImage, minimumImage) * (1.0 + 1.0e-10);
    }
    if (rr < forceField.cutOffFrameworkVDW * forceField.cutOffFrameworkVDW)
    {
      const Potentials::PairDerivatives<2> factors = Potentials::potentialVDW<2>(
          forceField.pair(static_cast<std::size_t>(atoms[A].type), static_cast<std::size_t>(atoms[B].type), is14), 1.0,
          1.0, rr);
      accumulateRadial(A, B, vanDerWaalsImages[index], potential.scaling * factors.energy,
                       potential.scaling * factors.firstDerivativeFactor,
                       potential.scaling * factors.secondDerivativeFactor, energies.intraVDW);
    }
  }

  if (forceField.useCharge)
  {
    for (std::size_t index = 0; index < potentials.coulombs.size(); ++index)
    {
      const CoulombPotential& potential = potentials.coulombs[index];
      const std::size_t A = potential.identifiers[0];
      const std::size_t B = potential.identifiers[1];
      const double3 dr = shiftedPosition(A, coulombImages[index][0]) - shiftedPosition(B, coulombImages[index][1]);
      const double rr = double3::dot(dr, dr);
      bool scaled14 = potential.scaling != 1.0 && pairs14.contains({std::min(A, B), std::max(A, B)});
      if (scaled14)
      {
        // the 1-4 pair at its bonded image only when that is the minimum image, as the 1-4 Van der Waals pairs
        const double3 minimumImage = simulationBox.applyPeriodicBoundaryConditions(dr);
        scaled14 = rr <= double3::dot(minimumImage, minimumImage) * (1.0 + 1.0e-10);
      }
      if (scaled14)
      {
        const Potentials::PairDerivatives<2> factors = Potentials::frameworkScaledPairCoulomb<2>(
            forceField, potential.scaling, std::sqrt(rr), potential.chargeA, potential.chargeB);
        accumulateRadial(A, B, coulombImages[index], factors.energy, factors.firstDerivativeFactor,
                         factors.secondDerivativeFactor, energies.intraCoul);
      }
      else if (rr < forceField.cutOffCoulomb * forceField.cutOffCoulomb)
      {
        const double r = std::sqrt(rr);
        const Potentials::PairDerivatives<2> factors =
            Potentials::potentialCoulomb<2>(forceField, 1.0, 1.0, r, potential.chargeA, potential.chargeB);
        accumulateRadial(A, B, coulombImages[index], potential.scaling * factors.energy,
                         potential.scaling * factors.firstDerivativeFactor,
                         potential.scaling * factors.secondDerivativeFactor, energies.intraCoul);
      }
    }
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularBondHessian(
    std::span<const Molecule> moleculeData, std::span<const Atom> atoms, std::span<const Component> components,
    const MinimizationDofLayout& layout, GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics)
{
  RunningEnergy energies{};

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    for (const BondPotential& bond : potentials.bonds)
    {
      const std::size_t A = bond.identifiers[0];
      const std::size_t B = bond.identifiers[1];
      auto [energy, gradient, strain, f1, f2] =
          bond.potentialEnergyGradientHessianStrain(atom_molecule_span[A].position, atom_molecule_span[B].position);
      energies.bond += energy;
      dynamics_molecule_span[A].gradient += gradient[0];
      dynamics_molecule_span[B].gradient += gradient[1];
      hessian.strainGradient() += strain;

      const double3 dr = atom_molecule_span[A].position - atom_molecule_span[B].position;
      if (semiFlexible)
      {
        removeRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B},
                                           {gradient[0], gradient[1]});
        Minimization::scatterRadialHessianSites(
            hessian, {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
                      Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B)},
            {gradient[0], gradient[1]}, f1, f2, dr);
        addSemiFlexibleIsotropicPairStrain(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, A, B, f1, f2,
                                           dr);
        continue;
      }
      Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2, dr);
      if (hessian.numStrain() == 1)
      {
        Minimization::scatterAtomicPositionStrainIsotropic(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2,
                                                           dr);
        Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, atom_molecule_span[A].position,
                                                         atom_molecule_span[A].position, atom_molecule_span[B].position,
                                                         atom_molecule_span[B].position, false, false);
      }
    }
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularBendHessian(
    std::span<const Molecule> moleculeData, std::span<const Atom> atoms, std::span<const Component> components,
    const MinimizationDofLayout& layout, GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics)
{
  RunningEnergy energies{};

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    for (const BendPotential& bend : potentials.bends)
    {
      const std::size_t A = bend.identifiers[0];
      const std::size_t B = bend.identifiers[1];
      const std::size_t C = bend.identifiers[2];
      auto [energy, gradient, strain, geometry] = Potentials::Internal::bendPotentialEnergyGradientHessianStrain(
          bend.type, bend.parameters, atom_molecule_span[A].position, atom_molecule_span[B].position,
          atom_molecule_span[C].position);
      energies.bend += energy;
      dynamics_molecule_span[A].gradient += gradient[0];
      dynamics_molecule_span[B].gradient += gradient[1];
      dynamics_molecule_span[C].gradient += gradient[2];
      hessian.strainGradient() += strain;
      if (semiFlexible)
      {
        removeRigidOffsetStrainGradient<3>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B, C},
                                           {gradient[0], gradient[1], gradient[2]});
        Minimization::scatterBendHessianSites(
            hessian,
            {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
             Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B),
             Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, C)},
            {gradient[0], gradient[1], gradient[2]}, geometry);
        if (hessian.numStrain() == 1)
        {
          GeneralizedHessian localHessian(9, 0);
          Minimization::scatterBendHessianByDof(localHessian, {0, 3, 6}, geometry);
          addSemiFlexibleIsotropicStrain<3>(
              hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B, C},
              {atom_molecule_span[A].position, atom_molecule_span[B].position, atom_molecule_span[C].position},
              {gradient[0], gradient[1], gradient[2]}, localHessian);
        }
        continue;
      }
      Minimization::scatterBendHessian(hessian, layout, moleculeIndex, A, B, C, geometry);
    }
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularUreyBradleyHessian(
    std::span<const Molecule> moleculeData, std::span<const Atom> atoms, std::span<const Component> components,
    const MinimizationDofLayout& layout, GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics)
{
  RunningEnergy energies{};

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    for (const UreyBradleyPotential& ureyBradley : potentials.ureyBradleys)
    {
      const std::size_t A = ureyBradley.identifiers[0];
      const std::size_t B = ureyBradley.identifiers[1];
      auto [energy, gradient, strain, f1, f2] = Potentials::Internal::distancePotentialEnergyGradientHessianStrain(
          bondTypeFromUreyBradley(ureyBradley.type), ureyBradley.parameters, atom_molecule_span[A].position,
          atom_molecule_span[B].position);
      energies.ureyBradley += energy;
      dynamics_molecule_span[A].gradient += gradient[0];
      dynamics_molecule_span[B].gradient += gradient[1];
      hessian.strainGradient() += strain;

      const double3 dr = atom_molecule_span[A].position - atom_molecule_span[B].position;
      if (semiFlexible)
      {
        removeRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B},
                                           {gradient[0], gradient[1]});
        Minimization::scatterRadialHessianSites(
            hessian, {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
                      Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B)},
            {gradient[0], gradient[1]}, f1, f2, dr);
        addSemiFlexibleIsotropicPairStrain(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, A, B, f1, f2,
                                           dr);
        continue;
      }
      Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2, dr);
      if (hessian.numStrain() == 1)
      {
        Minimization::scatterAtomicPositionStrainIsotropic(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2,
                                                           dr);
        Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, atom_molecule_span[A].position,
                                                         atom_molecule_span[A].position, atom_molecule_span[B].position,
                                                         atom_molecule_span[B].position, false, false);
      }
    }
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularVanDerWaalsHessian(
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<const Molecule> moleculeData,
    std::span<const Atom> atoms, std::span<const Component> components, const MinimizationDofLayout& layout,
    GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics, const CellMinimizationLayout& cellLayout)
{
  RunningEnergy energies{};

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    potentials.forEachVanDerWaalsPair(
        [&](std::size_t A, std::size_t B, double scaling, bool pair14)
    {
      const double3 dr = simulationBox.applyPeriodicBoundaryConditions(atom_molecule_span[A].position -
                                                                       atom_molecule_span[B].position);
      const double rr = double3::dot(dr, dr);

      const Potentials::PairDerivatives<2> pair = Potentials::intraMolecularVDW<2>(
          forceField, scaling, rr, static_cast<std::size_t>(atom_molecule_span[A].type),
          static_cast<std::size_t>(atom_molecule_span[B].type), pair14);
      if (pair.energy == 0.0 && pair.firstDerivativeFactor == 0.0 && pair.secondDerivativeFactor == 0.0) return;
      const double f1 = pair.firstDerivativeFactor;
      const double f2 = pair.secondDerivativeFactor;

      energies.intraVDW += pair.energy;
      const double3 gradientA = f1 * dr;
      dynamics_molecule_span[A].gradient += gradientA;
      dynamics_molecule_span[B].gradient -= gradientA;

      double3x3 strain{};
      strain.ax = dr.x * gradientA.x;
      strain.bx = dr.y * gradientA.x;
      strain.cx = dr.z * gradientA.x;
      strain.ay = dr.x * gradientA.y;
      strain.by = dr.y * gradientA.y;
      strain.cy = dr.z * gradientA.y;
      strain.az = dr.x * gradientA.z;
      strain.bz = dr.y * gradientA.z;
      strain.cz = dr.z * gradientA.z;
      hessian.strainGradient() += strain;

      // The pair is at the minimum image, which for a molecule reaching past half the box is another image of B
      // than the stored one: the affine cell derivatives, built from the stored positions, miss that shift.
      const double3 storedSeparation = atom_molecule_span[A].position - atom_molecule_span[B].position;
      const bool shifted = !cellLayout.empty() && isPeriodicImageShift(simulationBox, dr - storedSeparation);
      if (semiFlexible)
      {
        if (shifted)
        {
          throw std::runtime_error(
              "[Hessian]: a non-bonded pair of a semi-flexible molecule that interacts through a periodic image (the "
              "molecule reaches past half the box) is not supported with cell degrees of freedom\n");
        }
        removeRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B},
                                           {gradientA, -1.0 * gradientA});
        Minimization::scatterRadialHessianSites(
            hessian, {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
                      Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B)},
            {gradientA, -1.0 * gradientA}, f1, f2, dr);
        addSemiFlexibleIsotropicPairStrain(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, A, B, f1, f2,
                                           dr);
        return;
      }
      Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2, dr);
      if (shifted)
      {
        GeneralizedHessian localHessian(6, 0);
        Minimization::scatterAtomicPositionPositionByDof(localHessian, 0, 3, f1, f2, dr);
        addPeriodicTermCellCorrection(
            hessian, layout, cellLayout,
            std::array<std::size_t, 2>{layout.flexibleAtomDofBase(moleculeIndex, A),
                                       layout.flexibleAtomDofBase(moleculeIndex, B)},
            std::array<double3, 2>{atom_molecule_span[A].position, atom_molecule_span[B].position},
            std::array<double3, 2>{atom_molecule_span[A].position, atom_molecule_span[A].position - dr},
            std::array<double3, 2>{gradientA, -1.0 * gradientA}, localHessian);
      }
      if (hessian.numStrain() == 1)
      {
        Minimization::scatterAtomicPositionStrainIsotropic(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2,
                                                           dr);
        Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, atom_molecule_span[A].position,
                                                         atom_molecule_span[A].position, atom_molecule_span[B].position,
                                                         atom_molecule_span[B].position, false, false);
      }
    });
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularCoulombHessian(
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<const Molecule> moleculeData,
    std::span<const Atom> atoms, std::span<const Component> components, const MinimizationDofLayout& layout,
    GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics, const CellMinimizationLayout& cellLayout)
{
  RunningEnergy energies{};
  if (!forceField.useCharge) return energies;

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    potentials.forEachCoulombPair(
        [&](std::size_t A, std::size_t B, double scaling)
    {
      const double3 dr = simulationBox.applyPeriodicBoundaryConditions(atom_molecule_span[A].position -
                                                                       atom_molecule_span[B].position);
      const double r = std::sqrt(double3::dot(dr, dr));

      const Potentials::PairDerivatives<2> pair = Potentials::intraMolecularCoulomb<2>(
          forceField, scaling, atom_molecule_span[A].scalingCoulomb, atom_molecule_span[B].scalingCoulomb, r,
          atom_molecule_span[A].charge, atom_molecule_span[B].charge);
      if (pair.energy == 0.0 && pair.firstDerivativeFactor == 0.0 && pair.secondDerivativeFactor == 0.0) return;
      const double f1 = pair.firstDerivativeFactor;
      const double f2 = pair.secondDerivativeFactor;

      energies.intraCoul += pair.energy;
      const double3 gradientA = f1 * dr;
      dynamics_molecule_span[A].gradient += gradientA;
      dynamics_molecule_span[B].gradient -= gradientA;

      double3x3 strain{};
      strain.ax = dr.x * gradientA.x;
      strain.bx = dr.y * gradientA.x;
      strain.cx = dr.z * gradientA.x;
      strain.ay = dr.x * gradientA.y;
      strain.by = dr.y * gradientA.y;
      strain.cy = dr.z * gradientA.y;
      strain.az = dr.x * gradientA.z;
      strain.bz = dr.y * gradientA.z;
      strain.cz = dr.z * gradientA.z;
      hessian.strainGradient() += strain;

      // The pair is at the minimum image, which for a molecule reaching past half the box is another image of B
      // than the stored one: the affine cell derivatives, built from the stored positions, miss that shift.
      const double3 storedSeparation = atom_molecule_span[A].position - atom_molecule_span[B].position;
      const bool shifted = !cellLayout.empty() && isPeriodicImageShift(simulationBox, dr - storedSeparation);
      if (semiFlexible)
      {
        if (shifted)
        {
          throw std::runtime_error(
              "[Hessian]: a non-bonded pair of a semi-flexible molecule that interacts through a periodic image (the "
              "molecule reaches past half the box) is not supported with cell degrees of freedom\n");
        }
        removeRigidOffsetStrainGradient<2>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, {A, B},
                                           {gradientA, -1.0 * gradientA});
        Minimization::scatterRadialHessianSites(
            hessian, {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
                      Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B)},
            {gradientA, -1.0 * gradientA}, f1, f2, dr);
        addSemiFlexibleIsotropicPairStrain(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span, A, B, f1, f2,
                                           dr);
        return;
      }
      Minimization::scatterAtomicPositionPosition(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2, dr);
      if (shifted)
      {
        GeneralizedHessian localHessian(6, 0);
        Minimization::scatterAtomicPositionPositionByDof(localHessian, 0, 3, f1, f2, dr);
        addPeriodicTermCellCorrection(
            hessian, layout, cellLayout,
            std::array<std::size_t, 2>{layout.flexibleAtomDofBase(moleculeIndex, A),
                                       layout.flexibleAtomDofBase(moleculeIndex, B)},
            std::array<double3, 2>{atom_molecule_span[A].position, atom_molecule_span[B].position},
            std::array<double3, 2>{atom_molecule_span[A].position, atom_molecule_span[A].position - dr},
            std::array<double3, 2>{gradientA, -1.0 * gradientA}, localHessian);
      }
      if (hessian.numStrain() == 1)
      {
        Minimization::scatterAtomicPositionStrainIsotropic(hessian, layout, moleculeIndex, A, moleculeIndex, B, f1, f2,
                                                           dr);
        Minimization::scatterAtomicStrainStrainIsotropic(hessian, f1, f2, dr, atom_molecule_span[A].position,
                                                         atom_molecule_span[A].position, atom_molecule_span[B].position,
                                                         atom_molecule_span[B].position, false, false);
      }
    });
  }

  return energies;
}

RunningEnergy Interactions::computeIntraMolecularTorsionHessian(
    std::span<const Molecule> moleculeData, std::span<const Atom> atoms, std::span<const Component> components,
    const MinimizationDofLayout& layout, GeneralizedHessian& hessian, std::span<AtomDynamics> dynamics)
{
  RunningEnergy energies{};

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(moleculeData, components, atoms);

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    if (components[molecule.componentId].rigid)
    {
      continue;
    }
    const bool semiFlexible = components[molecule.componentId].isSemiFlexible();

    const Potentials::IntraMolecularPotentials& potentials = components[molecule.componentId].intraMolecularPotentials;
    std::span<const Atom> atom_molecule_span = {&atoms[molecule.atomIndex], molecule.numberOfAtoms};
    std::span<AtomDynamics> dynamics_molecule_span = {&dynamics[molecule.atomIndex], molecule.numberOfAtoms};

    auto accumulateTorsion = [&](const TorsionPotential& torsion, double& energyAccumulator)
    {
      const std::size_t A = torsion.identifiers[0];
      const std::size_t B = torsion.identifiers[1];
      const std::size_t C = torsion.identifiers[2];
      const std::size_t D = torsion.identifiers[3];
      auto [energy, gradient, strain, geometry] = Potentials::Internal::torsionPotentialEnergyGradientHessianStrain(
          torsion.type, torsion.parameters, atom_molecule_span[A].position, atom_molecule_span[B].position,
          atom_molecule_span[C].position, atom_molecule_span[D].position);
      energyAccumulator += energy;
      dynamics_molecule_span[A].gradient += gradient[0];
      dynamics_molecule_span[B].gradient += gradient[1];
      dynamics_molecule_span[C].gradient += gradient[2];
      dynamics_molecule_span[D].gradient += gradient[3];
      hessian.strainGradient() += strain;
      if (semiFlexible)
      {
        removeRigidOffsetStrainGradient<4>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span,
                                           {A, B, C, D}, {gradient[0], gradient[1], gradient[2], gradient[3]});
        Minimization::scatterTorsionHessianSites(
            hessian,
            {Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, A),
             Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, B),
             Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, C),
             Minimization::makeHessianSite(layout, rigidCache, moleculeIndex, D)},
            {gradient[0], gradient[1], gradient[2], gradient[3]}, geometry);
        if (hessian.numStrain() == 1)
        {
          GeneralizedHessian localHessian(12, 0);
          Minimization::scatterTorsionHessianByDof(localHessian, {0, 3, 6, 9}, geometry);
          addSemiFlexibleIsotropicStrain<4>(hessian, layout, rigidCache, moleculeIndex, atom_molecule_span,
                                            {A, B, C, D},
                                            {atom_molecule_span[A].position, atom_molecule_span[B].position,
                                             atom_molecule_span[C].position, atom_molecule_span[D].position},
                                            {gradient[0], gradient[1], gradient[2], gradient[3]}, localHessian);
        }
        return;
      }
      Minimization::scatterTorsionHessian(hessian, layout, moleculeIndex, A, B, C, D, geometry);
    };

    for (const TorsionPotential& torsion : potentials.torsions)
    {
      accumulateTorsion(torsion, energies.torsion);
    }
    for (const TorsionPotential& improperTorsion : potentials.improperTorsions)
    {
      accumulateTorsion(improperTorsion, energies.improperTorsion);
    }
  }

  return energies;
}
