module;

module phonon_force_constants;

import std;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import molecule;
import component;
import forcefield;
import framework;
import interactions_ewald;
import simulationbox;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import torsion_potential;
import van_der_waals_potential;
import coulomb_potential;
import bend_potential_gradient_hessian_strain;
import torsion_potential_gradient_hessian_strain;
import generalized_hessian;
import minimization_hessian_scatter;
import minimization_dof_layout;
import system;
import interactions_pair_kernel;
import interactions_hessian_intramolecular;
import interactions_polarization_derivatives;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_intra_pair;
import potential_pair_coulomb;
import potential_coulomb_real_space;

namespace
{
// Cartesian pair Hessian block B_{alpha,beta} = f2 dr_alpha dr_beta + f1 delta_{alpha,beta}.
std::array<double, 9> pairBlock(double f1, double f2, const double3& dr)
{
  const std::array<double, 3> d = {dr.x, dr.y, dr.z};
  std::array<double, 9> block{};
  for (std::size_t alpha = 0; alpha < 3; ++alpha)
  {
    for (std::size_t beta = 0; beta < 3; ++beta)
    {
      block[alpha * 3 + beta] = f2 * d[alpha] * d[beta] + (alpha == beta ? f1 : 0.0);
    }
  }
  return block;
}

// Integer lattice vector connecting the raw separation to the minimum-image separation.
// R_cart = (posA - posB) - dr is an exact lattice translation, so the rounding is unambiguous.
int3 latticeVectorFromImage(const SimulationBox& box, const double3& rawSeparation, const double3& dr)
{
  const double3 latticeCartesian = rawSeparation - dr;
  const double3 fractional = box.inverseCell * latticeCartesian;
  return int3(static_cast<std::int32_t>(std::llround(fractional.x)),
              static_cast<std::int32_t>(std::llround(fractional.y)),
              static_cast<std::int32_t>(std::llround(fractional.z)));
}

// Distribute a local dense Cartesian Hessian (built with atom bases {0, 3, 6, ...}) into the
// image-resolved force constants. By lattice translational invariance a term whose atom i sits in
// image cell shifts[i] couples atoms i and j through Phi_{ids[i], ids[j]}(shifts[j] - shifts[i]).
// Summing over all terms/images reproduces the folded (Gamma-point) framework Hessian.
void distributeLocalHessian(ForceConstants& forceConstants, std::span<const std::size_t> ids,
                            std::span<const int3> shifts, const GeneralizedHessian& local)
{
  const std::size_t n = ids.size();
  for (std::size_t i = 0; i < n; ++i)
  {
    for (std::size_t j = 0; j < n; ++j)
    {
      std::array<double, 9> block{};
      for (std::size_t alpha = 0; alpha < 3; ++alpha)
      {
        for (std::size_t beta = 0; beta < 3; ++beta)
        {
          block[alpha * 3 + beta] = local(3 * i + alpha, 3 * j + beta);
        }
      }
      forceConstants.addBlock(ids[i], ids[j], shifts[j] - shifts[i], block);
    }
  }
}

// Framework-framework intramolecular force constants (bonds, bends, torsions, improper torsions and
// the scaled/nonbonded intra van der Waals and Coulomb pairs) for a flexible framework, resolved by
// periodic image. Mirrors Interactions::computeFrameworkIntraMolecularHessian exactly, but records
// each term's local Cartesian block against the lattice vector between its atoms instead of folding.
void addFrameworkIntramolecular(const System& system, ForceConstants& forceConstants)
{
  const Framework& framework = *system.framework;
  if (framework.rigid) return;

  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> atoms = system.spanOfFrameworkAtoms();

  const auto shiftedPosition = [&](std::size_t atom, const int3& shift)
  {
    return atoms[atom].position + box.cell * double3(static_cast<double>(shift.x), static_cast<double>(shift.y),
                                                     static_cast<double>(shift.z));
  };

  const auto& potentials = framework.intraMolecularPotentials;
  const auto& images = framework.intraMolecularImageShifts;
  // a pair at its minimum image follows the atoms (a replicated list is evaluated as listed)
  const std::vector<std::array<int3, 2>> vanDerWaalsImages = framework.nonBondedPairImages(false, box, atoms);
  const std::vector<std::array<int3, 2>> coulombImages = framework.nonBondedPairImages(true, box, atoms);

  // 1-2/1-3 exclusions and 1-4 scaled pairs, reconstructed from the connectivity table exactly as in
  // the analytic framework-intra Hessian.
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

  const auto distributeRadial = [&](std::size_t A, std::size_t B, const std::array<int3, 2>& shifts, double f1,
                                    double f2, const double3& dr)
  {
    GeneralizedHessian local(6, 0);
    Minimization::scatterAtomicPositionPositionByDof(local, 0, 3, f1, f2, dr);
    const std::array<std::size_t, 2> ids{A, B};
    distributeLocalHessian(forceConstants, ids, shifts, local);
  };

  for (std::size_t index = 0; index < potentials.bonds.size(); ++index)
  {
    const BondPotential& bond = potentials.bonds[index];
    const std::size_t A = bond.identifiers[0];
    const std::size_t B = bond.identifiers[1];
    const double3 positionA = shiftedPosition(A, images.bonds[index][0]);
    const double3 positionB = shiftedPosition(B, images.bonds[index][1]);
    auto [energy, gradient, strain, f1, f2] = bond.potentialEnergyGradientHessianStrain(positionA, positionB);
    distributeRadial(A, B, images.bonds[index], f1, f2, positionA - positionB);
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
    GeneralizedHessian local(9, 0);
    Minimization::scatterBendHessianByDof(local, {0, 3, 6}, geometry);
    distributeLocalHessian(forceConstants, ids, shifts, local);
  }

  const auto distributeTorsions = [&](const std::vector<TorsionPotential>& torsions,
                                      const std::vector<std::array<int3, 4>>& termImages)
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
      GeneralizedHessian local(12, 0);
      Minimization::scatterTorsionHessianByDof(local, {0, 3, 6, 9}, geometry);
      distributeLocalHessian(forceConstants, ids, shifts, local);
    }
  };
  distributeTorsions(potentials.torsions, images.torsions);
  distributeTorsions(potentials.improperTorsions, images.improperTorsions);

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
      const double3 minimumImage = box.applyPeriodicBoundaryConditions(dr);
      is14 = rr <= double3::dot(minimumImage, minimumImage) * (1.0 + 1.0e-10);
    }
    if (rr < forceField.cutOffFrameworkVDW * forceField.cutOffFrameworkVDW)
    {
      const Potentials::PairDerivatives<2> factors = Potentials::potentialVDW<2>(
          forceField.pair(static_cast<std::size_t>(atoms[A].type), static_cast<std::size_t>(atoms[B].type), is14), 1.0,
          1.0, rr);
      distributeRadial(A, B, vanDerWaalsImages[index], potential.scaling * factors.firstDerivativeFactor,
                       potential.scaling * factors.secondDerivativeFactor, dr);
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
      // The scaled 1-4 pair as the energy, the gradient and the Gamma-point Hessian have it
      // (computeFrameworkIntraMolecularHessian): at its bonded image only when that is the minimum image, and
      // through 'frameworkScaledPairCoulomb' (the charge method inside the cutoff, the compensation of the unscaled
      // reciprocal-space weight beyond it). The bare, untruncated s q_A q_B / r that stood here made the force
      // constants folded to Gamma disagree with the Hessian the structure was minimized with.
      bool scaled14 = potential.scaling != 1.0 && pairs14.contains({std::min(A, B), std::max(A, B)});
      if (scaled14)
      {
        const double3 minimumImage = box.applyPeriodicBoundaryConditions(dr);
        scaled14 = rr <= double3::dot(minimumImage, minimumImage) * (1.0 + 1.0e-10);
      }
      if (scaled14)
      {
        const Potentials::PairDerivatives<2> factors = Potentials::frameworkScaledPairCoulomb<2>(
            forceField, potential.scaling, std::sqrt(rr), potential.chargeA, potential.chargeB);
        distributeRadial(A, B, coulombImages[index], factors.firstDerivativeFactor, factors.secondDerivativeFactor, dr);
      }
      else if (rr < forceField.cutOffCoulomb * forceField.cutOffCoulomb)
      {
        const double r = std::sqrt(rr);
        const Potentials::PairDerivatives<2> factors =
            Potentials::potentialCoulomb<2>(forceField, 1.0, 1.0, r, potential.chargeA, potential.chargeB);
        distributeRadial(A, B, coulombImages[index], potential.scaling * factors.firstDerivativeFactor,
                         potential.scaling * factors.secondDerivativeFactor, dr);
      }
    }
  }
}

// Molecule intramolecular terms (bonds, bends, urey-bradley, torsions, cross terms and the non-excluded
// intra van der Waals / Coulomb pairs). These are evaluated from the atom positions of the (whole) molecule,
// so every contribution lands in the home image Phi(0). Assembled by reusing the analytic
// intramolecular Hessian routines with a full-system DOF layout, whose position-position block indexes
// atoms exactly as the force-constant sites (flexible framework atoms first, then molecule atoms).
void addMoleculeIntramolecular(const System& system, ForceConstants& forceConstants,
                               std::size_t numberOfFlexibleFrameworkAtoms)
{
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  if (moleculeAtoms.empty()) return;

  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, numberOfFlexibleFrameworkAtoms);
  const std::size_t dimension = layout.numDofs();
  if (dimension != 3 * forceConstants.numberOfAtoms())
  {
    throw std::runtime_error("computeRealSpaceForceConstants: molecule intramolecular DOF layout mismatch");
  }

  GeneralizedHessian local(dimension, 0);
  std::vector<AtomDynamics> dynamicsStorage(moleculeAtoms.size());
  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  const std::span<const Molecule> moleculeData = system.moleculeData;
  const std::span<const Component> components = system.components;
  const std::span<AtomDynamics> dynamics = dynamicsStorage;

  Interactions::computeIntraMolecularBondHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularBendHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularUreyBradleyHessian(moleculeData, moleculeAtoms, components, layout, local,
                                                        dynamics);
  Interactions::computeIntraMolecularTorsionHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularVanDerWaalsHessian(forceField, box, moleculeData, moleculeAtoms, components, layout,
                                                        local, dynamics);
  Interactions::computeIntraMolecularCoulombHessian(forceField, box, moleculeData, moleculeAtoms, components, layout,
                                                    local, dynamics);
  Interactions::computeIntraMolecularBondBondHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularBondBendHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularBendBendHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularBondTorsionHessian(moleculeData, moleculeAtoms, components, layout, local,
                                                        dynamics);
  Interactions::computeIntraMolecularBendTorsionHessian(moleculeData, moleculeAtoms, components, layout, local,
                                                        dynamics);
  Interactions::computeIntraMolecularCMAPHessian(moleculeData, moleculeAtoms, components, layout, local, dynamics);
  Interactions::computeIntraMolecularInversionBendHessian(moleculeData, moleculeAtoms, components, layout, local,
                                                          dynamics);
  Interactions::computeIntraMolecularOutOfPlaneBendHessian(moleculeData, moleculeAtoms, components, layout, local,
                                                           dynamics);

  forceConstants.addToImage(int3(0, 0, 0), local.positionPosition());

  // The bonded terms above are evaluated from the atoms where they are and belong to the home image. The
  // non-bonded pairs of a molecule are evaluated at the nearest image of the pair, as the energy has them, and
  // in a molecule longer than half the cell that is another image: the coupling of A to B is then to the copy of
  // B a lattice vector away, and belongs in that image's block, where it takes its phase at k != 0. Filed under
  // the home image with the rest, as it was, it took none. The on-site blocks stay where they are.
  const auto moveToImage = [&](std::size_t moleculeIndex, std::size_t A, std::size_t B, double f1, double f2,
                               const double3& rawSeparation, const double3& dr)
  {
    const int3 image = latticeVectorFromImage(box, rawSeparation, dr);
    if (image.x == 0 && image.y == 0 && image.z == 0) return;
    const std::optional<std::size_t> dofA = layout.flexibleAtomDof(moleculeIndex, A, MinimizationDofAxis::X);
    const std::optional<std::size_t> dofB = layout.flexibleAtomDof(moleculeIndex, B, MinimizationDofAxis::X);
    if (!dofA || !dofB) return;

    GeneralizedHessian pairLocal(6, 0);
    Minimization::scatterAtomicPositionPositionByDof(pairLocal, 0, 3, f1, f2, dr);
    std::array<double, 9> crossAB{};
    std::array<double, 9> crossBA{};
    std::array<double, 9> minusAB{};
    std::array<double, 9> minusBA{};
    for (std::size_t alpha = 0; alpha < 3; ++alpha)
    {
      for (std::size_t beta = 0; beta < 3; ++beta)
      {
        crossAB[alpha * 3 + beta] = pairLocal(alpha, 3 + beta);
        crossBA[alpha * 3 + beta] = pairLocal(3 + alpha, beta);
        minusAB[alpha * 3 + beta] = -crossAB[alpha * 3 + beta];
        minusBA[alpha * 3 + beta] = -crossBA[alpha * 3 + beta];
      }
    }
    // dr = r_A - (r_B + R): B is the copy 'image' cells from the one in the molecule
    const std::size_t siteA = *dofA / 3;
    const std::size_t siteB = *dofB / 3;
    forceConstants.addBlock(siteA, siteB, int3(0, 0, 0), minusAB);
    forceConstants.addBlock(siteB, siteA, int3(0, 0, 0), minusBA);
    forceConstants.addBlock(siteA, siteB, image, crossAB);
    forceConstants.addBlock(siteB, siteA, int3(-image.x, -image.y, -image.z), crossBA);
  };

  for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = moleculeData[moleculeIndex];
    const Component& component = components[molecule.componentId];
    if (component.rigid || component.isSemiFlexible()) continue;
    const std::span<const Atom> atoms = {&moleculeAtoms[molecule.atomIndex], molecule.numberOfAtoms};

    component.intraMolecularPotentials.forEachVanDerWaalsPair(
        [&](std::size_t A, std::size_t B, double scaling, bool pair14)
        {
          const double3 raw = atoms[A].position - atoms[B].position;
          const double3 dr = box.applyPeriodicBoundaryConditions(raw);
          const Potentials::PairDerivatives<2> pair = Potentials::intraMolecularVDW<2>(
              forceField, scaling, double3::dot(dr, dr), static_cast<std::size_t>(atoms[A].type),
              static_cast<std::size_t>(atoms[B].type), pair14);
          if (pair.firstDerivativeFactor == 0.0 && pair.secondDerivativeFactor == 0.0) return;
          moveToImage(moleculeIndex, A, B, pair.firstDerivativeFactor, pair.secondDerivativeFactor, raw, dr);
        });
    component.intraMolecularPotentials.forEachCoulombPair(
        [&](std::size_t A, std::size_t B, double scaling)
        {
          const double3 raw = atoms[A].position - atoms[B].position;
          const double3 dr = box.applyPeriodicBoundaryConditions(raw);
          const Potentials::PairDerivatives<2> pair = Potentials::intraMolecularCoulomb<2>(
              forceField, scaling, atoms[A].scalingCoulomb, atoms[B].scalingCoulomb, std::sqrt(double3::dot(dr, dr)),
              atoms[A].charge, atoms[B].charge);
          if (pair.firstDerivativeFactor == 0.0 && pair.secondDerivativeFactor == 0.0) return;
          moveToImage(moleculeIndex, A, B, pair.firstDerivativeFactor, pair.secondDerivativeFactor, raw, dr);
        });
  }
}

// Intramolecular exclusion correction. The reciprocal Fourier sum counts every intramolecular charge pair; for the
// excluded pairs (IntraMolecularExclusions: 1-2, 1-3 and rigid-fragment pairs) that spurious contribution is
// removed by the pairwise term U(r) = -C q_i q_j erf(alpha r) / r; the other pairs carry their completion in the
// intramolecular Coulomb pair term. The finite-cutoff shifted methods (Wolf, damped-shifted-force, ...) have no
// reciprocal space; their excluded pairs carry the completion C q_i q_j (V(r) - 1/r) of the shifted pair sum
// instead. This mirrors the molecule branches of Interactions::computeEwaldFourierHessian exactly, but records
// each pair's Cartesian block against the lattice vector between the two atoms instead of folding to Gamma.
void addMoleculeEwaldExclusion(const System& system, ForceConstants& forceConstants,
                               std::size_t numberOfFrameworkSites)
{
  const ForceField& forceField = system.forceField;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  const bool fourier = forceField.usesEwaldFourier();
  const double cutOffSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;

  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  const double alpha = forceField.EwaldAlpha;

  for (const Molecule& molecule : system.moleculeData)
  {
    if (molecule.numberOfAtoms < 2) continue;
    const std::span<const Atom> atoms = moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    for (const std::array<std::uint32_t, 2>& excludedPair :
         system.components[molecule.componentId].intraMolecularPotentials.exclusions.pairs)
    {
      const std::size_t i = excludedPair[0];
      const std::size_t j = excludedPair[1];
      {
        // the separation of the two atoms in the molecule, not the minimum image (as in the energy and gradient
        // of the exclusion)
        const double3 rawSeparation = atoms[i].position - atoms[j].position;
        const double3 dr = rawSeparation;
        const double rr = double3::dot(dr, dr);
        const double r = std::sqrt(rr);

        const double scalingTotal = atoms[i].scalingCoulomb * atoms[j].scalingCoulomb;
        const double chargeProduct =
            Units::CoulombicConversionFactor * scalingTotal * atoms[i].charge * atoms[j].charge;
        if (chargeProduct == 0.0) continue;

        // Ewald: U(r) = -chargeProduct erf(alpha s)/s with s = r + Q (offset form); shifted methods:
        // U(r) = chargeProduct (V(r) - 1/r) inside the cutoff. RASPA convention f1 = U'/r, f2 = (U'' - U'/r)/r^2.
        double f1, f2;
        if (fourier)
        {
          const Potentials::EwaldExclusionFactors exclusion = Potentials::ewaldExclusionFactors(alpha, scalingTotal, r);
          f1 = -chargeProduct * exclusion.firstDerivativeFactor;
          f2 = -chargeProduct * exclusion.secondDerivativeFactor;
        }
        else
        {
          if (rr >= cutOffSquared) continue;
          const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceFactors(forceField, r);
          f1 = chargeProduct * (factors.firstDerivativeFactor + 1.0 / (rr * r));
          f2 = chargeProduct * (factors.secondDerivativeFactor - 3.0 / (rr * rr * r));
        }

        const std::array<double, 9> block = pairBlock(f1, f2, dr);
        std::array<double, 9> negativeBlock{};
        for (std::size_t index = 0; index < 9; ++index) negativeBlock[index] = -block[index];
        const int3 latticeVector = latticeVectorFromImage(box, rawSeparation, dr);

        const std::size_t siteI = numberOfFrameworkSites + molecule.atomIndex + i;
        const std::size_t siteJ = numberOfFrameworkSites + molecule.atomIndex + j;
        forceConstants.addBlock(siteI, siteI, int3(0, 0, 0), block);
        forceConstants.addBlock(siteJ, siteJ, int3(0, 0, 0), block);
        forceConstants.addBlock(siteI, siteJ, latticeVector, negativeBlock);
        forceConstants.addBlock(siteJ, siteI, -latticeVector, negativeBlock);
      }
    }
  }
}

// Intramolecular exclusion correction for a flexible framework. Unlike molecules, a framework keeps its nonbonded
// intraframework Coulomb, so only the excluded pairs (Interactions::frameworkExcludedChargePairs: bonds, 1-3 bends
// and 1-4 torsions that are absent from the Coulomb list or scaled away, and the pairs inside a Rigid group) receive
// the -C q_i q_j erf/r correction (Ewald) or the C q_i q_j (V(r) - 1/r) completion (shifted methods). Mirrors the
// framework branches of Interactions::computeEwaldFourierHessian; framework atoms are the leading force-constant
// sites, so their site index equals the atom index.
void addFrameworkEwaldExclusion(const System& system, ForceConstants& forceConstants)
{
  const ForceField& forceField = system.forceField;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  if (!system.framework.has_value() || system.framework->rigid) return;
  const bool fourier = forceField.usesEwaldFourier();
  const double cutOffSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;

  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  const double alpha = forceField.EwaldAlpha;
  const double alphaSquared = alpha * alpha;

  for (const std::array<std::size_t, 2>& pair : Interactions::frameworkExcludedChargePairs(*system.framework))
  {
    const std::size_t i = pair[0];
    const std::size_t j = pair[1];
    const double3 rawSeparation = frameworkAtoms[i].position - frameworkAtoms[j].position;
    const double3 dr = box.applyPeriodicBoundaryConditions(rawSeparation);
    const double rr = double3::dot(dr, dr);
    const double r = std::sqrt(rr);

    const double chargeProduct = Units::CoulombicConversionFactor * frameworkAtoms[i].scalingCoulomb *
                                 frameworkAtoms[j].scalingCoulomb * frameworkAtoms[i].charge * frameworkAtoms[j].charge;
    if (chargeProduct == 0.0) continue;

    double f1, f2;
    if (fourier)
    {
      // the kernel that takes the series at small r (the closed forms are 0/0 for two sites on top of each other)
      const Potentials::EwaldExclusionFactors exclusion = Potentials::ewaldExclusionFactors(alpha, 1.0, r);
      f1 = -chargeProduct * exclusion.firstDerivativeFactor;
      f2 = -chargeProduct * exclusion.secondDerivativeFactor;
    }
    else
    {
      if (rr >= cutOffSquared) continue;
      const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceFactors(forceField, r);
      f1 = chargeProduct * (factors.firstDerivativeFactor + 1.0 / (rr * r));
      f2 = chargeProduct * (factors.secondDerivativeFactor - 3.0 / (rr * rr * r));
    }

    const std::array<double, 9> block = pairBlock(f1, f2, dr);
    std::array<double, 9> negativeBlock{};
    for (std::size_t index = 0; index < 9; ++index) negativeBlock[index] = -block[index];
    const int3 latticeVector = latticeVectorFromImage(box, rawSeparation, dr);

    forceConstants.addBlock(i, i, int3(0, 0, 0), block);
    forceConstants.addBlock(j, j, int3(0, 0, 0), block);
    forceConstants.addBlock(i, j, latticeVector, negativeBlock);
    forceConstants.addBlock(j, i, -latticeVector, negativeBlock);
  }
}
}  // namespace

ForceConstants::ForceConstants(std::size_t numberOfAtoms)
    : _numberOfAtoms(numberOfAtoms), _dimension(3 * numberOfAtoms)
{
}

void ForceConstants::addBlock(std::size_t i, std::size_t j, int3 latticeVector, const std::array<double, 9>& block)
{
  std::vector<double>& matrix = _blocks.try_emplace(latticeVector, _dimension * _dimension, 0.0).first->second;
  for (std::size_t row = 0; row < 3; ++row)
  {
    for (std::size_t column = 0; column < 3; ++column)
    {
      matrix[(3 * i + row) * _dimension + (3 * j + column)] += block[row * 3 + column];
    }
  }
}

void ForceConstants::addToImage(int3 latticeVector, std::span<const double> matrix)
{
  if (matrix.size() != _dimension * _dimension)
  {
    throw std::runtime_error("ForceConstants::addToImage: matrix extent does not match the force-constant dimension");
  }
  std::vector<double>& block = _blocks.try_emplace(latticeVector, _dimension * _dimension, 0.0).first->second;
  for (std::size_t index = 0; index < block.size(); ++index) block[index] += matrix[index];
}

std::vector<double> ForceConstants::foldToGamma() const
{
  std::vector<double> folded(_dimension * _dimension, 0.0);
  for (const auto& [latticeVector, matrix] : _blocks)
  {
    for (std::size_t index = 0; index < folded.size(); ++index)
    {
      folded[index] += matrix[index];
    }
  }
  return folded;
}

bool systemHasRigidBodies(const System& system)
{
  if (system.framework && system.framework->isMixed()) return true;
  return std::ranges::any_of(system.moleculeData,
                             [&](const Molecule& molecule)
                             {
                               const Component& component = system.components[molecule.componentId];
                               return component.rigid || component.isSemiFlexible();
                             });
}

ForceConstants computeRealSpaceForceConstants(const System& system)
{
  if (systemHasRigidBodies(system))
  {
    throw std::runtime_error(
        "computeRealSpaceForceConstants: rigid molecules, semi-flexible molecules (rigid groups) and mixed frameworks "
        "carry generalized degrees of freedom; use computePhononDispersion, which projects a fully-flexible copy onto "
        "them");
  }
  const bool flexibleFramework = system.framework.has_value() && !system.framework->rigid;
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();

  // Global atom ordering matches the minimization DOF layout: flexible framework atoms first, then
  // molecule atoms. A rigid framework contributes no degrees of freedom, so its atoms are not sites.
  const std::size_t numberOfFrameworkSites = flexibleFramework ? frameworkAtoms.size() : 0;
  const std::size_t numberOfSites = numberOfFrameworkSites + moleculeAtoms.size();
  ForceConstants forceConstants(numberOfSites);

  // Nonbonded (van der Waals + real-space Coulomb) pair: atom i sits in the home cell, atom j in the
  // periodic image R. When j carries no degrees of freedom (rigid framework) only the home self-block
  // of atom i is recorded, matching scatterFrameworkMoleculeHessian.
  const auto addNonbondedPair = [&](std::size_t i, std::size_t j, const Potentials::PairDerivatives<2>& factors,
                                    const double3& rawSeparation, const double3& dr, bool jHasDof)
  {
    const std::array<double, 9> block = pairBlock(factors.firstDerivativeFactor, factors.secondDerivativeFactor, dr);
    forceConstants.addBlock(i, i, int3(0, 0, 0), block);
    if (!jHasDof) return;

    std::array<double, 9> negativeBlock{};
    for (std::size_t index = 0; index < 9; ++index) negativeBlock[index] = -block[index];
    const int3 latticeVector = latticeVectorFromImage(system.simulationBox, rawSeparation, dr);
    forceConstants.addBlock(j, j, int3(0, 0, 0), block);
    forceConstants.addBlock(i, j, latticeVector, negativeBlock);
    forceConstants.addBlock(j, i, -latticeVector, negativeBlock);
  };

  // Molecule-molecule intermolecular pairs; none under 'omitInterInteractions', as in the energy and its gradient.
  const bool omitInter = system.forceField.omitInterInteractions;
  if (!omitInter)
    Interactions::forEachMoleculeMoleculePair<2>(
        system.forceField, system.simulationBox, moleculeAtoms,
        [&](std::size_t indexA, std::size_t indexB, const Atom& atomA, const Atom& atomB,
            const Potentials::PairDerivatives<2>& factors, const double3& dr)
        {
          addNonbondedPair(numberOfFrameworkSites + indexA, numberOfFrameworkSites + indexB, factors,
                           atomA.position - atomB.position, dr, true);
        },
        [&](std::size_t indexA, std::size_t indexB, const Atom& atomA, const Atom& atomB,
            const Potentials::PairDerivatives<2>& factors, const double3& dr)
        {
          addNonbondedPair(numberOfFrameworkSites + indexA, numberOfFrameworkSites + indexB, factors,
                           atomA.position - atomB.position, dr, true);
        });

  // Framework-molecule pairs. dr = moleculeAtom - frameworkAtom, so the molecule atom is the home site.
  if (!frameworkAtoms.empty() && !moleculeAtoms.empty())
  {
    for (std::size_t moleculeIndex = 0; moleculeIndex < moleculeAtoms.size(); ++moleculeIndex)
    {
      const Atom& moleculeAtom = moleculeAtoms[moleculeIndex];
      const std::size_t moleculeSite = numberOfFrameworkSites + moleculeIndex;
      Interactions::forEachFrameworkMoleculePair<2>(
          system.forceField, system.simulationBox, moleculeAtom, frameworkAtoms,
          [&](std::size_t frameworkIndex, const Atom& frameworkAtom, const Potentials::PairDerivatives<2>& factors,
              const double3& dr)
          {
            addNonbondedPair(moleculeSite, frameworkIndex, factors, moleculeAtom.position - frameworkAtom.position, dr,
                             flexibleFramework);
          },
          [&](std::size_t frameworkIndex, const Atom& frameworkAtom, const Potentials::PairDerivatives<2>& factors,
              const double3& dr)
          {
            addNonbondedPair(moleculeSite, frameworkIndex, factors, moleculeAtom.position - frameworkAtom.position, dr,
                             flexibleFramework);
          });
    }
  }

  // Framework-framework intramolecular terms (flexible framework only).
  if (flexibleFramework)
  {
    addFrameworkIntramolecular(system, forceConstants);
    // none under 'omitInterInteractions', as in the energy (Interactions::computeEwaldFourierEnergy) and the Hessian
    // of the Ewald routines
    if (!omitInter) addFrameworkEwaldExclusion(system, forceConstants);
  }

  // Molecule intramolecular terms (image-free, home cell).
  addMoleculeIntramolecular(system, forceConstants, numberOfFrameworkSites);

  // Ewald intramolecular exclusion correction (removes the reciprocal-counted intramolecular charge
  // pairs). Its short-ranged Hessian folds directly into the image-resolved force constants. Under
  // 'omitInterInteractions' the reciprocal sum holds no molecule-molecule (nor intramolecular) charge pair, so there
  // is nothing to remove, as in Interactions::computeEwaldFourierHessian.
  if (!omitInter) addMoleculeEwaldExclusion(system, forceConstants, numberOfFrameworkSites);

  // Polarization (non-self-consistent induced-dipole) Hessian, resolved by periodic image so the Bloch
  // phase is applied per lattice vector. The real-space field-gradient blocks connecting a home-cell
  // field point to a source in image R are recorded against R (many-body Term A three-center blocks land
  // at R_C - R_B); the reciprocal-space (fixed framework) contribution is an on-site R = 0 term that is
  // k-independent. Summing over R reproduces the folded Gamma-point Hessian.
  if (system.forceField.computePolarization)
  {
    std::vector<std::uint8_t> movable(frameworkAtoms.size() + moleculeAtoms.size(), 0);
    if (flexibleFramework)
    {
      for (std::size_t atom = 0; atom < frameworkAtoms.size(); ++atom) movable[atom] = 1;
    }
    for (std::size_t atom = 0; atom < moleculeAtoms.size(); ++atom) movable[frameworkAtoms.size() + atom] = 1;

    const Interactions::PolarizationDerivatives derivatives =
        Interactions::computePolarizationDerivatives(system, movable);

    const auto siteOfGlobal = [&](std::size_t global) -> std::size_t
    {
      if (global < frameworkAtoms.size()) return global;  // flexible framework atom -> leading site
      return numberOfFrameworkSites + (global - frameworkAtoms.size());
    };

    for (const auto& [latticeVector, blocks] : derivatives.imageHessianBlocks)
    {
      for (const auto& [pair, block] : blocks)
      {
        const std::size_t i = pair[0];
        const std::size_t j = pair[1];
        if (!movable[i] || !movable[j]) continue;
        forceConstants.addBlock(siteOfGlobal(i), siteOfGlobal(j), latticeVector, block);
      }
    }
  }

  return forceConstants;
}
