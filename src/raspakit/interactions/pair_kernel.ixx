module;

export module interactions_pair_kernel;

import std;

import double3;
import double3x3;
import atom;
import simulationbox;
import forcefield;
import vdwparameters;
import double4;
import running_energy;
import mc_cell_list;
export import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;

export namespace Interactions
{
/// Project a pair already in the radial kernel, never walk the coordinates a second time.
/// The host role comes from the angular-Morse table. Only full-coupling, unshifted
/// linker potentials validated by System::beginHostGuestLog reach this routine.
inline void recordFrameworkPair(RunningEnergy& sum, const ForceField& ff, std::size_t host, std::size_t guest,
                                double rr, double energy, double sign = 1.0) noexcept
{
  if (ff.logMorseSite.empty()) return;
  using E = RunningEnergy;
  auto& v = sum.hostGuestValues();
  if (ff.logMorseSite[host])
  {
    v[guest == ff.logCenterType ? E::XWall : E::XCore] += sign * energy;
    return;
  }
  const auto& p = ff(host, guest);
  const double q = 1.0 / rr;
  const double q6 = q * q * q;
  if (p.type == VDWParameters::Type::LennardJones)
  {
    const double s2 = p.parameters.y * p.parameters.y;
    const double attraction = -4.0 * p.parameters.x * (s2 * s2 * s2 * q6);
    v[E::LinkR6] += sign * attraction;
    v[E::LinkR12] += sign * (energy - attraction);
  }
  else if (p.type == VDWParameters::Type::HydratedIonWater)
  {
    const double attraction = -p.parameters.w * q6;
    const double repulsion = -p.parameters2.x * (q6 * q6);
    v[E::LinkR6] += sign * attraction;
    v[E::LinkR12] += sign * repulsion;
    v[E::LinkExp] += sign * (energy - repulsion - attraction);
  }
  else if (p.type == VDWParameters::Type::Potential12_6)
  {
    const double attraction = -p.parameters.y * q6;
    v[E::LinkR6] += sign * attraction;
    v[E::LinkR12] += sign * (energy - attraction);
  }
}

/**
 * \brief Evaluates the VDW and Coulomb interaction of one atom pair at the requested derivative order.
 *
 * Shared pair kernel for the energy (Order 0), gradient (Order 1), and Hessian (Order 2) routines:
 * computes the minimum-image separation, applies the cutoffs, dispatches to the unified pair
 * potentials, and hands the resulting factors to the caller-supplied sinks. Pairs with a zero
 * charge product skip the Coulomb evaluation (the sink is not invoked), so this kernel is not
 * suitable for electric-field loops, where an uncharged field point still sees its sources.
 * Each sink is invoked
 * with (const Potentials::PairDerivatives<Order>&, const double3& dr), where dr = posA - posB
 * after periodic boundary conditions; the Cartesian force on atom A is firstDerivativeFactor * dr.
 */
template <std::size_t Order, typename VDWSink, typename CoulombSink>
[[clang::always_inline]] inline void evaluatePairAtSeparation(const ForceField& forceField, const Atom& atomA,
                                                              const Atom& atomB, const double3& dr, double rr,
                                                              double cutOffVDWSquared, double cutOffChargeSquared,
                                                              bool useCharge, VDWSink&& vdwSink,
                                                              CoulombSink&& coulombSink)
{
  if (rr < cutOffVDWSquared)
  {
    const Potentials::PairDerivatives<Order> factors =
        Potentials::potentialVDW<Order>(forceField, atomA.scalingVDW, atomB.scalingVDW, rr,
                                        static_cast<std::size_t>(atomA.type), static_cast<std::size_t>(atomB.type));
    vdwSink(factors, dr);
  }
  // every Coulomb factor is proportional to q_A q_B: a pair with an uncharged site contributes nothing.
  // A pair with a Coulomb-decoupled site (fractional molecule at lambda <= 0.5) contributes nothing either:
  // the energy is scaled by scalingA * scalingB, and its dU/dlambda term is multiplied by the derivative of
  // the Coulomb scaling, which vanishes there. Skipping it also keeps r -> 0 overlaps (permitted by the
  // soft-core VDW) away from the 1/r singularity of the non-Ewald charge methods.
  if (useCharge && rr < cutOffChargeSquared && atomA.charge * atomB.charge != 0.0 &&
      atomA.scalingCoulomb * atomB.scalingCoulomb != 0.0)
  {
    const double r = std::sqrt(rr);
    const Potentials::PairDerivatives<Order> factors = Potentials::potentialCoulomb<Order>(
        forceField, atomA.scalingCoulomb, atomB.scalingCoulomb, r, atomA.charge, atomB.charge);
    coulombSink(factors, dr);
  }
}

/// 'evaluatePairAtSeparation' with the minimum-image separation computed from the atom positions.
template <std::size_t Order, typename VDWSink, typename CoulombSink>
[[clang::always_inline]] inline void evaluatePair(const ForceField& forceField, const SimulationBox& simulationBox,
                                                  const Atom& atomA, const Atom& atomB, double cutOffVDWSquared,
                                                  double cutOffChargeSquared, bool useCharge, VDWSink&& vdwSink,
                                                  CoulombSink&& coulombSink)
{
  double3 dr = atomA.position - atomB.position;
  dr = simulationBox.applyPeriodicBoundaryConditions(dr);
  const double rr = double3::dot(dr, dr);
  evaluatePairAtSeparation<Order>(forceField, atomA, atomB, dr, rr, cutOffVDWSquared, cutOffChargeSquared, useCharge,
                                  std::forward<VDWSink>(vdwSink), std::forward<CoulombSink>(coulombSink));
}

/**
 * \brief Loops over all intermolecular atom pairs and evaluates them at the requested derivative order.
 *
 * Triangular double loop with the molecule self-interaction skip (atoms sharing a molecule id do
 * not interact). Uses the molecule-molecule VDW cutoff. Sinks are invoked with
 * (std::size_t indexA, std::size_t indexB, const Atom& atomA, const Atom& atomB,
 *  const Potentials::PairDerivatives<Order>&, const double3& dr).
 */
template <std::size_t Order, typename VDWSink, typename CoulombSink>
inline void forEachMoleculeMoleculePair(const ForceField& forceField, const SimulationBox& simulationBox,
                                        std::span<const Atom> moleculeAtoms, VDWSink&& vdwSink,
                                        CoulombSink&& coulombSink)
{
  const bool useCharge = forceField.useCharge;
  const double cutOffVDWSquared = forceField.cutOffMoleculeVDW * forceField.cutOffMoleculeVDW;
  const double cutOffChargeSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;

  if (moleculeAtoms.empty()) return;

  for (std::size_t indexA = 0; indexA + 1 < moleculeAtoms.size(); ++indexA)
  {
    const Atom& atomA = moleculeAtoms[indexA];
    for (std::size_t indexB = indexA + 1; indexB < moleculeAtoms.size(); ++indexB)
    {
      const Atom& atomB = moleculeAtoms[indexB];

      // skip interactions within the same molecule
      if (atomA.moleculeId == atomB.moleculeId) continue;

      evaluatePair<Order>(
          forceField, simulationBox, atomA, atomB, cutOffVDWSquared, cutOffChargeSquared, useCharge,
          [&](const Potentials::PairDerivatives<Order>& factors, const double3& dr)
          { vdwSink(indexA, indexB, atomA, atomB, factors, dr); },
          [&](const Potentials::PairDerivatives<Order>& factors, const double3& dr)
          { coulombSink(indexA, indexB, atomA, atomB, factors, dr); });
    }
  }
}

/**
 * \brief Cell-list variant of 'forEachMoleculeMoleculePair': same pairs, same sink signature, each pair once.
 *
 * Walks the cell pairs of \p cellList ('MCCellList::forEachPairOnce'), does the distance test on the compact
 * records and only gathers the two 'Atom's of a pair inside the largest cut-off. \p cellList must be built
 * over exactly \p moleculeAtoms; a disabled or stale list falls back to the brute-force loop. The order in
 * which a pair's two atoms are handed to the sinks (indexA, indexB) is arbitrary, 'dr = posA - posB' is
 * consistent with it.
 */
template <std::size_t Order, typename VDWSink, typename CoulombSink>
inline void forEachMoleculeMoleculePair(const ForceField& forceField, const SimulationBox& simulationBox,
                                        const MCCellList& cellList, std::span<const Atom> moleculeAtoms,
                                        VDWSink&& vdwSink, CoulombSink&& coulombSink,
                                        std::size_t worker = 0, std::size_t workers = 1)
{
  if (!cellList.enabled || !cellList.valid || cellList.numberOfAtoms != moleculeAtoms.size())
  {
    if (workers == 0 || worker != 0) return;
    forEachMoleculeMoleculePair<Order>(forceField, simulationBox, moleculeAtoms, std::forward<VDWSink>(vdwSink),
                                       std::forward<CoulombSink>(coulombSink));
    return;
  }

  const bool useCharge = forceField.useCharge;
  const double cutOffVDWSquared = forceField.cutOffMoleculeVDW * forceField.cutOffMoleculeVDW;
  const double cutOffChargeSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;
  const double cutOffSquared = std::max(cutOffVDWSquared, useCharge ? cutOffChargeSquared : 0.0);

  cellList.forEachPairOnce(
      [&](const MCCellList::Record& recordA, const MCCellList::Record& recordB)
      {
        // skip interactions within the same molecule
        if (recordA.moleculeId == recordB.moleculeId) return;

        double3 dr = recordA.position() - recordB.position();
        dr = simulationBox.applyPeriodicBoundaryConditions(dr);
        const double rr = double3::dot(dr, dr);
        if (rr >= cutOffSquared) return;

        const std::size_t indexA = recordA.atomIndex;
        const std::size_t indexB = recordB.atomIndex;
        const Atom& atomA = moleculeAtoms[indexA];
        const Atom& atomB = moleculeAtoms[indexB];
        evaluatePairAtSeparation<Order>(
            forceField, atomA, atomB, dr, rr, cutOffVDWSquared, cutOffChargeSquared, useCharge,
            [&](const Potentials::PairDerivatives<Order>& factors, const double3& separation)
            { vdwSink(indexA, indexB, atomA, atomB, factors, separation); },
            [&](const Potentials::PairDerivatives<Order>& factors, const double3& separation)
            { coulombSink(indexA, indexB, atomA, atomB, factors, separation); });
      }, worker, workers);
}

/**
 * \brief Loops over all framework atoms interacting with one molecule atom at the requested derivative order.
 *
 * Uses the framework-molecule VDW cutoff. dr = moleculeAtom.position - frameworkAtom.position, so
 * firstDerivativeFactor * dr is the force on the molecule atom. Sinks are invoked with
 * (std::size_t frameworkIndex, const Atom& frameworkAtom,
 *  const Potentials::PairDerivatives<Order>&, const double3& dr).
 */
template <std::size_t Order, typename VDWSink, typename CoulombSink>
inline void forEachFrameworkMoleculePair(const ForceField& forceField, const SimulationBox& simulationBox,
                                         const Atom& moleculeAtom, std::span<const Atom> frameworkAtoms,
                                         VDWSink&& vdwSink, CoulombSink&& coulombSink)
{
  const bool useCharge = forceField.useCharge;
  const double cutOffVDWSquared = forceField.cutOffFrameworkVDW * forceField.cutOffFrameworkVDW;
  const double cutOffChargeSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;

  for (std::size_t index = 0; index < frameworkAtoms.size(); ++index)
  {
    const Atom& frameworkAtom = frameworkAtoms[index];
    evaluatePair<Order>(
        forceField, simulationBox, moleculeAtom, frameworkAtom, cutOffVDWSquared, cutOffChargeSquared, useCharge,
        [&](const Potentials::PairDerivatives<Order>& factors, const double3& dr)
        { vdwSink(index, frameworkAtom, factors, dr); },
        [&](const Potentials::PairDerivatives<Order>& factors, const double3& dr)
        { coulombSink(index, frameworkAtom, factors, dr); });
  }
}

/**
 * \brief Optional side-channel that lets the real-space Coulomb strain loops also gather the
 * polarization electric field and its cell-strain response for the molecular pressure.
 *
 * All spans are indexed by molecule atom (framework atoms act as field sources, never as field
 * points). For every real-space Coulomb pair the strain loops add the source contribution to the
 * field E_A and to the tensor
 *   fieldStrain_A[3*i + j][m] = dE_A[i] / dF[j][m],
 * the derivative of the field with respect to the cell deformation gradient F under molecular
 * center-of-mass scaling: separations deform with the COM-COM arm delta = d - sigma_A + sigma_source
 * (sigma = position - mass-weighted COM of the owning molecule; zero for framework sources). Atoms
 * with zero polarizability are skipped as field points.
 *
 * The caller completes the field with the Ewald reciprocal fixed-framework contribution and
 * contracts field and fieldStrain into the polarization energy -1/2 sum_A alpha_A |E_A|^2 and its
 * strain derivative -sum_A alpha_A E_A . dE_A/dF (Interactions::computePolarizationMolecularPressureStrain).
 */
struct PolarizationFieldStrain
{
  std::span<double3> field;                       ///< E_A per molecule atom.
  std::span<std::array<double3, 9>> fieldStrain;  ///< dE_A[i]/dF[j][m] stored at [3*i+j][m].
  std::span<const double3> centerOfMassOffset;    ///< sigma_A = r_A - COM(molecule of A), per molecule atom.
  std::span<const double> polarizability;         ///< Internal units; zero skips the field point.
  /// sigma_B = r_B - COM(rigid group of B) per framework atom; empty (or zero) where the framework atoms follow
  /// the cell themselves (a fixed or flexible framework).
  std::span<const double3> frameworkCenterOfMassOffset{};
};

/**
 * \brief Adds one real-space Coulomb source contribution to the gathered polarization field.
 *
 * d = fieldPoint - source (minimum image), delta = d - sigma_fieldPoint + sigma_source, and the
 * derivative factors are the *unit-charge* Coulomb factors of the pair; sourceCharge is the scaled
 * charge (scalingCoulomb * charge) of the source atom.
 */
inline void accumulatePolarizationFieldStrain(const PolarizationFieldStrain& gather, std::size_t index,
                                              double sourceCharge, const double3& d, const double3& delta,
                                              double firstDerivativeFactor, double secondDerivativeFactor)
{
  if (gather.polarizability[index] == 0.0) return;

  // E_A += -q_source * firstDerivativeFactor * d.
  gather.field[index] -= sourceCharge * firstDerivativeFactor * d;

  // M[i][j] = -q (f1 delta_ij + f2 d_i d_j) is dE_A/dd of this source; under strain the separation
  // moves with the COM arm, dd/dF[j][m] = e_j delta_m, so dE_A[i]/dF[j][m] += M[i][j] delta_m.
  std::array<double3, 9>& tensor = gather.fieldStrain[index];
  const std::array<double, 3> dComponents = {d.x, d.y, d.z};
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j)
    {
      const double entry = -sourceCharge * (secondDerivativeFactor * dComponents[i] * dComponents[j] +
                                            (i == j ? firstDerivativeFactor : 0.0));
      tensor[3 * i + j] += entry * delta;
    }
  }
}

/**
 * \brief Accumulates the strain derivative of one term into the tensor: the gradient of the energy to a vector,
 *        times that vector (the displacement or arm that the strain deforms).
 *
 * The layout is that of the strain derivatives everywhere else (the molecular correction of the pressure in
 * system.cpp, the torsions, the bond dipoles): the letter of an element goes with the displacement and the suffix
 * with the gradient, tensor.{a,b,c}{x,y,z} += displacement.{x,y,z of the letter} * gradient.{x,y,z},
 * so tensor.bx += displacement.y * gradient.x.
 *
 * The two parameters were named the other way round (gradient first, with a comment that followed the names), and
 * the callers were divided: (arm, gradient) at the bond dipoles and the direct polarization, (gradient, arm) at the
 * pairs. For a pair with a central force the two vectors are parallel and the order makes no difference, which is
 * every caller that still gives the gradient first. Where the gradient is not along the displacement (the induced
 * dipoles and the many-body dispersion of PHAST, the orientation terms of a host) the other order adds the
 * transposed term; those now give the displacement first. Their sums did not come out wrong: the terms that belong
 * together are invariant under a rotation of all of their vectors, so that the antisymmetric part cancels (within
 * one orientation term, and over all pairs for the dipoles at their minimum and for the trace of the dispersion),
 * and a sum that is symmetric is its own transpose. A term whose antisymmetric part does not cancel would have had
 * its off-diagonal elements exchanged.
 */
inline void accumulateStrainDerivative(double3x3& tensor, const double3& displacement, const double3& gradient)
{
  tensor.ax += displacement.x * gradient.x;
  tensor.bx += displacement.y * gradient.x;
  tensor.cx += displacement.z * gradient.x;

  tensor.ay += displacement.x * gradient.y;
  tensor.by += displacement.y * gradient.y;
  tensor.cy += displacement.z * gradient.y;

  tensor.az += displacement.x * gradient.z;
  tensor.bz += displacement.y * gradient.z;
  tensor.cz += displacement.z * gradient.z;
}
}  // namespace Interactions
