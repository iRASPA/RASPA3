module;

export module interactions_ewald;

import std;

import ewald_structure_factor;
import units;

import int3;
import double3;
import double3x3;
import atom;
import atom_dynamics;
import running_energy;
import energy_status;
import simulationbox;
import forcefield;
import framework;
import component;

export namespace Interactions
{
/// Keep temporary tables for a simulation, including all its MC steps. The
/// outermost scope releases them on the calling thread. Worker threads release
/// theirs at thread exit. No accepted fields or structure factors are affected.
class ElectrostaticScratchScope
{
 public:
  ElectrostaticScratchScope() noexcept;
  ~ElectrostaticScratchScope();
  ElectrostaticScratchScope(const ElectrostaticScratchScope&) = delete;
  ElectrostaticScratchScope& operator=(const ElectrostaticScratchScope&) = delete;
};

/// Bytes retained for blocked probe positions and their three phase tables on this worker.
std::size_t polarizationPhaseBytes() noexcept;

/// Positive charge self coefficient. The energy subtracts it for every squared charge.
inline double ewaldChargeSelfPrefactor(double alpha, double conversion = Units::CoulombicConversionFactor)
{
  return conversion * alpha / std::sqrt(std::numbers::pi);
}

/// Coefficient of the net charge squared, including the single-ion Fourier contribution.
inline double ewaldIonCorrection(double alpha, double singleIonSum)
{
  return ewaldChargeSelfPrefactor(alpha) - singleIonSum;
}

/// Wave, field weight and charge structure factor used by polarization derivatives.
struct PolarizationWave
{
  double3 k{};
  double weight{};
  double structureReal{}, structureImaginary{};
  int3 index{};  ///< Signed phase-table indices in the same cutoff order as the permanent sum.
};

std::vector<PolarizationWave> polarizationWaves(const ForceField& ff, const SimulationBox& box,
                                               std::span<const Atom> framework);

/// Gather the field of a structure-factor difference, or the unscaled derivative of one group.
void addEwaldFieldFromSums(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                           std::span<double3> field, const EwaldStructureFactor& total,
                           const EwaldStructureFactor& subtract, std::size_t group = 0);

/// Add the reciprocal response of a complete tagged group at fixed geometry.
void addRescaledGroupField(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                           std::span<double3> field, const EwaldStructureFactor& stored, std::size_t group, double ds);

/**
 * \brief Computes the Ewald Fourier energy contribution for a single ion.
 *
 * Calculates the Fourier-space part of the Ewald summation for a single ion,
 * given its position and charge. This function is useful for computing
 * corrections due to net charges in the system or for inserting ions.
 *
 * References:
 * - An Exact Ewald Summation Method in Theory and Practice, S. Stenberg and B. Stenqvist,
 *   J. Phys. Chem. A 2020, 124, 3943−3946; https://doi.org/10.1021/acs.jpca.0c01684
 * - Removal of pressure and free energy artifacts in charged periodic systems via net charge corrections
 *   to the Ewald potential, Stephen Bogusz, Thomas E. Cheatham III, and Bernard R. Brooks,
 *   J. Chem. Phys. 108, 7070 (1998); https://doi.org/10.1063/1.476320
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param position The position of the ion.
 * \param charge The charge of the ion.
 * \return The Fourier energy contribution for the ion.
 */
double computeEwaldFourierEnergySingleIon(std::vector<std::complex<double>> &eik_x,
                                          std::vector<std::complex<double>> &eik_y,
                                          std::vector<std::complex<double>> &eik_z,
                                          std::vector<std::complex<double>> &eik_xy, const ForceField &forceField,
                                          const SimulationBox &simulationBox, double3 position, double charge);

/**
 * \brief Precomputes the Ewald Fourier terms for a rigid framework.
 *
 * Calculates and stores the Fourier-space components for a rigid framework,
 * which can be reused in subsequent Ewald summation calculations to improve efficiency.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Storage for the precomputed Fourier components.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param frameworkAtoms The atoms of the rigid framework.
 * \param fixedDipoles Permanent bond moments in the rigid supercell.
 */
void precomputeEwaldFourierRigid(std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
                                 std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
                                 EwaldStructureFactor& fixedFrameworkStoredEik, const ForceField& forceField,
                                 const SimulationBox& simulationBox, std::span<const Atom> frameworkAtoms,
                                 std::span<const BondDipoleSite> fixedDipoles = {});

/**
 * \brief Computes the Ewald Fourier energy for the system.
 *
 * Calculates the Fourier-space part of the Ewald summation for the entire system,
 * including interactions between molecules and between molecules and the rigid framework.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param storedEik Storage for the total Fourier components.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param components The molecular components in the system.
 * \param numberOfMoleculesPerComponent Number of molecules per component.
 * \param moleculeAtoms Positions and properties of the molecules' atoms.
 * \param netChargeFramework Net charge of the framework, used for the net-charge correction
 *                           (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)).
 * \param framework With 'frameworkAtoms': its mobile atoms take part in the energy and in 'storedEik', as in
 *                  computeEwaldFourierGradient.
 * \return The running energy containing the Ewald Fourier energy contributions.
 */
/**
 * \brief The energy a finite-cutoff charge method (Wolf, damped shifted force, ...) gives the molecules in 'atoms'
 * whatever surrounds them: the self term of their charges and the completion of their excluded pairs.
 *
 * It is what 'energyDifferenceEwaldFourier' adds for these molecules when they are put in a box, and it is there
 * in an empty box as well: with the Fourier sum of an Ewald summation these terms are cancelled by the sum of the
 * isolated molecule, and a method without the sum leaves them standing. So it is part of the energy of the isolated
 * molecule, and the ideal-gas reference of an open ensemble has to carry it (see
 * 'System::isolatedChargeCorrectionEnergy'). Zero for the Ewald summation, without charges, and under
 * 'omitInterInteractions' (where the box does not add it either). Taken at the Coulomb scaling of the atoms.
 */
RunningEnergy isolatedRealSpaceChargeCorrectionEnergy(const ForceField& forceField, const SimulationBox& simulationBox,
                                                      const std::vector<Component>& components,
                                                      std::span<const Atom> atoms);

RunningEnergy computeEwaldFourierEnergy(std::vector<std::complex<double>>& eik_x,
                                        std::vector<std::complex<double>>& eik_y,
                                        std::vector<std::complex<double>>& eik_z,
                                        std::vector<std::complex<double>>& eik_xy,
                                        EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik,
                                        const ForceField& forceField, const SimulationBox& simulationBox,
                                        const std::vector<Component>& components,
                                        const std::vector<std::size_t>& numberOfMoleculesPerComponent,
                                        std::span<const Atom> moleculeAtoms, double netChargeFramework = 0.0,
                                        const std::optional<Framework>& framework = std::nullopt,
                                        std::span<const Atom> frameworkAtoms = {});

/// The framework pairs that need an exclusion correction: the 1-2, 1-3 and 1-4 pairs of the connectivity table
/// without an unscaled intramolecular Coulomb term and the pairs inside a Rigid group, except the pairs of two
/// lab-fixed atoms.
std::set<std::array<std::size_t, 2>> frameworkExcludedChargePairs(const Framework& framework);

/**
 * \brief Computes the energy difference due to atom position changes in the Ewald Fourier summation.
 *
 * Calculates the change in Fourier-space Ewald energy when atoms are moved from old positions to new positions.
 * Useful for Monte Carlo moves or molecular dynamics steps.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param storedEik Previously stored Fourier components of the system.
 * \param trialEik Updated Fourier components after the move.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param components The components (indexed by Atom::componentId), for the intramolecular exclusion topology.
 * \param newatoms The new positions and properties of the atoms (whole molecules).
 * \param oldatoms The old positions and properties of the atoms (whole molecules).
 * \param netCharge The current total net charge of the system (framework plus adsorbates) before the
 *                  move; used for the net-charge correction when the move changes the net charge
 *                  (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)).
 * \param netChargeDerivativeExternal The per-group summed charge of dU/dlambda group-tagged atoms outside
 *                  'newatoms'/'oldatoms' (e.g. the partner fractional molecule in chained pair
 *                  moves); needed for the dU/dlambda of the net-charge correction.
 * \param trialField Optional field at newatoms. Adds the full reciprocal guest field including exclusions.
 * \param rescaledGroup Nonzero only when replacing the entire tagged group at fixed coordinates and charges
 *                      with a common change in Coulomb scaling. Its stored derivative supplies the phases.
 * \return The running energy containing the Ewald Fourier energy difference.
 */
RunningEnergy energyDifferenceEwaldFourier(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Component> components, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms, double netCharge = 0.0,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal = {},
    std::span<double3> trialField = {}, std::uint8_t rescaledGroup = 0);

/**
 * \brief Change of the Coulomb-scaled net charge sum(scalingCoulomb * charge) when 'oldatoms' is replaced by
 *        'newatoms'.
 *
 * A move that chains several 'energyDifferenceEwaldFourier' steps ('storedEik -> trialEik', then
 * 'trialEik -> trialEik') has to pass the net charge of the configuration each step starts from: the
 * system's net charge for the first step, then incremented by this difference after every step.
 */
double scaledNetChargeDifference(std::span<const Atom> newatoms, std::span<const Atom> oldatoms);

/**
 * \brief The Ewald (or real-space charge method) energy difference of a move that displaces only some atoms
 * of a molecule: 'newMolecule' and 'oldMolecule' are the complete molecule, 'movedIndices' the atoms whose
 * positions differ between the two.
 *
 * Equivalent to 'energyDifferenceEwaldFourier(.., newMolecule, oldMolecule)' but with a cost proportional
 * to the number of moved atoms instead of the molecule size: the Fourier, self and net-charge terms are
 * evaluated for the moved atoms only (the unmoved atoms contribute identically to the new and the old
 * configuration and cancel exactly), and the intramolecular exclusion correction only for the pairs that
 * contain a moved atom. Used by the bead displacement, bead flip and crankshaft moves of long chains.
 */
RunningEnergy energyDifferenceEwaldFourierMovedAtoms(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Component> components, std::span<const Atom> newMolecule,
    std::span<const Atom> oldMolecule, std::span<const std::size_t> movedIndices, double netCharge = 0.0,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal = {});

/// The indices at which the positions of 'newMolecule' and 'oldMolecule' differ (helper for the partial moves).
[[nodiscard]] std::vector<std::size_t> movedAtomIndices(std::span<const Atom> newMolecule,
                                                        std::span<const Atom> oldMolecule);

RunningEnergy energyDifferenceEwaldFourier(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik,
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<const Component> components,
    std::span<double3> electricFieldNew, std::span<double3> electricFieldOld, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms, double netCharge = 0.0,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal = {});

/**
 * \brief Computes the difference in electric field due to atom position changes in the Ewald Fourier summation.
 *
 * Calculates the change in electric field when atoms are moved from old positions to new positions,
 * using the Fourier-space Ewald summation.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param storedEik Previously stored Fourier components of the system.
 * \param trialEik Updated Fourier components after the move.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param electricField Output array to store the computed electric fields difference.
 * \param newatoms The new positions and properties of the atoms.
 * \param oldatoms The old positions and properties of the atoms.
 * \return The running energy containing the Ewald Fourier energy difference.
 */
void computeEwaldFourierElectricFieldDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik,
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<double3> electricFieldNew,
    std::span<double3> electricFieldOld, std::span<const Atom> newatoms, std::span<const Atom> oldatoms);

/**
 * \brief Computes the Ewald Fourier energy and its gradient (forces) on atoms.
 *
 * Calculates the Fourier-space part of the Ewald summation and computes the forces acting on each atom.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param components The molecular components in the system.
 * \param numberOfMoleculesPerComponent Number of molecules per component.
 * \param atomData Positions and properties of the atoms (updated with computed gradients).
 * \param netChargeFramework Net charge of the framework, used for the net-charge correction
 *                           (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)).
 * \return The running energy containing the Ewald Fourier energy contributions.
 */
/**
 * \brief Adds the per-atom self-energy of the active charge method to \p energy.ewald_self.
 *
 * Ewald: -alpha/sqrt(pi) sum_i (s_i q_i)^2; the finite-cutoff shifted schemes (Wolf, damped-shifted-force,
 * modified-shifted-force, zero-dipole): their per-atom completion term. No-op for other charge methods and when
 * 'omitInterInteractions' is set.
 */
void addChargeSelfEnergy(RunningEnergy &energy, const ForceField &forceField, std::span<const Atom> atoms);

/**
 * \brief Adds the intramolecular charge exclusion (and its atomic gradients) of whole molecules to \p energy.
 *
 * Only the excluded pairs of the molecules (IntraMolecularExclusions: 1-2, 1-3 and rigid-fragment pairs; every
 * pair of a rigid molecule) are corrected; the other intramolecular pairs are regular force-field pairs evaluated
 * by the component's intramolecular pair terms. Ewald: an excluded pair subtracts q_i q_j erf(alpha r)/r (no
 * cutoff), the intramolecular part of the reciprocal sum. The finite-cutoff shifted schemes: the completion
 * q_i q_j (V(r) - 1/r) inside the Coulomb cutoff. No-op for other charge methods. \p moleculeAtoms and
 * \p moleculeDynamics hold whole molecules (contiguous runs of equal componentId/moleculeId). When
 * \p strainDerivative is given the pair contributions gradient (x) dr are accumulated into it as well, in the
 * convention of the strain-derivative (molecular pressure) routines.
 */
void addIntraMolecularChargeExclusionGradient(RunningEnergy &energy, const ForceField &forceField,
                                              const SimulationBox &simulationBox,
                                              std::span<const Component> components,
                                              std::span<const Atom> moleculeAtoms,
                                              std::span<AtomDynamics> moleculeDynamics,
                                              double3x3 *strainDerivative = nullptr);

/**
 * \brief The charge exclusion correction of one excluded pair at squared distance \p rr (the per-pair term of
 * addIntraMolecularChargeExclusionGradient), for engines that visit the excluded pairs themselves.
 *
 * Ewald: -q_i q_j erf(alpha r)/r; the finite-cutoff shifted schemes: q_i q_j (V(r) - 1/r) inside the Coulomb
 * cutoff (inactive outside). The gradient on atom i is firstDerivativeFactor * (r_i - r_j); dUdlambda is the
 * argument of RunningEnergy::addDudlambdaEwald.
 */
struct ChargeExclusionPairTerm
{
  double energy{0.0};
  double dUdlambda{0.0};
  double firstDerivativeFactor{0.0};
  bool active{false};
};
ChargeExclusionPairTerm chargeExclusionPairTerm(const ForceField &forceField, const Atom &atomA, const Atom &atomB,
                                                double rr);

/**
 * \brief Self-energy plus the intramolecular exclusion gradient of all molecules (the position-dependent part of
 * the Ewald sum that is neither the real-space pair sum nor the reciprocal sum).
 *
 * The particle-mesh engine evaluates the reciprocal sum on a mesh and adds this function's result to it; the
 * exact reciprocal gradient below includes the same two terms itself.
 */
RunningEnergy computeChargeSelfAndExclusionGradient(const ForceField &forceField, const SimulationBox &simulationBox,
                                                    const std::vector<Component> &components,
                                                    const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                                    std::span<const Atom> atomData,
                                                    std::span<AtomDynamics> atomDynamics);

RunningEnergy computeEwaldFourierGradient(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy, EwaldStructureFactor& trialEik,
    EwaldStructureFactor& fixedFrameworkStoredEik, const ForceField& forceField, const SimulationBox& simulationBox,
    const std::vector<Component>& components, const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<const Atom> atomData, std::span<AtomDynamics> atomDynamics, double netChargeFramework = 0.0,
    const std::optional<Framework>& framework = std::nullopt, std::span<const Atom> frameworkAtoms = {},
    std::span<AtomDynamics> frameworkDynamics = {});

/**
 * \brief Computes the reciprocal-space (Fourier) Ewald force acting on the atoms of a single molecule.
 *
 * The reciprocal Ewald energy is a functional of the total structure factor S(k) = sum_j q_j s_j exp(i k.r_j)
 * of the whole system (rigid framework plus all molecules). The force on atom a of the selected molecule is
 *   F_a = -dU/dr_a = -prefactor sum_k A(k) 2 q_a s_a Im[ conj(S(k)) exp(i k.r_a) ] k,
 * which depends on the *complete* structure factor but only on the positions of the selected molecule's atoms.
 * This lets the force on one molecule be evaluated in O(N_k * n_selected) time by reusing a precomputed total
 * structure factor, instead of the O(N_k * N_atoms) full-system gradient.
 *
 * For a single-molecule move the caller supplies:
 *   - \p storedEik = S_old (the maintained structure factor) together with the current atom positions to obtain
 *     the force at the old configuration, or
 *   - \p storedEik = S_new (as produced by \ref energyDifferenceEwaldFourier in \c trialEik) together with the
 *     trial atom positions to obtain the force at the new configuration.
 *
 * Only the accumulated gradient stored in \p atomDynamics is updated; intramolecular self/exclusion corrections
 * are deliberately omitted because they cancel in the net (center-of-mass) force of a rigid translation.
 *
 * \param eik_x,eik_y,eik_z,eik_xy Scratch buffers for the exp(i k.r) recurrences (resized as needed).
 * \param storedEik The total structure factor S(k) of the whole system (framework + molecules).
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box.
 * \param components Component definitions. The selected molecule must have no bond dipoles.
 * \param atoms The atoms of the selected molecule at the configuration whose force is requested.
 * \param atomDynamics Per-atom gradient accumulator (size = atoms.size()).
 */
void computeEwaldFourierGradientSingleMolecule(std::vector<std::complex<double>>& eik_x,
                                               std::vector<std::complex<double>>& eik_y,
                                               std::vector<std::complex<double>>& eik_z,
                                               std::vector<std::complex<double>>& eik_xy,
                                               const EwaldStructureFactor& storedEik, const ForceField& forceField,
                                               const SimulationBox& simulationBox, std::span<const Component> components,
                                               std::span<const Atom> atoms,
                                               std::span<AtomDynamics> atomDynamics);

/**
 * \brief Computes the Ewald Fourier energy and its strain derivative.
 *
 * Calculates the Fourier-space part of the Ewald summation, including the strain derivative, which is necessary
 * for pressure and stress calculations in simulations involving variable cell shapes.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param storedEik Stored Fourier components of the system (unused).
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param frameworkComponents The framework components in the system.
 * \param components The molecular components in the system.
 * \param numberOfMoleculesPerComponent Number of molecules per component.
 * \param atomData Positions and properties of the atoms (updated with computed gradients).
 * \param netChargeFramework Net charge of the framework.
 * \param netChargePerComponent Net charges per component.
 * \return A pair containing the energy status and the strain derivative tensor.
 *
 * The net-charge correction (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)) is computed
 * internally from the wave-vector sum, so that it remains consistent with the current
 * simulation box; its contribution to the strain derivative is included.
 */
std::pair<EnergyStatus, double3x3> computeEwaldFourierEnergyStrainDerivative(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, const std::optional<Framework>& framework,
    const std::vector<Component>& components, const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<const Atom> atomData, std::span<AtomDynamics> atomDynamics, double netChargeFramework,
    std::vector<double> netChargePerComponent, std::span<const Atom> frameworkAtoms = {},
    std::span<AtomDynamics> frameworkDynamics = {});

/**
 * \brief Accepts a move by updating the stored Ewald Fourier components.
 *
 * Updates the stored Fourier components after a move is accepted by exchanging them with the trial arrays
 * already filled by the energy difference (no copy of the wave-vector sums).
 *
 * \param forceField The force field parameters.
 * \param storedEik The stored Fourier components to be updated.
 * \param trialEik The new Fourier components after the move.
 */
void acceptEwaldMove(const ForceField& forceField, EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik);

/**
 * \brief Computes the electric potential at molecule positions using the Ewald Fourier summation.
 *
 * Calculates the electrostatic potential at each atom's position due to the Fourier-space Ewald summation,
 * including contributions from the rigid framework.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param electricPotentialMolecules Output array to store the computed electric potentials for each molecule.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param components The molecular components in the system.
 * \param numberOfMoleculesPerComponent Number of molecules per component.
 * \param moleculeAtomPositions Positions and properties of the molecules' atoms.
 */
void computeEwaldFourierElectrostaticPotential(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, std::span<double> electricPotentialMolecules,
    const ForceField& forceField, const SimulationBox& simulationBox, const std::vector<Component>& components,
    std::span<const Atom> moleculeAtomPositions, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms);

/**
 * \brief Computes the electric field at molecule positions using the Ewald Fourier summation.
 *
 * Calculates the electrostatic field at each atom's position due to the Fourier-space Ewald summation,
 * including contributions from the rigid framework.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param fixedFrameworkStoredEik Precomputed Fourier components of the rigid framework.
 * \param storedEik Storage for the total Fourier components.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box parameters.
 * \param electricFieldMolecules Output array to store the computed electric fields for each molecule.
 * \param components The molecular components in the system.
 * \param numberOfMoleculesPerComponent Number of molecules per component.
 * \param atomData Positions and properties of the atoms (updated with computed fields).
 * \return The running energy containing the Ewald Fourier energy contributions.
 */
RunningEnergy computeEwaldFourierElectricField(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<double3> electricFieldMolecules,
    const std::vector<Component>& components, const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<Atom> atomData, double netChargeFramework = 0.0, const std::optional<Framework>& framework = std::nullopt,
    std::span<const Atom> frameworkAtoms = {}, EwaldStructureFactor* frameworkField = nullptr);

/**
 * \brief Computes the periodic Coulomb potential matrix used in charge equilibration.
 *
 * Fills the N x N matrix V (row-major) with the Ewald lattice sum of 1/|r_i - r_j + L| over all
 * periodic images L (with neutralizing background). The diagonal contains the interaction of a
 * site with its own periodic images (self/Wigner potential). The matrix is in units of
 * [1/Angstrom]; no Coulomb conversion factor is applied.
 *
 * The Ewald parameters (alpha and the number of wave vectors) are derived internally from the
 * simulation box, because charge equilibration runs during CIF-reading, before the force-field
 * Ewald parameters have been initialized. The real-space part uses the minimum-image convention
 * with a cutoff of half the smallest perpendicular box width; the Fourier part uses the same
 * exp(ik.r) recursion as the other Ewald routines and accumulates each wave vector as a
 * symmetric rank-2 update of the matrix.
 *
 * \param eik_x Preallocated vector to temporarily store exponential terms along x-axis.
 * \param eik_y Preallocated vector to temporarily store exponential terms along y-axis.
 * \param eik_z Preallocated vector to temporarily store exponential terms along z-axis.
 * \param eik_xy Preallocated vector to temporarily store exponential terms along xy-plane.
 * \param simulationBox The simulation box parameters.
 * \param atoms The atoms (only positions are used).
 * \param potentialMatrix Output buffer of size atoms.size() * atoms.size(), row-major.
 */
void computeEwaldFourierChargeEquilibrationPotentialMatrix(
    std::vector<std::complex<double>> &eik_x, std::vector<std::complex<double>> &eik_y,
    std::vector<std::complex<double>> &eik_z, std::vector<std::complex<double>> &eik_xy,
    const SimulationBox &simulationBox, std::span<const Atom> atoms, std::span<double> potentialMatrix);

}  // namespace Interactions
