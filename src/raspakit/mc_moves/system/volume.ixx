module;

export module mc_moves_volume;

import std;

import int3;
import double3;
import randomnumbers;
import running_energy;
import atom;
import molecule;
import simulationbox;
import ewald_structure_factor;
import system;

export namespace MC_Moves
{
/**
 * \brief The state of a system a volume move changes, saved before the trial box is applied and restored
 * when the move is rejected (see 'applyTrialVolume').
 */
struct SavedVolumeState
{
  SimulationBox box;
  std::vector<Molecule> molecules;
  std::vector<Atom> atoms;
  EwaldStructureFactor storedEik;
  EwaldStructureFactor fixedFrameworkStoredEik;  ///< The rigid framework's sums belong to the old reciprocal mesh.
  std::vector<double3> electricField;            ///< Only when the force field computes polarization.
  double cutOffFrameworkVDW;
  double cutOffMoleculeVDW;
  double cutOffCoulomb;
  double ewaldAlpha;
  int3 numberOfWaveVectors;
  std::size_t reciprocalIntegerCutOffSquared;
  double reciprocalCutOffSquared;
};

SavedVolumeState saveVolumeState(const System& system);

/// Centres of mass that carry a factor V in the weight of a volume move: every record in 'moleculeData',
/// including the reserved fractional slots, except the switched-off placeholders of the serial Gibbs CFCMC swap
/// in the box that does not hold the fractional molecule of their component (each component on its own, see
/// 'System::containsTheFractionalMoleculeOfComponent'). The configuration-space Jacobian is (V_new / V_old)^n
/// with this n; loadings and TMMC keep using the integer count.
///
/// A placeholder is scaled with the box but its position is not a coordinate of the state: it is drawn anew
/// whenever the fractional molecule moves into its box, and that move weighs the two boxes V_B / V_A, one volume
/// factor for the fractional molecule in the box that holds it. Counting the placeholder as well gave the other
/// box a volume factor too: the two moves then aim at different distributions (no weight of the box that holds
/// the fractional molecule satisfies both), and the box volumes drifted toward the box with the placeholder.
[[nodiscard]] inline double numberOfScaledMolecules(const System& system)
{
  std::size_t count = system.moleculeData.size();
  for (std::size_t componentId = 0;
       componentId < system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size(); ++componentId)
  {
    if (!system.containsTheFractionalMolecule(componentId))
    {
      count -= std::min(count, system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId]);
    }
  }
  return static_cast<double>(count);
}

/**
 * \brief Applies a trial box to the system and returns the exact total energy of the resulting configuration.
 *
 * The molecules are translated rigidly so that their centres of mass keep their fractional positions
 * ('System::scaledCenterOfMassPositions'); the automatic cut-offs and the Ewald parameters are re-derived for
 * the new box ('initializeAutomaticCutOff' followed by 'initializeEwaldParameters', as every driver does at
 * stage entry: with a user-fixed Coulomb cut-off the number of wave vectors still follows the box). The energy
 * is a full recomputation ('System::computeTotalEnergies'), so it carries every term the running energy
 * carries -- inter-molecular, tail, Ewald, intra-molecular, cross-links, polymer links, external field and
 * polarization -- and the stored Ewald structure factors and electric field describe the trial configuration
 * afterwards. A rejected move restores all of that with 'restoreVolumeState'.
 *
 * Nothing is returned for a trial with an overlap, which the move refuses outright: a pair of the trial above
 * 'ForceField::energyOverlapCriteria' (molecule-molecule or framework-molecule) or an atom outside the confining
 * geometry of an external field, the configurations a move of a single molecule can neither enter nor leave. The
 * test is on the pairs; the totals of a pair family grow with the system and pass the criterion in a dense or
 * ionic system without any overlap. The state is the trial state either way and is restored by the caller.
 *
 * With MBX and 'classicalEnergy' the energy is the one of the classical force field, which a volume move with
 * delayed acceptance proposes with ('System::computeClassicalEnergies').
 */
std::optional<RunningEnergy> applyTrialVolume(System& system, const SimulationBox& newBox, bool classicalEnergy = false,
                                              std::span<double> mbxTerms = {});

void restoreVolumeState(System& system, const SavedVolumeState& saved);

/// Protect a live configuration while a move evaluates an in-place proposal.
template<class Restore>
struct RestoreOnException
{
  Restore restore;
  int pending{std::uncaught_exceptions()};

  ~RestoreOnException()
  {
    if (std::uncaught_exceptions() > pending) restore();
  }
};

/// Whether every user-fixed cut-off still fits the minimum-image convention of the trial box (at most half of
/// its smallest perpendicular width); the automatic cut-offs follow the box. A trial box that does not fit is
/// refused before its energy is evaluated, as a compression or shear of the cell would otherwise sample pair
/// energies beyond the minimum image.
bool volumeTrialBoxFitsCutOffs(const System& system, const SimulationBox& newBox);

/**
 * \brief Performs a volume move in a Monte Carlo simulation.
 *
 * Attempts to change the system volume by a random amount, scaling the simulation box and molecule positions
 * accordingly. Computes the new energies and decides whether to accept the move based on the Metropolis criterion.
 *
 * \param random A random number generator.
 * \param system The simulation system to modify.
 * \return The new total energy if the move is accepted; std::nullopt otherwise.
 */
std::optional<RunningEnergy> volumeMove(RandomNumber& random, System& system);

/**
 * \brief The work of the imposed pressure tensor for a change of the box lengths in the anisotropic volume move.
 *
 * The move samples the constant-stress enthalpy (Parrinello and Rahman, J. Appl. Phys. 52, 7182 (1981))
 *
 *   H(L) = U + p V + V_0 sum_a (p_aa - p) (L_a / L_a^0 - 1)
 *
 * with p = (p_xx + p_yy + p_zz) / 3 the hydrostatic part of the pressure tensor and the deviatoric part acting
 * as a constant tension on each pair of box faces, measured relative to the reference cell h_0
 * ('System::referenceSimulationBox', volume V_0 and lengths L_a^0). The returned value is the difference of the
 * pressure terms of H between the new and the old box, i.e. an exact difference of a state function, so that the
 * acceptance rule obeys detailed balance. For a hydrostatic pressure tensor it reduces to p (V_new - V_old).
 *
 * The earlier first-order form V_old sum_a p_aa (s_a - 1) is not a state function: the forward and reverse
 * works do not cancel (even for a hydrostatic tensor it differs from p dV at second order) and the resulting
 * chain samples no equilibrium ensemble.
 */
double anisotropicPressureWork(const System& system, const SimulationBox& oldBox, const SimulationBox& newBox);

/**
 * \brief The energy change of an accepted volume move: the recomputed energies of the trial box minus the
 *        running energies, with the kinetic and thermostat terms left where they are.
 *
 * The recomputation holds potential terms only. Subtracting the running energies as a whole took the kinetic and
 * thermostat energies an accepted hybrid Monte Carlo move had left there away again, with the velocities still
 * in the system.
 */
RunningEnergy volumeEnergyDifference(RunningEnergy newTotalEnergy, const RunningEnergy& oldTotalEnergy);

/**
 * \brief Performs an anisotropic volume move with independent pressures along a, b, and c.
 *
 * Scales each lattice vector length independently (the angles are kept) and accepts with the constant-stress
 * enthalpy of 'anisotropicPressureWork'.
 */
std::optional<RunningEnergy> anisotropicVolumeMove(RandomNumber& random, System& system);
}  // namespace MC_Moves
