module;

export module interactions_external_field;

import std;

import double3;
import double3x3;
import atom;
import running_energy;
import energy_status;
import simulationbox;
import forcefield;
import component;
import interpolation_energy_grid;

export namespace Interactions
{
/// The energy of the analytic potential energy surface at 'position', evaluated at 'position' plus
/// ForceField::potentialEnergySurfaceOrigin as in the interpolation grid. Zero for the types without a surface
/// energy (the confining geometries, and a field that only exists as a grid).
[[nodiscard]] double analyticExternalFieldEnergy(const ForceField &forceField, const double3 &position);

/// Whether 'position' lies within the rectangular channel along 'axisBegin -> axisEnd', of half-width
/// 'halfWidth' and half-height 'halfHeight'. 'first' and 'second' (0 = x, 1 = y, 2 = z) are the Cartesian axes
/// whose cross products with the channel axis give the two directions the position is measured along: (y, z) for
/// a channel along x, (z, x) along y and (x, y) along z, so that in an orthorhombic cell the width is the extent
/// along z, x and y, and the height the extent along y, z and x, respectively. The two directions are made
/// orthonormal and perpendicular to the channel, so that the cross-section is the same rectangle whatever the
/// direction of the cell vector the channel runs along.
[[nodiscard]] bool insideRectangularChannel(const double3 &position, const double3 &axisBegin,
                                            const double3 &axisEnd, std::size_t first, std::size_t second,
                                            double halfWidth, double halfHeight);

/**
 * \brief Computes the external field energy contribution for the system.
 *
 * Calculates the energy contribution from an external field acting on a set of atoms,
 * updating the running energy status accordingly.
 *
 * \param hasExternalField Flag indicating if the external field is active.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box containing the atoms.
 * \param moleculeAtoms A span of atoms to compute the energy for.
 * \param energyStatus The running total of energies to be updated.
 */
void computeExternalFieldEnergy(bool hasExternalField, const ForceField &forceField, const SimulationBox &simulationBox,
                                std::span<const Atom> moleculeAtoms, RunningEnergy &energyStatus,
                                const std::optional<InterpolationEnergyGrid> &externalFieldGrid,
                                bool *overlap = nullptr) noexcept;

/**
 * \brief Computes the tail correction for the external field energy.
 *
 * Calculates the tail corrections for the external field energy, accounting for
 * interactions beyond the cutoff distance.
 *
 * \param hasExternalField Flag indicating if the external field is active.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box containing the atoms.
 * \param moleculeAtoms A span of atoms to compute the tail energy for.
 * \param energyStatus The running total of energies to be updated.
 */
void computeExternalFieldTailEnergy(bool hasExternalField, const ForceField &forceField,
                                    const SimulationBox &simulationBox, std::span<const Atom> moleculeAtoms,
                                    RunningEnergy &energyStatus) noexcept;

/**
 * \brief Computes the difference in external field energy between two states.
 *
 * Calculates the energy difference due to an external field when atoms have moved or changed,
 * which is useful for evaluating Monte Carlo moves. Returns an optional RunningEnergy,
 * which is `std::nullopt` if a new position lies outside a confining geometry. The field
 * couples through the VDW scaling of the atoms (U = scalingVDW * U_ext, dU/dlambda factor U_ext),
 * so lambda changes of a fractional molecule at a fixed position carry an energy difference.
 *
 * \param hasExternalField Flag indicating if the external field is active.
 * \param forceField The force field parameters.
 * \param simulationBox The simulation box containing the atoms.
 * \param newatoms A span of new atom positions and properties.
 * \param oldatoms A span of old atom positions and properties.
 * \return An optional RunningEnergy containing the energy difference, or `std::nullopt` if overlap occurs.
 */
[[nodiscard]] std::optional<RunningEnergy> computeExternalFieldEnergyDifference(
    bool hasExternalField, const ForceField &forceField, const SimulationBox &simulationBox,
    const std::optional<InterpolationEnergyGrid> &externalFieldInterpolationGrid,
    std::span<const Atom> newatoms, std::span<const Atom> oldatoms) noexcept;

}  // namespace Interactions
