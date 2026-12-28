module;

export module integrators_update;

import std;

import ewald_structure_factor;

import molecule;
import double3;
import atom;
import atom_dynamics;
import component;
import running_energy;
import simulationbox;
import forcefield;
import randomnumbers;
import interpolation_energy_grid;
import framework;
import thermostat;
import cross_links;
import polymer_links;

export namespace Integrators
{
/// SHAKE or RATTLE could not hold the constraints of a molecule within their iterations: the step was too large for
/// them. Molecular dynamics stops on it as on any other error. A hybrid Monte Carlo trajectory, whose time step is
/// adapted and not set, refuses the proposal.
struct ConstraintConvergenceError : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

/**
 * \brief Scales the velocities and orientation momenta of molecules.
 *
 * For rigid molecules the center-of-mass velocity and orientation momentum are scaled;
 * for flexible molecules the atomic velocities are scaled as well.
 *
 * \param moleculeData Span of molecules whose velocities are to be scaled.
 * \param moleculeAtomPositions Span of atoms corresponding to the molecules.
 * \param components Vector of component definitions.
 * \param scaling Pair of scaling factors for velocity and orientation momentum.
 * \param framework Optional framework definition.
 * \param frameworkDynamics Per-framework-atom velocities to scale for a flexible framework.
 */
void scaleVelocities(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                     std::span<AtomDynamics> moleculeDynamics, const std::vector<Component>& components,
                     std::pair<double, double> scaling, const std::optional<Framework>& framework = std::nullopt,
                     std::span<AtomDynamics> frameworkDynamics = {}, std::span<GroupState> groupData = {},
                     std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Removes total movable-system center-of-mass velocity.
 *
 * \param moleculeData Span of molecules whose velocities are to be scaled.
 * \param moleculeAtomPositions Span of atoms corresponding to the molecules.
 * \param components Vector of component definitions.
 * \param framework Optional framework definition.
 * \param frameworkAtomPositions Framework atoms used to obtain pseudo-atom masses.
 * \param frameworkDynamics Per-framework-atom velocities.
 * \param forceField Force field containing framework pseudo-atom masses.
 */
void removeCenterOfMassVelocityDrift(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                                     std::span<AtomDynamics> moleculeDynamics,
                                     const std::vector<Component>& components,
                                     const std::optional<Framework>& framework = std::nullopt,
                                     std::span<const Atom> frameworkAtomPositions = {},
                                     std::span<AtomDynamics> frameworkDynamics = {},
                                     const ForceField* forceField = nullptr, std::span<GroupState> groupData = {},
                                     std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Rebuilds the centre-of-mass position and velocity record of a flexible or semi-flexible molecule from its
 *        integration variables (rigid fragments and flexible atoms); the record is what the VACF, MSD and
 *        centre-of-mass routines read. A rigid molecule is left alone, its record is the integration variable.
 */
void syncNonRigidMoleculeCenterOfMass(Molecule& molecule, std::span<const Atom> atoms,
                                      std::span<const AtomDynamics> dynamics, const Component& component,
                                      std::span<const GroupState> groupData, std::size_t groupIndex);
/**
 * \brief Updates the positions of molecules based on their velocities.
 *
 * For rigid molecules the center-of-mass position is propagated; for flexible molecules
 * the atomic positions are the integration variables and are propagated directly.
 *
 * \param moleculeData Span of molecules whose positions are to be updated.
 * \param moleculeAtomPositions Span of atoms corresponding to the molecules.
 * \param components Vector of component definitions.
 * \param dt Time step for the update.
 * \param framework Optional framework definition.
 * \param frameworkAtomPositions Framework atoms to propagate when flexible.
 * \param frameworkDynamics Per-framework-atom velocities.
 */
void updatePositions(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                     std::span<const AtomDynamics> moleculeDynamics, const std::vector<Component>& components,
                     double dt, const std::optional<Framework>& framework = std::nullopt,
                     std::span<Atom> frameworkAtomPositions = {},
                     std::span<const AtomDynamics> frameworkDynamics = {}, std::span<GroupState> groupData = {},
                     std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Updates the velocities and orientation momenta of molecules based on gradients.
 *
 * For rigid molecules the center-of-mass velocity and orientation momentum are updated;
 * for flexible molecules the atomic velocities are updated from the atomic gradients.
 *
 * \param moleculeData Span of molecules whose velocities are to be updated.
 * \param moleculeAtomPositions Span of atoms corresponding to the molecules.
 * \param components Vector of component definitions.
 * \param dt Time step for the update.
 * \param framework Optional framework definition.
 * \param frameworkAtomPositions Framework atoms used to obtain pseudo-atom masses.
 * \param frameworkDynamics Per-framework-atom velocities and gradients.
 * \param forceField Force field containing framework pseudo-atom masses.
 */
void updateVelocities(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                      std::span<AtomDynamics> moleculeDynamics, const std::vector<Component>& components, double dt,
                      const std::optional<Framework>& framework = std::nullopt,
                      std::span<const Atom> frameworkAtomPositions = {},
                      std::span<AtomDynamics> frameworkDynamics = {}, const ForceField* forceField = nullptr,
                      std::span<GroupState> groupData = {}, std::span<GroupState> frameworkGroupData = {});

/**
 * \brief SHAKE, the position stage of RATTLE: moves the atoms of every molecule with distance constraints
 *        ('Component::distanceConstraints') back onto the constrained lengths after an unconstrained drift, and
 *        gives the velocities the matching correction.
 *
 * Called after the positions were advanced by 'dt' with the current velocities and before anything else changes
 * either: the bond vectors of before the drift, along which the constraint forces act, are rebuilt from the two
 * (r_ab - dt v_ab). This holds for the plain drift and for the cell propagation of a barostat with molecular
 * coupling alike, which moves a molecule as a whole and lets its atoms drift relative to the centre of mass.
 * The corrections conserve the momentum of the molecule, so its centre of mass is not moved.
 *
 * \throws std::runtime_error when a molecule does not converge in 'Component::constraintMaximumIterations'.
 */
void applyPositionConstraints(std::span<const Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                              std::span<AtomDynamics> moleculeDynamics, const std::vector<Component>& components,
                              double dt);

/**
 * \brief The velocity stage of RATTLE: removes the velocity components along the constrained distances of every
 *        molecule with distance constraints, so that the constraints are stationary. Called after the second
 *        half-kick of a step, and on freshly drawn velocities.
 *
 * \throws std::runtime_error when a molecule does not converge in 'Component::constraintMaximumIterations'.
 */
void applyVelocityConstraints(std::span<const Molecule> moleculeData, std::span<const Atom> moleculeAtomPositions,
                              std::span<AtomDynamics> moleculeDynamics, const std::vector<Component>& components);

/**
 * \brief Sets the velocities of one molecule from a velocity per atom [Angstrom/ps].
 *
 * A rigid molecule, and every rigid group of a semi-flexible one (its state in 'groupData' from 'groupIndex'),
 * takes the rigid motion with the momentum and the angular momentum of its atomic velocities; flexible atoms take
 * their velocity, less what the distance constraints of the molecule do not allow. The positions (and the
 * orientations of the rigid bodies) must be current.
 */
void setMoleculeVelocities(Molecule& molecule, std::span<const Atom> atoms, std::span<AtomDynamics> dynamics,
                           const Component& component, std::span<GroupState> groupData, std::size_t groupIndex,
                           std::span<const double3> velocities);

/**
 * \brief The Langevin thermostat: an exact Ornstein-Uhlenbeck step of all thermostatted velocities over 'dt',
 *        v -> c v + sqrt(1 - c^2) sqrt(k_B T / m) xi with c = exp(-friction dt) and xi a unit Gaussian.
 *
 * It acts on the centre-of-mass velocity and the body-frame angular velocity of rigid molecules, rigid groups and
 * rigid framework groups, and on the velocities of flexible atoms (of molecules and of the framework); what the
 * distance constraints of a molecule do not allow is taken out of the kicks again. The kinetic energy the step
 * adds is accumulated in 'Thermostat::langevinHeat'. A molecular-dynamics step applies it over half a time step
 * before and after the velocity-Verlet step, where the Nose-Hoover chain scales the velocities.
 */
void langevinVelocityStep(Thermostat& thermostat, double dt, std::span<Molecule> moleculeData,
                          std::span<const Atom> moleculeAtomPositions, std::span<AtomDynamics> moleculeDynamics,
                          const std::vector<Component>& components,
                          const std::optional<Framework>& framework = std::nullopt,
                          std::span<const Atom> frameworkAtomPositions = {},
                          std::span<AtomDynamics> frameworkDynamics = {}, const ForceField* forceField = nullptr,
                          std::span<GroupState> groupData = {}, std::span<GroupState> frameworkGroupData = {});

/// The velocity stage of RATTLE for the atoms of one molecule of 'component'.
void constrainMoleculeVelocities(const Component& component, std::span<const Atom> moleculeAtoms,
                                 std::span<AtomDynamics> moleculeDynamics);

/**
 * \brief Initializes the velocities according to the Boltzmann distribution
 *
 * Rigid molecules get a center-of-mass velocity and an orientation momentum; flexible
 * molecules get per-atom velocities (their molecule record is synchronized to the
 * center-of-mass velocity).
 *
 * \param random A random number generator
 * \param molecule The molecule to initialize the velocity of.
 * \param moleculeAtoms The atoms of the molecule (their current types give the atom masses of a flexible molecule).
 * \param moleculeDynamics The per-atom dynamics of the molecule.
 * \param component Component to get the inertiaVector
 * \param temperature Temperature to set velocities to.
 */
void initializeMoleculeVelocity(RandomNumber& random, Molecule& molecule, std::span<const Atom> moleculeAtoms,
                                std::span<AtomDynamics> moleculeDynamics, const Component& component,
                                double temperature);

/**
 * \brief Initializes one rigid group's center-of-mass velocity and orientation momentum from the
 *        Boltzmann distribution at the given temperature.
 */
void initializeGroupVelocity(RandomNumber& random, GroupState& state, const Fragment& group,
                             double temperature);

void initializeFrameworkGroupVelocity(RandomNumber& random, GroupState& state, const FrameworkGroup& group,
                                      double temperature);

void initializeVelocities(RandomNumber& random, std::span<Molecule> moleculeData,
                          std::span<Atom> moleculeAtomPositions, std::span<AtomDynamics> moleculeDynamics,
                          const std::vector<Component>& components, double temperature,
                          const std::optional<Framework>& framework = std::nullopt,
                          std::span<const Atom> frameworkAtomPositions = {},
                          std::span<AtomDynamics> frameworkDynamics = {}, const ForceField* forceField = nullptr,
                          std::span<GroupState> groupData = {}, std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Converts molecule positions and orientations into Cartesian atom positions.
 *
 * For rigid molecules the atom positions are reconstructed from the center of mass and
 * orientation. For flexible molecules the atomic positions are authoritative and the
 * molecule center-of-mass record is synchronized from them instead.
 *
 * \param moleculeData Span of molecules.
 * \param moleculeAtomPositions Span to store the resulting atom positions.
 * \param components Vector of component definitions.
 */
void createCartesianPositions(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                              const std::vector<Component>& components, std::span<const GroupState> groupData = {},
                              const std::optional<Framework>& framework = std::nullopt,
                              std::span<Atom> frameworkAtomPositions = {},
                              std::span<const GroupState> frameworkGroupData = {});

/**
 * \brief Performs second-order NoSquish free rotor integration.
 *
 * \param moleculeData Span of molecules to be updated.
 * \param components Vector of component definitions.
 * \param dt Time step for the integration.
 */
void noSquishFreeRotorOrderTwo(std::span<Molecule> moleculeData, const std::vector<Component>& components, double dt,
                               std::span<GroupState> groupData = {}, const std::optional<Framework>& framework = std::nullopt,
                               std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Updates center of mass velocities and orientation momenta of molecules.
 *
 * \param moleculeData Span of molecules to be updated.
 * \param moleculeAtomPositions Span of atom positions corresponding to the molecules.
 * \param components Vector of component definitions.
 */
void updateCenterOfMassAndQuaternionVelocities(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                                               std::span<const AtomDynamics> moleculeDynamics,
                                               const std::vector<Component>& components,
                                               std::span<GroupState> groupData = {});

/**
 * \brief Updates gradients of center of mass and orientation for molecules.
 *
 * \param moleculeData Span of molecules to be updated.
 * \param moleculeAtomPositions Span of atom positions corresponding to the molecules.
 * \param components Vector of component definitions.
 */
void updateCenterOfMassAndQuaternionGradients(std::span<Molecule> moleculeData, std::span<Atom> moleculeAtomPositions,
                                              std::span<const AtomDynamics> moleculeDynamics,
                                              const std::vector<Component>& components,
                                              std::span<GroupState> groupData = {},
                                              const std::optional<Framework>& framework = std::nullopt,
                                              std::span<const AtomDynamics> frameworkDynamics = {},
                                              std::span<GroupState> frameworkGroupData = {});

/**
 * \brief Gradients of an energy the force field does not hold (the MBX many-body potentials).
 *
 * Called by 'updateGradients' with the atoms of the molecules, after the gradients of the force field: adds its
 * gradients to the dynamics and returns its energy.
 */
using AdditionalGradients = std::function<RunningEnergy(std::span<const Atom>, std::span<AtomDynamics>)>;

/**
 * \brief Updates gradients and computes energies due to interactions.
 *
 * \param moleculeAtomPositions Span of molecule atom positions.
 * \param frameworkAtomPositions Span of framework atom positions.
 * \param forceField Force field parameters.
 * \param simulationBox Simulation box parameters.
 * \param components Vector of component definitions.
 * \param eik_x Vector of complex exponentials in x-direction.
 * \param eik_y Vector of complex exponentials in y-direction.
 * \param eik_z Vector of complex exponentials in z-direction.
 * \param eik_xy Vector of complex exponentials in xy-plane.
 * \param fixedFrameworkStoredEik Stored complex exponentials for the fixed framework.
 * \param numberOfMoleculesPerComponent Vector of molecule counts per component.
 * \return The total running energy computed from interactions.
 */
RunningEnergy updateGradients(
    std::span<const Molecule> moleculeData, std::span<const Atom> moleculeAtomPositions,
    std::span<AtomDynamics> moleculeDynamics, std::span<const Atom> frameworkAtomPositions, const ForceField& forceField,
    const SimulationBox& simulationBox, const std::vector<Component>& components,
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& trialEik,
    EwaldStructureFactor& fixedFrameworkStoredEik,
    const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids,
    const std::vector<std::size_t> numberOfMoleculesPerComponent,
    const std::optional<Framework>& framework = std::nullopt,
    std::span<AtomDynamics> frameworkDynamics = {}, const CrossLinkTable* crossLinks = nullptr,
    PolymerLinkTable* polymerLinks = nullptr, const AdditionalGradients& additionalGradients = {});
}  // namespace Integrators
