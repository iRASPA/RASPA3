module;

module mc_moves_hybridmc;

import std;

import finite_value;
import mc_moves_acceptance;

import ewald_structure_factor;

import running_energy;
import randomnumbers;
import system;
import atom;
import atom_dynamics;
import molecule;
import component;
import integrators;
import integrators_update;
import integrators_compute;
import thermostat;
import interactions_ewald;
import interactions_intermolecular;
import interactions_framework_molecule;
import mc_moves_move_types;
import mc_moves_cputime;
import forcefield;
import mc_moves_volume;
import simulationbox;
import double3;
import spatial_decomposition_settings;
import force_engine;
import spatial_decomposition_integrator;

namespace
{
/// The force engine kept in 'System::hybridMCForceEngine' between moves, with what it was built for: a change of
/// the atom count (swap moves) or of the system it belongs to (a copied System shares the pointer) rebuilds it; a
/// changed box is handled by the engine itself.
struct HybridMCEngine
{
  ForceEngine engine;
  const System* owner{nullptr};
  std::size_t numberOfAtoms{0};
  // A change of species can change the dipole topology even at fixed molecule and atom counts.
  std::vector<std::size_t> composition;
  /// The Verlet skin the engine was built with (clamped to the box of that moment, see 'settingsFor').
  double verletSkin{0.0};

  HybridMCEngine(const System& system, const SpatialDecompositionSettings& settings)
      : engine(settingsFor(system, settings)), verletSkin(settingsFor(system, settings).verletSkin)
  {
  }

  /// The move integrates on the host (the state is reset between the short trajectories and restored on
  /// rejection), the engine supplies the forces only. The Verlet skin is clamped to what the box allows (the MC
  /// cutoffs are often exactly half the box, which leaves no room for the MD default): the trajectories are short,
  /// so the extra list rebuilds of a thin skin cost little.
  static SpatialDecompositionSettings settingsFor(const System& system, SpatialDecompositionSettings settings)
  {
    settings.resident = false;
    double cutoff = system.forceField.cutOffMoleculeVDW;
    if (system.forceField.useCharge) cutoff = std::max(cutoff, system.forceField.cutOffCoulomb);
    const double3 widths = system.simulationBox.perpendicularWidths();
    const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z});
    settings.verletSkin = std::clamp(halfWidth - cutoff - 1.0e-9 * halfWidth, 0.0, settings.verletSkin);
    return settings;
  }
};

/// The engine for this system, (re)initialised when needed; nullptr when the engine does not cover the system (the
/// move then takes the exact path, and stays on it).
HybridMCEngine* hybridMCEngine(System& system)
{
  if (!system.hybridMCUseForceEngine || system.numberOfHybridMCSteps == 0) return nullptr;
  // the engine knows the force field only: the MBX gradients come with the exact path
  if (system.usesMBX() || system.framework) return nullptr;
  std::string reason;
  if (!ForceEngine::supports(system, reason))
  {
    system.hybridMCUseForceEngine = false;
    system.hybridMCForceEngine.reset();
    return nullptr;
  }

  std::shared_ptr<HybridMCEngine> holder = std::static_pointer_cast<HybridMCEngine>(system.hybridMCForceEngine);
  // The skin was clamped to the box the engine was built for. A volume move (or the automatic cut-offs re-derived
  // after one) can leave less room than that: cutoff + skin then exceeds half the box and the engine threw at its
  // next list update. An engine whose skin no longer fits is rebuilt for the box as it is now.
  const double fittingSkin = HybridMCEngine::settingsFor(system, system.forceEngineSettings).verletSkin;
  if (!holder || holder->owner != &system || holder->verletSkin > fittingSkin)
  {
    holder = std::make_shared<HybridMCEngine>(system, system.forceEngineSettings);
    system.hybridMCForceEngine = holder;
  }
  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  if (!holder->engine.initialized() || holder->owner != &system || holder->numberOfAtoms != numberOfAtoms ||
      holder->composition != system.numberOfMoleculesPerComponent)
  {
    try
    {
      holder->engine.initialize(system);
    }
    catch (const std::exception& e)
    {
      // the engine refuses the system (e.g. the box is too small for the cutoff): the exact path from here on
      std::print(std::cerr, "[Hybrid MC]: force engine unavailable, using the exact integrator: {}", e.what());
      system.hybridMCUseForceEngine = false;
      system.hybridMCForceEngine.reset();
      return nullptr;
    }
    holder->owner = &system;
    holder->numberOfAtoms = numberOfAtoms;
    holder->composition = system.numberOfMoleculesPerComponent;
  }
  return holder.get();
}

/// The configurations a trajectory may not end in: a molecule inside a blocking pocket of its component, or a
/// declared chiral centre that the trajectory inverted (a hard constraint, which every move that changes a
/// molecule's internal geometry enforces).
bool trajectoryEndsInRefusedConfiguration(const System& system, std::span<const Molecule> molecules,
                                          std::span<const Atom> atoms)
{
  std::size_t offset = 0;
  for (const Molecule& molecule : molecules)
  {
    const Component& component = system.components[molecule.componentId];
    const std::span<const Atom> moleculeAtoms = atoms.subspan(offset, molecule.numberOfAtoms);
    if (system.insideBlockedPockets(component, moleculeAtoms) ||
        !component.intraMolecularPotentials.preservesChiralCenters(moleculeAtoms))
    {
      return true;
    }
    offset += molecule.numberOfAtoms;
  }
  return false;
}

/**
 * \brief Integrates a trajectory of 'steps' steps; nothing when it has diverged.
 *
 * A time step too large for the forces (atoms close together) takes velocities and positions beyond the range of a
 * double. Such a trajectory is a proposal that is refused, not an error: the run goes on, and the adaptive step size
 * becomes smaller. The comparisons of the Metropolis test can not refuse it, since -ffast-math assumes that these
 * values do not occur. The energies are looked at after every step, before the next one uses the positions. A cell
 * list refuses a position that is not finite with an exception: that one means the same. So does SHAKE or RATTLE
 * that can not hold the constraints at this time step, with positions that are still finite: the run stopped on it,
 * although the step size of the move is adapted and not set. Every other exception is passed on.
 */
std::optional<RunningEnergy> integrateTrajectory(std::size_t steps, RunningEnergy energy,
                                                 std::span<const Atom> moleculeAtoms,
                                                 std::span<const Atom> frameworkAtoms, auto&& step)
{
  const auto positionsAreFinite = [&]
  {
    const auto finite = [](const Atom& atom)
    {
      return isFiniteValue(atom.position.x) && isFiniteValue(atom.position.y) && isFiniteValue(atom.position.z);
    };
    return std::ranges::all_of(moleculeAtoms, finite) && std::ranges::all_of(frameworkAtoms, finite);
  };
  for (std::size_t i = 0; i < steps; ++i)
  {
    try
    {
      energy = step();
    }
    catch (const Integrators::ConstraintConvergenceError&)
    {
      return std::nullopt;
    }
    catch (const std::exception&)
    {
      if (positionsAreFinite()) throw;
      return std::nullopt;
    }
    if (!isFiniteValue(energy.potentialEnergy()) || !isFiniteValue(energy.kineticEnergy())) return std::nullopt;
  }
  if (!positionsAreFinite()) return std::nullopt;
  return energy;
}

/**
 * \brief The hybrid MC move with the trajectory integrated by the spatial-decomposition force engine, on the
 * system's own arrays (restored on rejection).
 *
 * The acceptance is exact: velocity Verlet is time-reversible and volume-preserving for any force that depends on
 * the positions only, so the engine forces (cell lists, particle-mesh Ewald, optionally mixed precision) make a
 * valid proposal, and the Metropolis test uses the exact Hamiltonian, U_exact + K, with both U_exact(old) and
 * U_exact(new) a full recomputation (System::computeTotalEnergies, which also refreshes the stored Ewald
 * structure factors for the configuration it evaluates).
 */
std::optional<RunningEnergy> hybridMCMoveWithEngine(RandomNumber& random, System& system, ForceEngine& engine,
                                                    double dt, bool removeDrift)
{
  const Move::Types move = Move::Types::HybridMC;

  // the rigid-group states of the semi-flexible molecules follow the (authoritative) atom positions, which the
  // other moves change without updating them
  system.initializeGroupData();

  // the state restored on rejection (the move integrates in place)
  const std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  const std::span<AtomDynamics> dynamicsData = system.spanOfMoleculeDynamics();
  const std::span<GroupState> groupDataSpan = system.spanOfGroupData();
  const std::vector<Atom> savedAtoms(atomData.begin(), atomData.end());
  const std::vector<AtomDynamics> savedDynamics(dynamicsData.begin(), dynamicsData.end());
  const std::vector<Molecule> savedMolecules(system.moleculeData);
  const std::vector<GroupState> savedGroups(groupDataSpan.begin(), groupDataSpan.end());
  const double savedTimeStep = system.timeStep;
  // Recompute the exact Hamiltonian, including direct polarization, at both endpoints even
  // when the trajectory uses mesh forces or mixed precision.
  const std::chrono::steady_clock::time_point time_old_energy = std::chrono::steady_clock::now();
  const RunningEnergy oldEnergy = system.computeTotalEnergies();
  // 'computeTotalEnergies' refreshes the stored Ewald structure factors and the electric field for the configuration
  // it evaluates: the state to restore on rejection is the one it just left, not the one before it
  const EwaldStructureFactor savedStoredEik(system.storedEik);
  std::vector<double3> savedElectricField;
  if (system.forceField.computePolarization)
  {
    const std::span<const double3> electricField = system.spanOfMoleculeElectricField();
    savedElectricField.assign(electricField.begin(), electricField.end());
  }
  system.mc_moves_cputime[move][Move::Timing::Energy] += (std::chrono::steady_clock::now() - time_old_energy);

  const auto restoreSavedConfiguration = [&]
  {
    std::copy(savedAtoms.begin(), savedAtoms.end(), atomData.begin());
    std::copy(savedDynamics.begin(), savedDynamics.end(), dynamicsData.begin());
    std::copy(savedGroups.begin(), savedGroups.end(), groupDataSpan.begin());
    system.moleculeData = savedMolecules;
    system.storedEik = savedStoredEik;
    system.mobileFrameworkFieldEik.clear();
    if (system.forceField.computePolarization)
    {
      std::copy(savedElectricField.begin(), savedElectricField.end(), system.spanOfMoleculeElectricField().begin());
    }
    system.timeStep = savedTimeStep;
    // the molecule cell list was rebuilt by 'computeTotalEnergies' for the rejected trial positions
    system.invalidateCellList();
  };
  // an NVE proposal: no thermostat along the trajectory
  std::optional<Thermostat> savedThermostat = std::exchange(system.thermostat, std::nullopt);
  system.timeStep = dt;

  bool thermostatRestored = false;
  const MC_Moves::RestoreOnException rollback{[&]
  {
    if (!thermostatRestored) system.thermostat = std::move(savedThermostat);
    restoreSavedConfiguration();
  }};

  // Boltzmann velocities (the reference energy carries their kinetic energy); a bulk fluid has a free lab frame
  Integrators::initializeVelocities(random, system.moleculeData, atomData, dynamicsData, system.components,
                                    system.temperature, std::nullopt, {}, {}, &system.forceField, groupDataSpan);
  // Total momentum is conserved along this trajectory (no rigid framework, no external field, no mesh forces).
  // Removing the centre-of-mass velocity puts the draw on the P = 0 hyperplane, which the reverse move then shares;
  // it is done only when the system counts that constraint in its degrees of freedom (not for a single atom or a
  // single rigid molecule, which would otherwise never translate and report a translational temperature of zero).
  if (removeDrift)
  {
    Integrators::removeCenterOfMassVelocityDrift(system.moleculeData, atomData, dynamicsData, system.components,
                                                 std::nullopt, {}, {}, &system.forceField, groupDataSpan);
  }
  const double initialKinetic =
      Integrators::computeTranslationalKineticEnergy(system.moleculeData, atomData, dynamicsData, system.components,
                                                     std::nullopt, {}, {}, &system.forceField, groupDataSpan) +
      Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, groupDataSpan);

  // the forces for the first half-kick, then the trajectory
  const std::chrono::steady_clock::time_point time_begin = std::chrono::steady_clock::now();
  engine.computeGradients(system, false);
  Integrators::updateCenterOfMassAndQuaternionGradients(system.moleculeData, atomData, dynamicsData, system.components,
                                                        groupDataSpan);
  const std::optional<RunningEnergy> trajectoryEnergy =
      integrateTrajectory(system.numberOfHybridMCSteps, RunningEnergy{}, atomData, {},
                          [&] { return SpatialDecompositionIntegrator::engineVelocityVerlet(system, engine); });
  const std::chrono::steady_clock::time_point time_end = std::chrono::steady_clock::now();
  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_statistics.addConstructed(move);
  system.thermostat = std::move(savedThermostat);
  thermostatRestored = true;

  if (!trajectoryEnergy)
  {
    restoreSavedConfiguration();
    // Its lists were made for the positions of the diverged trajectory: the next move starts with a new engine.
    system.hybridMCForceEngine.reset();
    return std::nullopt;
  }

  if (trajectoryEndsInRefusedConfiguration(system, system.moleculeData, atomData))
  {
    restoreSavedConfiguration();
    return std::nullopt;
  }

  const double finalKinetic = trajectoryEnergy->kineticEnergy();
  // the exact energy of the new configuration (this also refreshes the stored Ewald structure factors)
  const std::chrono::steady_clock::time_point time_energy = std::chrono::steady_clock::now();
  bool overlap = false;
  RunningEnergy finalEnergy = system.computeTotalEnergies(&overlap);
  system.mc_moves_cputime[move][Move::Timing::Energy] += (std::chrono::steady_clock::now() - time_energy);
  const double deltaH = (finalEnergy.potentialEnergy() + finalKinetic) - (oldEnergy.potentialEnergy() + initialKinetic);

  // a configuration a CBMC move could not retrace (a pair above the overlap criterion, an atom outside a
  // confining wall) is refused as the volume move refuses it; the test is on the pairs, not on the totals
  if (!overlap && isFiniteValue(finalEnergy.potentialEnergy()) &&
      random.uniform() < MC_Moves::boundedExp(-system.beta * deltaH))
  {
    system.mc_moves_statistics.addAccepted(move);
    if (system.framework && system.framework->hasMobileAtoms())
    {
      system.maybeRebuildEnergyBiasGridsAfterFrameworkMove();
    }
    // the adaptive HMC step size is a property of the move, not of the system (the MD drivers read 'timeStep')
    system.timeStep = savedTimeStep;
    finalEnergy.translationalKineticEnergy = trajectoryEnergy->translationalKineticEnergy;
    finalEnergy.rotationalKineticEnergy = trajectoryEnergy->rotationalKineticEnergy;
    if (system.writeEnergyLog)
    {
      std::array<double, 7> terms{};
      if (system.usesMBX()) (void)system.mbxEnergy(0, {}, {}, &terms);
      system.writeAcceptedEnergyLog("hybrid_mc", std::numeric_limits<std::size_t>::max(), finalEnergy,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    finalEnergy.potentialEnergy() - oldEnergy.potentialEnergy(),
                                    std::min(1.0, MC_Moves::boundedExp(-system.beta * deltaH)));
    }
    return finalEnergy;
  }

  restoreSavedConfiguration();
  return std::nullopt;
}
}  // namespace

std::string MC_Moves::hybridMCForceEngineReport(const System& system)
{
  const std::shared_ptr<HybridMCEngine> holder = std::static_pointer_cast<HybridMCEngine>(system.hybridMCForceEngine);
  if (!holder || !holder->engine.initialized()) return {};
  return std::format("Hybrid MC: {}{}\n", holder->engine.writeStatus(), holder->engine.writeTimings());
}

std::optional<RunningEnergy> MC_Moves::hybridMCMove(RandomNumber& random, System& system)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::HybridMC;

  system.mc_moves_statistics.addTrial(move);

  // the trajectory is molecular dynamics, with the same limits (tested at every move: a reaction or an identity
  // change can bring in molecules of a component that had none): a site without mass outside a rigid group is
  // never kicked while the drift removal and the constraints move around it, and a body without mass draws its
  // velocity with a division by zero
  if (const std::optional<std::string> reason = system.masslessFlexibleSiteReason())
  {
    throw std::runtime_error(std::format("[Hybrid MC]: the trajectory can not integrate {}\n", reason.value()));
  }

  const bool flexibleFramework = system.framework && !system.framework->rigid;
  const bool hasMovableFramework = flexibleFramework && system.framework->hasMobileAtoms();
  // the framework limits of molecular dynamics hold for the trajectory as well: FIXED bonds and FIXED/RIGID bends
  // between flexible atoms are not held (no energy, no force, no SHAKE), and the periodic-image pair list of a
  // cell narrower than twice the cutoff is not rebuilt along the trajectory
  system.requireSupportedFrameworkDynamicsConstraints();

  // The total momentum is conserved along the trajectory of a bulk fluid or of a flexible framework without Fixed
  // atoms (the lab frame is free). The centre-of-mass velocity is removed from the drawn velocities by the same rule
  // the MD drivers use, 'System::conservesCenterOfMassMomentum', so that the removal matches the constraint
  // subtracted from the translational degrees of freedom: a single atom or a single rigid molecule keeps its
  // centre-of-mass velocity (it is free to translate, and its three degrees of freedom are counted). Not removing the
  // drift is always a valid proposal; a rigid framework, the Fixed atoms of a mixed one, or an external field pin the
  // lab frame and the momentum is left intact.
  const bool momentumIsConserved = system.conservesCenterOfMassMomentum();

  // Reject when there is nothing to propagate: no molecules without mobile framework atoms.
  if (!hasMovableFramework && system.moleculeData.empty()) return std::nullopt;

  // The removal needs forces that conserve the momentum, and the forces of a mesh do not: the PPPM mesh of the
  // engine and the PME meshes of MBX leave a small net force. The trajectory then ends off the P = 0 hyperplane, at
  // momenta the reverse move can not draw, and the centre-of-mass kinetic energy it gained was added to the energy
  // difference of the acceptance. The velocities of such a trajectory keep their drift.
  const bool engineForcesConserveMomentum = !system.forceField.usesEwaldFourier();
  const bool exactForcesConserveMomentum = !system.usesMBX();

  if (HybridMCEngine* engineHolder = hybridMCEngine(system))
  {
    return hybridMCMoveWithEngine(random, system, engineHolder->engine, system.mc_moves_statistics.getMaxChange(move),
                                  momentumIsConserved && engineForcesConserveMomentum);
  }

  // all copied data: moleculeData, moleculeAtomPositions, moleculeDynamics,
  //                  frameworkAtomPositions/frameworkDynamics (flexible), thermostat, dt
  // all const data: components, forcefield, simulationbox, numberofmoleculespercomponents,
  //                 fixedFrameworkStoredEik (rigid framework only)
  // all scratch data: eik_x, eik_y, eik_z, eik_xy
  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  std::vector<Atom> moleculeAtomPositions(atomData.begin(), atomData.end());

  std::span<AtomDynamics> dynamicsData = system.spanOfMoleculeDynamics();
  std::vector<AtomDynamics> moleculeDynamics(dynamicsData.begin(), dynamicsData.end());

  std::vector<Molecule> moleculeData(system.moleculeData);

  // Rigid-body state for every rigid group of every semi-flexible molecule, derived from the current
  // (authoritative) atom positions. Integrated on this local copy and committed on acceptance.
  std::vector<GroupState> groupData;
  {
    std::size_t atomIndex{};
    for (const Molecule& molecule : moleculeData)
    {
      const Component& component = system.components[molecule.componentId];
      if (component.isSemiFlexible())
      {
        std::span<const Atom> span = std::span(&moleculeAtomPositions[atomIndex], molecule.numberOfAtoms);
        for (std::size_t g = 0; g != component.fragmentGraph.fragments.size(); ++g)
        {
          if (component.fragmentGraph.fragments[g].isRigidBody())
          {
            groupData.push_back(component.deriveFragmentState(g, span));
          }
        }
      }
      atomIndex += molecule.numberOfAtoms;
    }
  }
  std::span<GroupState> groupDataSpan(groupData);

  std::span<Atom> frameworkAtomData = system.spanOfFrameworkAtoms();
  std::vector<Atom> frameworkAtomPositions;
  std::span<AtomDynamics> frameworkDynamicsData = system.spanOfFrameworkDynamics();
  std::vector<AtomDynamics> frameworkDynamics;
  if (flexibleFramework)
  {
    frameworkAtomPositions.assign(frameworkAtomData.begin(), frameworkAtomData.end());
    frameworkDynamics.assign(frameworkDynamicsData.begin(), frameworkDynamicsData.end());
  }

  std::span<Atom> trialFrameworkAtoms = flexibleFramework ? std::span<Atom>(frameworkAtomPositions) : frameworkAtomData;
  std::span<AtomDynamics> trialFrameworkDynamics =
      flexibleFramework ? std::span<AtomDynamics>(frameworkDynamics) : std::span<AtomDynamics>{};

  // Rigid mobile groups of a mixed framework: the same per-group state the MD integrator uses.
  std::vector<GroupState> frameworkGroupData;
  if (flexibleFramework && system.framework->numberOfRigidGroups() > 0)
  {
    for (std::size_t g = 0; g != system.framework->groups.size(); ++g)
    {
      if (system.framework->groups[g].isRigidBody())
      {
        frameworkGroupData.push_back(system.framework->deriveGroupState(g, trialFrameworkAtoms));
      }
    }
  }
  std::span<GroupState> frameworkGroupDataSpan(frameworkGroupData);

  // Hybrid MC is an NVE proposal; do not carry over an MD thermostat.
  std::optional<Thermostat> thermostat = std::nullopt;

  // get Timestep from the max change
  double dt = system.mc_moves_statistics.getMaxChange(move);

  // The Ewald gradient includes direct polarization. The exact endpoint evaluation
  // also includes terms omitted from the proposal forces, such as external fields.
  // Save the refreshed structure factors and fields for the rejection path.
  time_begin = std::chrono::steady_clock::now();
  const RunningEnergy oldEnergy = system.computeTotalEnergies();
  const EwaldStructureFactor savedStoredEik(system.storedEik);
  std::vector<double3> savedElectricField;
  if (system.forceField.computePolarization)
  {
    const std::span<const double3> electricField = system.spanOfMoleculeElectricField();
    savedElectricField.assign(electricField.begin(), electricField.end());
  }
  system.mc_moves_cputime[move][Move::Timing::Energy] += (std::chrono::steady_clock::now() - time_begin);

  // initialize the velocities according to Boltzmann distribution
  // NOTE: it is important that the reference energy has the initial kinetic energies
  Integrators::initializeVelocities(random, moleculeData, moleculeAtomPositions, moleculeDynamics, system.components,
                                    system.temperature, system.framework, trialFrameworkAtoms, trialFrameworkDynamics,
                                    &system.forceField, groupDataSpan, frameworkGroupDataSpan);

  // Remove the centre-of-mass drift when the momentum is conserved: the P = 0 hyperplane the velocities are drawn
  // on is then invariant along the trajectory, so the reversed final momenta can be drawn by the reverse move.
  if (momentumIsConserved && exactForcesConserveMomentum)
  {
    Integrators::removeCenterOfMassVelocityDrift(
        moleculeData, moleculeAtomPositions, moleculeDynamics, system.components, system.framework, trialFrameworkAtoms,
        trialFrameworkDynamics, &system.forceField, groupDataSpan, frameworkGroupDataSpan);
  }

  // With MBX on a rigid framework or bulk box, the trajectory follows the retained classical VDW terms plus MBX
  // guest gradients. On a flexible framework ('hasMovableFramework'), MBX does not differentiate with respect to
  // external host charges, so the NVE proposal trajectory uses the full conservative classical force field (exact
  // action-reaction between framework and guests, bonded + Coulomb + Ewald on mobile linkers), and the Metropolis
  // acceptance test below decides on the exact MBX + flexible-framework Hamiltonian ('System::computeTotalEnergies').
  const bool useMBXTrajectoryGradients = system.usesMBX() && !hasMovableFramework;
  const std::optional<ForceField> mbxRetainedForceField =
      useMBXTrajectoryGradients ? std::optional<ForceField>(system.mbxRetainedForceField()) : std::nullopt;
  const ForceField& trajectoryForceField = mbxRetainedForceField ? *mbxRetainedForceField : system.forceField;
  Integrators::AdditionalGradients mbxGradients{};
  if (useMBXTrajectoryGradients)
  {
    mbxGradients = [&system, move](std::span<const Atom> atoms, std::span<AtomDynamics> dynamics)
    { return MC_Moves::timed(system, move, Move::Timing::MBX, [&] { return system.mbxGradients(atoms, dynamics); }); };
  }

  // Gradients must live on the trial copies: Velocity Verlet's first half-kick uses them.
  RunningEnergy referenceEnergy = Integrators::updateGradients(
      moleculeData, moleculeAtomPositions, moleculeDynamics, trialFrameworkAtoms, trajectoryForceField,
      system.simulationBox, system.components, system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.trialEik,
      system.fixedFrameworkStoredEik, system.interpolationGrids, system.numberOfMoleculesPerComponent, system.framework,
      trialFrameworkDynamics, &system.crossLinks, &system.polymerLinks, mbxGradients);
  Integrators::updateCenterOfMassAndQuaternionGradients(moleculeData, moleculeAtomPositions, moleculeDynamics,
                                                        system.components, groupDataSpan, system.framework,
                                                        trialFrameworkDynamics, frameworkGroupDataSpan);
  referenceEnergy.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      moleculeData, moleculeAtomPositions, moleculeDynamics, system.components, system.framework, trialFrameworkAtoms,
      trialFrameworkDynamics, &system.forceField, groupDataSpan, frameworkGroupDataSpan);
  referenceEnergy.rotationalKineticEnergy = Integrators::computeRotationalKineticEnergy(
      moleculeData, system.components, groupDataSpan, system.framework, frameworkGroupDataSpan);

  // integrate for N steps
  time_begin = std::chrono::steady_clock::now();
  const std::optional<RunningEnergy> currentEnergy = integrateTrajectory(
      system.numberOfHybridMCSteps, referenceEnergy, moleculeAtomPositions, trialFrameworkAtoms,
      [&]
      {
        return Integrators::velocityVerlet(
            moleculeData, moleculeAtomPositions, moleculeDynamics, system.components, dt, thermostat,
            trialFrameworkAtoms, trajectoryForceField, system.simulationBox, system.eik_x, system.eik_y, system.eik_z,
            system.eik_xy, system.trialEik, system.fixedFrameworkStoredEik, system.interpolationGrids,
            system.numberOfMoleculesPerComponent, system.framework, trialFrameworkDynamics, groupDataSpan,
            frameworkGroupDataSpan, &system.crossLinks, &system.polymerLinks, mbxGradients);
      });
  time_end = std::chrono::steady_clock::now();

  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_statistics.addConstructed(move);

  // (the trajectory ran on copies: the system is still in its old configuration)
  if (!currentEnergy || trajectoryEndsInRefusedConfiguration(system, moleculeData, moleculeAtomPositions))
  {
    return std::nullopt;
  }

  // The trial configuration goes into the system for its exact energy (the only energy routines are the
  // system's own); the current one is kept for the rejection path.
  const std::vector<Atom> savedAtoms(atomData.begin(), atomData.end());
  const std::vector<AtomDynamics> savedDynamics(dynamicsData.begin(), dynamicsData.end());
  const std::vector<Molecule> savedMolecules(std::move(system.moleculeData));
  const std::vector<GroupState> savedGroups(std::move(system.groupData));
  const std::vector<GroupState> savedFrameworkGroups(std::move(system.frameworkGroupData));
  std::vector<Atom> savedFrameworkAtoms;
  std::vector<AtomDynamics> savedFrameworkDynamics;
  if (flexibleFramework)
  {
    savedFrameworkAtoms.assign(frameworkAtomData.begin(), frameworkAtomData.end());
    savedFrameworkDynamics.assign(frameworkDynamicsData.begin(), frameworkDynamicsData.end());
  }

  const double savedMBXFrameworkPermanentEnergy = system.mbx.frameworkPermanentEnergy;
  const bool savedMBXFrameworkPermanentEnergyValid = system.mbx.frameworkPermanentEnergyValid;
  const std::array<double, 9> savedMBXFrameworkHostCell = system.mbx.frameworkEnergyHostCell;
  const std::vector<double> savedMBXFrameworkHostXYZ = system.mbx.frameworkEnergyHostXYZ;

  // the old configuration, structure factors and electric field back into the system
  const auto restoreSavedConfiguration = [&]
  {
    std::copy(savedAtoms.begin(), savedAtoms.end(), atomData.begin());
    std::copy(savedDynamics.begin(), savedDynamics.end(), dynamicsData.begin());
    system.moleculeData = savedMolecules;
    system.groupData = savedGroups;
    system.frameworkGroupData = savedFrameworkGroups;
    if (flexibleFramework)
    {
      std::copy(savedFrameworkAtoms.begin(), savedFrameworkAtoms.end(), frameworkAtomData.begin());
      std::copy(savedFrameworkDynamics.begin(), savedFrameworkDynamics.end(), frameworkDynamicsData.begin());
    }
    system.mbx.frameworkPermanentEnergy = savedMBXFrameworkPermanentEnergy;
    system.mbx.frameworkPermanentEnergyValid = savedMBXFrameworkPermanentEnergyValid;
    system.mbx.frameworkEnergyHostCell = savedMBXFrameworkHostCell;
    system.mbx.frameworkEnergyHostXYZ = savedMBXFrameworkHostXYZ;
    system.storedEik = savedStoredEik;
    system.mobileFrameworkFieldEik.clear();
    if (system.forceField.computePolarization)
    {
      std::copy(savedElectricField.begin(), savedElectricField.end(), system.spanOfMoleculeElectricField().begin());
    }
    // the molecule cell list was rebuilt by 'computeTotalEnergies' for the rejected trial positions
    system.invalidateCellList();
  };

  system.moleculeData = std::move(moleculeData);
  system.groupData = std::move(groupData);
  system.frameworkGroupData = std::move(frameworkGroupData);
  std::copy(moleculeAtomPositions.begin(), moleculeAtomPositions.end(), atomData.begin());
  std::copy(moleculeDynamics.begin(), moleculeDynamics.end(), dynamicsData.begin());
  if (flexibleFramework)
  {
    std::copy(frameworkAtomPositions.begin(), frameworkAtomPositions.end(), frameworkAtomData.begin());
    std::copy(frameworkDynamics.begin(), frameworkDynamics.end(), frameworkDynamicsData.begin());
  }
  Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                        system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                        system.spanOfFrameworkGroupData());

  // the exact energy of the new configuration (this also refreshes the stored Ewald structure factors and the
  // electric field)
  time_begin = std::chrono::steady_clock::now();
  bool overlap = false;
  RunningEnergy newEnergy;
  try
  {
    newEnergy = system.computeTotalEnergies(&overlap);
  }
  catch (...)
  {
    // an energy routine that throws (MBX refusing the configuration) leaves the system as it was before the move
    restoreSavedConfiguration();
    throw;
  }
  system.mc_moves_cputime[move][Move::Timing::Energy] += (std::chrono::steady_clock::now() - time_begin);

  // the Metropolis rule on the exact Hamiltonian H = U + K: a trajectory that lowers H is always accepted (the
  // proposal is reversible and volume-preserving, so this is detailed balance for the Boltzmann distribution)
  const double initialKinetic = referenceEnergy.translationalKineticEnergy + referenceEnergy.rotationalKineticEnergy;
  const double finalKinetic = currentEnergy->kineticEnergy();
  const double deltaH = (newEnergy.potentialEnergy() + finalKinetic) - (oldEnergy.potentialEnergy() + initialKinetic);

  // accept or reject based on energy difference
  if (!overlap && isFiniteValue(newEnergy.potentialEnergy()) &&
      random.uniform() < MC_Moves::boundedExp(-system.beta * deltaH))
  {
    system.mc_moves_statistics.addAccepted(move);
    if (hasMovableFramework)
    {
      system.maybeRebuildEnergyBiasGridsAfterFrameworkMove();
    }

    // The stored Ewald structure factors and the electric field already describe the new configuration. The
    // returned energy is the exact one (tail corrections, external field and polarization included); the caller
    // overwrites system.runningEnergies with it.
    newEnergy.translationalKineticEnergy = currentEnergy->translationalKineticEnergy;
    newEnergy.rotationalKineticEnergy = currentEnergy->rotationalKineticEnergy;
    // The MBX energy does not go through the molecule cell list, which then still holds the old positions as
    // current (the classical energy rebuilt it). The drivers invalidate it after this move; a direct caller did not.
    if (system.usesMBX()) system.invalidateCellList();
    if (system.writeEnergyLog)
    {
      std::array<double, 7> terms{};
      if (system.usesMBX()) (void)system.mbxEnergy(0, {}, {}, &terms);
      system.writeAcceptedEnergyLog("hybrid_mc", std::numeric_limits<std::size_t>::max(), newEnergy,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    newEnergy.potentialEnergy() - oldEnergy.potentialEnergy(),
                                    std::min(1.0, MC_Moves::boundedExp(-system.beta * deltaH)));
    }
    return newEnergy;
  }

  // rejected: the old configuration, structure factors and electric field
  restoreSavedConfiguration();
  return std::nullopt;
}
