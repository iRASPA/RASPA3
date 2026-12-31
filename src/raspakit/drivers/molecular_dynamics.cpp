module;

module molecular_dynamics;

import std;

import finite_value;

import stringutils;
import hardware_info;
import archive;
import graceful_shutdown;
import system;
import framework;
import randomnumbers;
import input_reader;
import component;
import averages;
import property_loading;
import units;
import property_enthalpy;
import simulationbox;
import forcefield;
import sample_movies;
import energy_status;
import energy_status_intra;
import energy_status_inter;
import running_energy;
import atom;
import atom_dynamics;
import molecule;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import property_widom;
import property_simulationbox;
import property_energy;
import property_msd;
import property_vacf;
import mc_moves;
import system_preparation;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_cputime;
import mc_moves_statistics;
import property_pressure;
import transition_matrix;
import interactions_ewald;
import interactions_mutual_polarization;
import equation_of_states;
import integrators;
import integrators_compute;
import integrators_update;
import integrators_cputime;
import interpolation_energy_grid;
import simulation_schedule;
import thermobarostat;
import minimization_cell_layout;
import elastic_constants;
import property_elastic_constants_fluctuation;

namespace
{
std::array<double, 6> stressVoigt(const double3x3& stress)
{
  return {stress.ax,
          stress.by,
          stress.cz,
          0.5 * (stress.bz + stress.cy),
          0.5 * (stress.az + stress.cx),
          0.5 * (stress.ay + stress.bx)};
}

// Barostat coupling of the velocities. With molecular coupling the cell acts on the centre-of-mass velocity V of
// every molecule only: each atom (or rigid group) of a non-rigid molecule receives the same increment (S - 1) V, so
// the velocities relative to the centre of mass are untouched. With atomic coupling every flexible atom is scaled
// individually. Framework atoms are always coupled atomically (rigid groups through their centre of mass).
void applyVelocityMatrix(System& system, const double3x3& matrix, BarostatCoupling coupling)
{
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<GroupState> groupData = system.spanOfGroupData();
  std::size_t atomIndex{};
  std::size_t groupIndex{};
  for (Molecule& molecule : system.moleculeData)
  {
    const Component& component = system.components[molecule.componentId];
    molecule.velocity = matrix * molecule.velocity;
    if (!component.rigid && coupling == BarostatCoupling::Molecular)
    {
      const double3 comVelocity = moleculeCenterOfMass(system, molecule, groupIndex).velocity;
      const double3 increment = matrix * comVelocity - comVelocity;
      if (component.isSemiFlexible())
      {
        std::size_t rigidRank{};
        for (const Fragment& group : component.fragmentGraph.fragments)
        {
          if (group.isRigidBody())
          {
            groupData[groupIndex + rigidRank].velocity += increment;
            ++rigidRank;
          }
        }
        for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
        {
          if (!component.rigidFragmentContaining(i).has_value()) moleculeDynamics[atomIndex + i].velocity += increment;
        }
        groupIndex += component.numberOfRigidFragments();
      }
      else
      {
        for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i) moleculeDynamics[atomIndex + i].velocity += increment;
      }
    }
    else if (component.isSemiFlexible())
    {
      // Semi-flexible molecule: the barostat couples to the rigid-group center-of-mass velocities and
      // to the flexible-atom velocities; orientation momenta are not coupled to the cell.
      std::size_t rigidRank{};
      for (const Fragment& group : component.fragmentGraph.fragments)
      {
        if (group.isRigidBody())
        {
          GroupState& state = groupData[groupIndex + rigidRank];
          state.velocity = matrix * state.velocity;
          ++rigidRank;
        }
      }
      for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
      {
        if (!component.rigidFragmentContaining(i).has_value())
          moleculeDynamics[atomIndex + i].velocity = matrix * moleculeDynamics[atomIndex + i].velocity;
      }
      groupIndex += component.numberOfRigidFragments();
    }
    else if (!component.rigid)
    {
      for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
        moleculeDynamics[atomIndex + i].velocity = matrix * moleculeDynamics[atomIndex + i].velocity;
    }
    atomIndex += molecule.numberOfAtoms;
  }
  if (system.framework && system.framework->hasMobileAtoms())
  {
    std::span<GroupState> frameworkGroups = system.spanOfFrameworkGroupData();
    std::size_t rigidRank{};
    for (const FrameworkGroup& group : system.framework->groups)
    {
      if (!group.isRigidBody()) continue;
      frameworkGroups[rigidRank].velocity = matrix * frameworkGroups[rigidRank].velocity;
      ++rigidRank;
    }
    std::span<AtomDynamics> frameworkDynamics = system.spanOfFrameworkDynamics();
    for (std::size_t i = 0; i != frameworkDynamics.size(); ++i)
    {
      if (system.framework->isFlexibleAtom(i))
        frameworkDynamics[i].velocity = matrix * frameworkDynamics[i].velocity;
    }
  }
}

// Cell and position propagation. The coupled points (centres of mass of rigid molecules; with molecular coupling the
// centres of mass of all molecules, with atomic coupling the rigid groups and the flexible atoms individually; the
// mobile framework atoms) are propagated with the cell by 'propagateCellAndPosition'. With molecular coupling the
// atoms and rigid groups of a non-rigid molecule then follow their centre of mass, R_com' - R_com, plus the plain
// drift of their velocity relative to the centre of mass, dt (v - V): the internal geometry is not strained.
void propagateCell(System& system, const double3x3& cellVelocity, BarostatCoupling coupling)
{
  std::vector<double3> positions;
  std::vector<double3> velocities;
  std::vector<double3*> targets;
  std::vector<double3> centerOfMassPositions;  // molecular coupling: R_com of every non-rigid molecule
  std::span<Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<GroupState> groupData = system.spanOfGroupData();
  std::size_t atomIndex{};
  std::size_t groupIndex{};
  const bool molecular = coupling == BarostatCoupling::Molecular;
  for (Molecule& molecule : system.moleculeData)
  {
    const Component& component = system.components[molecule.componentId];
    if (component.rigid)
    {
      positions.push_back(molecule.centerOfMassPosition);
      velocities.push_back(molecule.velocity);
      targets.push_back(&molecule.centerOfMassPosition);
    }
    else if (molecular)
    {
      const MoleculeCenterOfMass com = moleculeCenterOfMass(system, molecule, groupIndex);
      positions.push_back(com.position);
      velocities.push_back(com.velocity);
      centerOfMassPositions.push_back(com.position);
      targets.push_back(nullptr);
      if (component.isSemiFlexible()) groupIndex += component.numberOfRigidFragments();
    }
    else if (component.isSemiFlexible())
    {
      // Semi-flexible molecule: the cell drives the rigid-group centers of mass (preserving the
      // internal group geometry; the atoms are rebuilt from the GroupState afterwards) and the
      // flexible atoms individually.
      std::size_t rigidRank{};
      for (const Fragment& group : component.fragmentGraph.fragments)
      {
        if (group.isRigidBody())
        {
          GroupState& state = groupData[groupIndex + rigidRank];
          positions.push_back(state.centerOfMassPosition);
          velocities.push_back(state.velocity);
          targets.push_back(&state.centerOfMassPosition);
          ++rigidRank;
        }
      }
      for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
      {
        if (!component.rigidFragmentContaining(i).has_value())
        {
          positions.push_back(moleculeAtoms[atomIndex + i].position);
          velocities.push_back(moleculeDynamics[atomIndex + i].velocity);
          targets.push_back(&moleculeAtoms[atomIndex + i].position);
        }
      }
      groupIndex += component.numberOfRigidFragments();
    }
    else
    {
      for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
      {
        positions.push_back(moleculeAtoms[atomIndex + i].position);
        velocities.push_back(moleculeDynamics[atomIndex + i].velocity);
        targets.push_back(&moleculeAtoms[atomIndex + i].position);
      }
    }
    atomIndex += molecule.numberOfAtoms;
  }
  if (system.framework)
  {
    std::span<Atom> atoms = system.spanOfFrameworkAtoms();
    std::span<AtomDynamics> dynamics = system.spanOfFrameworkDynamics();
    std::span<GroupState> frameworkGroups = system.spanOfFrameworkGroupData();
    if (system.framework->isMixed())
    {
      // Fixed atoms and flexible atoms move with the cell; rigid groups through their COM.
      for (std::size_t i = 0; i != atoms.size(); ++i)
      {
        if (system.framework->isFlexibleAtom(i) || system.framework->isFixedAtom(i))
        {
          positions.push_back(atoms[i].position);
          velocities.push_back(dynamics[i].velocity);
          targets.push_back(&atoms[i].position);
        }
      }
      std::size_t rigidRank{};
      for (std::size_t g = 0; g != system.framework->groups.size(); ++g)
      {
        if (!system.framework->groups[g].isRigidBody()) continue;
        positions.push_back(frameworkGroups[rigidRank].centerOfMassPosition);
        velocities.push_back(frameworkGroups[rigidRank].velocity);
        targets.push_back(&frameworkGroups[rigidRank].centerOfMassPosition);
        ++rigidRank;
      }
    }
    else if (!system.framework->rigid)
    {
      for (std::size_t i = 0; i != atoms.size(); ++i)
      {
        positions.push_back(atoms[i].position);
        velocities.push_back(dynamics[i].velocity);
        targets.push_back(&atoms[i].position);
      }
    }
  }

  double3x3 cell = system.simulationBox.cell;
  const bool upper = system.thermobarostat->cellType == CellMinimizationType::RegularUpperTriangle ||
                     system.thermobarostat->cellType == CellMinimizationType::MonoclinicUpperTriangle;
  propagateCellAndPosition(cell, positions, velocities, cellVelocity, system.timeStep, upper);
  if (!isFiniteValue(cell.determinant()) || cell.determinant() <= 1.0e-10)
    throw std::runtime_error("Thermobarostat produced an invalid or singular cell");
  for (std::size_t i = 0; i != targets.size(); ++i)
  {
    if (targets[i] != nullptr) *targets[i] = positions[i];
  }
  if (molecular)
  {
    // distribute the centre-of-mass displacement over the atoms and rigid groups of the non-rigid molecules (the
    // molecules are the first entries of the coupled points, one per molecule)
    const double dt = system.timeStep;
    std::size_t point{};
    std::size_t comIndex{};
    atomIndex = 0;
    groupIndex = 0;
    for (Molecule& molecule : system.moleculeData)
    {
      const Component& component = system.components[molecule.componentId];
      if (!component.rigid)
      {
        const double3 comDisplacement = positions[point] - centerOfMassPositions[comIndex];
        const double3 comVelocity = velocities[point];
        ++comIndex;
        if (component.isSemiFlexible())
        {
          std::size_t rigidRank{};
          for (const Fragment& group : component.fragmentGraph.fragments)
          {
            if (group.isRigidBody())
            {
              GroupState& state = groupData[groupIndex + rigidRank];
              state.centerOfMassPosition += comDisplacement + dt * (state.velocity - comVelocity);
              ++rigidRank;
            }
          }
          for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
          {
            if (!component.rigidFragmentContaining(i).has_value())
              moleculeAtoms[atomIndex + i].position +=
                  comDisplacement + dt * (moleculeDynamics[atomIndex + i].velocity - comVelocity);
          }
          groupIndex += component.numberOfRigidFragments();
        }
        else
        {
          for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
            moleculeAtoms[atomIndex + i].position +=
                comDisplacement + dt * (moleculeDynamics[atomIndex + i].velocity - comVelocity);
        }
      }
      ++point;
      atomIndex += molecule.numberOfAtoms;
    }
  }
  system.simulationBox = SimulationBox(cell);
  const double3 widths = system.simulationBox.perpendicularWidths();
  // (the cut-offs the system is held to when it is built, 'System::checkMinimumImageCutOffs': not that of a
  // framework that is not there, nor the Coulomb cut-off of a system without charges)
  const double requiredWidth = 2.0 * system.minimumImageCutOff();
  if (std::min({widths.x, widths.y, widths.z}) < requiredWidth)
    throw std::runtime_error(std::format(
        "Thermobarostat cell violates the minimum-image cutoff requirement (widths: {}, {}, {}; required >= {})",
        widths.x, widths.y, widths.z, requiredWidth));
  system.forceField.initializeAutomaticCutOff(system.simulationBox);
  system.forceField.initializeEwaldParameters(system.simulationBox);
  // The framework keeps a cell of its own, that of one unit cell, and the atoms it was built with, and both follow the
  // cell of the system, for every framework (and with them the bond dipoles between its fixed atoms). They followed
  // only where the framework has such dipoles: after a run at constant pressure any other framework had the cell the
  // run started with, and the density grid of a unit cell was written with it. (On a device they always followed.)
  if (system.framework) system.framework->updateBondDipoleCell(system.simulationBox);
  // The reciprocal mesh and the stored rigid-framework structure factor belong to the old cell.
  system.precomputeTotalRigidEnergy();
}

// Offset of a molecule's rigid-group states inside System::groupData: the entries are ordered like
// the molecules (component-major), with one GroupState per rigid group of the component.
void refreshParticleNumberDependentState(RandomNumber& random, System& system, std::size_t selectedComponent,
                                         MC_Moves::ParticleExchangeResult result, std::size_t exchangedMolecule,
                                         bool previouslyConstrained)
{
  if (result == MC_Moves::ParticleExchangeResult::Rejected) return;

  const Component& component = system.components[selectedComponent];

  // the rigid-group states of a deleted molecule were dropped with it (System::deleteMolecule keeps groupData aligned
  // with the molecule layout)

  if (result == MC_Moves::ParticleExchangeResult::Inserted)
  {
    const std::size_t selectedMolecule = exchangedMolecule;
    Molecule& molecule =
        system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];
    std::span<AtomDynamics> dynamics =
        system.spanOfMoleculeDynamics().subspan(molecule.atomIndex, molecule.numberOfAtoms);
    std::span<Atom> atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);

    if (component.isSemiFlexible())
    {
      // Derive the rigid-group states of the freshly grown molecule from its atom positions and give
      // the groups thermal velocities; flexible atoms get per-atom thermal velocities and rigid-group
      // atoms carry no independent velocity (mirrors Integrators::initializeVelocities).
      std::vector<GroupState> states;
      states.reserve(component.numberOfRigidFragments());
      for (std::size_t g = 0; g != component.fragmentGraph.fragments.size(); ++g)
      {
        if (component.fragmentGraph.fragments[g].isRigidBody())
        {
          GroupState state = component.deriveFragmentState(g, atoms);
          Integrators::initializeGroupVelocity(random, state, component.fragmentGraph.fragments[g], system.temperature);
          states.push_back(state);
        }
      }
      // System::insertMolecule gave the molecule its derived states (when groupData was in use, else none): they
      // take the thermal velocities here
      const std::size_t offset = system.groupDataOffsetOfMolecule(selectedComponent, selectedMolecule);
      std::size_t expectedGroups{};
      for (const Molecule& record : system.moleculeData)
      {
        const Component& recordComponent = system.components[record.componentId];
        if (recordComponent.isSemiFlexible()) expectedGroups += recordComponent.numberOfRigidFragments();
      }
      if (system.groupData.size() == expectedGroups)
      {
        std::copy(states.begin(), states.end(), system.groupData.begin() + static_cast<std::ptrdiff_t>(offset));
      }
      else
      {
        system.groupData.insert(system.groupData.begin() + static_cast<std::ptrdiff_t>(offset), states.begin(),
                                states.end());
      }

      for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
      {
        if (component.rigidFragmentContaining(i).has_value())
        {
          dynamics[i].velocity = double3(0.0, 0.0, 0.0);
          continue;
        }
        const double mass = component.atomMass(i, atoms[i]);
        dynamics[i].velocity = double3(random.Gaussian(), random.Gaussian(), random.Gaussian()) *
                               std::sqrt(Units::KB * system.temperature / mass);
      }
      Integrators::constrainMoleculeVelocities(component, atoms, dynamics);
      // the molecule record (what the drift removal below and the VACF read) follows the fragments and atoms
      Integrators::syncNonRigidMoleculeCenterOfMass(molecule, atoms, dynamics, component, system.spanOfGroupData(),
                                                    offset);
    }
    else
    {
      Integrators::initializeMoleculeVelocity(random, molecule, atoms, dynamics, component, system.temperature);
    }

    // When the old system already had zero momentum, draw the relative motion with
    // reduced mass m M_old / M_new before projection. A single unconstrained molecule
    // already contributes its thermal COM motion to the relative velocity.
    if (previouslyConstrained && system.conservesCenterOfMassMomentum())
    {
      double newMass = 0.0;
      for (const Atom& atom : system.spanOfFrameworkAtoms()) newMass += system.forceField.pseudoAtoms[atom.type].mass;
      for (const Molecule& record : system.moleculeData) newMass += record.mass;
      const double oldMass = newMass - molecule.mass;
      if (oldMass > 0.0 && molecule.mass > 0.0)
      {
        const double3 shift = (std::sqrt(newMass / oldMass) - 1.0) * molecule.velocity;
        molecule.velocity += shift;
        if (component.isSemiFlexible())
        {
          const std::size_t offset = system.groupDataOffsetOfMolecule(selectedComponent, selectedMolecule);
          for (std::size_t g = 0; g != component.numberOfRigidFragments(); ++g)
          {
            system.groupData[offset + g].velocity += shift;
          }
          for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
          {
            if (!component.rigidFragmentContaining(i).has_value()) dynamics[i].velocity += shift;
          }
        }
        else if (!component.rigid)
        {
          for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i) dynamics[i].velocity += shift;
        }
      }
    }
  }
  else if (previouslyConstrained && !system.conservesCenterOfMassMomentum() && system.moleculeData.size() == 1)
  {
    // Restore the independent thermal COM velocity removed from the former two-molecule system.
    auto& survivor = system.moleculeData.front();
    const double sigma = std::sqrt(Units::KB * system.temperature / (survivor.mass + component.totalMass));
    const double3 drift = sigma * double3(random.Gaussian(), random.Gaussian(), random.Gaussian());
    survivor.velocity += drift;
    if (!system.components[survivor.componentId].rigid)
      system.spanOfMoleculeDynamics()[survivor.atomIndex].velocity += drift;
  }

  // An inserted molecule brings thermal momentum and a deleted one takes its momentum along: while the centre-of-mass
  // degrees of freedom are constrained, the momentum has to stay at the zero the constraint assumes.
  if (system.conservesCenterOfMassMomentum())
  {
    Integrators::removeCenterOfMassVelocityDrift(
        system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
        system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
        system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  }
  system.updateCenterOfMassConstraint();

  if (system.thermobarostat)
  {
    // the barostat couples to molecules (or rigid groups / flexible atoms), not to the thermostat's atomic
    // degrees of freedom: the same count 'equilibrate' uses when the barostat is set up
    system.thermobarostat->refreshDegreesOfFreedom(
        barostatTranslationalDegreesOfFreedom(system, system.thermobarostat->coupling),
        system.translationalCenterOfMassConstraint, system.simulationBox.volume);
  }

  system.precomputeTotalGradients();
  Integrators::updateCenterOfMassAndQuaternionGradients(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                        system.spanOfMoleculeDynamics(), system.components,
                                                        system.spanOfGroupData(), system.framework,
                                                        system.spanOfFrameworkDynamics(),
                                                        system.spanOfFrameworkGroupData());

  // The exchange changes the Hamiltonian (the potential energy of the swap, the momentum the molecule brings or
  // takes, the degrees of freedom of the thermostat and the barostat): the jump of the conserved energy shifts the
  // drift reference, so that 'conservedEnergy - referenceEnergy' stays the integration drift. It used to be counted
  // as drift.
  system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
      system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  system.runningEnergies.rotationalKineticEnergy =
      Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                  system.framework, system.spanOfFrameworkGroupData());
  if (system.thermostat.has_value()) system.runningEnergies.NoseHooverEnergy = system.thermostat->getEnergy();
  if (system.thermobarostat.has_value())
  {
    system.runningEnergies.thermobarostatEnergy =
        system.thermobarostat->energy(system.simulationBox.volume, system.simulationBox.cell);
  }
  const double previous = system.conservedEnergy;
  system.conservedEnergy = system.runningEnergies.conservedEnergy();
  system.referenceEnergy += system.conservedEnergy - previous;
}

// The barostat is driven by the virial of the points it couples to (molecular coupling: the centres of mass of
// all molecules; atomic coupling: centers of mass of rigid molecules and rigid groups, flexible atoms
// individually): see 'computeBarostatVirial'. Its kinetic partner is 'computeMolecularKineticVirial'.
// The Langevin thermostat over half a time step (see 'Integrators::langevinVelocityStep').
void langevinHalfStep(System& system)
{
  Integrators::langevinVelocityStep(*system.thermostat, 0.5 * system.timeStep, system.moleculeData,
                                    system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
                                    system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(),
                                    &system.forceField, system.spanOfGroupData(), system.spanOfFrameworkGroupData());
}

RunningEnergy thermobarostatVelocityVerlet(System& system)
{
  Thermobarostat& barostat = *system.thermobarostat;
  // The constraint forces are left out of the atomic virial: with constrained bonds the barostat has to couple to
  // the centres of mass of the molecules, where forces inside a molecule cancel.
  if (system.thermobarostat->coupling == BarostatCoupling::Atomic &&
      std::ranges::any_of(system.components,
                          [](const Component& component) { return !component.distanceConstraints.empty(); }))
  {
    throw std::runtime_error(
        "[Molecular dynamics]: molecules with FIXED (constrained) bonds need 'BarostatCoupling' : \"Molecular\"\n");
  }
  // an upper-triangular cell rate is driven by the unsymmetrized virial (see System::computeMolecularPressure)
  const bool symmetricVirial = barostat.cellType != CellMinimizationType::RegularUpperTriangle &&
                               barostat.cellType != CellMinimizationType::MonoclinicUpperTriangle;
  const double3x3 pressureBefore = computeBarostatVirial(
      system, system.computeMolecularPressure(symmetricVirial).second, barostat.coupling, symmetricVirial);

  const double barostatKinetic = barostat.barostatKineticEnergy();
  const double chainScale = barostat.chainStep(barostatKinetic);
  barostat.logVolumeVelocity *= chainScale;
  barostat.cellVelocity = barostat.cellVelocity * chainScale;

  if (system.thermostat)
  {
    const auto scaling = system.thermostat->NoseHooverNVT(
        Integrators::computeTranslationalKineticEnergy(
            system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
            system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
            system.spanOfGroupData(), system.spanOfFrameworkGroupData()),
        Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                    system.framework, system.spanOfFrameworkGroupData()));
    Integrators::scaleVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                 system.components, scaling, system.framework, system.spanOfFrameworkDynamics(),
                                 system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    if (system.thermostat->isLangevin()) langevinHalfStep(system);
  }
  // the barostat kick follows the particle chain (the mirror image of the closing half-step): it takes the kinetic
  // virial of the scaled velocities
  const double3x3 kineticBefore = computeMolecularKineticVirial(system, barostat.coupling);

  double3x3 cellRate{};
  if (molecularDynamicsUsesIsotropicBarostat(barostat.ensemble))
  {
    const double mtkFactor =
        1.0 + 3.0 / static_cast<double>(std::max<std::size_t>(1, barostat.translationalDegreesOfFreedom));
    // x = ln(V) = 3 epsilon: xddot = 3 G_epsilon / W with G_epsilon = virial + alpha 2K - 3 P V (MTK)
    const double scalarForce =
        3.0 *
        (pressureBefore.trace() + mtkFactor * kineticBefore.trace() + barostat.centerOfMassConstraintForce() -
         3.0 * barostat.pressure * system.simulationBox.volume) /
        barostat.logVolumeMass;
    barostat.logVolumeVelocity += 0.5 * system.timeStep * scalarForce;
    cellRate =
        double3x3(barostat.logVolumeVelocity / 3.0, barostat.logVolumeVelocity / 3.0, barostat.logVolumeVelocity / 3.0);
  }
  else
  {
    double3x3 correctedKinetic = kineticBefore;
    const double mtkCorrection =
        kineticBefore.trace() / static_cast<double>(std::max<std::size_t>(1, barostat.translationalDegreesOfFreedom)) +
        barostat.centerOfMassConstraintForce() / 3.0;
    correctedKinetic.ax += mtkCorrection;
    correctedKinetic.by += mtkCorrection;
    correctedKinetic.cz += mtkCorrection;
    const double3x3 acceleration =
        cellForce(pressureBefore, correctedKinetic, system.simulationBox.volume, barostat.pressure,
                  barostat.cellMass, barostat.temperature, barostat.cellType, barostat.monoclinicAngle);
    barostat.cellVelocity += 0.5 * system.timeStep * acceleration;
    barostat.cellVelocity = projectCellTensor(barostat.cellVelocity, barostat.cellType, barostat.monoclinicAngle);
    cellRate = barostat.cellVelocity;
  }

  applyVelocityMatrix(system,
                      velocityPropagator(cellRate, 0.5 * system.timeStep, barostat.translationalDegreesOfFreedom),
                      barostat.coupling);
  Integrators::updateVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                system.components, system.timeStep, system.framework, system.spanOfFrameworkAtoms(),
                                system.spanOfFrameworkDynamics(), &system.forceField, system.spanOfGroupData(),
                                system.spanOfFrameworkGroupData());
  propagateCell(system, cellRate, barostat.coupling);
  // SHAKE (molecular coupling moves a molecule as a whole: its atoms drifted relative to the centre of mass)
  Integrators::applyPositionConstraints(system.moleculeData, system.spanOfMoleculeAtoms(),
                                        system.spanOfMoleculeDynamics(), system.components, system.timeStep);
  if (molecularDynamicsUsesIsotropicBarostat(barostat.ensemble))
    barostat.logVolumePosition += system.timeStep * barostat.logVolumeVelocity;
  Integrators::noSquishFreeRotorOrderTwo(system.moleculeData, system.components, system.timeStep,
                                         system.spanOfGroupData(), system.framework,
                                         system.spanOfFrameworkGroupData());
  Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                        system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                        system.spanOfFrameworkGroupData());
  RunningEnergy energies = Integrators::updateGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.spanOfFrameworkAtoms(),
      system.forceField, system.simulationBox, system.components, system.eik_x, system.eik_y, system.eik_z,
      system.eik_xy, system.trialEik, system.fixedFrameworkStoredEik, system.interpolationGrids,
      system.numberOfMoleculesPerComponent, system.framework, system.spanOfFrameworkDynamics(), &system.crossLinks,
      &system.polymerLinks);
  Integrators::updateCenterOfMassAndQuaternionGradients(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                        system.spanOfMoleculeDynamics(), system.components,
                                                        system.spanOfGroupData(), system.framework,
                                                        system.spanOfFrameworkDynamics(),
                                                        system.spanOfFrameworkGroupData());
  Integrators::updateVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                system.components, system.timeStep, system.framework, system.spanOfFrameworkAtoms(),
                                system.spanOfFrameworkDynamics(), &system.forceField, system.spanOfGroupData(),
                                system.spanOfFrameworkGroupData());
  // RATTLE
  Integrators::applyVelocityConstraints(system.moleculeData, system.spanOfMoleculeAtoms(),
                                        system.spanOfMoleculeDynamics(), system.components);
  applyVelocityMatrix(system,
                      velocityPropagator(cellRate, 0.5 * system.timeStep, barostat.translationalDegreesOfFreedom),
                      barostat.coupling);

  energies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
      system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  energies.rotationalKineticEnergy =
      Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                  system.framework, system.spanOfFrameworkGroupData());
  const double3x3 pressureAfter = computeBarostatVirial(
      system, system.computeMolecularPressure(symmetricVirial).second, barostat.coupling, symmetricVirial);
  const double3x3 kineticAfter = computeMolecularKineticVirial(system, barostat.coupling);
  if (molecularDynamicsUsesIsotropicBarostat(barostat.ensemble))
  {
    const double mtkFactor =
        1.0 + 3.0 / static_cast<double>(std::max<std::size_t>(1, barostat.translationalDegreesOfFreedom));
    // x = ln(V) = 3 epsilon: xddot = 3 G_epsilon / W with G_epsilon = virial + alpha 2K - 3 P V (MTK)
    const double scalarForce =
        3.0 *
        (pressureAfter.trace() + mtkFactor * kineticAfter.trace() + barostat.centerOfMassConstraintForce() -
         3.0 * barostat.pressure * system.simulationBox.volume) /
        barostat.logVolumeMass;
    barostat.logVolumeVelocity += 0.5 * system.timeStep * scalarForce;
  }
  else
  {
    double3x3 correctedKinetic = kineticAfter;
    const double mtkCorrection =
        kineticAfter.trace() / static_cast<double>(std::max<std::size_t>(1, barostat.translationalDegreesOfFreedom)) +
        barostat.centerOfMassConstraintForce() / 3.0;
    correctedKinetic.ax += mtkCorrection;
    correctedKinetic.by += mtkCorrection;
    correctedKinetic.cz += mtkCorrection;
    barostat.cellVelocity +=
        0.5 * system.timeStep *
        cellForce(pressureAfter, correctedKinetic, system.simulationBox.volume, barostat.pressure,
                  barostat.cellMass, barostat.temperature, barostat.cellType, barostat.monoclinicAngle);
    barostat.cellVelocity = projectCellTensor(barostat.cellVelocity, barostat.cellType, barostat.monoclinicAngle);
  }

  if (system.thermostat)
  {
    const auto scaling =
        system.thermostat->NoseHooverNVT(energies.translationalKineticEnergy, energies.rotationalKineticEnergy);
    Integrators::scaleVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                 system.components, scaling, system.framework, system.spanOfFrameworkDynamics(),
                                 system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    // the reported kinetic energies are those of the scaled velocities, the state the chain energy belongs to
    // (as in Integrators::velocityVerlet)
    energies.translationalKineticEnergy *= scaling.first * scaling.first;
    energies.rotationalKineticEnergy *= scaling.second * scaling.second;
    if (system.thermostat->isLangevin())
    {
      langevinHalfStep(system);
      energies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
          system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
          system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
          system.spanOfGroupData(), system.spanOfFrameworkGroupData());
      energies.rotationalKineticEnergy = Integrators::computeRotationalKineticEnergy(
          system.moleculeData, system.components, system.spanOfGroupData(), system.framework,
          system.spanOfFrameworkGroupData());
    }
    energies.NoseHooverEnergy = system.thermostat->getEnergy();
  }
  const double finalBarostatKinetic = barostat.barostatKineticEnergy();
  const double finalScale = barostat.chainStep(finalBarostatKinetic);
  barostat.logVolumeVelocity *= finalScale;
  barostat.cellVelocity = barostat.cellVelocity * finalScale;
  energies.thermobarostatEnergy = barostat.energy(system.simulationBox.volume, system.simulationBox.cell);
  return energies;
}
}  // namespace

MC_Moves::ParticleExchangeResult attemptParticleExchange(RandomNumber& random, System& system)
{
  if (!molecularDynamicsHasParticleExchange(system.molecularDynamicsEnsemble) || system.components.empty())
    return MC_Moves::ParticleExchangeResult::Rejected;

  const std::size_t selectedComponent =
      std::min(static_cast<std::size_t>(random.uniform() * static_cast<double>(system.components.size())),
               system.components.size() - 1);
  if (system.components[selectedComponent].mc_moves_probabilities.getProbability(Move::Types::SwapCBMC) <= 0.0)
    return MC_Moves::ParticleExchangeResult::Rejected;

  const bool previouslyConstrained = system.conservesCenterOfMassMomentum();
  std::size_t exchangedMolecule{};
  const MC_Moves::ParticleExchangeResult result =
      MC_Moves::performMolecularDynamicsSwap(random, system, selectedComponent, exchangedMolecule);
  refreshParticleNumberDependentState(random, system, selectedComponent, result, exchangedMolecule, previouslyConstrained);
  return result;
}

RunningEnergy molecularDynamicsStep(System& system)
{
  RunningEnergy energies =
      system.thermobarostat
          ? thermobarostatVelocityVerlet(system)
          : Integrators::velocityVerlet(
                system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
                system.timeStep, system.thermostat, system.spanOfFrameworkAtoms(), system.forceField,
                system.simulationBox, system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.trialEik,
                system.fixedFrameworkStoredEik, system.interpolationGrids, system.numberOfMoleculesPerComponent,
                system.framework, system.spanOfFrameworkDynamics(), system.spanOfGroupData(),
                system.spanOfFrameworkGroupData(), &system.crossLinks, &system.polymerLinks);

  // The integrator returns the gradient-based energies, which exclude the VDW tail corrections. They do not affect
  // the forces, but they are part of the potential energy (and, in NPT, of the conserved quantity through their
  // volume dependence); add them after the step so the volume used is the updated one.
  return energies + system.computeTailCorrectionEnergies();
}

MolecularDynamics::MolecularDynamics() : random(std::nullopt) {};

MolecularDynamics::MolecularDynamics(InputReader& reader) noexcept
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, reader.printEvery)),
      writeRestartEvery(reader.writeRestartEvery),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      systems(std::move(reader.systems)),
      outputJsons(systems.size()),
      estimation(reader.numberOfBlocks, reader.numberOfProductionCycles)
{
}

MolecularDynamics::MolecularDynamics(const SimulationSchedule& schedule, const std::vector<System>& systems,
                                     std::optional<std::size_t> randomSeed, std::size_t numberOfBlocks,
                                     bool outputToFiles)
    : outputToFiles(outputToFiles),
      random(RandomNumber(randomSeed)),
      numberOfProductionCycles(schedule.numberOfProductionCycles),
      numberOfPreInitializationCycles(schedule.numberOfPreInitializationCycles),
      numberOfInitializationCycles(schedule.numberOfInitializationCycles),
      numberOfEquilibrationCycles(schedule.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, schedule.printEvery)),
      writeRestartEvery(schedule.writeRestartEvery),
      writeBinaryRestartEvery(schedule.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, schedule.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, schedule.optimizeMCMovesEvery)),
      systems(systems),
      outputJsons(systems.size()),
      estimation(numberOfBlocks, schedule.numberOfProductionCycles)
{
  // every stage reads the components of the first system
  if (this->systems.empty()) throw std::invalid_argument("MolecularDynamics: no systems given\n");
  // the block of a sample comes from 'estimation': the systems must hold as many blocks of averages
  for (const System& system : this->systems)
  {
    if (system.averageEnergies.numberOfBlocks != numberOfBlocks)
    {
      throw std::invalid_argument(
          std::format("MolecularDynamics: number_of_blocks {} differs from the {} blocks of a system\n", numberOfBlocks,
                      system.averageEnergies.numberOfBlocks));
    }
  }
}

// The integrators take the forces of the classical force field ('System::precomputeTotalGradients'), while the
// energies and the virial of the barostat of an MBX system are those of MBX: the input reader refuses the
// combination, and a system handed over through the library was integrated on the wrong forces without a word.
static void requireClassicalSystems(const std::vector<System>& systems)
{
  if (std::ranges::any_of(systems, [](const System& system) { return system.usesMBX(); }))
  {
    throw std::runtime_error("[Molecular dynamics]: MBX systems are unsupported; MBX is sampled with Monte Carlo\n");
  }
}

// A restart can enter any stage directly, bypassing setup.
static void validateMutualDynamics(const MolecularDynamics& md)
{
  for (const auto& system : md.systems)
  {
    if (!system.forceField.mutualPolarization()) continue;
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MolecularDynamics);
    if (md.numberOfPreInitializationCycles || md.numberOfInitializationCycles ||
        molecularDynamicsHasParticleExchange(system.molecularDynamicsEnsemble))
      throw std::runtime_error("Mutual polarization requires fixed composition and zero Monte Carlo "
                               "pre-initialization and initialization cycles. Use MD equilibration instead.");
  }
}

// the phases write to the streams that 'setup' opens: called before it they indexed an empty vector
static void requireOpenedOutput(bool outputToFiles, std::size_t numberOfStreams, std::size_t numberOfSystems)
{
  if (outputToFiles && numberOfStreams < numberOfSystems)
  {
    throw std::runtime_error("[Molecular dynamics]: output not opened, did you forget to call 'setup'?\n");
  }
}

System& MolecularDynamics::randomSystem()
{
  return systems[std::size_t(random.uniform() * static_cast<double>(systems.size()))];
}

void MolecularDynamics::run()
{
  Interactions::ElectrostaticScratchScope scratchScope;
  // Semi-flexible molecules (components with rigid/flexible 'Groups') are integrated with a per-group
  // rigid-body scheme. The fixed-cell (NVE / NVT) and constant-pressure (NPT / NPT-PR) ensembles couple
  // the barostat to the rigid-group centers of mass and the flexible atoms. In the grand-canonical MD
  // ensembles the particle-exchange step splices the per-group rigid-body states (GroupState) of the
  // inserted/deleted molecule in or out of System::groupData (see refreshParticleNumberDependentState).
  switch (simulationStage)
  {
    case SimulationStage::Uninitialized:
      setup();
      break;
    case SimulationStage::PreInitialization:
      goto continuePreInitializationStage;
    case SimulationStage::Initialization:
      goto continueInitializationStage;
    case SimulationStage::Equilibration:
      goto continueEquilibrationStage;
    case SimulationStage::Production:
      goto continueProductionStage;
    default:
      // an unlisted stage (e.g. a newly added stage without resume dispatch) must fail loudly
      // instead of silently rerunning the simulation from the beginning
      throw std::runtime_error("MolecularDynamics::run(): no resume dispatch for the checkpointed simulation stage");
  }

continuePreInitializationStage:
  preInitialize();
continueInitializationStage:
  initialize();
continueEquilibrationStage:
  equilibrate();
continueProductionStage:
  production();

  tearDown();
}

void MolecularDynamics::createOutputFiles()
{
  // on a binary-restart resume append to the existing output files instead of truncating them,
  // so each log continues where the interrupted run left off
  const std::ios::openmode mode =
      (simulationStage != SimulationStage::Uninitialized) ? std::ios::app : std::ios::out;

  // a second call (a restart after setup) replaces the streams: appended ones were never indexed
  streams.clear();
  std::filesystem::create_directories("output");
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::string fileNameString =
        std::format("output/output_{}_{}.s{}.txt", system.temperature, system.input_pressure, system_id);
    streams.emplace_back(fileNameString, mode);
    ++system_id;
  }
}

void MolecularDynamics::checkpointIfDue(std::size_t cycle)
{
  if (outputToFiles && writeRestartEvery && (cycle + 1uz) % writeRestartEvery == 0uz)
    for (std::size_t id = 0; id < systems.size(); ++id) systems[id].writeRestartFile(id);
  // After every 'writeBinaryRestartEvery' cycles of the stage: the cycle counted here is the one that has just been
  // done, from zero, and the test on it wrote after the first cycle and then one cycle after each interval, and
  // never at the end of a stage of exactly that many cycles.
  const bool periodic =
      writeBinaryRestartEvery != 0uz && (currentCycle + 1uz) % writeBinaryRestartEvery == 0uz && outputToFiles;
  if (periodic)
  {
    writeBinaryRestartFile(*this);
  }

  if (GracefulShutdown::requested())
  {
    writeBinaryRestartFile(*this);
    for (std::ofstream& outputStream : streams) std::flush(outputStream);
    GracefulShutdown::exitAfterCheckpoint();
  }
}

void MolecularDynamics::createInterpolationGrids()
{
  for (std::size_t system_id{0}; System& system : systems)
  {
    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      system.createExternalFieldInterpolationGrid(stream, system_id);
      system.createFrameworkInterpolationGrids(stream);
    }
    else
    {
      std::ostringstream local;
      system.createExternalFieldInterpolationGrid(local, system_id);
      system.createFrameworkInterpolationGrids(local);
    }

    ++system_id;
  }
}

void MolecularDynamics::setup()
{
  requireClassicalSystems(systems);
  validateMutualDynamics(*this);
  // the Monte Carlo steps of the (pre-)initialization pair two systems and address the component of both by one
  // index (as MonteCarlo::performCycle refuses)
  if (std::ranges::any_of(
          systems, [&](const System& system) { return system.components.size() != systems.front().components.size(); }))
  {
    throw std::runtime_error(
        "[Molecular dynamics]: the systems must have the same components: a Monte Carlo step pairs two systems and "
        "addresses the component of both by one index\n");
  }
  if (numberOfPreInitializationCycles + numberOfInitializationCycles > 0uz && !systems.empty() &&
      systems.front().components.empty())
  {
    throw std::runtime_error(
        "[Molecular dynamics]: the Monte Carlo (pre-)initialization needs at least one component\n");
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    // FIXED terms are held with SHAKE/RATTLE: refuse what cannot be held before the first step
    system.requireSupportedDynamicsConstraints();
    // the MSD, VACF and end-to-end ACF follow the molecules by their index within a component (as the input reader;
    // the Monte Carlo moves of the initialization come before the sampling)
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(false))
      throw std::runtime_error(std::format("[Molecular dynamics]: system {}: {}\n", system_id, reason.value()));
    if (system.propertyElasticConstantsFluctuation)
    {
      if (system.molecularDynamicsEnsemble != MolecularDynamicsEnsemble::NVT)
        throw std::runtime_error("Stress-fluctuation elastic constants require fixed-cell NVT molecular dynamics");
      throwIfElasticConstantsUnsupported(system);
      if (system.elasticConstantsSampleEvery == 0)
        throw std::runtime_error("ElasticConstantsSampleEvery must be positive");
      if (system.hasExternalField || system.forceField.computePolarization)
        throw std::runtime_error("Stress-fluctuation elastic constants do not support external fields or polarization");
      // the Born term and the stress are those of the atoms, which leave out the constraint forces and the stiffness
      // of a FIXED bond (as the atomic barostat coupling, see thermobarostatVelocityVerlet)
      if (std::ranges::any_of(system.components,
                              [](const Component& component) { return !component.distanceConstraints.empty(); }))
        throw std::runtime_error(
            "Stress-fluctuation elastic constants do not support FIXED (constrained) bonds; use stiff potentials");
    }
    // the integrator evaluates the pair, Ewald and intramolecular forces only
    if (system.hasExternalField)
      throw std::runtime_error(
          "MolecularDynamics does not support an external field: the integrator evaluates no "
          "external-field forces");
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MolecularDynamics);
    if (const std::optional<std::string> reason = system.molecularDynamicsEnsembleMismatchReason())
      throw std::runtime_error(std::format("MolecularDynamics can not run {}\n", reason.value()));
    if (const std::optional<std::string> reason = system.thermobarostatUnsupportedReason())
      throw std::runtime_error(std::format("MolecularDynamics does not support {}\n", reason.value()));
    if (const std::optional<std::string> reason = system.masslessFlexibleSiteReason())
      throw std::runtime_error(std::format("MolecularDynamics can not integrate {}\n", reason.value()));
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);

    // as in MonteCarlo::setup: the serial Gibbs swap shares one active fractional molecule between its boxes (on in
    // the first, off in the others); every other system owns its fractional molecules and keeps them active (they
    // were switched off in every system after the first, which stopped their dU/dlambda sampling)
    system.setContainsTheFractionalMolecules(!(system.usesGibbsSwapCFCMC() && system_id != 0uz));

    // inactive fractional molecules must not contribute dUdlambda: set their groupId to zero
    system.initializeGibbsSwapFractionalMoleculeGroupIds();

    // if the MC/MD hybrid move is on, make sure that interpolation-method include gradients
    if (system.forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Polynomial)
    {
      system.forceField.settings.interpolationScheme = ForceFieldSettings::InterpolationScheme::Tricubic;
    }

    ++system_id;
  }

  // what the Monte Carlo stages before the dynamics need worked out: the ideal-gas Rosenbluth weight of the flexible
  // molecules that are inserted, deleted or probed with configurational bias and were given none
  Preparation::prepareSystems(systems);

  if (outputToFiles)
  {
    createOutputFiles();

    for (std::size_t system_id{0}; const System& system : systems)
    {
      std::ostream stream(streams[system_id].rdbuf());

      std::print(stream, "{}", system.writeOutputHeader());
      std::print(stream, "Random seed: {}\n\n", random.seed);
      std::print(stream, "{}\n", HardwareInfo::writeInfo());
      std::print(stream, "{}", Units::printStatus());
      std::print(stream, "{}", system.writeSystemStatus());
      std::print(stream, "{}", system.forceField.printPseudoAtomStatus());
      std::print(stream, "{}", system.forceField.printForceFieldStatus());
      std::print(stream, "{}", system.writeComponentStatus());
      std::print(stream, "{}", system.reactions.printStatus());
      std::print(stream, "{}", system.crossLinks.printStatus());

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
      outputJsons[system_id]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif

      outputJsons[system_id]["seed"] = random.seed;
      outputJsons[system_id]["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
      outputJsons[system_id]["initialization"]["units"] = Units::jsonStatus();
      outputJsons[system_id]["initialization"]["initialConditions"] = system.jsonSystemStatus();
      outputJsons[system_id]["initialization"]["forceField"] = system.forceField.jsonForceFieldStatus();
      outputJsons[system_id]["initialization"]["forceField"]["pseudoAtoms"] = system.forceField.jsonPseudoAtomStatus();
      outputJsons[system_id]["initialization"]["components"] = system.jsonComponentStatus();
      outputJsons[system_id]["initialization"]["reactions"] = system.reactions.jsonStatus();
      outputJsons[system_id]["initialization"]["crossLinks"] = system.crossLinks.jsonStatus();

      ++system_id;
    }
  }

  createInterpolationGrids();

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    system.precomputeTotalRigidEnergy();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
    system.precomputeTotalGradients();
    system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
        system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
        system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
        system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    system.runningEnergies.rotationalKineticEnergy =
        Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                    system.framework, system.spanOfFrameworkGroupData());

    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      stream << system.runningEnergies.printMC("Recomputed from scratch");
      std::print(stream, "\n\n\n\n");
    }

    ++system_id;
  };
}

void MolecularDynamics::tearDown()
{
  if (outputToFiles)
  {
    requireOpenedOutput(outputToFiles, streams.size(), systems.size());
    output();
  }
}

void MolecularDynamics::preInitialize(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  requireClassicalSystems(systems);
  validateMutualDynamics(*this);
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::PreInitialization) goto continuePreInitializationStage;
  simulationStage = SimulationStage::PreInitialization;

  for (System& system : systems)
  {
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();
    // The Monte Carlo moves of this stage displace, rotate and regrow the molecules: velocities read with the
    // starting configuration no longer belong to it, and the equilibration draws them anew.
    if (numberOfPreInitializationCycles > 0uz) system.initialVelocities.clear();
  }

  for (currentCycle = 0uz; currentCycle < numberOfPreInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    totalNumberOfMolecules = std::transform_reduce(
        systems.begin(), systems.end(), 0uz, [](const std::size_t& acc, const std::size_t& b) { return acc + b; },
        [](const System& system) { return system.numberOfMolecules(); });
    totalNumberOfComponents = systems.front().numerOfAdsorbateComponents();

    numberOfStepsPerCycle = std::max(totalNumberOfMolecules, 20uz) * totalNumberOfComponents;

    for (std::size_t j = 0uz; j != numberOfStepsPerCycle; j++)
    {
      std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
      System& selectedSystem = systems[selectedSystemPair.first];
      System& selectSecondSystem = systems[selectedSystemPair.second];

      std::size_t selectedComponent = selectedSystem.randomComponent(random);
      MC_Moves::performRandomMovePreInitialization(random, selectedSystem, selectSecondSystem, selectedComponent,
                                                   fractionalMoleculeSystem);

      for (System& system : systems)
      {
        for (std::size_t componentId = 0; componentId != system.components.size(); ++componentId)
        {
          system.components[componentId].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(componentId));
        }
      }
    }

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());

          std::print(stream, "{}",
                     system.writePreInitializationStatusReport(currentCycle, numberOfPreInitializationCycles));
          std::print(stream, "{}\n\n\n\n", system.runningEnergies.printMC(""));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if (call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

  continuePreInitializationStage:;
  }
}

void MolecularDynamics::initialize(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  requireClassicalSystems(systems);
  validateMutualDynamics(*this);
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::Initialization) goto continueInitializationStage;
  simulationStage = SimulationStage::Initialization;

  for (System& system : systems)
  {
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();
    // The Monte Carlo moves of this stage displace, rotate and regrow the molecules: velocities read with the
    // starting configuration no longer belong to it, and the equilibration draws them anew.
    if (numberOfInitializationCycles > 0uz) system.initialVelocities.clear();
  }

  for (currentCycle = 0uz; currentCycle < numberOfInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    totalNumberOfMolecules = std::transform_reduce(
        systems.begin(), systems.end(), 0uz, [](const std::size_t& acc, const std::size_t& b) { return acc + b; },
        [](const System& system) { return system.numberOfMolecules(); });
    totalNumberOfComponents = systems.front().numerOfAdsorbateComponents();

    numberOfStepsPerCycle = std::max(totalNumberOfMolecules, 20uz) * totalNumberOfComponents;

    for (std::size_t j = 0uz; j != numberOfStepsPerCycle; j++)
    {
      // move to 'slide' when implemented in llvm
      // [[maybe_unused]] auto s = std::ranges::views::iota(0uz, systems.size());
      // std::ranges::views::slide(s, 2uz);

      std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
      System& selectedSystem = systems[selectedSystemPair.first];
      System& selectSecondSystem = systems[selectedSystemPair.second];

      std::size_t selectedComponent = selectedSystem.randomComponent(random);
      MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectSecondSystem, selectedComponent,
                                                fractionalMoleculeSystem);

      for (System& system : systems)
      {
        for (std::size_t componentId = 0; componentId != system.components.size(); ++componentId)
        {
          system.components[componentId].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(componentId));
        }
      }
    }

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());

          std::print(stream, "{}", system.writeInitializationStatusReport(currentCycle, numberOfInitializationCycles));
          std::print(stream, "{}\n\n\n\n", system.runningEnergies.printMC(""));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if (call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

  continueInitializationStage:;
  }
}

void MolecularDynamics::equilibrate(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  requireClassicalSystems(systems);
  validateMutualDynamics(*this);
  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::Equilibration) goto continueEquilibrationStage;
  simulationStage = SimulationStage::Equilibration;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
    Integrators::initializeVelocities(random, system.moleculeData, system.spanOfMoleculeAtoms(),
                                      system.spanOfMoleculeDynamics(), system.components, system.temperature,
                                      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(),
                                      &system.forceField, system.spanOfGroupData(),
                                      system.spanOfFrameworkGroupData());
    // a configuration read with its velocities starts from those
    system.applyInitialVelocities();

    // Only a conserved momentum can be removed, and then its degrees of freedom go with it, with or without a
    // thermostat. Lab-fixed atoms or an external field exert a net force, and a single molecule would freeze.
    if (system.conservesCenterOfMassMomentum())
    {
      Integrators::removeCenterOfMassVelocityDrift(
          system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
          system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
          system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    }
    system.updateCenterOfMassConstraint();
    if (system.thermostat.has_value())
    {
      system.thermostat->initialize(random);
    }
    if (system.thermobarostat.has_value())
    {
      system.thermobarostat->translationalDegreesOfFreedom =
          barostatTranslationalDegreesOfFreedom(system, system.thermobarostat->coupling);
      system.thermobarostat->centerOfMassConstraint = system.translationalCenterOfMassConstraint;
      system.thermobarostat->logVolumePosition = std::log(system.simulationBox.volume);
      system.thermobarostat->initialize(random);
    }

    system.precomputeTotalGradients();
    system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
        system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
        system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
        system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    system.runningEnergies.rotationalKineticEnergy =
        Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                    system.framework, system.spanOfFrameworkGroupData());
    if (system.thermostat.has_value())
    {
      system.runningEnergies.NoseHooverEnergy = system.thermostat->getEnergy();
    }
    if (system.thermobarostat.has_value())
      system.runningEnergies.thermobarostatEnergy =
          system.thermobarostat->energy(system.simulationBox.volume, system.simulationBox.cell);
    system.resetConservedEnergyBookkeeping();

    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      stream << system.runningEnergies.printMD("Recomputed from scratch", system.referenceEnergy);
      std::print(stream, "\n\n\n\n");
    }

    for (Component& component : system.components)
    {
      component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      component.lambdaGC.clear();
    }

    ++system_id;
  };

  for (currentCycle = 0uz; currentCycle < numberOfEquilibrationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    for (System& system : systems)
    {
      if (currentCycle % 3uz == 0uz) attemptParticleExchange(random, system);
      system.runningEnergies = molecularDynamicsStep(system);

      system.accountConservedEnergy();
    }

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());

          std::print(stream, "{}", system.writeEquilibrationStatusReportMD(currentCycle, numberOfEquilibrationCycles));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if (call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % rescaleWangLandauEvery == 0uz)
    {
      for (System& system : systems)
      {
        for (Component& component : system.components)
        {
          component.lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
        }
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

  continueEquilibrationStage:;
  }
}

void MolecularDynamics::production(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  requireClassicalSystems(systems);
  validateMutualDynamics(*this);
  std::chrono::steady_clock::time_point t1, t2;
  // Record the last solve of each integration step, separately for each box.
  std::vector<Interactions::Polarization::Statistics> statistics;
  if (outputToFiles && std::ranges::any_of(systems, [](const System& s) { return s.forceField.mutualPolarization(); }))
    statistics.resize(systems.size());

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::Production) goto continueProductionStage;
  // 'equilibrate' draws the velocities and sets the masses of the thermostat and barostat chains: without it the
  // production step divided by masses of zero
  if (simulationStage != SimulationStage::Equilibration)
  {
    throw std::runtime_error(
        "[Molecular dynamics]: 'production' needs 'equilibrate' first (with zero cycles, if none are wanted): it sets "
        "up the velocities and the thermostat and barostat masses\n");
  }
  simulationStage = SimulationStage::Production;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
    system.precomputeTotalGradients();
    system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
        system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
        system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
        system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    system.runningEnergies.rotationalKineticEnergy =
        Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                    system.framework, system.spanOfFrameworkGroupData());
    if (system.thermostat.has_value())
    {
      system.runningEnergies.NoseHooverEnergy = system.thermostat->getEnergy();
    }
    if (system.thermobarostat.has_value())
      system.runningEnergies.thermobarostatEnergy =
          system.thermobarostat->energy(system.simulationBox.volume, system.simulationBox.cell);
    system.resetConservedEnergyBookkeeping();

    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      stream << system.runningEnergies.printMD("Recomputed from scratch", system.referenceEnergy);
      std::print(stream, "\n");
    }

    system.mc_moves_statistics.clearMoveStatistics();
    system.mc_moves_cputime.clearTimingStatistics();
    integratorsCPUTime.clearTimingStatistics();

    system.accumulatedDrift = 0.0;

    for (Component& component : system.components)
    {
      component.mc_moves_statistics.clearMoveStatistics();
      component.mc_moves_cputime.clearTimingStatistics();

      component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
      component.lambdaGC.clear();
    }

    ++system_id;
  };

  // every lambda bias to a minimum of zero, histogram by histogram, as in MonteCarlo::production (see
  // System::normalizeLambdaBiasFactors). One minimum over all systems and components was taken off the GC
  // histograms alone: a histogram that lies above the deepest one kept a positive offset, and the weight
  // exp(-bias) of its samples was smaller by that factor, down to zero for a large one.
  System::normalizeLambdaBiasFactors(systems);

  numberOfSteps = 0uz;
  for (currentCycle = 0uz; currentCycle < numberOfProductionCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    estimation.setCurrentSample(currentCycle);

    for (std::size_t index = 0; System& system : systems)
    {
      if (currentCycle % 3uz == 0uz) attemptParticleExchange(random, system);
      system.runningEnergies = molecularDynamicsStep(system);
      if (!statistics.empty() && system.forceField.mutualPolarization()) statistics[index].addLastSolve();
      ++index;
      ++numberOfSteps;

      system.accountConservedEnergy();

      // Stress-fluctuation elastic constants are a production-phase average (the block estimator uses
      // 'estimation.currentBin', which is only advanced during production).
      if (system.propertyElasticConstantsFluctuation && currentCycle % system.elasticConstantsSampleEvery == 0)
      {
        System samplingSystem = system;
        const auto molecularPressure = samplingSystem.computeMolecularPressure();
        system.currentEnergyStatus = molecularPressure.first;
        // The Born term is the affine stiffness of the atoms (with the bonded terms of flexible molecules in it), so
        // the stress it is paired with is the atomic one, as is the kinetic stress: the molecular centre-of-mass
        // virial leaves the intramolecular stress out, and its fluctuations then cannot cancel the stiff bonded
        // modes of the Born term. (The gradients of the step just taken are those at the current positions.)
        const double3x3 atomicStress =
            computeBarostatVirial(system, molecularPressure.second, BarostatCoupling::Atomic) /
            system.simulationBox.volume;
        const double3x3 kineticPressure =
            computeMolecularKineticVirial(system, BarostatCoupling::Atomic) / system.simulationBox.volume;
        const double effectiveKineticEntities =
            // (clamped as in System::sampleProperties: the unsigned difference wrapped around for a box an open
            // ensemble had emptied)
            static_cast<double>(system.translationalDegreesOfFreedom -
                                std::min(system.translationalDegreesOfFreedom,
                                         system.translationalCenterOfMassConstraint)) /
            3.0;
        const ElasticFluctuationTerms terms(stressVoigt(atomicStress), stressVoigt(kineticPressure),
                                            computeGreenLagrangeBornTensor(system), system.beta,
                                            system.simulationBox.volume, effectiveKineticEntities);
        system.propertyElasticConstantsFluctuation->addSample(estimation.currentBin, terms, 1.0);
      }
    }

    // The energies and the pressure tensor of the configuration that is sampled below: computed after the step. They
    // were computed before the particle exchange and the step of this cycle, and the excess pressure of that
    // configuration was then averaged with the ideal-gas pressure N / (beta V) and the weight of the one after
    // them, which a varying number of molecules, volume or weight does not survive.
    for ([[maybe_unused]] System& system : systems)
    {
      // add the sample energy to the averages
      if (currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz)
      {
        std::chrono::steady_clock::time_point time1 = std::chrono::steady_clock::now();
        std::pair<EnergyStatus, double3x3> molecularPressure = system.computeMolecularPressure();
        system.currentEnergyStatus = molecularPressure.first;
        system.currentExcessPressureTensor = molecularPressure.second / system.simulationBox.volume;
        // Under a barostat the reported pressure is the estimator it drives to the external pressure (the atomic
        // pressure under atomic coupling), as in MolecularDynamicsSpatialDecomposition: the molecular pressure was
        // reported whatever the coupling. 'sampleProperties' adds the ideal-gas part back.
        if (system.thermobarostat.has_value())
        {
          system.currentExcessPressureTensor =
              barostatPressureTensor(system, molecularPressure.second, system.thermobarostat->coupling,
                                     system.thermobarostat->translationalDegreesOfFreedom);
          const double ideal = system.sampledIdealPressure();
          system.currentExcessPressureTensor.ax -= ideal;
          system.currentExcessPressureTensor.by -= ideal;
          system.currentExcessPressureTensor.cz -= ideal;
        }
        std::chrono::steady_clock::time_point time2 = std::chrono::steady_clock::now();
        system.mc_moves_cputime.energyPressureComputation += (time2 - time1);
        system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
      }
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);
      ++system_id;
    }

    // sample properties
    for (std::size_t system_id{0}; System& system : systems)
    {
      // (the pressure is sampled in the cycles its tensor was computed for)
      // (dU/dlambda of the polarization reads the field and the structure factors of the Monte Carlo moves, which
      // the dynamics does not update)
      system.refreshPolarizationCachesForDUdlambda();
      system.sampleProperties(system_id, estimation.currentBin, currentCycle, false,
                              currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz);
      // MD forces from the integrator step above are current; reuse them for the force-based RDF.
      if (system.forceBasedRDFSampleDue(currentCycle))
      {
        system.sampleForceBasedRDFFromCurrentGradients(currentCycle, estimation.currentBin);
      }

      ++system_id;
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());
          std::print(stream, "{}", system.writeProductionStatusReportMD(currentCycle, numberOfProductionCycles));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if (call_back_function)
      {
        call_back_function();
      }
    }

    // The parameters of the Monte Carlo moves are not adapted in production, as in the Monte Carlo drivers: a
    // run with particle exchange grows its molecules with them, and a kernel that changes while it is sampled
    // is not the kernel of one chain (the counts the adaptation reads were reset under the statistics as well).

    // output properties to files
    for (std::size_t system_id{0}; System& system : systems)
    {
      if (!outputToFiles) break;
      if (system.propertyConventionalRadialDistributionFunction.has_value())
      {
        system.propertyConventionalRadialDistributionFunction->writeOutput(
            system.forceField, system_id, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, currentCycle);
      }

      if (system.propertyRadialDistributionFunction.has_value())
      {
        system.propertyRadialDistributionFunction->writeOutput(
            system.forceField, system_id, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, currentCycle);
      }
      if (system.propertyDensityGrid.has_value())
      {
        system.propertyDensityGrid->writeOutput(system_id, system.simulationBox, system.forceField, system.framework,
                                                system.components, currentCycle,
                                            system.spanOfFrameworkAtoms());
      }

      if (system.propertyMSD.has_value())
      {
        system.propertyMSD->writeOutput(system_id, system.components, currentCycle);
      }

      if (system.propertyVACF.has_value())
      {
        system.propertyVACF->writeOutput(system_id, system.components, currentCycle);
      }

      if (system.propertyEndToEndACF.has_value())
      {
        system.propertyEndToEndACF->writeOutput(system_id, system.components, currentCycle);
      }

      if (system.propertyMoleculeProperties.has_value())
      {
        system.propertyMoleculeProperties->writeOutput(system_id, system.components, currentCycle);
      }

      if (system.propertyMoleculeShape.has_value())
      {
        system.propertyMoleculeShape->writeOutput(system_id, system.components, currentCycle);
      }

      if (system.propertyMoleculeBackbone.has_value())
      {
        system.propertyMoleculeBackbone->writeOutput(system_id, system.components, currentCycle);
      }

      // the histograms of the energy and of the number of molecules are sampled with the other properties (see
      // System::sampleProperties) and were written by the Monte Carlo drivers only
      if (system.averageEnergyHistogram.has_value())
      {
        system.averageEnergyHistogram->writeOutput(system_id, currentCycle);
      }
      if (system.averageNumberOfMoleculesHistogram.has_value())
      {
        system.averageNumberOfMoleculesHistogram->writeOutput(system_id, system.components, currentCycle);
      }

      ++system_id;
    }

    checkpointIfDue(currentCycle);
    t2 = std::chrono::steady_clock::now();
    totalSimulationTime += (t2 - t1);
  continueProductionStage:;
  }

  // the samples of the time-evolution properties collected over all stages
  for (std::size_t system_id{0}; System& system : systems)
  {
    if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle, true);
    if (!statistics.empty() && statistics[system_id].solves)
    {
      const auto& pcg = statistics[system_id];
      std::print(streams[system_id], "Mutual polarization PCG over {} production steps, mean iterations {:.3f}, "
                                     "maximum {}, final relative residual {:.6e}\n",
                 pcg.solves, pcg.averageIterations(), pcg.maximumIterations, pcg.lastRelativeResidual);
      outputJsons[system_id]["mutualPolarization"] = {{"steps", pcg.solves},
                                                     {"averageIterations", pcg.averageIterations()},
                                                     {"maximumIterations", pcg.maximumIterations},
                                                     {"lastRelativeResidual", pcg.lastRelativeResidual}};
    }
    ++system_id;
  }

  // output properties to files; cycle zero writes whatever the interval of a property (the last cycle wrote only
  // when it is a multiple of it, and the samples since the last write, all of them in a short run, were lost)
  for (std::size_t system_id{0}; System& system : systems)
  {
    if (!outputToFiles) break;
    if (system.propertyConventionalRadialDistributionFunction.has_value())
    {
      system.propertyConventionalRadialDistributionFunction->writeOutput(
          system.forceField, system_id, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, 0uz);
    }

    if (system.propertyRadialDistributionFunction.has_value())
    {
      system.propertyRadialDistributionFunction->writeOutput(system.forceField, system_id, system.simulationBox.volume,
                                                             system.totalNumberOfPseudoAtoms, 0uz);
    }
    if (system.propertyDensityGrid.has_value())
    {
      system.propertyDensityGrid->writeOutput(system_id, system.simulationBox, system.forceField, system.framework,
                                              system.components, 0uz,
                                            system.spanOfFrameworkAtoms());
    }

    if (system.propertyMSD.has_value())
    {
      system.propertyMSD->writeOutput(system_id, system.components, 0uz);
    }

    if (system.propertyVACF.has_value())
    {
      system.propertyVACF->writeOutput(system_id, system.components, 0uz);
    }

    if (system.propertyEndToEndACF.has_value())
    {
      system.propertyEndToEndACF->writeOutput(system_id, system.components, 0uz);
    }

    if (system.propertyMoleculeProperties.has_value())
    {
      system.propertyMoleculeProperties->writeOutput(system_id, system.components, 0uz);
    }

    if (system.propertyMoleculeShape.has_value())
    {
      system.propertyMoleculeShape->writeOutput(system_id, system.components, 0uz);
    }

    if (system.propertyMoleculeBackbone.has_value())
    {
      system.propertyMoleculeBackbone->writeOutput(system_id, system.components, 0uz);
    }

    if (system.averageEnergyHistogram.has_value())
    {
      system.averageEnergyHistogram->writeOutput(system_id, 0uz);
    }
    if (system.averageNumberOfMoleculesHistogram.has_value())
    {
      system.averageNumberOfMoleculesHistogram->writeOutput(system_id, system.components, 0uz);
    }

    ++system_id;
  }
}

void MolecularDynamics::output()
{
  MCMoveCpuTime total;
  MCMoveStatistics countTotal;
  for (const System& system : systems)
  {
    total += system.mc_moves_cputime;
    countTotal += system.mc_moves_statistics;
    for (const Component& component : system.components)
    {
      countTotal += component.mc_moves_statistics;
    }
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    std::print(stream, "\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "                             Simulation finished!\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "\n");

    std::print(stream, "Final state after {} cycles\n\n", numberOfProductionCycles);

    std::print(stream, "Production run CPU timings of the MD simulation\n");
    std::print(stream, "========================================================================================================================\n\n");

    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(stream, "{}", component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(stream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(stream, "{}", integratorsCPUTime.writeIntegratorsCPUTimeStatistics(totalSimulationTime));
    std::print(stream, "\n\n");

    std::print(stream, "{}",
               system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework,
                                                              system.components, system.usesMBX()));

    std::print(stream, "Temperature averages and statistics:\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "{}", system.averageTemperature.writeAveragesStatistics("Total"));
    std::print(stream, "{}", system.averageTranslationalTemperature.writeAveragesStatistics("Translational"));
    std::print(stream, "{}", system.averageRotationalTemperature.writeAveragesStatistics("Rotational"));

    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(stream, "{}", system.averagePressure.writeAveragesStatistics());
    }
    if (system.propertyElasticConstantsFluctuation)
    {
      std::print(stream, "{}", system.propertyElasticConstantsFluctuation->writeAveragesStatistics());
      outputJsons[system_id]["properties"]["elasticConstantsFromStressFluctuations"] =
          system.propertyElasticConstantsFluctuation->jsonAveragesStatistics();
    }

    std::print(
        stream, "{}",
        system.averageEnthalpiesOfAdsorption.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(
        stream, "{}",
        system.averagePartialMolarProperties.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(stream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));

    outputJsons[system_id]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    outputJsons[system_id]["properties"]["averagePressure"] = system.averagePressure.jsonAveragesStatistics();
    outputJsons[system_id]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
    outputJsons[system_id]["properties"]["averageEnthalpy"] =
        system.averageEnthalpiesOfAdsorption.jsonAveragesStatistics(system.swappableComponents, system.components);
    outputJsons[system_id]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);
    std::ofstream json(
        std::format("output/output_{}_{}.s{}.json", system.temperature, system.input_pressure, system_id));
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MolecularDynamics& mc)
{
  archive << mc.versionNumber;

  archive << mc.outputToFiles;
  archive << mc.random;

  archive << mc.numberOfProductionCycles;
  archive << mc.numberOfSteps;
  archive << mc.numberOfPreInitializationCycles;
  archive << mc.numberOfInitializationCycles;
  archive << mc.numberOfEquilibrationCycles;

  archive << mc.printEvery;
  archive << mc.writeRestartEvery;
  archive << mc.writeBinaryRestartEvery;
  archive << mc.rescaleWangLandauEvery;
  archive << mc.optimizeMCMovesEvery;

  archive << mc.currentCycle;
  archive << mc.absoluteCurrentCycle;
  archive << mc.simulationStage;

  archive << mc.systems;
  // the JSON output so far: its header (version, seed, initial conditions) is written by setup(), which a resumed
  // run skips, so the final output written after a restart lost it
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : mc.outputJsons) jsons.push_back(json.dump());
    archive << jsons;
  }
  archive << mc.fractionalMoleculeSystem;

  archive << mc.estimation;
  archive << mc.totalSimulationTime;
  archive << integratorsCPUTime;

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MolecularDynamics& mc)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > mc.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'MolecularDynamics' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> mc.outputToFiles;
  archive >> mc.random;

  archive >> mc.numberOfProductionCycles;
  archive >> mc.numberOfSteps;
  archive >> mc.numberOfPreInitializationCycles;
  archive >> mc.numberOfInitializationCycles;
  archive >> mc.numberOfEquilibrationCycles;

  archive >> mc.printEvery;
  archive >> mc.writeRestartEvery;
  archive >> mc.writeBinaryRestartEvery;
  archive >> mc.rescaleWangLandauEvery;
  archive >> mc.optimizeMCMovesEvery;

  archive >> mc.currentCycle;
  archive >> mc.absoluteCurrentCycle;
  archive >> mc.simulationStage;

  archive >> mc.systems;
  {
    std::vector<std::string> jsons;
    archive >> jsons;
    mc.outputJsons.clear();
    for (const std::string& json : jsons) mc.outputJsons.push_back(nlohmann::json::parse(json));
  }
  archive >> mc.fractionalMoleculeSystem;

  archive >> mc.estimation;
  archive >> mc.totalSimulationTime;
  archive >> integratorsCPUTime;

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format(
        "MolecularDynamics: Invalid magic number {} at the end of the restart data\n", magicNumber));
  }
  return archive;
}
