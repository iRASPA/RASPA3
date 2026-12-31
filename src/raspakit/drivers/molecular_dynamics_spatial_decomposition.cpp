module;

module molecular_dynamics_spatial_decomposition;

import std;

import finite_value;

import hardware_info;
import archive;
import graceful_shutdown;
import system;
import interactions_ewald;
import interactions_mutual_polarization;
import framework;
import randomnumbers;
import input_reader;
import component;
import polymer_links;
import averages;
import property_loading;
import units;
import simulationbox;
import forcefield;
import energy_status;
import energy_status_inter;
import energy_status_intra;
import energy_dudlambda;
import running_energy;
import atom;
import atom_dynamics;
import molecule;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import mc_moves;
import mc_moves_cputime;
import mc_moves_statistics;
import integrators;
import integrators_compute;
import integrators_update;
import integrators_cputime;
import thermobarostat;
import minimization_cell_layout;
import elastic_constants;
import system_preparation;
import spatial_decomposition_settings;
import force_engine;
import spatial_decomposition_integrator;
import interactions_intermolecular;
import interactions_framework_molecule;

namespace
{
using namespace SpatialDecompositionIntegrator;

// The molecule-range passes of the integrator (ranges, centre-of-mass table, kinetic energies) and the NVE / NVT
// velocity-Verlet step are shared with the hybrid MC move and live in spatial_decomposition_integrator; the
// barostat couplings and the thermobarostat step below build on them.

// Barostat coupling of the velocities (mobile frameworks use the resident integrator). With molecular coupling the
// cell acts on the centre-of-mass velocity V of every molecule only: each atom (or rigid group) of a non-rigid
// molecule receives the same increment (S - 1) V, so the velocities relative to the centre of mass are untouched;
// the table holds V of every molecule on entry and S V on return. With atomic coupling every flexible atom is
// scaled individually (the table is not used).
void applyVelocityMatrix(System& system, const MoleculeRange& range, const double3x3& matrix,
                         BarostatCoupling coupling, CenterOfMassTable& table)
{
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<GroupState> groupData = system.spanOfGroupData();
  std::size_t atomIndex = range.atomBegin;
  std::size_t groupIndex = range.groupBegin;
  for (std::size_t m = range.moleculeBegin; m < range.moleculeEnd; ++m)
  {
    Molecule& molecule = system.moleculeData[m];
    const Component& component = system.components[molecule.componentId];
    molecule.velocity = matrix * molecule.velocity;
    if (!component.rigid && coupling == BarostatCoupling::Molecular)
    {
      const double3 comVelocity = table.velocity[m];
      const double3 increment = matrix * comVelocity - comVelocity;
      table.velocity[m] = matrix * comVelocity;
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
    if (component.rigid) table.velocity[m] = molecule.velocity;
    atomIndex += molecule.numberOfAtoms;
  }
}

// Cell and position propagation. The coupled points (centres of mass of rigid molecules; with molecular coupling the
// centres of mass of all molecules, with atomic coupling the rigid groups and the flexible atoms individually) are
// propagated with the cell by 'propagateCellAndPosition'. With molecular coupling the atoms and rigid groups of a
// non-rigid molecule then follow their centre of mass, R_com' - R_com, plus the plain drift of their velocity
// relative to the centre of mass, dt (v - V): the internal geometry is not strained by the cell.
//
// With molecular coupling the coupled points are taken from the table (filled with positions by centersOfMass
// after the velocity half-kick); on return the table holds the propagated centres of mass and `comDisplacement`
// the shift R_com' - R_com of every molecule, which distributeCenterOfMassDisplacement applies to the atoms and
// rigid groups range by range. With atomic coupling the points are updated in place here.
void propagateCell(System& system, const double3x3& cellVelocity, BarostatCoupling coupling,
                   CenterOfMassTable& table, std::vector<double3>& comDisplacement)
{
  std::span<Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<GroupState> groupData = system.spanOfGroupData();

  // the coupled points are at most one per atom (plus the rigid groups); the buffers persist between steps so
  // that the NPT step does not reallocate them every time
  static thread_local std::vector<double3> positions;
  static thread_local std::vector<double3> velocities;
  static thread_local std::vector<double3*> targets;
  const std::size_t numberOfMolecules = system.moleculeData.size();
  positions.clear();
  velocities.clear();
  targets.clear();
  std::size_t atomIndex{};
  std::size_t groupIndex{};
  const bool molecular = coupling == BarostatCoupling::Molecular;
  if (molecular)
  {
    positions.assign(table.position.begin(), table.position.begin() + static_cast<std::ptrdiff_t>(numberOfMolecules));
    velocities.assign(table.velocity.begin(), table.velocity.begin() + static_cast<std::ptrdiff_t>(numberOfMolecules));
  }
  const std::size_t capacity = moleculeAtoms.size() + groupData.size();
  if (!molecular)
  {
    positions.reserve(capacity);
    velocities.reserve(capacity);
    targets.reserve(capacity);
  }
  for (Molecule& molecule : system.moleculeData)
  {
    if (molecular) break;
    const Component& component = system.components[molecule.componentId];
    if (component.rigid)
    {
      positions.push_back(molecule.centerOfMassPosition);
      velocities.push_back(molecule.velocity);
      targets.push_back(&molecule.centerOfMassPosition);
    }
    else if (component.isSemiFlexible())
    {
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

  double3x3 cell = system.simulationBox.cell;
  const bool upper = system.thermobarostat->cellType == CellMinimizationType::RegularUpperTriangle ||
                     system.thermobarostat->cellType == CellMinimizationType::MonoclinicUpperTriangle;
  propagateCellAndPosition(cell, positions, velocities, cellVelocity, system.timeStep, upper);
  if (!isFiniteValue(cell.determinant()) || cell.determinant() <= 1.0e-10)
    throw std::runtime_error("Thermobarostat produced an invalid or singular cell");
  if (molecular)
  {
    comDisplacement.resize(numberOfMolecules);
    for (std::size_t m = 0; m < numberOfMolecules; ++m)
    {
      Molecule& molecule = system.moleculeData[m];
      if (system.components[molecule.componentId].rigid)
      {
        molecule.centerOfMassPosition = positions[m];
        comDisplacement[m] = double3{};
      }
      else
      {
        comDisplacement[m] = positions[m] - table.position[m];
      }
      table.position[m] = positions[m];
    }
  }
  else
  {
    for (std::size_t i = 0; i != targets.size(); ++i)
    {
      if (targets[i] != nullptr) *targets[i] = positions[i];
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
  // The reciprocal mesh and the stored rigid-framework structure factor belong to the old cell.
  system.precomputeTotalRigidEnergy();
}

// Molecular coupling: the atoms and rigid groups of the non-rigid molecules of the range follow their centre of
// mass, R_com' - R_com, plus the plain drift of their velocity relative to the centre of mass, dt (v - V).
void distributeCenterOfMassDisplacement(System& system, const MoleculeRange& range, const CenterOfMassTable& table,
                                        const std::vector<double3>& comDisplacement)
{
  std::span<Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<GroupState> groupData = system.spanOfGroupData();
  const double dt = system.timeStep;
  std::size_t atomIndex = range.atomBegin;
  std::size_t groupIndex = range.groupBegin;
  for (std::size_t m = range.moleculeBegin; m < range.moleculeEnd; ++m)
  {
    const Molecule& molecule = system.moleculeData[m];
    const Component& component = system.components[molecule.componentId];
    if (!component.rigid)
    {
      const double3 displacement = comDisplacement[m];
      const double3 comVelocity = table.velocity[m];
      if (component.isSemiFlexible())
      {
        std::size_t rigidRank{};
        for (const Fragment& group : component.fragmentGraph.fragments)
        {
          if (group.isRigidBody())
          {
            GroupState& state = groupData[groupIndex + rigidRank];
            state.centerOfMassPosition += displacement + dt * (state.velocity - comVelocity);
            ++rigidRank;
          }
        }
        for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
        {
          if (!component.rigidFragmentContaining(i).has_value())
            moleculeAtoms[atomIndex + i].position +=
                displacement + dt * (moleculeDynamics[atomIndex + i].velocity - comVelocity);
        }
      }
      else
      {
        for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
          moleculeAtoms[atomIndex + i].position +=
              displacement + dt * (moleculeDynamics[atomIndex + i].velocity - comVelocity);
      }
    }
    atomIndex += molecule.numberOfAtoms;
    groupIndex += rigidGroupsOf(component);
  }
}

// A single bulk component can use running totals directly. Frameworks, mixtures,
// polymer links and full-strength intramolecular pairs need a separate sample
// to partition the pair and reciprocal energies.
bool canUseRunningTotals(const System& system)
{
  if (system.framework || !system.polymerLinks.empty() || system.components.size() != 1) return false;
  const auto& exclusions = system.components.front().intraMolecularPotentials.exclusions;
  return exclusions.numberOfNonExcludedPairs() == exclusions.scaledPairs.size();
}

// Thermobarostat step (NPT / NPT-PR) with the engine forces. The barostat is driven by the virial of the
// points it couples to (molecular coupling: the centres of mass of all molecules; atomic coupling: centers of
// rigid molecules and rigid groups, flexible atoms individually), obtained from the engine's molecular pressure
// tensor with 'computeBarostatVirial'; its kinetic partner is 'computeMolecularKineticVirial'. The reported
// pressure is the estimator of the same coupling (see 'barostatPressureTensor'), so its average is the set point.
RunningEnergy engineThermobarostatVelocityVerlet(System& system, ForceEngine& engine)
{
  if (engine.usesResident())
  {
    // Molecular barostat coupling on the device, with the chains on the host from device reductions.
    std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    RunningEnergy energies = engine.residentVelocityVerlet(system);
    integratorsCPUTime.velocityVerlet += std::chrono::steady_clock::now() - start;
    return energies;
  }

  // The constraint forces are left out of the atomic virial: with constrained bonds the barostat has to couple to
  // the centres of mass of the molecules, where forces inside a molecule cancel.
  if (system.thermobarostat->coupling == BarostatCoupling::Atomic &&
      std::ranges::any_of(system.components,
                          [](const Component& component) { return !component.distanceConstraints.empty(); }))
  {
    throw std::runtime_error(
        "[Molecular dynamics]: molecules with FIXED (constrained) bonds need 'BarostatCoupling' : \"Molecular\"\n");
  }
  Thermobarostat& barostat = *system.thermobarostat;
  // a local reference: a thread_local is not captured by the lambdas below, each worker thread would see its own
  static thread_local IntegratorWorkspace workspace;
  IntegratorWorkspace& w = workspace;
  w.prepare(system, engine.numberOfThreads());
  const std::vector<Component>& components = system.components;
  const ForceField* forceField = &system.forceField;
  const double dt = system.timeStep;
  const BarostatCoupling coupling = barostat.coupling;
  const bool molecular = coupling == BarostatCoupling::Molecular;
  const bool thermostat = system.thermostat.has_value();

  // The Langevin thermostat acts before the pass below takes the centre-of-mass velocities and the kinetic virial
  // of the thermostatted velocities (it commutes with the barostat chain, which sees the cell only).
  if (thermostat && system.thermostat->isLangevin()) SpatialDecompositionIntegrator::langevinHalfStep(system);

  // an upper-triangular cell rate is driven by the unsymmetrized virial (see System::computeMolecularPressure)
  const bool symmetricVirial = barostat.cellType != CellMinimizationType::RegularUpperTriangle &&
                               barostat.cellType != CellMinimizationType::MonoclinicUpperTriangle;
  const double3x3 pressureBefore = computeBarostatVirial(
      system, symmetricVirial ? engine.molecularPressureTensor() : engine.unsymmetrizedMolecularPressureTensor(),
      coupling, symmetricVirial);
  // one pass: the centre-of-mass velocities of the molecules and their kinetic virial (molecular coupling), the
  // kinetic energies for the thermostat
  forEachRange(engine, w,
               [&](std::size_t r, const MoleculeRange& range)
               {
                 if (molecular)
                 {
                   centersOfMass(system, range, false, w.table);
                   w.virial[r] = tableKineticVirial(range, w.table);
                 }
                 if (thermostat) w.kinetic[r] = rangeKineticEnergies(system, range);
               });
  const double3x3 kineticUnscaled = molecular ? w.totalVirial() : computeMolecularKineticVirial(system, coupling);

  const double barostatKinetic = barostat.barostatKineticEnergy();
  const double chainScale = barostat.chainStep(barostatKinetic);
  barostat.logVolumeVelocity *= chainScale;
  barostat.cellVelocity = barostat.cellVelocity * chainScale;

  // the thermostat scaling is applied in the next pass, together with the barostat coupling
  std::pair<double, double> scaling{1.0, 1.0};
  if (thermostat)
  {
    const auto [translational, rotational] = w.totalKinetic();
    scaling = system.thermostat->NoseHooverNVT(translational, rotational);
  }
  // the barostat kick follows the particle chain (the mirror image of the closing half-step): it takes the kinetic
  // virial of the scaled velocities
  const double3x3 kineticBefore = kineticUnscaled * (scaling.first * scaling.first);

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
        cellForce(pressureBefore, correctedKinetic, system.simulationBox.volume, barostat.pressure, barostat.cellMass,
                  barostat.temperature, barostat.cellType, barostat.monoclinicAngle);
    barostat.cellVelocity += 0.5 * system.timeStep * acceleration;
    barostat.cellVelocity = projectCellTensor(barostat.cellVelocity, barostat.cellType, barostat.monoclinicAngle);
    cellRate = barostat.cellVelocity;
  }

  const double3x3 propagator = velocityPropagator(cellRate, 0.5 * dt, barostat.translationalDegreesOfFreedom);
  // one pass: thermostat scaling, barostat coupling of the velocities, the half-kick, and (molecular coupling) the
  // centres of mass with their velocities as the coupled points of the cell propagation
  forEachRange(engine, w,
               [&](std::size_t, const MoleculeRange& range)
               {
                 const RangeViews v = viewsOf(system, range);
                 if (thermostat)
                 {
                   Integrators::scaleVelocities(v.molecules, v.atoms, v.dynamics, components, scaling, std::nullopt, {},
                                                v.groups, {});
                   // every translational velocity is scaled by scaling.first, so the centres of mass are too
                   if (molecular)
                   {
                     for (std::size_t m = range.moleculeBegin; m < range.moleculeEnd; ++m)
                       w.table.velocity[m] *= scaling.first;
                   }
                 }
                 applyVelocityMatrix(system, range, propagator, coupling, w.table);
                 Integrators::updateVelocities(v.molecules, v.atoms, v.dynamics, components, dt, std::nullopt, {}, {},
                                               forceField, v.groups, {});
                 if (molecular) centersOfMass(system, range, true, w.table);
               });
  propagateCell(system, cellRate, coupling, w.table, w.comDisplacement);
  if (molecularDynamicsUsesIsotropicBarostat(barostat.ensemble))
    barostat.logVolumePosition += dt * barostat.logVolumeVelocity;
  forEachRange(engine, w,
               [&](std::size_t, const MoleculeRange& range)
               {
                 const RangeViews v = viewsOf(system, range);
                 if (molecular) distributeCenterOfMassDisplacement(system, range, w.table, w.comDisplacement);
                 Integrators::applyPositionConstraints(v.molecules, v.atoms, v.dynamics, components, dt);
                 Integrators::noSquishFreeRotorOrderTwo(v.molecules, components, dt, v.groups, std::nullopt, {});
                 Integrators::createCartesianPositions(v.molecules, v.atoms, components, v.groups, std::nullopt, {}, {});
               });

  RunningEnergy energies = engine.computeGradients(system, true);

  // one pass: the second half-kick, the barostat coupling of the velocities, the centre-of-mass velocities with
  // their kinetic virial (molecular coupling) and the kinetic energies
  forEachRange(engine, w,
               [&](std::size_t r, const MoleculeRange& range)
               {
                 const RangeViews v = viewsOf(system, range);
                 Integrators::updateCenterOfMassAndQuaternionGradients(v.molecules, v.atoms, v.dynamics, components,
                                                                       v.groups, std::nullopt, {}, {});
                 Integrators::updateVelocities(v.molecules, v.atoms, v.dynamics, components, dt, std::nullopt, {}, {},
                                               forceField, v.groups, {});
                 Integrators::applyVelocityConstraints(v.molecules, v.atoms, v.dynamics, components);
                 if (molecular) centersOfMass(system, range, false, w.table);
                 applyVelocityMatrix(system, range, propagator, coupling, w.table);
                 if (molecular) w.virial[r] = tableKineticVirial(range, w.table);
                 w.kinetic[r] = rangeKineticEnergies(system, range);
               });

  {
    const auto [translational, rotational] = w.totalKinetic();
    energies.translationalKineticEnergy = translational;
    energies.rotationalKineticEnergy = rotational;
  }
  const double3x3 pressureAfter = computeBarostatVirial(
      system, symmetricVirial ? engine.molecularPressureTensor() : engine.unsymmetrizedMolecularPressureTensor(),
      coupling, symmetricVirial);
  const double3x3 kineticAfter = molecular ? w.totalVirial() : computeMolecularKineticVirial(system, coupling);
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
    barostat.cellVelocity += 0.5 * system.timeStep *
                             cellForce(pressureAfter, correctedKinetic, system.simulationBox.volume, barostat.pressure,
                                       barostat.cellMass, barostat.temperature, barostat.cellType,
                                       barostat.monoclinicAngle);
    barostat.cellVelocity = projectCellTensor(barostat.cellVelocity, barostat.cellType, barostat.monoclinicAngle);
  }

  if (thermostat)
  {
    scaling = system.thermostat->NoseHooverNVT(energies.translationalKineticEnergy, energies.rotationalKineticEnergy);
    forEachRange(engine, w,
                 [&](std::size_t, const MoleculeRange& range)
                 {
                   const RangeViews v = viewsOf(system, range);
                   Integrators::scaleVelocities(v.molecules, v.atoms, v.dynamics, components, scaling, std::nullopt, {},
                                                v.groups, {});
                 });
    // the reported kinetic energies are those of the scaled velocities, the state the chain energy belongs to
    // (as in the NVT step)
    energies.translationalKineticEnergy *= scaling.first * scaling.first;
    energies.rotationalKineticEnergy *= scaling.second * scaling.second;
    if (system.thermostat->isLangevin())
    {
      std::tie(energies.translationalKineticEnergy, energies.rotationalKineticEnergy) =
          SpatialDecompositionIntegrator::langevinHalfStep(system);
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

MolecularDynamicsSpatialDecomposition::MolecularDynamicsSpatialDecomposition() : random(std::nullopt) {};

MolecularDynamicsSpatialDecomposition::MolecularDynamicsSpatialDecomposition(InputReader& reader) noexcept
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
      engineSettings(reader.spatialDecompositionSettings),
      outputJsons(systems.size()),
      estimation(reader.numberOfBlocks, reader.numberOfProductionCycles)
{
}

static void validateMutualStages(const MolecularDynamicsSpatialDecomposition& md)
{
  for (const auto& system : md.systems)
  {
    if (!system.forceField.mutualPolarization()) continue;
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MolecularDynamicsSpatialDecomposition);
    if (md.numberOfPreInitializationCycles || md.numberOfInitializationCycles)
      throw std::runtime_error("Mutual polarization requires zero MC initialization cycles. Use MD equilibration instead.");
  }
}

void MolecularDynamicsSpatialDecomposition::run()
{
  validateMutualStages(*this);
  Interactions::ElectrostaticScratchScope scratchScope;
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
      throw std::runtime_error(
          "MolecularDynamicsSpatialDecomposition::run(): no resume dispatch for the checkpointed simulation stage");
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

void MolecularDynamicsSpatialDecomposition::createOutputFiles()
{
  const std::ios::openmode mode = (simulationStage != SimulationStage::Uninitialized) ? std::ios::app : std::ios::out;

  // a second call replaces the streams: appended ones were never indexed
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

void MolecularDynamicsSpatialDecomposition::writeCheckpoint()
{
  if (checkpointWriter)
    checkpointWriter();
  else
    writeBinaryRestartFile(*this);
}

void MolecularDynamicsSpatialDecomposition::checkpointIfDue(std::size_t cycle)
{
  // After every 'writeBinaryRestartEvery' cycles of the stage: the cycle counted here is the one that has just been
  // done, from zero, and the test on it wrote after the first cycle and then one cycle after each interval, and
  // never at the end of a stage of exactly that many cycles.
  const bool periodic =
      writeBinaryRestartEvery != 0uz && (cycle + 1uz) % writeBinaryRestartEvery == 0uz && outputToFiles;
  const bool stop = GracefulShutdown::requested();
  const bool coordinates = outputToFiles && writeRestartEvery && (cycle + 1uz) % writeRestartEvery == 0uz;
  if (!periodic && !stop && !coordinates) return;

  // a graceful stop (or a writeBinaryRestartEvery that is not a multiple of printEvery) can fall between
  // host downloads; the archive must see the current device positions
  if (!engines.empty())
  {
    const bool production = simulationStage == SimulationStage::Production;
    for (std::size_t system_id{0}; system_id < systems.size(); ++system_id)
      refreshHostState(system_id, production, true);
  }

  if (coordinates)
    for (std::size_t id = 0; id < systems.size(); ++id) systems[id].writeRestartFile(id);
  if (periodic || stop) writeCheckpoint();
  if (stop)
  {
    for (std::ofstream& outputStream : streams) std::flush(outputStream);
    GracefulShutdown::exitAfterCheckpoint();
  }
}

void MolecularDynamicsSpatialDecomposition::setup()
{
  validateMutualStages(*this);
  // (the forces of these systems are those of the classical force field)
  System::requireWithoutMBX(systems, "MolecularDynamicsSpatialDecomposition");
  // as MolecularDynamics::setup: the Monte Carlo steps of the (pre-)initialization pair two systems and address the
  // component of both by one index
  if (std::ranges::any_of(
          systems, [&](const System& system) { return system.components.size() != systems.front().components.size(); }))
  {
    throw std::runtime_error(
        "MolecularDynamicsSpatialDecomposition: the systems must have the same components: a Monte Carlo step pairs "
        "two systems and addresses the component of both by one index\n");
  }
  if (numberOfPreInitializationCycles + numberOfInitializationCycles > 0uz && !systems.empty() &&
      systems.front().components.empty())
  {
    throw std::runtime_error(
        "MolecularDynamicsSpatialDecomposition: the Monte Carlo (pre-)initialization needs at least one component\n");
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MolecularDynamicsSpatialDecomposition);
    // FIXED terms are held with SHAKE/RATTLE: refuse what cannot be held before the first step
    system.requireSupportedDynamicsConstraints();
    std::string unsupportedFeature;
    if (!ForceEngine::supports(system, unsupportedFeature))
    {
      throw std::runtime_error(
          std::format("MolecularDynamicsSpatialDecomposition: system {} uses {}, which the spatial-decomposition "
                      "force engine does not support; use 'SimulationType': 'MolecularDynamics'\n",
                      system_id, unsupportedFeature));
    }
    if (system.propertyElasticConstantsFluctuation)
    {
      throw std::runtime_error(
          "MolecularDynamicsSpatialDecomposition: stress-fluctuation elastic constants are not available with the "
          "spatial-decomposition force engine; use 'SimulationType': 'MolecularDynamics'\n");
    }
    if (const std::optional<std::string> reason = system.molecularDynamicsEnsembleMismatchReason())
    {
      throw std::runtime_error(
          std::format("MolecularDynamicsSpatialDecomposition: system {} can not run {}\n", system_id, reason.value()));
    }
    const bool affineFixedSites = system.hasMobileMeshFramework();
    if (const auto why = system.thermobarostatUnsupportedReason(affineFixedSites))
    {
      throw std::runtime_error(
          std::format("MolecularDynamicsSpatialDecomposition: system {} uses {}\n", system_id, *why));
    }
    if (const std::optional<std::string> reason = system.masslessFlexibleSiteReason())
    {
      throw std::runtime_error(std::format("MolecularDynamicsSpatialDecomposition: system {} can not integrate {}\n",
                                           system_id, reason.value()));
    }
    // as MolecularDynamics::setup: the MSD, VACF and end-to-end ACF follow the molecules by their index within a
    // component (for systems built programmatically, which the input reader does not check)
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(false))
    {
      throw std::runtime_error(
          std::format("MolecularDynamicsSpatialDecomposition: system {}: {}\n", system_id, reason.value()));
    }

    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);

    // as in MonteCarlo::setup: the serial Gibbs swap shares one active fractional molecule between its boxes (on in
    // the first, off in the others); every other system owns its fractional molecules and keeps them active (they
    // were switched off in every system after the first, which stopped their dU/dlambda sampling)
    system.setContainsTheFractionalMolecules(!(system.usesGibbsSwapCFCMC() && system_id != 0uz));
    system.initializeGibbsSwapFractionalMoleculeGroupIds();

    if (system.forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Polynomial)
    {
      system.forceField.settings.interpolationScheme = ForceFieldSettings::InterpolationScheme::Tricubic;
    }

    ++system_id;
  }

  // what the Monte Carlo stages before the dynamics need worked out: the ideal-gas Rosenbluth weight of the flexible
  // molecules that are inserted, deleted or probed with configurational bias and were given none
  Preparation::prepareSystems(systems);

  // the box, the Verlet skin and the device: report a layout that the engine cannot host before any MC cycles
  // are spent. The engines themselves are built in startEngines after the MC initialization (the pair-kernel
  // flags, the switching polynomials and the PPPM mesh follow the composition and the box of that point).
  for (const System& system : systems)
  {
    ForceEngine probe(engineSettings);
    probe.validateLayout(system);
  }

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

      std::print(stream, "Spatial-decomposition settings\n");
      std::print(stream, "========================================================================================================================\n");
      std::print(stream, "    number of threads (sub-domains): {}\n", engineSettings.numberOfThreads);
      std::print(stream, "    Verlet skin:                     {} [A]\n", engineSettings.verletSkin);
      std::print(stream, "    PPPM mesh spacing:               {} [A]\n", engineSettings.meshSpacing);
      std::print(stream, "    PPPM interpolation order:        {}\n", engineSettings.interpolationOrder);
      std::print(stream, "    pair kernel device:              {}\n", pairDeviceName(engineSettings.pairDevice));
      if (engineSettings.pairDevice == PairDevice::CPU)
      {
        std::print(stream, "    pair kernel precision:           {}\n",
                   pairPrecisionName(engineSettings.pairPrecision));
      }
      if (isDevice(engineSettings.pairDevice) || engineSettings.pairPrecision == PairPrecision::Mixed)
      {
        std::print(stream, "    prune skin:                      {} [A]\n", engineSettings.pruneSkin);
      }
      if (engineSettings.domainGrid.has_value())
      {
        std::print(stream, "    domain grid:                     {} x {} x {}\n", engineSettings.domainGrid->x,
                   engineSettings.domainGrid->y, engineSettings.domainGrid->z);
      }
      std::print(stream, "    MD ensemble:                     {}\n",
                 molecularDynamicsEnsembleName(system.molecularDynamicsEnsemble));
      if (system.thermobarostat.has_value())
      {
        std::print(stream, "    barostat coupling:               {} (the reported pressure is the {} estimator)\n",
                   barostatCouplingName(system.thermobarostat->coupling),
                   system.thermobarostat->coupling == BarostatCoupling::Molecular ? "molecular" : "atomic");
      }
      std::print(stream, "\n\n");

      ++system_id;
    }
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    system.precomputeTotalRigidEnergy();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
    // The setup reference is only printed. The first MD kick uses fresh engine gradients in equilibrate().
    if (!outputToFiles || !engineSettings.checkForces(system.atomDynamics.size()))
    {
      ++system_id;
      continue;
    }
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

void MolecularDynamicsSpatialDecomposition::tearDown()
{
  if (outputToFiles)
  {
    output();
  }
}

void MolecularDynamicsSpatialDecomposition::preInitialize()
{
  validateMutualStages(*this);
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  if (simulationStage == SimulationStage::PreInitialization) goto continuePreInitializationStage;
  simulationStage = SimulationStage::PreInitialization;
  if (numberOfPreInitializationCycles == 0) return;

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

void MolecularDynamicsSpatialDecomposition::initialize()
{
  validateMutualStages(*this);
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  if (simulationStage == SimulationStage::Initialization) goto continueInitializationStage;
  simulationStage = SimulationStage::Initialization;
  if (numberOfInitializationCycles == 0) return;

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
      std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
      System& selectedSystem = systems[selectedSystemPair.first];
      System& selectSecondSystem = systems[selectedSystemPair.second];

      std::size_t selectedComponent = selectedSystem.randomComponent(random);
      MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectSecondSystem, selectedComponent,
                                                fractionalMoleculeSystem);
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

void MolecularDynamicsSpatialDecomposition::startEngines(std::string_view stageName)
{
  // always rebuild: MC initialization (and NPT equilibration before production) can change the box and the
  // set of present atom types, and initialize() bakes those into the pair kernels and the PPPM mesh
  engines.clear();
  engines.reserve(systems.size());
  meshReferenceBoxes.clear();
  meshReferenceBoxes.reserve(systems.size());
  for (const System& system : systems)
  {
    engines.emplace_back(engineSettings);
    meshReferenceBoxes.push_back(system.simulationBox);
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    ForceEngine& engine = engines[system_id];
    engine.initialize(system);

    const bool check = outputToFiles && engineSettings.checkForces(system.atomDynamics.size());
    const auto validation = check ? engine.validate(system) : ForceEngine::Validation{};
    // Build the lists before reporting domain sizes and prepare the first kick, including rigid-body forces.
    recomputeGradients(system_id);
    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      std::print(stream, "{}", engine.writeStatus());
      if (!check)
      {
        std::println(stream, "Direct force engine check skipped for {} sites at {} (ValidateForceEngine).\n",
                     system.atomDynamics.size(), stageName);
        ++system_id;
        continue;
      }
      std::print(stream, "Spatial-decomposition force engine check at the start of the {} stage\n", stageName);
      std::print(stream, "========================================================================================================================\n");
      std::print(stream, "    potential energy      engine {:20.10f} exact {:20.10f} [K]  difference {:.3e}\n",
                 validation.engineEnergy, validation.referenceEnergy,
                 validation.engineEnergy - validation.referenceEnergy);
      std::print(stream, "    Ewald reciprocal      engine {:20.10f} exact {:20.10f} [K]  difference {:.3e}\n",
                 validation.engineReciprocalEnergy, validation.referenceReciprocalEnergy,
                 validation.engineReciprocalEnergy - validation.referenceReciprocalEnergy);
      std::print(
          stream,
          "    gradients             rms difference {:.3e}, maximum difference {:.3e}, rms gradient {:.3e} [K/A]\n",
          validation.rmsGradientDifference, validation.maximumGradientDifference, validation.rmsGradient);
      std::print(stream,
                 "    wall time             engine {:.4f} [s] (including the first neighbour-list build), exact "
                 "{:.4f} [s]\n",
                 validation.engineSeconds, validation.referenceSeconds);
      std::print(stream, "\n\n");
      std::flush(stream);
    }

    ++system_id;
  }
}

void MolecularDynamicsSpatialDecomposition::ensureEngines()
{
  if (engines.size() == systems.size() &&
      std::all_of(engines.begin(), engines.end(), [](const ForceEngine& engine) { return engine.initialized(); }))
  {
    return;
  }
  engines.clear();
  // Version 1 archives did not record the starting cell.
  if (meshReferenceBoxes.empty())
    for (const System& system : systems) meshReferenceBoxes.push_back(system.simulationBox);
  for (std::size_t system_id{0}; system_id < systems.size(); ++system_id)
  {
    engines.emplace_back(engineSettings);
    engines.back().initialize(systems[system_id], &meshReferenceBoxes[system_id]);
    const auto savedEnergy = systems[system_id].runningEnergies;
    recomputeGradients(system_id);
    systems[system_id].runningEnergies = savedEnergy;

    if (outputToFiles && system_id < streams.size())
    {
      std::ostream stream(streams[system_id].rdbuf());
      std::print(stream, "{}    (rebuilt after the binary restart)\n\n", engines.back().writeStatus());
      std::flush(stream);
    }
  }
}

void MolecularDynamicsSpatialDecomposition::recomputeGradients(std::size_t systemId)
{
  System& system = systems[systemId];
  ForceEngine& engine = engines[systemId];
  system.runningEnergies = engine.computeGradients(system, true) + system.computeTailCorrectionEnergies();
  Integrators::updateCenterOfMassAndQuaternionGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.spanOfGroupData(), system.framework, system.spanOfFrameworkDynamics(), system.spanOfFrameworkGroupData());
  updateReportedPressure(systemId, false);
}

bool MolecularDynamicsSpatialDecomposition::energyStatusSampleDue() const
{
  return currentCycle % std::max(1uz, std::min(printEvery, static_cast<std::size_t>(estimation.binSize / 10.0))) ==
         0uz;
}

void MolecularDynamicsSpatialDecomposition::refreshHostState(std::size_t systemId, bool production, bool always)
{
  System& system = systems[systemId];
  ForceEngine& engine = engines[systemId];
  if (!engine.usesResident()) return;
  bool needed = always || (currentCycle % printEvery == 0uz);
  if (!needed && production)
  {
    needed = system.samplePDBMovie.has_value() || system.writeLammpsData.has_value() ||
             system.propertyConventionalRadialDistributionFunction.has_value() ||
             system.propertyMoleculeProperties.has_value() || system.propertyMoleculeShape.has_value() ||
             system.propertyMoleculeBackbone.has_value() || system.propertyMSD.has_value() ||
             system.propertyVACF.has_value() || system.propertyEndToEndACF.has_value() ||
             system.propertyDensityGrid.has_value() || system.forceBasedRDFSampleDue(currentCycle);
    // Host sampling needs positions from the same step as the current cell.
    // The resident sampler reads the device state without downloading it.
    needed = needed || (!canUseRunningTotals(system) && !engine.componentEnergyReady() && energyStatusSampleDue());
  }
  if (needed) engine.downloadResidentState(system);
}

void MolecularDynamicsSpatialDecomposition::updateReportedPressure(std::size_t systemId, bool accumulate)
{
  System& system = systems[systemId];
  ForceEngine& engine = engines[systemId];
  const double volume = system.simulationBox.volume;
  if (!system.thermobarostat.has_value())
  {
    system.currentExcessPressureTensor = engine.molecularPressureTensor() / volume;
    return;
  }

  // The reported pressure is the estimator the barostat drives to the external pressure. 'sampleProperties' adds
  // the ideal-gas part (System::numberOfIdealGasPressurePoints) k T / V to the excess tensor, so the excess tensor
  // stored here is the barostat tensor minus that part: with molecular coupling simply the molecular virial over the
  // volume, with atomic coupling the atomic virial plus the ideal-gas part of the extra coupled atoms.
  const Thermobarostat& barostat = *system.thermobarostat;
  const double3x3 pressure = barostatPressureTensor(system, engine.molecularPressureTensor(), barostat.coupling,
                                                    barostat.translationalDegreesOfFreedom);
  const double molecularIdeal = system.sampledIdealPressure();
  system.currentExcessPressureTensor = pressure;
  system.currentExcessPressureTensor.ax -= molecularIdeal;
  system.currentExcessPressureTensor.by -= molecularIdeal;
  system.currentExcessPressureTensor.cz -= molecularIdeal;

  if (accumulate)
  {
    if (barostatPressureWindowSum.size() != systems.size())
    {
      barostatPressureWindowSum.assign(systems.size(), double3x3{});
      barostatPressureWindowCount.assign(systems.size(), 0uz);
    }
    barostatPressureWindowSum[systemId] += pressure;
    ++barostatPressureWindowCount[systemId];
  }
}

std::string MolecularDynamicsSpatialDecomposition::writeBarostatPressureWindow(std::size_t systemId)
{
  const System& system = systems[systemId];
  if (!system.thermobarostat.has_value() || systemId >= barostatPressureWindowCount.size() ||
      barostatPressureWindowCount[systemId] == 0)
    return {};

  const Thermobarostat& barostat = *system.thermobarostat;
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  const double conversion = reduced ? 1.0 : 1e-5 * Units::PressureConversionFactor;
  const std::string unit = reduced ? Units::unitOfPressureString : "bar";
  const double3x3 tensor =
      conversion * barostatPressureWindowSum[systemId] / static_cast<double>(barostatPressureWindowCount[systemId]);
  std::ostringstream stream;
  std::print(stream,
             "Barostat pressure tensor ({} coupling, average over the last {} steps; the estimator whose "
             "average is the external pressure):\n",
             barostatCouplingName(barostat.coupling), barostatPressureWindowCount[systemId]);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "{: .4e} {: .4e} {: .4e} [{}]\n", tensor.ax, tensor.bx, tensor.cx, unit);
  std::print(stream, "{: .4e} {: .4e} {: .4e} [{}]\n", tensor.ay, tensor.by, tensor.cy, unit);
  std::print(stream, "{: .4e} {: .4e} {: .4e} [{}]\n", tensor.az, tensor.bz, tensor.cz, unit);
  std::print(stream, "Barostat pressure:   {: .6e} [{}]   (external pressure {: .6e} [{}])\n\n",
             tensor.trace() / 3.0, unit, conversion * barostat.pressure, unit);

  barostatPressureWindowSum[systemId] = double3x3{};
  barostatPressureWindowCount[systemId] = 0;
  return stream.str();
}

RunningEnergy MolecularDynamicsSpatialDecomposition::tailCorrectionEnergies(std::size_t systemId)
{
  const System& system = systems[systemId];
  if (tailCorrectionCounts.size() != systems.size()) tailCorrectionCounts.resize(systems.size());
  TailCorrectionCounts& counts = tailCorrectionCounts[systemId];
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  if (counts.numberOfAtoms != atoms.size())
  {
    const std::size_t numberOfPseudoAtomTypes = system.forceField.numberOfPseudoAtoms;
    counts.effectiveTypeCounts.assign(numberOfPseudoAtomTypes, 0.0);
    for (std::vector<double>& group : counts.groupCounts) group.assign(numberOfPseudoAtomTypes, 0.0);
    Interactions::updateEffectiveTypeCounts(counts.effectiveTypeCounts, counts.groupCounts, atoms, {});
    counts.numberOfAtoms = atoms.size();
  }
  return Interactions::computeFrameworkMoleculeTailEnergyAggregated(system.forceField, system.simulationBox,
                                                                    system.spanOfFrameworkAtoms(),
                                                                    counts.effectiveTypeCounts, counts.groupCounts) +
         Interactions::computeInterMolecularTailEnergyAggregated(system.forceField, system.simulationBox,
                                                                 counts.effectiveTypeCounts, counts.groupCounts);
}

RunningEnergy MolecularDynamicsSpatialDecomposition::molecularDynamicsStep(std::size_t systemId)
{
  System& system = systems[systemId];
  ForceEngine& engine = engines[systemId];
  RunningEnergy energies =
      system.thermobarostat ? engineThermobarostatVelocityVerlet(system, engine) : engineVelocityVerlet(system, engine);
  updateReportedPressure(systemId, true);
  // the engine returns the gradient-based energies; the tail corrections are added for the updated volume
  return energies + tailCorrectionEnergies(systemId);
}

void MolecularDynamicsSpatialDecomposition::equilibrate()
{
  if (simulationStage == SimulationStage::Equilibration)
  {
    ensureEngines();
    goto continueEquilibrationStage;
  }
  simulationStage = SimulationStage::Equilibration;

  for (System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
    Integrators::initializeVelocities(random, system.moleculeData, system.spanOfMoleculeAtoms(),
                                      system.spanOfMoleculeDynamics(), system.components, system.temperature,
                                      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(),
                                      &system.forceField, system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    // a configuration read with its velocities starts from those
    system.applyInitialVelocities();

    // Only a conserved momentum can be removed, and then its degrees of freedom go with it, with or without a
    // thermostat; a single molecule would freeze.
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
  }

  startEngines("equilibration");

  for (std::size_t system_id{0}; System& system : systems)
  {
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
    for (std::size_t system_id{0}; System& system : systems)
    {
      if (beforeSystemStep) beforeSystemStep(system_id);
      system.runningEnergies = molecularDynamicsStep(system_id);

      system.accountConservedEnergy();
      refreshHostState(system_id, false);
      if (afterSystemStep) afterSystemStep(system_id);
      ++system_id;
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
          std::print(stream, "{}", writeBarostatPressureWindow(system_id));
          if (extraStatus) std::print(stream, "{}", extraStatus(system_id));
          std::flush(stream);
        }

        ++system_id;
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
  // the host state of the stage end (the production stage starts from it)
  for (std::size_t system_id{0}; system_id < systems.size(); ++system_id) refreshHostState(system_id, false, true);
}

void MolecularDynamicsSpatialDecomposition::production()
{
  std::vector<Interactions::Polarization::Statistics> statistics;
  if (outputToFiles && std::ranges::any_of(systems, [](const System& s) { return s.forceField.mutualPolarization(); }))
    statistics.resize(systems.size());
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::Production)
  {
    ensureEngines();
    goto continueProductionStage;
  }
  // 'equilibrate' draws the velocities and sets the masses of the thermostat and barostat chains: without it the
  // production step divided by masses of zero (as MolecularDynamics::production)
  if (simulationStage != SimulationStage::Equilibration)
  {
    throw std::runtime_error(
        "[Molecular dynamics]: 'production' needs 'equilibrate' first (with zero cycles, if none are wanted): it sets "
        "up the velocities and the thermostat and barostat masses\n");
  }
  simulationStage = SimulationStage::Production;
  barostatPressureWindowSum.clear();
  barostatPressureWindowCount.clear();

  for (System& system : systems)
  {
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                          system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                          system.spanOfFrameworkGroupData());
  }

  startEngines("production");

  for (std::size_t system_id{0}; System& system : systems)
  {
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

  numberOfSteps = 0uz;
  for (currentCycle = 0uz; currentCycle < numberOfProductionCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    estimation.setCurrentSample(currentCycle);

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (beforeSystemStep) beforeSystemStep(system_id);
      system.runningEnergies = molecularDynamicsStep(system_id);
      if (!statistics.empty() && system.forceField.mutualPolarization())
      {
        const auto [iterations, residual] = engines[system_id].lastMutualSolve();
        statistics[system_id].add(iterations, residual);
      }
      ++numberOfSteps;

      system.accountConservedEnergy();
      refreshHostState(system_id, true);
      if (afterSystemStep) afterSystemStep(system_id);
      ++system_id;
    }

    // Device component sampling batches the real and reciprocal reductions.
    // The host decomposition follows the same schedule and uses the current downloaded state.
    for (std::size_t id = 0; id < systems.size(); ++id)
    {
      System& system = systems[id];
      ForceEngine& engine = engines[id];
      if (canUseRunningTotals(system))
      {
        engine.sampleBulkEnergy(system, system.runningEnergies, system.currentEnergyStatus);
        system.averageEnergies.addSample(estimation.currentBin, system.currentEnergyStatus, system.weight());
      }
      // (also when the status is about to be printed: 'printEvery' need not be a whole number of sampling intervals,
      // and what was printed then was the energy of the last sample)
      else if (energyStatusSampleDue() || currentCycle % printEvery == 0uz)
      {
        std::chrono::steady_clock::time_point time1 = std::chrono::steady_clock::now();
        // A reaction can replace the resident step with a fresh force evaluation before this sample.
        if (engine.componentEnergyReady())
          engine.sampleComponentEnergy(system, system.runningEnergies, system.currentEnergyStatus);
        else if (!system.framework)
          engine.sampleBulkEnergy(system, system.runningEnergies, system.currentEnergyStatus);
        else
          system.currentEnergyStatus = system.computeMolecularPressure().first;
        std::chrono::steady_clock::time_point time2 = std::chrono::steady_clock::now();
        system.mc_moves_cputime.energyPressureComputation += (time2 - time1);
        if (energyStatusSampleDue())
          system.averageEnergies.addSample(estimation.currentBin, system.currentEnergyStatus, system.weight());
      }
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
      // (the files only when the driver writes them, as the other drivers: they were written into the working
      // directory of a driver run without output files, a Python one)
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);
      ++system_id;
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      // the temperatures from the kinetic energies of the step: with the resident integrator the host velocities
      // are refreshed only when needed (refreshHostState), the step's kinetic energies are reduced on the device
      // every cycle; the host integrators store the same quantities for the velocities they leave behind
      // (dU/dlambda of the polarization reads the field and the structure factors of the Monte Carlo moves, which
      // the dynamics does not update)
      system.refreshPolarizationCachesForDUdlambda();
      system.sampleProperties(system_id, estimation.currentBin, currentCycle, true);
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
          std::print(stream, "{}", writeBarostatPressureWindow(system_id));
          if (extraStatus) std::print(stream, "{}", extraStatus(system_id));
          std::flush(stream);
        }
        ++system_id;
      }
    }

    // The parameters of the Monte Carlo moves are not adapted in production, as in the Monte Carlo drivers: a
    // run with particle exchange grows its molecules with them, and a kernel that changes while it is sampled
    // is not the kernel of one chain (the counts the adaptation reads were reset under the statistics as well).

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
  for (std::size_t system_id{0}; system_id < systems.size(); ++system_id) refreshHostState(system_id, true, true);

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

void MolecularDynamicsSpatialDecomposition::output()
{
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    std::print(stream, "\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "                             Simulation finished!\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "\n");

    std::print(stream, "Production run CPU timings of the MD simulation\n");
    std::print(stream, "========================================================================================================================\n\n");

    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(stream, "{}", component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(stream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(stream, "{}", integratorsCPUTime.writeIntegratorsCPUTimeStatistics(totalSimulationTime));
    std::print(stream, "\n");
    if (system_id < engines.size())
    {
      std::print(stream, "{}", engines[system_id].writeTimings());
    }
    std::print(stream, "\n");

    std::print(
        stream, "{}",
        system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework, system.components));

    std::print(stream, "Temperature averages and statistics:\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "{}", system.averageTemperature.writeAveragesStatistics("Total"));
    std::print(stream, "{}", system.averageTranslationalTemperature.writeAveragesStatistics("Translational"));
    std::print(stream, "{}", system.averageRotationalTemperature.writeAveragesStatistics("Rotational"));

    // As MolecularDynamics: with a framework whose atoms are all held in place the virial of the forces on the
    // framework is not a pressure of the system (the framework takes up momentum without moving), and the
    // average is left out of the report. It was printed here whatever the framework.
    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(stream, "{}", system.averagePressure.writeAveragesStatistics());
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

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MolecularDynamicsSpatialDecomposition& md)
{
  archive << md.versionNumber;

  archive << md.outputToFiles;
  archive << md.random;

  archive << md.numberOfProductionCycles;
  archive << md.numberOfSteps;
  archive << md.numberOfPreInitializationCycles;
  archive << md.numberOfInitializationCycles;
  archive << md.numberOfEquilibrationCycles;

  archive << md.printEvery;
  archive << md.writeRestartEvery;
  archive << md.writeBinaryRestartEvery;
  archive << md.rescaleWangLandauEvery;
  archive << md.optimizeMCMovesEvery;

  archive << md.currentCycle;
  archive << md.absoluteCurrentCycle;
  archive << md.simulationStage;

  archive << md.systems;
  archive << md.fractionalMoleculeSystem;
  archive << md.engineSettings;
  archive << md.meshReferenceBoxes;

  archive << md.estimation;
  archive << md.totalSimulationTime;
  archive << integratorsCPUTime;
  // the JSON output written at the start of the run (its header and initial conditions), as MonteCarlo keeps it
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : md.outputJsons) jsons.push_back(json.dump());
    archive << jsons;
  }

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MolecularDynamicsSpatialDecomposition& md)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > md.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'MolecularDynamicsSpatialDecomposition' at line {} in file {}\n",
                    location.line(), location.file_name()));
  }

  archive >> md.outputToFiles;
  archive >> md.random;

  archive >> md.numberOfProductionCycles;
  archive >> md.numberOfSteps;
  archive >> md.numberOfPreInitializationCycles;
  archive >> md.numberOfInitializationCycles;
  archive >> md.numberOfEquilibrationCycles;

  archive >> md.printEvery;
  archive >> md.writeRestartEvery;
  archive >> md.writeBinaryRestartEvery;
  archive >> md.rescaleWangLandauEvery;
  archive >> md.optimizeMCMovesEvery;

  archive >> md.currentCycle;
  archive >> md.absoluteCurrentCycle;
  archive >> md.simulationStage;

  archive >> md.systems;
  archive >> md.fractionalMoleculeSystem;

  // The engine settings (thread count, sub-domain grid, skin, mesh) describe the hardware layout and the numerical
  // approximation, not the state of the simulation: a restarted run keeps the values of its own input file.
  SpatialDecompositionSettings archivedSettings;
  archive >> archivedSettings;
  md.meshReferenceBoxes.clear();
  if (versionNumber >= 2)
  {
    archive >> md.meshReferenceBoxes;
    if (!md.meshReferenceBoxes.empty() && md.meshReferenceBoxes.size() != md.systems.size())
      throw std::runtime_error("MolecularDynamicsSpatialDecomposition: inconsistent mesh reference cells in restart");
  }

  archive >> md.estimation;
  archive >> md.totalSimulationTime;
  archive >> integratorsCPUTime;
  {
    std::vector<std::string> jsons;
    archive >> jsons;
    md.outputJsons.clear();
    for (const std::string& json : jsons) md.outputJsons.push_back(nlohmann::json::parse(json));
  }

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(
        std::format("MolecularDynamicsSpatialDecomposition: Invalid magic number {} at the end of the restart data\n",
                    magicNumber));
  }

  // the engines are rebuilt lazily from the settings when the interrupted MD stage resumes
  md.engines.clear();
  return archive;
}
