module;

module mc_moves_random_rotation;

import std;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import interactions_framework_molecule;
import interactions_external_field;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::randomRotationMove(RandomNumber& random, System& system,
                                                          std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  Move::Types move = Move::Types::RandomRotation;
  Component& component = system.components[selectedComponent];

  // A random orientation is a single isotropic SO(3) proposal, recorded in the first statistics channel.
  constexpr std::size_t statisticsChannel = 0;
  component.mc_moves_statistics.addTrial(move, statisticsChannel);

  // Construct the trial positions by rotating the molecule
  // the transpose keeps the drawn rotation identical to the one before 'quaternion' became the inverse of
  // 'double3x3(simd_quatd)'; the inverse of a uniform rotation is uniform as well
  const simd_quatd q = random.randomRotationMatrix().transpose().quaternion();
  std::pair<Molecule, std::vector<Atom>> trialMolecule = component.rotate(molecule, molecule_atoms, q);

  // Check if the trial molecule is inside any blocked pockets
  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return std::nullopt;
  }

  PairFieldTrial fields(system, trialMolecule.second, molecule_atoms);

  // Compute external field energy contribution
  std::optional<RunningEnergy> externalFieldMolecule =
      timed(system, component, move, Move::Timing::ExternalFieldMolecule,
            [&]
            {
              return Interactions::computeExternalFieldEnergyDifference(
                  system.hasExternalField, system.forceField, system.simulationBox,
                  system.externalFieldInterpolationGrid, trialMolecule.second, molecule_atoms);
            });
  if (!externalFieldMolecule.has_value()) return std::nullopt;

  // Compute framework-molecule energy contribution
  std::optional<RunningEnergy> frameworkMolecule =
      timed(system, component, move, Move::Timing::FrameworkMolecule,
            [&]() -> std::optional<RunningEnergy>
            {
              if (system.forceField.computePolarization)
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                    system.spanOfFrameworkAtoms(), fields.newField, fields.oldField,
                    trialMolecule.second, molecule_atoms);
              }
              return Interactions::computeFrameworkMoleculeEnergyDifference(
                  system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                  system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, molecule_atoms);
            });
  if (!frameworkMolecule.has_value()) return std::nullopt;

  const auto guest = fields.displacement(move, selectedComponent, selectedMolecule);
  if (!guest) return std::nullopt;
  RunningEnergy energyDifference = *externalFieldMolecule + *frameworkMolecule + *guest;

  // Update constructed move statistics
  component.mc_moves_statistics.addConstructed(move, statisticsChannel);

  // Apply acceptance/rejection rule based on Metropolis criterion
  if (random.uniform() < MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy()) &&
      fields.secondStage(random, energyDifference))
  {
    // Move accepted; update statistics
    component.mc_moves_statistics.addAccepted(move, statisticsChannel);

    // Accept Ewald move and update molecule atoms
    fields.accept();
    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    return energyDifference;
  };
  // Move rejected
  return std::nullopt;
}
