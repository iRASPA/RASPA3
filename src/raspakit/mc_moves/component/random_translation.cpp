module;

module mc_moves_random_translation;

import std;

import mc_moves_acceptance;

import component;
import atom;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import molecule;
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

std::optional<RunningEnergy> MC_Moves::randomTranslationMove(RandomNumber &random, System &system,
                                                             std::size_t selectedComponent,
                                                             std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  double3 s, displacement{};
  Move::Types move = Move::Types::RandomTranslation;
  Component &component = system.components[selectedComponent];

  // Select a random direction (0: x, 1: y, 2: z)
  std::size_t selectedDirection = std::size_t(3.0 * random.uniform());
  // A random displacement of at most half a cell vector to either side along the selected direction. On the torus
  // of a periodic system that is the same uniform position along the cell vector as a displacement over [0, 1) of
  // it, which was drawn before. The one-sided draw had no reverse move where the energy is not periodic (an analytic
  // external field or a non-periodic grid is evaluated at the position itself, which is not wrapped), and it moved
  // every accepted molecule half a cell further along +a, +b or +c on average, at the cost of the digits of its
  // coordinates in a long run.
  s[selectedDirection] = random.uniform() - 0.5;
  displacement = system.simulationBox.cell * s;

  // Update move counts for the selected direction
  component.mc_moves_statistics.addTrial(move, selectedDirection);

  // Construct the trial positions
  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.translate(molecule, molecule_atoms, displacement);

  // Reject move if trial positions are inside blocked pockets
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

  // Update constructed move counts for the selected direction
  component.mc_moves_statistics.addConstructed(move, selectedDirection);

  // Apply Metropolis acceptance criterion
  if (random.uniform() < MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy()) &&
      fields.secondStage(random, energyDifference))
  {
    // Move accepted, update accepted move counts
    component.mc_moves_statistics.addAccepted(move, selectedDirection);

    // Accept Ewald move and update system state
    fields.accept();
    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    return energyDifference;
  };
  // Move rejected
  return std::nullopt;
}
