module;
#include "../../raspa27_profile.hpp"

module mc_moves_rotation;

import std;
import mbx_trial;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import cbmc_external_energy;
import cbmc_grow_context;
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

std::optional<RunningEnergy> MC_Moves::rotationMove(RandomNumber &random, System &system, std::size_t selectedComponent,
                                                    std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  double3 angle{};
  Move::Types move = Move::Types::Rotation;
  MBXTrial mbxTrial(system, move, selectedComponent);
  Component &component = system.components[selectedComponent];

  std::array<double3, 3> axes{double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0)};
  std::size_t selectedDirection = std::size_t(3.0 * random.uniform());

  double maxAngle = component.mc_moves_statistics.getMaxChange(move, selectedDirection);

  angle[selectedDirection] = maxAngle * 2.0 * (random.uniform() - 0.5);

  component.mc_moves_statistics.addTrial(move, selectedDirection);

  // construct the trial positions
  double rotationAngle = angle[selectedDirection];
  double3 rotationAxis = double3(axes[selectedDirection]);
  simd_quatd q = simd_quatd::fromAxisAngle(rotationAngle, rotationAxis);
  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.rotate(molecule, molecule_atoms, q);

  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return std::nullopt;
  }

  PairFieldTrial fields(system, trialMolecule.second, molecule_atoms);

  // compute external field energy contribution
  std::optional<RunningEnergy> externalFieldMolecule =
      timed(system, component, move, Move::Timing::ExternalFieldMolecule,
            [&]
            {
              return Interactions::computeExternalFieldEnergyDifference(
                  system.hasExternalField, system.forceField, system.simulationBox,
                  system.externalFieldInterpolationGrid, trialMolecule.second, molecule_atoms);
            });
  if (!externalFieldMolecule.has_value()) return std::nullopt;

  // compute framework-molecule energy contribution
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
              if (system.forceField.mbxCBMC.gpuFrameworkPairDifference && system.framework)
              {
                const auto ctx = system.makeGrowContext(std::span<const Atom>{}, CBMC::CutOffMode::Full);
                if (auto exact = CBMC::gpuFrameworkDifference(ctx, component, molecule_atoms, trialMolecule.second))
                  return exact;
              }
              return Interactions::computeFrameworkMoleculeEnergyDifference(
                  system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                  system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, molecule_atoms);
            });
  if (!frameworkMolecule.has_value()) return std::nullopt;

  const auto guest = fields.displacement(move, selectedComponent, selectedMolecule);
  if (!guest) return std::nullopt;
  RunningEnergy energyDifference = *externalFieldMolecule + *frameworkMolecule + *guest;
  if (mbxTrial.singleTest)
    energyDifference =
        mbxTrial.singleDifference(selectedMolecule, trialMolecule.second, *externalFieldMolecule + *frameworkMolecule);

  component.mc_moves_statistics.addConstructed(move, selectedDirection);

  // apply acceptance/rejection rule
  double acceptanceProbability = MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy());
  if (mbxTrial.accept(raspa27_screen(random.uniform() < acceptanceProbability), random, selectedMolecule,
                      trialMolecule.second, *externalFieldMolecule + *frameworkMolecule,
                      energyDifference.potentialEnergy(), energyDifference, acceptanceProbability) &&
      fields.secondStage(random, energyDifference, &acceptanceProbability))
  {
    component.mc_moves_statistics.addAccepted(move, selectedDirection);

    fields.accept();

    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = energyDifference;
      system.writeAcceptedEnergyLog("rotation", selectedComponent, system.runningEnergies + difference,
                                    mbxTrial.logTerms(), difference.potentialEnergy(), acceptanceProbability);
    }
    return energyDifference;
  };
  return std::nullopt;
}
