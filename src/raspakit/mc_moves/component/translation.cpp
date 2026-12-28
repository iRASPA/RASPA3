module;
#include <cstdio>
#include <cstdlib>

#include "../../raspa27_profile.hpp"

module mc_moves_translation;

import std;
import mbx_trial;

import mc_moves_acceptance;

import component;
import molecule;
import atom;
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
import interactions_phast;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::translationMove(RandomNumber &random, System &system,
                                                       std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  double3 displacement{};
  Move::Types move = Move::Types::Translation;
  MBXTrial mbxTrial(system, move, selectedComponent);
  Component &component = system.components[selectedComponent];

  // Randomly select a direction (0 for x, 1 for y, 2 for z)
  std::size_t selectedDirection = std::size_t(3.0 * random.uniform());

  // Get the maximum displacement allowed for the selected component
  double maxDisplacement = component.mc_moves_statistics.getMaxChange(move, selectedDirection);

  // Compute the displacement along the selected direction
  displacement[selectedDirection] = maxDisplacement * 2.0 * (random.uniform() - 0.5);

  // Update move statistics for the selected direction
  component.mc_moves_statistics.addTrial(move, selectedDirection);

  // Construct the trial molecule with the new displacement
  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.translate(molecule, molecule_atoms, displacement);

  // Check if the trial molecule is inside blocked pockets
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
              if (system.forceField.mbxCBMC.gpuFrameworkPairDifference && system.framework)
              {
                const auto ctx = system.makeGrowContext(std::span<const Atom>{}, CBMC::CutOffMode::Full);
                static thread_local bool auditedSnapshot = false;
                if (!auditedSnapshot && system.components.size() == 1 &&
                    CBMC::rigidCO2Composition(system.forceField, component) && component.atoms.size() == 3 &&
                    std::getenv("RASPA29_FRAMEWORK_COMPARE"))
                {
                  auditedSnapshot = true;
                  const auto all = system.spanOfMoleculeAtoms();
                  std::fprintf(stderr, "R29_SNAPSHOT sites=%zu\n", all.size());
                  for (std::size_t i = 0; i + 3 <= all.size(); i += 3)
                  {
                    const auto molecule = all.subspan(i, 3);
                    if (!CBMC::gpuFrameworkDifference(ctx, component, molecule, molecule))
                      std::fprintf(stderr, "R29_SNAPSHOT_SKIP %zu\n", i);
                  }
                }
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

  RunningEnergy polarizationDifference;
  if (system.forceField.phastMBD)
  {
    auto delta = Interactions::phastDispersionDifference(
        system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), system.spanOfMoleculeAtoms(),
        trialMolecule.second, molecule_atoms, system.runningEnergies.phastMBD);
    if (!delta) return std::nullopt;
    polarizationDifference.phastMBD = *delta;
  }
  if (system.forceField.phastMutualPolarization)
  {
    auto delta = Interactions::phastInductionDifference(
        system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), system.spanOfMoleculeAtoms(),
        trialMolecule.second, molecule_atoms, system.runningEnergies.polarization);
    if (!delta) return std::nullopt;
    polarizationDifference.polarization = *delta;
  }

  RunningEnergy energyDifference = *externalFieldMolecule + *frameworkMolecule + *guest + polarizationDifference;
  if (mbxTrial.singleTest)
    energyDifference =
        mbxTrial.singleDifference(selectedMolecule, trialMolecule.second, *externalFieldMolecule + *frameworkMolecule);

  // Update move construction statistics
  component.mc_moves_statistics.addConstructed(move, selectedDirection);

  // Apply acceptance/rejection rule based on Metropolis criterion
  double acceptanceProbability = MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy());
  if (mbxTrial.accept(raspa27_screen(random.uniform() < acceptanceProbability), random, selectedMolecule,
                      trialMolecule.second, *externalFieldMolecule + *frameworkMolecule,
                      energyDifference.potentialEnergy(), energyDifference, acceptanceProbability) &&
      fields.secondStage(random, energyDifference, &acceptanceProbability))
  {
    // Update acceptance statistics
    component.mc_moves_statistics.addAccepted(move, selectedDirection);

    fields.accept();

    // Update the molecule atoms with the trial positions
    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = energyDifference;
      system.writeAcceptedEnergyLog("translation", selectedComponent, system.runningEnergies + difference,
                                    mbxTrial.logTerms(), difference.potentialEnergy(), acceptanceProbability);
    }
    return energyDifference;
  };
  return std::nullopt;
}
