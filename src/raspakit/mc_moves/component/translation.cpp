module;
#include <cstdio>
#include <cstdlib>

#include "../../raspa27_profile.hpp"

module mc_moves_translation;

import std;
import mbx_proposal_performance;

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
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::translationMove(RandomNumber &random, System &system,
                                                       std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  double3 displacement{};
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::Translation;
  MBXStageOneScope stageOne(&system, move,
                            [&] {
                              return system.usesMBX() && !system.mbxBlockClassicalActive &&
                                     !system.mbxSingleTest(move, selectedComponent);
                            });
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

  std::vector<double3> electricFieldMoleculeNew(molecule_atoms.size());
  std::vector<double3> electricFieldMoleculeOld(molecule_atoms.size());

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
                    system.spanOfFrameworkAtoms(), electricFieldMoleculeNew, electricFieldMoleculeOld,
                    trialMolecule.second, molecule_atoms);
              }
              if (system.forceField.gpuFrameworkPairDifference && system.framework)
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

  // Compute molecule-molecule energy contribution. When molecule-molecule polarization is enabled the same
  // neighbor loop also produces (i) the inter-molecular electric field on the moved molecule (new and old) and
  // (ii) the change of the electric field on every other atom, so that the neighbor polarization energy can be
  // updated incrementally.
  time_begin = std::chrono::steady_clock::now();
  std::vector<double3> electricFieldNeighborDelta;
  std::optional<RunningEnergy> interMolecule;
  // With MBX the classical force field proposes and MBX decides on what it accepts ('System::acceptMBX'), unless
  // the move is tested once on the MBX energy: of the classical energy between
  // the molecules only the overlap is then used, which keeps a trial out of the short distances the polynomials
  // of MBX were not fitted for.
  const bool mbxSingleTest = system.mbxSingleTest(move, selectedComponent);
  if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
  {
    electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
    interMolecule = Interactions::computeInterMolecularPolarizationElectricFieldDifference(
        system.forceField, system.simulationBox, electricFieldNeighborDelta, electricFieldMoleculeNew,
        electricFieldMoleculeOld, system.spanOfMoleculeAtoms(), trialMolecule.second, molecule_atoms,
        !system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule));
  }
  else
  {
    interMolecule = Interactions::computeInterMolecularEnergyDifference(
        system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialMolecule.second,
        molecule_atoms, !system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule));
  }
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::MoleculeMolecule] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::MoleculeMolecule] += (time_end - time_begin);
  if (!interMolecule.has_value()) return std::nullopt;
  // A linked molecule is tested apart: the pairs its links exclude stand at bond distance, every other pair at
  // the same hard wall as for an unlinked molecule.
  if (system.crossLinkedMoleculeOverlaps(selectedComponent, selectedMolecule, trialMolecule.second)) return std::nullopt;

  // Compute Ewald energy contribution
  RunningEnergy ewaldFourierEnergy =
      timed(system, component, move, Move::Timing::Ewald,
            [&]() -> RunningEnergy
            {
              if (system.forceField.computePolarization)
              {
                return Interactions::energyDifferenceEwaldFourier(
                    system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik,
                    system.storedEik, system.trialEik, system.forceField, system.simulationBox, system.components,
                    electricFieldMoleculeNew, electricFieldMoleculeOld, trialMolecule.second, molecule_atoms);
              }
              return Interactions::energyDifferenceEwaldFourier(
                  system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
                  system.forceField, system.simulationBox, system.components, trialMolecule.second, molecule_atoms);
            });

  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    // Polarization energy change of the moved molecule (framework + reciprocal [+ inter-molecular] field).
    polarizationDifference = Interactions::computePolarizationEnergyDifference(
        system.forceField, electricFieldMoleculeNew, electricFieldMoleculeOld, trialMolecule.second, molecule_atoms);

    // Polarization energy change of all other molecules whose field changed because this molecule moved.
    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Calculate the total energy difference
  RunningEnergy energyDifference =
      externalFieldMolecule.value() + frameworkMolecule.value() + interMolecule.value() + ewaldFourierEnergy +
      polarizationDifference +
      system.crossLinkEnergyDifference(selectedComponent, selectedMolecule, trialMolecule.second, molecule_atoms);
  std::array<double, 7> terms{};
  if (mbxSingleTest)
    energyDifference = timed(system, component, move, Move::Timing::MBX,
        [&]
        {
          return system.mbxTrialDifference(selectedComponent, selectedMolecule, trialMolecule.second, *externalFieldMolecule + *frameworkMolecule,
                                           system.writeEnergyLog ? &terms : nullptr);
        });

  // Update move construction statistics
  component.mc_moves_statistics.addConstructed(move, selectedDirection);

  // Apply acceptance/rejection rule based on Metropolis criterion
  double acceptanceProbability = MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy());
  if (stageOne.decision(raspa27_screen(random.uniform() < acceptanceProbability)) &&
      system.acceptMBX(random, move, selectedComponent, selectedMolecule, trialMolecule.second,
                       *externalFieldMolecule + *frameworkMolecule, energyDifference.potentialEnergy(),
                       energyDifference, system.writeEnergyLog ? &terms : nullptr, &acceptanceProbability))
  {
    // Update acceptance statistics
    component.mc_moves_statistics.addAccepted(move, selectedDirection);

    // Accept the Ewald move
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);

    // Update the molecule atoms with the trial positions
    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    // Commit the electric field to the stored (committed) field so that the running polarization energy stays
    // consistent with a full recomputation. In the framework-only model moving one molecule only changes its own
    // field; with molecule-molecule polarization the neighbor field changes are applied as well.
    if (system.forceField.computePolarization)
    {
      if (!system.forceField.omitInterPolarization)
      {
        std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
        for (std::size_t i = 0; i < storedElectricField.size(); ++i)
        {
          storedElectricField[i] += electricFieldNeighborDelta[i];
        }
      }
      std::span<double3> electricFieldMolecule = system.spanElectricFieldOld(selectedComponent, selectedMolecule);
      std::copy(electricFieldMoleculeNew.begin(), electricFieldMoleculeNew.end(), electricFieldMolecule.begin());
    }

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = energyDifference;
      system.writeAcceptedEnergyLog("translation", selectedComponent, system.runningEnergies + difference,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    difference.potentialEnergy(), acceptanceProbability);
    }
    return energyDifference;
  };
  return std::nullopt;
}
