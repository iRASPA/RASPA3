module;
#include "../../raspa27_profile.hpp"

module mc_moves_deletion_cbmc;

import std;
import mbx_trial;

import double3;
import double3x3;
import simd_quatd;
import component;
import atom;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import running_energy;
import forcefield;
import transition_matrix;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_external_field;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::deletionMoveCBMC(RandomNumber& random, System& system,
                                                                            std::size_t selectedComponent,
                                                                            std::size_t selectedMolecule)
{
  Move::Types move = Move::Types::SwapCBMC;
  MBXTrial mbxTrial(system, move, selectedComponent, MBXTrial::SwapBranch::DeletionCBMC);
  Component& component = system.components[selectedComponent];

  // Increment the count of swap deletion moves for the selected component
  component.mc_moves_statistics.addTrial(move, 1);

  // Proceed only if there is at least one molecule of the selected component
  if (system.numberOfIntegerMoleculesPerComponent[selectedComponent] > 0)
  {
    // A cross-linked molecule can not leave the system while it is bonded to another molecule.
    if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
    {
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Get a reference to the molecule being deleted
    std::span<Atom> molecule = system.spanOfMolecule(selectedComponent, selectedMolecule);

    const CBMC::GrowContext retraceContext = system.makeAcceptedGuestGrowContext();

    // Retrace the molecule for the swap deletion using CBMC algorithm
    const auto retraceData = timed(system, component, move, Move::Timing::NonEwald, [&]
    {
      return CBMC::retraceForMove(random, retraceContext, component, molecule, system.usesMBX() && component.rigid);
    });
    if (!retraceData) return {std::nullopt, double3(0.0, 1.0, 0.0)};

    ElectrostaticTrial electrostatics{ElectrostaticTrial::Test::Delayed};
    const auto correction = electrostatics.replace(system, {}, molecule, EwaldTiming{system, component, move});

    // Compute the tail energy difference due to the deletion
    [[maybe_unused]] RunningEnergy tailEnergyDifference =
        timed(system, component, move, Move::Timing::Tail,
              [&]
              {
                return Interactions::computeInterMolecularTailEnergyDifference(
                           system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), {}, molecule) +
                       Interactions::computeFrameworkMoleculeTailEnergyDifference(
                           system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, molecule);
              });

    // Update the constructed count for the move statistics
    component.mc_moves_statistics.addConstructed(move, 1);

    // Ewald, tail and polarization energy differences in log space (see insertion)
    double logCorrectionFactorEwald =
        -system.beta * (correction.potentialEnergy() + tailEnergyDifference.potentialEnergy());
    // The classical energy difference; with MBX what the classical force field proposes with (see insertion)
    RunningEnergy energyDifference =
        -retraceData->energies + correction + tailEnergyDifference;
    // (with MBX the classical test is taken without the isolated-charge energy of the molecule: see insertion)
    // A classical block retains the full force-field energy in its endpoint correction.
    const double proposalIsolatedEnergy =
        system.usesMBX() && !system.mbx.blockClassicalActive ? system.isolatedChargeCorrectionEnergy(molecule) : 0.0;
    logCorrectionFactorEwald -= system.beta * proposalIsolatedEnergy;
    const double classicalEnergyDifference = energyDifference.potentialEnergy() + proposalIsolatedEnergy;
    if (mbxTrial.singleTest)
    {
      const RunningEnergy proposalDifference = -retraceData->energies;
      energyDifference = mbxTrial.singleDifference(selectedMolecule, {}, proposalDifference);
      logCorrectionFactorEwald =
          -system.beta * (energyDifference.potentialEnergy() - proposalDifference.potentialEnergy());
    }

    // Compute acceptance probability factors
    const double logIdealGasRosenbluthWeight = component.logIdealGasRosenbluthWeight();
    const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
    const double logPreFactor = -MC_Moves::logInsertionPrefactor(system.beta, component.molFraction,
                                                                 component.fugacityCoefficient.value_or(1.0),
                                                                 system.pressure, system.simulationBox.volume, oldN);
    // Rosenbluth weight through its exact logarithm: the raw weight of a long chain underflows to zero,
    // which would turn this quotient into +inf and unconditionally accept every deletion.
    double Pacc = logPreFactor >= 1.0e300
                      ? MC_Moves::boundedExp(1.0e300)
                      : MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + logIdealGasRosenbluthWeight -
                                             retraceData->logRosenbluthWeight);

    // Check if the new macrostate is within the allowed TMMC range
    if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
    {
      return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
    }

    const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
    double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : (!system.tmmc.directCBMC.empty() && system.tmmcTracks(selectedComponent) &&
             component.lambdaGC.currentBin == 0uz)
              ? system.tmmc.biasFactor(newN, oldN, 0uz, 0uz)
              : system.tmmcIntegerSwapBiasFactor(selectedComponent, newN, oldN);

    // Apply acceptance/rejection rule
    double acceptanceProbability = Pacc;
    if (mbxTrial.accept(raspa27_screen(MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc)),
                        random, selectedMolecule, {}, -retraceData->energies, classicalEnergyDifference,
                        energyDifference, acceptanceProbability) &&
        electrostatics.secondStage(random, system, energyDifference, &acceptanceProbability))
    {
      component.mc_moves_statistics.addAccepted(move, 1);

      electrostatics.accept(system);
      system.deleteMolecule(selectedComponent, selectedMolecule, molecule);

      if (system.writeEnergyLog)
      {
        system.writeAcceptedEnergyLog("deletion_cbmc", selectedComponent, system.runningEnergies + energyDifference,
                                      mbxTrial.logTerms(), energyDifference.potentialEnergy(), acceptanceProbability);
      }
      // The caller subtracts the returned energy from the running energies.
      return {-energyDifference, double3(Pacc, 1.0 - Pacc, 0.0)};
    };
    return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  // Return default values if no molecules are available for deletion
  return {std::nullopt, double3(0.0, 1.0, 0.0)};
}
