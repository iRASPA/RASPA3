module;
#include "../../raspa27_profile.hpp"

module mc_moves_insertion_cbmc;

import std;
import mbx_proposal_performance;

import component;
import molecule;
import atom;
import double3;
import double3x3;
import simd_quatd;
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
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::insertionMoveCBMC(RandomNumber& random, System& system,
                                                                             std::size_t selectedComponent)
{
  Move::Types move = Move::Types::SwapCBMC;
  MBXStageOneScope stageOne(
      &system, move, [&]
      {
        return system.usesMBX() && !system.mbxBlockClassicalActive && !system.mbxSingleTest(move, selectedComponent);
      }, 2);
  Component& component = system.components[selectedComponent];

  // Set trial moleculeId to something that does not overlap with the current molecules
  // The 'insertMolecule' routine will place it after the last molecule of the component
  std::size_t selectedMolecule = system.numberOfMolecules();

  // Update move counts statistics for swap insertion move
  component.mc_moves_statistics.addTrial(move, 0);

  const CBMC::GrowContext growContext = system.makeAcceptedGuestGrowContext();

  // Attempt to grow a new molecule using CBMC
  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(random, growContext, component,
                                           {.componentId = selectedComponent, .moleculeId = selectedMolecule});
            });

  // If growth failed, reject the move
  if (!growData) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());
  std::vector<double3> new_electric_field = std::vector<double3>(newMolecule.size());

  // Update statistics for successfully constructed molecules
  system.components[selectedComponent].mc_moves_statistics.addConstructed(move, 0);

  // Compute energy difference due to Ewald Fourier components
  RunningEnergy energyFourierDifference =
      timed(system, component, move, Move::Timing::Ewald,
            [&]
            {
              return Interactions::energyDifferenceEwaldFourier(
                  system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
                  system.forceField, system.simulationBox, system.components, newMolecule, {},
                  system.ewaldMoveNetCharge(), system.ewaldMoveChargeDerivative({}));
            });

  // Compute tail energy difference due to long-range corrections
  RunningEnergy tailEnergyDifference =
      timed(system, component, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), newMolecule, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMolecule, {});
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), new_electric_field, {},
                                                                  growData->atoms, {});

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, new_electric_field, {}, growData->atoms, {});

    // Molecule-molecule polarization: field on the inserted molecule plus the change of the field on every
    // existing molecule (inter-molecular energy is already accounted for through CBMC, discard returned energy).
    if (!system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
      [[maybe_unused]] std::optional<RunningEnergy> interPolarizationEnergy =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, new_electric_field,
              std::span<double3>{}, system.spanOfMoleculeAtoms(), growData->atoms, {});
    }

    // Compute polarization energy difference
    polarizationDifference = Interactions::computePolarizationEnergyDifference(system.forceField, new_electric_field,
                                                                               {}, growData->atoms, {});

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Ewald, tail and polarization energy differences enter the acceptance in log space: the Fourier/self
  // terms of a charged molecule and the real-space terms in the Rosenbluth weight are large and of opposite
  // sign, so the separate Boltzmann factor would overflow or underflow even when their sum is moderate.
  double logCorrectionFactorEwald =
      -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifference.potentialEnergy() +
                      polarizationDifference.potentialEnergy());
  // The classical energy difference; with MBX what the classical force field proposes with. MBX then decides on
  // the growth it accepts ('System::acceptMBX'), unless the move is tested once on the MBX energy (a swap the
  // transition matrix records): the growth is then weighted with the MBX energy right away.
  RunningEnergy energyDifference =
      growData->energies + energyFourierDifference + tailEnergyDifference + polarizationDifference;
  // A finite-cutoff charge method gives the molecule an energy of its own with the Fourier difference
  // ('System::isolatedChargeCorrectionEnergy'). Without MBX the ideal-gas Rosenbluth weight divides it out; MBX
  // has no such energy and no such weight, so the classical test is taken without it, as the conventional
  // insertion does: left in, the second test accepted with a spurious exp(+beta E_isolated).
  // A classical block retains the full force-field energy in its endpoint correction.
  const double proposalIsolatedEnergy =
      system.usesMBX() && !system.mbxBlockClassicalActive ? system.isolatedChargeCorrectionEnergy(newMolecule) : 0.0;
  logCorrectionFactorEwald += system.beta * proposalIsolatedEnergy;
  const double classicalEnergyDifference = energyDifference.potentialEnergy() - proposalIsolatedEnergy;
  std::array<double, 7> terms{};
  if (system.mbxSingleTest(move, selectedComponent))
  {
    const RunningEnergy proposalDifference = growData->energies;
    energyDifference = timed(system, component, move, Move::Timing::MBX,
        [&]
        {
          return system.mbxTrialDifference(selectedComponent, std::nullopt, newMolecule, proposalDifference,
                                           system.writeEnergyLog ? &terms : nullptr);
        });
    logCorrectionFactorEwald =
        -system.beta * (energyDifference.potentialEnergy() - proposalDifference.potentialEnergy());
  }

  // Compute the acceptance probability pre-factor
  double fugacity = component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.pressure;
  const double logIdealGasRosenbluthWeight = component.logIdealGasRosenbluthWeight();
  // (a reservoir of no fugacity gives no insertion: see 'logSwapPrefactor')
  const double logPreFactor =
      MC_Moves::logSwapPrefactor(system.beta * fugacity * system.simulationBox.volume,
                                 double(1 + system.numberOfIntegerMoleculesPerComponent[selectedComponent]));

  // Calculate the acceptance probability Pacc, with the Rosenbluth weight entering through its exact
  // logarithm: the raw weight of a long chain underflows to zero, which would silently drive the
  // acceptance to zero regardless of the actual weight ratio.
  double Pacc = MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + growData->logRosenbluthWeight -
                                     logIdealGasRosenbluthWeight);

  std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];

  // Check if TMMC is enabled and macrostate limit is not exceeded
  if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
  {
    return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
  }

  const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
  double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcIntegerSwapBiasFactor(selectedComponent, newN, oldN);

  // Apply acceptance/rejection criterion
  double acceptanceProbability = Pacc;
  if (stageOne.decision(raspa27_screen(MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc))) &&
      stageOne.secondDecision(system.acceptMBX(random, move, selectedComponent, std::nullopt, newMolecule,
                                               growData->energies, classicalEnergyDifference, energyDifference,
                                               system.writeEnergyLog ? &terms : nullptr, &acceptanceProbability)))
  {
    // Move accepted; update acceptance statistics
    component.mc_moves_statistics.addAccepted(move, 0);

    // Accept Ewald move and insert the new molecule into the system
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);

    if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
    {
      std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
      for (std::size_t i = 0; i < storedElectricField.size(); ++i)
      {
        storedElectricField[i] += electricFieldNeighborDelta[i];
      }
    }

    system.insertMoleculePolarization(selectedComponent, growData->molecule, growData->atoms, new_electric_field);

    if (system.writeEnergyLog)
    {
      system.writeAcceptedEnergyLog("insertion_cbmc", selectedComponent, system.runningEnergies + energyDifference,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    energyDifference.potentialEnergy(), acceptanceProbability);
    }
    return {energyDifference, double3(0.0, 1.0 - Pacc, Pacc)};
  };

  // Move rejected
  return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
}
