module;

module mc_moves_widom;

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
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import running_energy;
import forcefield;
import interactions_framework_molecule;
import interactions_intermolecular;
import mc_moves_electrostatics;
import interactions_external_field;
import mc_moves_move_types;
import mc_moves_cputime;

MC_Moves::WidomTrialResult MC_Moves::WidomMove(RandomNumber& random, System& system, std::size_t selectedComponent)
{
  // Set trial moleculeId to something that does not overlap with the current molecules
  std::size_t selectedMolecule = system.numberOfMolecules();

  Move::Types move = Move::Types::Widom;
  Component& component = system.components[selectedComponent];

  // Update move statistics for Widom insertion move.
  component.mc_moves_statistics.addTrial(move);

  // Widom sampling averages the Rosenbluth weight itself, so the chain must be grown with
  // configurational bias regardless of the production scheme: the recoil-growth weight is a valid
  // factor in an acceptance ratio, not the Rosenbluth weight whose average is the excess chemical
  // potential (see 'CBMC::ChainScheme').
  const CBMC::GrowContext growContext =
      system.makeGrowContext().withChainScheme(CBMC::ChainScheme::ConfigurationalBias);

  // Attempt to grow a new molecule using Configurational Bias Monte Carlo (CBMC) insertion.
  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(random, growContext, component,
                                           {.componentId = selectedComponent, .moleculeId = selectedMolecule});
            });

  // If molecule growth failed, terminate the move.
  if (!growData) return {};

  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  // Update statistics for successfully constructed molecules.
  component.mc_moves_statistics.addConstructed(move);

  ElectrostaticTrial trial;
  const auto electrostatics = trial.replace(system, newMolecule, {}, EwaldTiming{system, component, move});

  // Compute the tail corrections for the energy due to the new molecule.
  RunningEnergy tailEnergyDifference =
      timed(system, component, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), newMolecule, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMolecule, {});
            });

  // Ewald, tail and polarization energy differences in log space: the Boltzmann factor of the Fourier/self
  // terms of a charged molecule overflows or underflows on its own, although together with the real-space
  // terms in the Rosenbluth weight the sample is of order one.
  double logCorrectionFactorEwald =
      -system.beta * (electrostatics.potentialEnergy() + tailEnergyDifference.potentialEnergy());
  RunningEnergy targetDifference;
  std::array<double, 7> terms{};
  if (system.usesMBX())
  {
    const RunningEnergy proposalDifference = growData->energies;
    targetDifference = timed(system, component, move, Move::Timing::MBX,
        [&]
        {
          return system.mbxTrialDifference(selectedComponent, std::nullopt, newMolecule, proposalDifference,
                                           system.writeEnergyLog ? &terms : nullptr);
        });
    logCorrectionFactorEwald =
        -system.beta * (targetDifference.potentialEnergy() - proposalDifference.potentialEnergy());
  }

  const double logIdealGasRosenbluthWeight = component.logIdealGasRosenbluthWeight();

  // The Rosenbluth weight enters through its exact logarithm: the raw weight of a long chain underflows
  // to zero even when the normalized sample W/W_ideal is of order one.
  // (held finite: an exponent beyond the range of a double is an infinity, which the averages do not survive)
  const double weight = MC_Moves::boundedExp(logCorrectionFactorEwald + growData->logRosenbluthWeight -
                                               logIdealGasRosenbluthWeight);
  const RunningEnergy difference = system.usesMBX() ? targetDifference :
      growData->energies + electrostatics + tailEnergyDifference;
  if (system.writeEnergyLog)
    system.writeWidomEnergyLog(selectedComponent, system.runningEnergies + difference,
                               system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                               difference.potentialEnergy(), weight);
  return {weight, difference.potentialEnergy()};
}
