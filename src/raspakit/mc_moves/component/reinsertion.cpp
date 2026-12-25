module;
#include "../../raspa27_profile.hpp"

module mc_moves_reinsertion;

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
import cross_links;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import forcefield;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::reinsertionMove(RandomNumber &random, System &system,
                                                       std::size_t selectedComponent, std::size_t selectedMolecule,
                                                       Move::Types move)
{
  MBXTrial mbxTrial(system, move, selectedComponent);
  Component &component = system.components[selectedComponent];

  // Increment move counts for reinsertion CBMC statistics.
  component.mc_moves_statistics.addTrial(move);

  // If no molecules of selected component are present, exit the move.
  if (system.numberOfMoleculesPerComponent[selectedComponent] == 0)
  {
    return std::nullopt;
  }

  // only now: with no molecule of the component the span and the molecule index read past the molecule data
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  // A cross-linked molecule is held by its links: it is regrown in place with its linked sites kept
  // fixed (a partial regrowth whose placed set is the linked sites), with the links' terms entering
  // the Rosenbluth weights through the tethers of the grow context. Nothing to regrow when every atom
  // is a linked site.
  std::optional<std::vector<std::size_t>> linkedPlacedSet{};
  std::vector<CrossLinkTether> tethers{};
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    linkedPlacedSet = system.crossLinkRegrowthPlacedSet(selectedComponent, selectedMolecule);
    if (!linkedPlacedSet.has_value()) return std::nullopt;
    tethers = system.crossLinkTethers(selectedComponent, selectedMolecule);
  }
  const CBMC::GrowContext context = system.makeAcceptedGuestGrowContext().withCrossLinkTethers(tethers);
  const CBMC::FirstBeadScheme scheme =
      linkedPlacedSet.has_value() ? CBMC::FirstBeadScheme::AlreadyPlaced : CBMC::FirstBeadScheme::Reinsertion;
  const std::vector<std::size_t> &beadsAlreadyPlaced =
      linkedPlacedSet.has_value() ? linkedPlacedSet.value() : CBMC::noBeadsAlreadyPlaced;

  // Attempt to grow the molecule using CBMC reinsertion.
  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::regrowMolecule(random, context, component, molecule, molecule_atoms,
                                          {.firstBead = scheme, .beadsAlreadyPlaced = beadsAlreadyPlaced});
            });

  // If growth was unsuccessful, exit the move.
  if (!growData) return std::nullopt;

  // Get the new molecule configuration.
  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  // Increment the constructed moves count.
  component.mc_moves_statistics.addConstructed(move);

  // Retrace the old molecule configuration using CBMC retracing.
  const auto retraceData = timed(system, component, move, Move::Timing::NonEwald, [&]
  {
    return CBMC::retraceForMove(random, context, component, molecule_atoms,
                                system.usesMBX() && component.rigid && !linkedPlacedSet.has_value(),
                                {.firstBead = scheme, .logStoredR = growData->firstBeadLogStoredR,
                                 .beadsAlreadyPlaced = beadsAlreadyPlaced});
  });
  if (!retraceData) return std::nullopt;

  ElectrostaticTrial electrostatics{ElectrostaticTrial::Test::Delayed};
  const auto correction = electrostatics.displace(system, component, move, newMolecule, molecule_atoms);

  // Metropolis acceptance with the weight ratio evaluated in log space: the raw Rosenbluth weights of a
  // long chain underflow to zero (their product spans hundreds of exp(-beta u) factors), which turns the
  // raw quotient into 0/0 = NaN (silent reject) or x/0 = inf (unconditional accept). The log difference
  // is exact for any chain length.
  double logAcceptance =
      -system.beta * correction.potentialEnergy() +
      growData->logRosenbluthWeight - retraceData->logRosenbluthWeight;
  // The classical energy difference; with MBX what the classical force field proposes with. MBX then decides on
  // the regrowth it accepts ('MBXTrial'), unless the move is tested once on the MBX energy.
  const RunningEnergy growthDifference = growData->energies - retraceData->energies;
  RunningEnergy energyDifference = growthDifference + correction;
  const double classicalEnergyDifference = energyDifference.potentialEnergy();
  if (mbxTrial.singleTest)
  {
    energyDifference = mbxTrial.singleDifference(selectedMolecule, newMolecule, growthDifference);
    logAcceptance = growData->logRosenbluthWeight - retraceData->logRosenbluthWeight -
                    system.beta * (energyDifference.potentialEnergy() - growthDifference.potentialEnergy());
  }

  // Apply Metropolis acceptance criterion.
  // the exponent held to the range of a double: a regrowth out of a high-energy state overflowed to infinity
  double acceptanceProbability = MC_Moves::boundedExp(logAcceptance);
  if (mbxTrial.accept(raspa27_screen(random.uniform() < acceptanceProbability), random, selectedMolecule, newMolecule,
                      growthDifference, classicalEnergyDifference, energyDifference, acceptanceProbability) &&
      electrostatics.secondStage(random, system, energyDifference, &acceptanceProbability))
  {
    // Move is accepted; update statistics and state.
    component.mc_moves_statistics.addAccepted(move);

    std::copy(newMolecule.begin(), newMolecule.end(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);

    electrostatics.accept(system);

    // the grown record carries the new center of mass and orientation; the position of the molecule in the atom
    // array is unchanged and is not part of a grow result
    const std::size_t atomIndex = molecule.atomIndex;
    molecule = growData->molecule;
    molecule.atomIndex = atomIndex;

    if (system.writeEnergyLog)
    {
      system.writeAcceptedEnergyLog("reinsertion", selectedComponent, system.runningEnergies + energyDifference,
                                    mbxTrial.logTerms(), energyDifference.potentialEnergy(), acceptanceProbability);
    }
    return energyDifference;
  };

  // Move is rejected.
  return std::nullopt;
}
