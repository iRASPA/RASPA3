module;

module mc_moves_reinsertion_multi_trial_cbmc;

import std;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import cbmc;
import cbmc_multi_trial;
import randomnumbers;
import system;
import running_energy;
import forcefield;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_multi_trial_common;

// Multiple-try reinsertion. Every weight is W~ = W e^{-beta U_F(state)} with U_F the correction energy of the
// whole state the trial would produce; the common factor e^{-beta U_F(current)} cancels between the two
// sets, so the energies are measured relative to the CURRENT state throughout. Forward set: M regrowths k
// with W~_k = W_k e^{-beta dU_F(k, o)}; the selected trial is i. Reverse set: the old configuration o itself
// (dU_F = 0) and M-1 regrowths j with W'_j e^{-beta dU_F(j, o)}. The acceptance is the ratio of the two mean
// weights; with M = 1 it reduces to e^{-beta dU_F(i, o)} W_i / W_o, the ordinary reinsertion rule. The tail
// corrections do not change under a reinsertion.

std::optional<RunningEnergy> MC_Moves::reinsertionMoveMultiTrialCBMC(RandomNumber& random, System& system,
                                                                     std::size_t selectedComponent,
                                                                     std::size_t selectedMolecule)
{
  const Move::Types move = Move::Types::ReinsertionMultiTrialCBMC;
  Component& component = system.components[selectedComponent];
  checkMultiTrialSupported(system, "Reinsertion multi-trial (CBMC)");

  component.mc_moves_statistics.addTrial(move);
  if (system.numberOfMoleculesPerComponent[selectedComponent] == 0) return std::nullopt;

  // A cross-linked molecule is held by its links; the plain reinsertion handles that case.
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule)) return std::nullopt;

  std::span<Atom> moleculeAtoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  const std::span<const Atom> oldMolecule = moleculeAtoms;
  Molecule& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  const CBMC::GrowContext context = system.makeGrowContext();
  const CBMC::MultiTrialGrower& grower = multiTrialGrower(system);
  const std::size_t numberOfTrials = std::max<std::size_t>(1, component.numberOfTrialMolecules);

  // Both sets: the long-range energy of a regrowth k is dU_F(k, o); that of the old configuration is zero.
  MultiTrialCorrection correction(system, MultiTrialCorrection::Mode::Reinsertion, oldMolecule);
  const auto longRange = correction.weights();

  std::optional<CBMC::MultiTrialGrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&] { return grower.regrow(random, context, component, molecule, oldMolecule, numberOfTrials, longRange); });
  if (!growData) return std::nullopt;
  component.mc_moves_statistics.addConstructed(move);

  CBMC::MultiTrialRetraceResult retraceData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return grower.retraceRegrow(random, context, component, molecule, oldMolecule,
                                          growData->selected.firstBeadLogStoredR, numberOfTrials, longRange);
            });

  const double logAcceptance = growData->logMeanWeight - retraceData.logMeanWeight +
                               growData->logProposalCorrection + retraceData.logProposalCorrection;
  // the exponent held to the range of a double: a regrowth out of a high-energy state overflowed to infinity
  if (random.uniform() < MC_Moves::boundedExp(logAcceptance))
  {
    component.mc_moves_statistics.addAccepted(move);
    const std::span<const Atom> newMolecule = growData->selected.atoms;
    const RunningEnergy selectedLongRange =
        timed(system, component, move, Move::Timing::Ewald, [&] { return correction.accept(newMolecule); });
    std::copy(newMolecule.begin(), newMolecule.end(), moleculeAtoms.begin());
    system.cellListAtomsMoved(moleculeAtoms);
    // the grown record carries the new center of mass and orientation; the position of the molecule in the atom
    // array is unchanged and is not part of a grow result
    const std::size_t atomIndex = molecule.atomIndex;
    molecule = growData->selected.molecule;
    molecule.atomIndex = atomIndex;
    return (growData->selected.energies - retraceData.old.energies) + selectedLongRange;
  }
  return std::nullopt;
}
