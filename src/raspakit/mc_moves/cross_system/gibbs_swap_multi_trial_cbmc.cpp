module;

module mc_moves_gibbs_swap_multi_trial_cbmc;

import std;

import double3;
import randomnumbers;
import running_energy;
import system;
import atom;
import cbmc;
import cbmc_multi_trial;
import forcefield;
import component;
import simulationbox;
import interactions_ewald;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import mc_moves_multi_trial_common;

namespace
{
// The transition-matrix bookkeeping of a two-box transfer (mirrors the one of the plain Gibbs swap).
class DualTMMCTrial
{
 public:
  DualTMMCTrial(System& systemA, System& systemB, std::size_t selectedComponent)
      : systemA_(systemA),
        systemB_(systemB),
        oldNA_(systemA.numberOfIntegerMoleculesPerComponent[selectedComponent]),
        oldNB_(systemB.numberOfIntegerMoleculesPerComponent[selectedComponent]),
        selectedComponent_(selectedComponent)
  {
  }

  ~DualTMMCTrial()
  {
    if (!recorded_)
    {
      if (systemA_.tmmcTracksIntegerSwap(selectedComponent_))
        systemA_.tmmc.updateMatrix(double3(0.0, 1.0, 0.0), oldNA_);
      if (systemB_.tmmcTracksIntegerSwap(selectedComponent_))
        systemB_.tmmc.updateMatrix(double3(0.0, 1.0, 0.0), oldNB_);
    }
  }

  bool transferIsInBounds() const
  {
    return (!systemA_.tmmcTracksIntegerSwap(selectedComponent_) || !systemA_.tmmc.rejectOutOfBound ||
            oldNA_ < systemA_.tmmc.maxMacrostate) &&
           (!systemB_.tmmcTracksIntegerSwap(selectedComponent_) || !systemB_.tmmc.rejectOutOfBound ||
            (oldNB_ > 0 && oldNB_ - 1 >= systemB_.tmmc.minMacrostate));
  }

  // one box carries the bias of the shared Gibbs macrostate (System::gibbsTransferTMMCBiasFactor)
  double biasFactor() const
  {
    return System::gibbsTransferTMMCBiasFactor(systemA_, systemB_, selectedComponent_, oldNA_, oldNB_);
  }

  void recordTransfer(double physicalAcceptance)
  {
    if (systemA_.tmmcTracksIntegerSwap(selectedComponent_))
      systemA_.tmmc.updateMatrix(double3(0.0, 1.0 - physicalAcceptance, physicalAcceptance), oldNA_);
    if (systemB_.tmmcTracksIntegerSwap(selectedComponent_))
      systemB_.tmmc.updateMatrix(double3(physicalAcceptance, 1.0 - physicalAcceptance, 0.0), oldNB_);
    recorded_ = true;
  }

 private:
  System& systemA_;
  System& systemB_;
  std::size_t oldNA_;
  std::size_t oldNB_;
  std::size_t selectedComponent_;
  bool recorded_{false};
};
}  // namespace

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsSwapMoveMultiTrialCBMC(
    RandomNumber& random, System& systemA, System& systemB, std::size_t selectedComponent)
{
  // one system paired with itself is not a pair of boxes: both ends of the move would act on the same storage
  if (&systemA == &systemB) return std::nullopt;
  // the transfers move molecules between the boxes without the induced-dipole terms (the input reader refuses the
  // mix up front; a system built in code is held here)
  if (systemA.forceField.computePolarization || systemB.forceField.computePolarization) return std::nullopt;
  const Move::Types move = Move::Types::GibbsSwapMultiTrialCBMC;
  Component& componentA = systemA.components[selectedComponent];
  Component& componentB = systemB.components[selectedComponent];
  checkMultiTrialSupported(systemA, "Gibbs swap multi-trial (CBMC)");
  checkMultiTrialSupported(systemB, "Gibbs swap multi-trial (CBMC)");
  DualTMMCTrial tmmcTrial(systemA, systemB, selectedComponent);

  // an attempt out of an empty box B is counted, as the transition matrix records it (see GibbsSwapMove_CBMC)
  componentA.mc_moves_statistics.addTrial(move);
  componentB.mc_moves_statistics.addTrial(move);

  if (systemB.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0) return std::nullopt;

  // One trial count for the grow in A and the retrace in B, and the same one for the transfer the other way:
  // the reverse of this move retraces the molecule in A among as many trials as it was grown with. The count
  // is therefore a symmetric function of the two boxes (their per-system values may differ).
  const std::size_t numberOfTrials =
      std::max<std::size_t>({1uz, componentA.numberOfTrialMolecules, componentB.numberOfTrialMolecules});

  // Insertion side (system A): M trials grown into the unchanged system A.
  const std::size_t newMoleculeIndex = systemA.numberOfMolecules();
  const CBMC::GrowContext growContext = systemA.makeGrowContext();
  const CBMC::LongRangeCorrection longRangeA = longRangeCorrection(systemA, {}, true, 0.0);

  std::optional<CBMC::MultiTrialGrowResult> growData =
      timed(systemA, componentA, move, Move::Timing::NonEwald,
            [&]
            {
              return multiTrialGrower(systemA).growNew(random, growContext, componentA,
                                                       {.componentId = selectedComponent, .moleculeId = newMoleculeIndex},
                                                       numberOfTrials, longRangeA);
            });
  if (!growData) return std::nullopt;
  componentA.mc_moves_statistics.addConstructed(move);

  std::span<const Atom> newMolecule = std::span(growData->selected.atoms.begin(), growData->selected.atoms.end());
  const LongRangeDifference longRangeDifferenceA =
      timed(systemA, componentA, move, Move::Timing::Ewald,
            [&] { return longRangeDifference(systemA, newMolecule, {}, true); });

  // Deletion side (system B): the molecule retraced and M-1 references grown into B without it.
  const std::size_t selectedMolecule = systemB.randomIntegerMoleculeOfComponent(random, selectedComponent);

  // A cross-linked molecule can not leave the system while it is bonded to another molecule.
  if (systemB.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule)) return std::nullopt;

  std::span<Atom> molecule = systemB.spanOfMolecule(selectedComponent, selectedMolecule);
  const std::span<const Atom> oldMolecule = molecule;
  const std::size_t oldGlobalMoleculeId = systemB.moleculeIndexOfComponent(selectedComponent, selectedMolecule);

  const CBMC::GrowContext retraceContext = systemB.makeGrowContext();
  const double baselineB =
      timed(systemA, componentA, move, Move::Timing::Ewald,
            [&] { return longRangeDifference(systemB, {}, oldMolecule, true).potentialEnergy(); });
  const CBMC::LongRangeCorrection longRangeB = longRangeCorrection(systemB, oldMolecule, true, baselineB);

  CBMC::MultiTrialRetraceResult retraceData =
      timed(systemA, componentA, move, Move::Timing::NonEwald,
            [&]
            {
              return multiTrialGrower(systemB).retraceNew(
                  random, retraceContext, componentB, oldMolecule,
                  {.componentId = selectedComponent, .moleculeId = oldGlobalMoleculeId}, numberOfTrials, longRangeB);
            });
  componentB.mc_moves_statistics.addConstructed(move);

  const LongRangeDifference longRangeDifferenceB =
      timed(systemA, componentA, move, Move::Timing::Ewald,
            [&] { return longRangeDifference(systemB, {}, oldMolecule, true); });

  // The energy a finite-cutoff charge method gives the isolated molecule (its self term and excluded pairs) is in
  // the Fourier differences of both boxes and belongs to the ideal-gas reference: it cancels between boxes of one
  // Coulomb cut-off, and with different cut-offs (an automatic cut-off follows each box) it was left in as a shift
  // of the chemical potential between the boxes ('System::logIsolatedChargeWeightOfRigidComponent').
  const double logIsolatedChargeWeight = systemB.logIsolatedChargeWeightOfRigidComponent(selectedComponent) -
                                         systemA.logIsolatedChargeWeightOfRigidComponent(selectedComponent);
  const double physicalAcceptance = MC_Moves::boundedExp(
      growData->logMeanWeight - retraceData.logMeanWeight + growData->logProposalCorrection +
      retraceData.logProposalCorrection + logIsolatedChargeWeight +
      std::log((static_cast<double>(systemB.numberOfIntegerMoleculesPerComponent[selectedComponent]) *
                systemA.simulationBox.volume) /
               ((1.0 + static_cast<double>(systemA.numberOfIntegerMoleculesPerComponent[selectedComponent])) *
                systemB.simulationBox.volume)));

  if (!tmmcTrial.transferIsInBounds())
  {
    tmmcTrial.recordTransfer(physicalAcceptance);
    return std::nullopt;
  }
  const double tmmcBias = tmmcTrial.biasFactor();
  tmmcTrial.recordTransfer(physicalAcceptance);

  if (MC_Moves::acceptedWithBias(random.uniform(), tmmcBias, physicalAcceptance))
  {
    componentA.mc_moves_statistics.addAccepted(move);
    Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);
    systemA.insertMolecule(selectedComponent, growData->selected.molecule, growData->selected.atoms);

    componentB.mc_moves_statistics.addAccepted(move);
    Interactions::acceptEwaldMove(systemB.forceField, systemB.storedEik, systemB.trialEik);
    systemB.deleteMolecule(selectedComponent, selectedMolecule, molecule);

    return std::make_pair(growData->selected.energies + longRangeDifferenceA.total(),
                          -(retraceData.old.energies - longRangeDifferenceB.total()));
  }
  return std::nullopt;
}
