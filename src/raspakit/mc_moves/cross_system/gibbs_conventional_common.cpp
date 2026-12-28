module;

module mc_moves_gibbs_conventional_common;

import std;

import mc_moves_acceptance;

import double3;
import randomnumbers;
import running_energy;
import system;
import molecule;
import atom;
import component;
import property_lambda_probability_histogram;
import forcefield;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_polarization;
import interactions_external_field;
import mc_moves_move_types;
import cbmc;
import intra_molecular_potentials;

namespace
{

enum class GibbsMoveKind : std::uint8_t
{
  LambdaChange = 0,
  Insert = 1,
  Delete = 2
};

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

  // An attempt that exits before its acceptance probability is known (overlap, empty box) is a
  // rejected transfer for the boxes whose macrostate it would have changed; a box whose fractional
  // molecule only changes lambda records nothing (N is unchanged there).
  ~DualTMMCTrial()
  {
    if (!recorded_)
    {
      if (systemA_.tmmcTracksIntegerSwap(selectedComponent_))
        systemA_.tmmc.updateMatrix(transitionVector(0.0, deltaA_), oldNA_);
      if (systemB_.tmmcTracksIntegerSwap(selectedComponent_))
        systemB_.tmmc.updateMatrix(transitionVector(0.0, deltaB_), oldNB_);
    }
  }

  void setMacrostateDeltas(int deltaA, int deltaB)
  {
    deltaA_ = deltaA;
    deltaB_ = deltaB;
  }

  bool transitionsAreInBounds(int deltaA, int deltaB) const
  {
    return transitionIsInBounds(systemA_, selectedComponent_, oldNA_, deltaA) &&
           transitionIsInBounds(systemB_, selectedComponent_, oldNB_, deltaB);
  }

  // The logarithm of the bias of the two boxes together, none where a box gives no weight to its new macrostate
  // (out of the window). As a sum of logarithms: the product of the two factors can leave the range of a double
  // where each of them is in it.
  std::optional<double> logBiasFactor(int deltaA, int deltaB) const
  {
    const double biasA = transitionBias(systemA_, selectedComponent_, oldNA_, deltaA);
    const double biasB = transitionBias(systemB_, selectedComponent_, oldNB_, deltaB);
    if (!(biasA > 0.0) || !(biasB > 0.0)) return std::nullopt;
    return std::log(biasA) + std::log(biasB);
  }

  void record(double physicalAcceptance, int deltaA, int deltaB)
  {
    if (systemA_.tmmcTracksIntegerSwap(selectedComponent_))
      systemA_.tmmc.updateMatrix(transitionVector(physicalAcceptance, deltaA), oldNA_);
    if (systemB_.tmmcTracksIntegerSwap(selectedComponent_))
      systemB_.tmmc.updateMatrix(transitionVector(physicalAcceptance, deltaB), oldNB_);
    recorded_ = true;
  }

 private:
  static bool transitionIsInBounds(const System& system, std::size_t componentId, std::size_t oldN, int delta)
  {
    if (!system.tmmcTracksIntegerSwap(componentId) || !system.tmmc.rejectOutOfBound || delta == 0) return true;
    if (delta > 0) return oldN < system.tmmc.maxMacrostate;
    return oldN > 0 && oldN - 1 >= system.tmmc.minMacrostate;
  }

  static double transitionBias(System& system, std::size_t componentId, std::size_t oldN, int delta)
  {
    if (delta > 0) return system.tmmcIntegerSwapBiasFactor(componentId, oldN + 1, oldN);
    if (delta < 0) return system.tmmcIntegerSwapBiasFactor(componentId, oldN - 1, oldN);
    return 1.0;
  }

  // A pure lambda change leaves N unchanged and is not recorded (a zero vector is a no-op in updateMatrix).
  static double3 transitionVector(double physicalAcceptance, int delta)
  {
    if (delta > 0) return double3(0.0, 1.0 - physicalAcceptance, physicalAcceptance);
    if (delta < 0) return double3(physicalAcceptance, 1.0 - physicalAcceptance, 0.0);
    return double3(0.0, 0.0, 0.0);
  }

  System& systemA_;
  System& systemB_;
  std::size_t oldNA_;
  std::size_t oldNB_;
  std::size_t selectedComponent_;
  int deltaA_{0};
  int deltaB_{0};
  bool recorded_{false};
};

void applyTargetScaling(std::span<Atom> atoms, GibbsMoveKind moveKind, double lambda)
{
  for (Atom& atom : atoms)
  {
    switch (moveKind)
    {
      case GibbsMoveKind::Insert:
        atom.setScalingToInteger();
        break;
      case GibbsMoveKind::Delete:
        atom.setScalingToInactiveFractional();
        break;
      case GibbsMoveKind::LambdaChange:
        atom.setScaling(lambda);
        break;
    }
  }
}

// Brick-CFCMC-style aggregated tail-correction difference. The effective type counts are threaded across the
// sequential sub-steps of the move: each call returns the difference for its (newAtoms, oldAtoms) change and then
// advances the running counts so the next sub-step sees the updated background.
RunningEnergy computeTailEnergyDifference(
    System& system, std::vector<double>& tailEffectiveCounts,
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, std::span<const Atom> newAtoms,
    std::span<const Atom> oldAtoms)
{
  RunningEnergy result =
      Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
          system.forceField, system.simulationBox, tailEffectiveCounts, tailGroupCounts, newAtoms, oldAtoms) +
      Interactions::computeFrameworkMoleculeTailEnergyDifference(system.forceField, system.simulationBox,
                                                                system.spanOfFrameworkAtoms(), newAtoms, oldAtoms);
  Interactions::updateEffectiveTypeCounts(tailEffectiveCounts, tailGroupCounts, newAtoms, oldAtoms);
  return result;
}

// Non-committing probe variant: computes the aggregated tail difference against the current running counts without
// advancing them (used by the CBMC grow/retrace correction factors, which do not represent a committed state change).
RunningEnergy probeTailEnergyDifference(
    System& system, const std::vector<double>& tailEffectiveCounts,
    const std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, std::span<const Atom> newAtoms,
    std::span<const Atom> oldAtoms)
{
  return Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
             system.forceField, system.simulationBox, tailEffectiveCounts, tailGroupCounts, newAtoms, oldAtoms) +
         Interactions::computeFrameworkMoleculeTailEnergyDifference(system.forceField, system.simulationBox,
                                                                   system.spanOfFrameworkAtoms(), newAtoms, oldAtoms);
}

// Energy difference of replacing 'oldAtoms' by 'trialAtoms'. Like the tail counts, the Coulomb-scaled net charge the
// Ewald net-charge correction expands around is threaded across the sequential sub-steps: the call uses the running
// value and then advances it, so the next sub-step (which chains its structure factor on this one) starts from the
// configuration after this change.
std::optional<RunningEnergy> computeMoleculeEnergyDifference(
    System& system, std::vector<double>& tailEffectiveCounts,
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, double& runningNetCharge,
    std::span<const Atom> trialAtoms, std::span<const Atom> oldAtoms)
{
  std::optional<RunningEnergy> frameworkDifference = Interactions::computeFrameworkMoleculeEnergyDifference(
      system.forceField, system.simulationBox, system.interpolationGrids, system.framework, system.frameworkCellList(),
      system.spanOfFrameworkAtoms(), trialAtoms, oldAtoms);
  if (!frameworkDifference.has_value())
  {
    return std::nullopt;
  }

  std::optional<RunningEnergy> moleculeDifference = Interactions::computeInterMolecularEnergyDifference(
      system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialAtoms, oldAtoms);
  if (!moleculeDifference.has_value())
  {
    return std::nullopt;
  }

  RunningEnergy ewaldDifference = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, trialAtoms, oldAtoms, runningNetCharge,
      system.ewaldMoveChargeDerivative(oldAtoms));
  if (system.hasBondDipoles()) ewaldDifference += system.bondDipoleRealDifference(trialAtoms, oldAtoms);
  // under 'omitInterInteractions' the handed-over charge is the framework's and stays fixed
  if (!system.forceField.omitInterInteractions)
    runningNetCharge += Interactions::scaledNetChargeDifference(trialAtoms, oldAtoms);

  RunningEnergy tailDifference =
      computeTailEnergyDifference(system, tailEffectiveCounts, tailGroupCounts, trialAtoms, oldAtoms);

  if (system.hasExternalField)
  {
    std::optional<RunningEnergy> externalFieldDifference = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid,
        trialAtoms, oldAtoms);
    if (!externalFieldDifference.has_value())
    {
      return std::nullopt;
    }
    return frameworkDifference.value() + moleculeDifference.value() + ewaldDifference + tailDifference +
           externalFieldDifference.value();
  }

  return frameworkDifference.value() + moleculeDifference.value() + ewaldDifference + tailDifference;
}

void acceptInsertStep(System& system, std::size_t selectedComponent, std::size_t fractionalMoleculeIndex,
                      const Molecule& molecule, std::vector<Atom> atoms, double remainderLambda)
{
  Component& component = system.components[selectedComponent];
  std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, fractionalMoleculeIndex);
  for (Atom& atom : fractionalMolecule)
  {
    atom.setScalingToInteger();
  }

  for (Atom& atom : atoms)
  {
    atom.componentId = static_cast<std::uint8_t>(selectedComponent);
    atom.setScalingToFractional(remainderLambda, component.lambdaGibbs.dUdlambdaGroupId);
  }

  system.insertMolecule(selectedComponent, molecule, atoms);

  system.swapMolecules(selectedComponent, fractionalMoleculeIndex,
                       system.numberOfMoleculesPerComponent[selectedComponent] - 1);

  component.lambdaGibbs.setCurrentBin(component.lambdaGibbs.binOfLambda(remainderLambda));
}

void acceptDeleteStep(System& system, std::size_t selectedComponent, std::size_t fractionalMoleculeIndex,
                      std::size_t selectedIntegerMoleculeIndex, double remainderLambda)
{
  Component& component = system.components[selectedComponent];
  std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, fractionalMoleculeIndex);
  std::span<Atom> selectedMolecule = system.spanOfMolecule(selectedComponent, selectedIntegerMoleculeIndex);

  for (Atom& atom : fractionalMolecule)
  {
    atom.setScalingToInactiveFractional();
  }

  std::vector<Atom> savedFractional(fractionalMolecule.begin(), fractionalMolecule.end());
  system.swapMolecules(selectedComponent, selectedIntegerMoleculeIndex, fractionalMoleculeIndex);

  std::span<Atom> newFractionalMolecule = system.spanOfMolecule(selectedComponent, fractionalMoleculeIndex);
  const std::uint8_t groupId = component.lambdaGibbs.dUdlambdaGroupId;
  for (Atom& atom : newFractionalMolecule)
  {
    atom.setScalingToFractional(remainderLambda, groupId);
  }

  system.deleteMolecule(selectedComponent, selectedIntegerMoleculeIndex, savedFractional);

  component.lambdaGibbs.setCurrentBin(component.lambdaGibbs.binOfLambda(remainderLambda));
}

// Non-committing probe variants (see probeTailEnergyDifference): 'runningNetCharge' is the net charge of the
// configuration the structure factor in 'storedEik' corresponds to.
RunningEnergy growEwaldTailDifference(
    System& system, const std::vector<double>& tailEffectiveCounts,
    const std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, double runningNetCharge,
    std::span<const Atom> growAtoms)
{
  RunningEnergy ewaldDifference = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, growAtoms, {}, runningNetCharge, system.ewaldMoveChargeDerivative({}));
  if (system.hasBondDipoles()) ewaldDifference += system.bondDipoleRealDifference(growAtoms, {});
  RunningEnergy tailDifference = probeTailEnergyDifference(system, tailEffectiveCounts, tailGroupCounts, growAtoms, {});
  return ewaldDifference + tailDifference;
}

RunningEnergy retraceEwaldTailDifference(
    System& system, const std::vector<double>& tailEffectiveCounts,
    const std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, double runningNetCharge,
    std::span<const Atom> retraceAtoms)
{
  RunningEnergy ewaldDifference = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, {}, retraceAtoms, runningNetCharge,
      system.ewaldMoveChargeDerivative(retraceAtoms));
  if (system.hasBondDipoles()) ewaldDifference += system.bondDipoleRealDifference({}, retraceAtoms);
  RunningEnergy tailDifference =
      probeTailEnergyDifference(system, tailEffectiveCounts, tailGroupCounts, {}, retraceAtoms);
  return ewaldDifference + tailDifference;
}

}  // namespace

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(
    RandomNumber& random, System& systemA, System& systemB, std::size_t selectedComponent, bool useCBMC)
{
  // one system paired with itself is not a pair of boxes: both ends of the move would act on the same storage
  if (&systemA == &systemB) return std::nullopt;
  if ((systemA.forceField.computePolarization && !systemA.forceField.usesEwaldFourier()) ||
      (systemB.forceField.computePolarization && !systemB.forceField.usesEwaldFourier()))
    return std::nullopt;

  const Move::Types move = useCBMC ? Move::Types::GibbsConventionalCBCFCMC : Move::Types::GibbsConventionalCFCMC;
  Component& componentA = systemA.components[selectedComponent];
  Component& componentB = systemB.components[selectedComponent];
  // Not a step of a transition matrix (the input reader refuses the mix up front): the transfers are the lambda
  // crossings of a walk over (N, k) biased by the Wang-Landau factors of the Gibbs lambda, which an N-chain matrix
  // does not see, and with a single bin the move has no crossing at all.
  if (systemA.tmmcTracks(selectedComponent) || systemB.tmmcTracks(selectedComponent))
  {
    return std::nullopt;
  }
  // each box must hold its fractional molecule of the pair (the input reader and the driver refuse a pair of which
  // one box does not enable the move for this component; a system built in code is held here: with a single lambda
  // bin the sum rule below holds as well, and the missing molecule was indexed)
  if (systemA.numberOfGibbsFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0uz ||
      systemB.numberOfGibbsFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0uz)
  {
    return std::nullopt;
  }
  DualTMMCTrial tmmcTrial(systemA, systemB, selectedComponent);

  PropertyLambdaProbabilityHistogram& lambdaA = componentA.lambdaGibbs;
  PropertyLambdaProbabilityHistogram& lambdaB = componentB.lambdaGibbs;

  // Both fractional molecules live on the lambda grid of the histograms (lambda = bin * delta, as the other CFCMC
  // moves), with lambda_A + lambda_B = 1: bin_A + bin_B = points - 1. The move steps both bins by the same number
  // of grid points in opposite directions, so the sum rule holds exactly; a lambda stored as a continuous value and
  // read back from its bin would drift off it (and off the scalings of the atoms), creating or losing molecules.
  const std::size_t oldBinA = lambdaA.currentBin;
  const std::size_t oldBinB = lambdaB.currentBin;
  const double lambdaOldA = lambdaA.lambdaValue();
  const double lambdaOldB = lambdaB.lambdaValue();
  const double biasOldA = lambdaA.biasFactor[oldBinA];
  const double biasOldB = lambdaB.biasFactor[oldBinB];

  const int numberOfBins = static_cast<int>(lambdaA.numberOfSamplePoints);
  // The two boxes must be a complementary pair. A third box paired with one of them (the drivers pair neighbours in
  // the list of systems) breaks the sum rule, and a box then crosses a boundary of the grid while its partner does
  // not: a molecule would be created or destroyed. The input reader and the drivers refuse such a setup; a pair
  // that is not complementary is left alone here.
  if (lambdaB.numberOfSamplePoints != lambdaA.numberOfSamplePoints ||
      oldBinA + oldBinB + 1uz != lambdaA.numberOfSamplePoints)
  {
    return std::nullopt;
  }
  const double maxChange = componentA.mc_moves_statistics.getMaxChange(move, 2);
  // the step in grid points (at most one period of the grid, so a box crosses at most one boundary)
  const int deltaBins =
      std::clamp(lambdaA.selectNewBin(random, maxChange) - static_cast<int>(oldBinA), -numberOfBins, numberOfBins);

  int newBinSignedA = static_cast<int>(oldBinA) + deltaBins;
  int newBinSignedB = static_cast<int>(oldBinB) - deltaBins;

  // Crossing lambda = 1 (insertion) or lambda = 0 (deletion) wraps the bin by the number of bins, as in the
  // CFCMC swap moves: the grid has 'numberOfBins' live states per molecule count, the bins 0 and
  // numberOfBins - 1 both among them. A step +d out of the last bin lands in bin d - 1, and the step -d from
  // there crosses back into the last bin; wrapped by the lambda period numberOfBins - 1 the step back would end
  // in bin 0 without a transfer, and the crossing had no reverse. Both boxes cross together (bin_A + d reaches
  // numberOfBins exactly when bin_B - d drops below zero), and the sum rule bin_A + bin_B = numberOfBins - 1 is
  // kept: (bin_A + d - numberOfBins) + (bin_B - d + numberOfBins).
  GibbsMoveKind moveKindA = GibbsMoveKind::LambdaChange;
  if (newBinSignedA >= numberOfBins)
  {
    moveKindA = GibbsMoveKind::Insert;
    newBinSignedA -= numberOfBins;
  }
  else if (newBinSignedA < 0)
  {
    moveKindA = GibbsMoveKind::Delete;
    newBinSignedA += numberOfBins;
  }

  GibbsMoveKind moveKindB = GibbsMoveKind::LambdaChange;
  if (newBinSignedB >= numberOfBins)
  {
    moveKindB = GibbsMoveKind::Insert;
    newBinSignedB -= numberOfBins;
  }
  else if (newBinSignedB < 0)
  {
    moveKindB = GibbsMoveKind::Delete;
    newBinSignedB += numberOfBins;
  }
  const double lambdaNewA = static_cast<double>(newBinSignedA) * lambdaA.delta;
  const double lambdaNewB = static_cast<double>(newBinSignedB) * lambdaB.delta;

  // The statistics channels follow the CFCMC swap moves: 0 and 1 for the moves that carry a whole molecule
  // across a lambda boundary (towards A, towards B), 2 for a pure lambda change. The step size is optimized
  // on channel 2, so only the lambda changes may be counted there.
  const std::size_t channel = (moveKindA == GibbsMoveKind::LambdaChange && moveKindB == GibbsMoveKind::LambdaChange)
                                  ? 2uz
                              : (deltaBins > 0) ? 0uz
                                             : 1uz;
  componentA.mc_moves_statistics.addTrial(move, channel);

  const auto macrostateDelta = [](GibbsMoveKind moveKind)
  {
    if (moveKind == GibbsMoveKind::Insert) return 1;
    if (moveKind == GibbsMoveKind::Delete) return -1;
    return 0;
  };
  const int deltaA = macrostateDelta(moveKindA);
  const int deltaB = macrostateDelta(moveKindB);
  tmmcTrial.setMacrostateDeltas(deltaA, deltaB);

  if (moveKindA == GibbsMoveKind::Delete && systemA.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0)
  {
    return std::nullopt;
  }
  if (moveKindB == GibbsMoveKind::Delete && systemB.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0)
  {
    return std::nullopt;
  }

  const std::size_t newBinA = lambdaA.binOfLambda(lambdaNewA);
  const std::size_t newBinB = lambdaB.binOfLambda(lambdaNewB);
  const double biasNewA = lambdaA.biasFactor[newBinA];
  const double biasNewB = lambdaB.biasFactor[newBinB];

  const std::size_t indexFractionalA =
      systemA.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, selectedComponent);
  const std::size_t indexFractionalB =
      systemB.indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, selectedComponent);
  std::span<Atom> fractionalMoleculeA = systemA.spanOfMolecule(selectedComponent, indexFractionalA);
  std::span<Atom> fractionalMoleculeB = systemB.spanOfMolecule(selectedComponent, indexFractionalB);

  const auto originalStoredEikA = systemA.storedEik;
  const auto originalTrialEikA = systemA.trialEik;
  const auto originalStoredEikB = systemB.storedEik;
  const auto originalTrialEikB = systemB.trialEik;
  auto restoreEwaldState = [&]()
  {
    systemA.storedEik = originalStoredEikA;
    systemA.trialEik = originalTrialEikA;
    systemB.storedEik = originalStoredEikB;
    systemB.trialEik = originalTrialEikB;
  };

  // Snapshot effective tail-correction counts for both systems; threaded through the sequential sub-steps.
  std::vector<double> tailEffA = systemA.effectiveNumberOfPseudoAtomsVDW;
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupA =
      systemA.fractionalPseudoAtomCountsPerGroup;
  std::vector<double> tailEffB = systemB.effectiveNumberOfPseudoAtomsVDW;
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupB =
      systemB.fractionalPseudoAtomCountsPerGroup;
  // Coulomb-scaled net charge of each box, threaded across the sub-steps like the tail counts.
  double netChargeA = systemA.ewaldMoveNetCharge();
  double netChargeB = systemB.ewaldMoveNetCharge();

  // Deletion prelude (lambda < 0): upon acceptance the fractional molecule leaves its box. Its intra-molecular
  // energy leaves the running energies (not the acceptance rule: the reverse insertion draws the conformation from
  // the ideal-gas distribution, CBMC or not). With CBMC the molecule is retraced at lambda_old, before anything is
  // rescaled, exactly mirroring the grow of the insertion side: 1 / W replaces the short-range
  // Boltzmann factor of its removal, and only the Ewald Fourier + tail part of that removal stays explicit.
  struct DeletionPrelude
  {
    RunningEnergy internalEnergy{};
    double logRosenbluthWeight{0.0};
    RunningEnergy retraceEwaldTail{};
    /// Conventional variant: the reverse insertion draws the leaving conformation at full coupling and places it at
    /// lambda_old (see 'System::intraCoulombScalingEnergy').
    double intraCoulombScaling{0.0};
  };
  auto prepareDeletion = [&](System& system, const std::vector<double>& tailEffectiveCounts,
                             const std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts,
                             const Component& component, std::span<const Atom> fractionalMolecule) -> DeletionPrelude
  {
    DeletionPrelude prelude{};
    prelude.internalEnergy = component.intraMolecularPotentials.computeInternalEnergies(
        system.forceField, system.simulationBox, fractionalMolecule);
    if (!useCBMC) prelude.intraCoulombScaling = system.intraCoulombScalingEnergy(fractionalMolecule);
    if (useCBMC)
    {
      const CBMC::GrowContext context = system.makeGrowContext();
      CBMC::RetraceResult retraceData = CBMC::retraceMolecule(random, context, component, fractionalMolecule);
      prelude.logRosenbluthWeight = retraceData.logRosenbluthWeight;
      prelude.retraceEwaldTail = retraceEwaldTailDifference(system, tailEffectiveCounts, tailGroupCounts,
                                                            system.ewaldMoveNetCharge(), fractionalMolecule);
    }
    return prelude;
  };
  DeletionPrelude deletionA{};
  DeletionPrelude deletionB{};
  if (moveKindA == GibbsMoveKind::Delete)
  {
    deletionA = prepareDeletion(systemA, tailEffA, tailGroupA, componentA, fractionalMoleculeA);
  }
  if (moveKindB == GibbsMoveKind::Delete)
  {
    deletionB = prepareDeletion(systemB, tailEffB, tailGroupB, componentB, fractionalMoleculeB);
  }

  // First step: the fractional molecule of each box takes its target scaling
  std::vector<Atom> trialFractionalA(fractionalMoleculeA.begin(), fractionalMoleculeA.end());
  applyTargetScaling(trialFractionalA, moveKindA, lambdaNewA);
  if (systemA.insideBlockedPockets(componentA, trialFractionalA)) return std::nullopt;
  std::optional<RunningEnergy> energyFirstStepA =
      computeMoleculeEnergyDifference(systemA, tailEffA, tailGroupA, netChargeA, trialFractionalA, fractionalMoleculeA);
  // the fractional molecule is rescaled in place and stays, unless this box deletes it (its whole internal energy
  // at the old coupling then leaves with it, see prepareDeletion)
  if (energyFirstStepA.has_value() && moveKindA != GibbsMoveKind::Delete)
  {
    *energyFirstStepA += systemA.intraCoulombRescaleDifference(trialFractionalA, fractionalMoleculeA);
  }
  if (!energyFirstStepA.has_value())
  {
    restoreEwaldState();
    return std::nullopt;
  }

  std::vector<Atom> trialFractionalB(fractionalMoleculeB.begin(), fractionalMoleculeB.end());
  applyTargetScaling(trialFractionalB, moveKindB, lambdaNewB);
  if (systemB.insideBlockedPockets(componentB, trialFractionalB))
  {
    restoreEwaldState();
    return std::nullopt;
  }
  std::optional<RunningEnergy> energyFirstStepB =
      computeMoleculeEnergyDifference(systemB, tailEffB, tailGroupB, netChargeB, trialFractionalB, fractionalMoleculeB);
  if (energyFirstStepB.has_value() && moveKindB != GibbsMoveKind::Delete)
  {
    *energyFirstStepB += systemB.intraCoulombRescaleDifference(trialFractionalB, fractionalMoleculeB);
  }
  if (!energyFirstStepB.has_value())
  {
    restoreEwaldState();
    return std::nullopt;
  }

  std::optional<std::vector<Atom>> savedFractionalA{};
  std::optional<std::vector<Atom>> savedFractionalB{};
  if (moveKindA != GibbsMoveKind::LambdaChange)
  {
    savedFractionalA = std::vector<Atom>(fractionalMoleculeA.begin(), fractionalMoleculeA.end());
    applyTargetScaling(fractionalMoleculeA, moveKindA, lambdaNewA);
    // The cell list caches the scaling and group id of every atom: refresh the rescaled molecule, or a CBMC
    // grow in the boundary step sees the fractional molecule at its old scaling.
    systemA.cellListAtomsMoved(fractionalMoleculeA);
    // The second boundary operation starts from the structure factor produced by
    // the first fractional-scaling operation, so reciprocal-space cross terms are retained.
    systemA.storedEik = systemA.trialEik;
  }
  if (moveKindB != GibbsMoveKind::LambdaChange)
  {
    savedFractionalB = std::vector<Atom>(fractionalMoleculeB.begin(), fractionalMoleculeB.end());
    applyTargetScaling(fractionalMoleculeB, moveKindB, lambdaNewB);
    systemB.cellListAtomsMoved(fractionalMoleculeB);
    systemB.storedEik = systemB.trialEik;
  }

  auto restoreFractionals = [&]()
  {
    if (savedFractionalA.has_value())
    {
      std::copy(savedFractionalA->begin(), savedFractionalA->end(), fractionalMoleculeA.begin());
      systemA.cellListAtomsMoved(fractionalMoleculeA);
    }
    if (savedFractionalB.has_value())
    {
      std::copy(savedFractionalB->begin(), savedFractionalB->end(), fractionalMoleculeB.begin());
      systemB.cellListAtomsMoved(fractionalMoleculeB);
    }
    restoreEwaldState();
  };

  struct BoundaryTrial
  {
    Interactions::PolarizationTrial polarization;
    RunningEnergy energy{};
    double logAcceptanceFactor{0.0};  // ln of the box's boundary acceptance factor
    std::pair<Molecule, std::vector<Atom>> conventionalInsert{};
    std::optional<CBMC::GrowResult> cbmcInsert{};
    std::size_t selectedInteger{0};
  };

  auto constructBoundaryTrial = [&](System& system, std::vector<double>& tailEffectiveCounts,
                                    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts,
                                    double& runningNetCharge, Component& component, GibbsMoveKind moveKind,
                                    double lambdaNew, BoundaryTrial& trial) -> bool
  {
    const double integerCount = static_cast<double>(system.numberOfIntegerMoleculesPerComponent[selectedComponent]);
    const double volume = system.simulationBox.volume;
    const CBMC::GrowContext context = system.makeGrowContext();

    if (moveKind == GibbsMoveKind::LambdaChange)
    {
      return true;
    }

    if (moveKind == GibbsMoveKind::Insert)
    {
      if (useCBMC)
      {
        trial.cbmcInsert = CBMC::growNewMolecule(random, context, component,
                                                 {.componentId = selectedComponent,
                                                  .moleculeId = system.numberOfMolecules(),
                                                  .scaling = lambdaNew,
                                                  .groupId = component.lambdaGibbs.dUdlambdaGroupId,
                                                  .isFractional = true});
        if (!trial.cbmcInsert.has_value()) return false;

        RunningEnergy ewaldTail = growEwaldTailDifference(system, tailEffectiveCounts, tailGroupCounts,
                                                          runningNetCharge, trial.cbmcInsert->atoms);
        trial.energy = trial.cbmcInsert->energies + ewaldTail;
        // No ideal-gas Rosenbluth weight here or in the retrace of the partner box: a move that inserts in one
        // box deletes in the other, both boxes are at one temperature, and the true weights cancel (as in the
        // other Gibbs transfers). Read per box, two slightly different input values left their ratio behind as
        // a spurious fugacity ratio on every transfer.
        // What does not cancel is the part of the weight that depends on the box: the ideal-gas weight a
        // finite-cutoff charge method gives the molecule at the Coulomb cut-off of this box
        // ('System::logIsolatedChargeWeightOfRigidComponent'), which the conventional variant takes off as well.
        // Rosenbluth weight through its exact logarithm (raw weights of long chains underflow to zero).
        trial.logAcceptanceFactor = trial.cbmcInsert->logRosenbluthWeight -
                                    system.beta * ewaldTail.potentialEnergy() -
                                    system.logIsolatedChargeWeightOfRigidComponent(selectedComponent) +
                                    std::log(volume / (integerCount + 1.0));
        return true;
      }

      trial.conventionalInsert = system.equilibratedIdealGasMoleculeRandomInBox(random, selectedComponent);
      auto& trialAtoms = trial.conventionalInsert.second;
      const std::size_t upcomingMoleculeId = system.numberOfMolecules();
      for (Atom& atom : trialAtoms)
      {
        atom.moleculeId = static_cast<std::uint32_t>(upcomingMoleculeId);
        atom.componentId = static_cast<std::uint8_t>(selectedComponent);
        atom.setScalingToFractional(lambdaNew, component.lambdaGibbs.dUdlambdaGroupId);
      }
      // Random (non-CBMC) placement: a position inside a blocked pocket is rejected before any energy is
      // evaluated (CBMC growth performs this check inside the trial-position selection).
      if (system.insideBlockedPockets(component, trialAtoms)) return false;
      std::optional<RunningEnergy> insertionEnergy = computeMoleculeEnergyDifference(
          system, tailEffectiveCounts, tailGroupCounts, runningNetCharge, trialAtoms, std::span<const Atom>{});
      if (!insertionEnergy.has_value())
      {
        return false;
      }
      // The intra-molecular energy of the inserted conformation enters the running energies but not the
      // acceptance rule: the conformation is drawn from the ideal-gas Boltzmann distribution exp(-beta U_intra),
      // so it cancels against the generation probability (zero for rigid molecules).
      RunningEnergy internalEnergyNew = component.intraMolecularPotentials.computeInternalEnergies(
          system.forceField, system.simulationBox, trialAtoms);
      trial.energy = insertionEnergy.value() + internalEnergyNew;
      // the conformation was drawn at full coupling and is placed at lambda_new
      trial.logAcceptanceFactor =
          -system.beta * (insertionEnergy->potentialEnergy() + system.intraCoulombScalingEnergy(trialAtoms)) +
          std::log(volume / (integerCount + 1.0));
      return true;
    }

    // Deletion: a randomly chosen integer molecule becomes the fractional molecule at lambda_new. This step is the
    // same for the CBMC and the conventional variant (the CBMC part of a deletion is the retrace of the leaving
    // fractional molecule, done in the deletion prelude before the first step).
    trial.selectedInteger = system.randomIntegerMoleculeOfComponent(random, selectedComponent);
    // A cross-linked molecule can not become the fractional molecule (it leaves the box when lambda reaches zero,
    // and only integer molecules carry links).
    if (system.crossLinks.moleculeIsLinked(selectedComponent, trial.selectedInteger)) return false;
    std::span<Atom> selectedMolecule = system.spanOfMolecule(selectedComponent, trial.selectedInteger);
    std::vector<Atom> trialSelected(selectedMolecule.begin(), selectedMolecule.end());
    for (Atom& atom : trialSelected)
    {
      atom.setScalingToFractional(lambdaNew, component.lambdaGibbs.dUdlambdaGroupId);
    }
    std::optional<RunningEnergy> deletionEnergy = computeMoleculeEnergyDifference(
        system, tailEffectiveCounts, tailGroupCounts, runningNetCharge, trialSelected, selectedMolecule);
    // the selected whole molecule becomes the fractional one in place and stays
    if (deletionEnergy.has_value())
      *deletionEnergy += system.intraCoulombRescaleDifference(trialSelected, selectedMolecule);
    if (!deletionEnergy.has_value())
    {
      return false;
    }
    trial.energy = deletionEnergy.value();
    trial.logAcceptanceFactor = -system.beta * trial.energy.potentialEnergy() + std::log(integerCount / volume);
    return true;
  };

  BoundaryTrial boundaryA{};
  BoundaryTrial boundaryB{};
  if (!constructBoundaryTrial(systemA, tailEffA, tailGroupA, netChargeA, componentA, moveKindA, lambdaNewA,
                              boundaryA) ||
      !constructBoundaryTrial(systemB, tailEffB, tailGroupB, netChargeB, componentB, moveKindB, lambdaNewB, boundaryB))
  {
    restoreFractionals();
    return std::nullopt;
  }

  // The two substeps share a single direct polarization energy. Use the original structure factor
  // even when the fractional rescale has already been applied to the live slots.
  const auto stagePolarization = [&](System& system, BoundaryTrial& trial, GibbsMoveKind kind, double lambda,
                                     std::span<const Atom> original, std::span<const Atom> target, const auto& originalEik)
  {
    if (!system.forceField.computePolarization) return;
    std::vector<Atom> removed, added;
    if (kind == GibbsMoveKind::Delete)
    {
      const auto selected = system.spanOfMolecule(selectedComponent, trial.selectedInteger);
      removed.assign_range(original);
      removed.append_range(selected);
      added.assign_range(selected);
      for (Atom& atom : added)
        atom.setScalingToFractional(lambda, system.components[selectedComponent].lambdaGibbs.dUdlambdaGroupId);
      original = removed;
      target = added;
    }
    else if (kind == GibbsMoveKind::Insert)
    {
      added.assign_range(target);
      added.append_range(useCBMC ? trial.cbmcInsert->atoms : trial.conventionalInsert.second);
      target = added;
    }
    const double polarizationChange = trial.polarization.evaluate(system, target, original, &originalEik);
    trial.energy.polarization += polarizationChange;
    trial.logAcceptanceFactor -= system.beta * polarizationChange;
  };
  stagePolarization(systemA, boundaryA, moveKindA, lambdaNewA,
                    savedFractionalA ? std::span<const Atom>(*savedFractionalA) : fractionalMoleculeA,
                    trialFractionalA, originalStoredEikA);
  stagePolarization(systemB, boundaryB, moveKindB, lambdaNewB,
                    savedFractionalB ? std::span<const Atom>(*savedFractionalB) : fractionalMoleculeB,
                    trialFractionalB, originalStoredEikB);

  componentA.mc_moves_statistics.addConstructed(move, channel);

  // The first-step factor of a box (as its logarithm): the Boltzmann factor of rescaling its fractional molecule, except for a CBMC
  // deletion, where the retrace of the leaving molecule replaces the short-range part (the mirror image of the
  // insertion side, where W replaces the grown molecule's Boltzmann factor):
  //   1 / W_retrace * exp(-beta (Ewald Fourier + tail of the removal)).
  auto firstStepFactor = [&](const System& system, GibbsMoveKind moveKind,
                             const RunningEnergy& energyFirstStep, const DeletionPrelude& prelude)
  {
    if (useCBMC && moveKind == GibbsMoveKind::Delete)
    {
      // Rosenbluth weight through its exact logarithm (raw weights of long chains underflow to zero,
      // which would turn this quotient into +inf). The ideal-gas weight cancels against that of the
      // insertion in the partner box and is left out of both (see 'constructBoundaryTrial').
      // (but for its part of the Coulomb cut-off of this box, 'System::logIsolatedChargeWeightOfRigidComponent')
      return -prelude.logRosenbluthWeight - system.beta * prelude.retraceEwaldTail.potentialEnergy() +
             system.logIsolatedChargeWeightOfRigidComponent(selectedComponent);
    }
    return -system.beta * (energyFirstStep.potentialEnergy() - prelude.intraCoulombScaling);
  };

  // The factors of the two boxes are summed as logarithms: each one alone can overflow or underflow exp() (an
  // overlap energy is ~1e7 K), and inf * 0 = NaN in the product, which 'u >= NaN' then accepted.
  const double logPhysicalAcceptance =
      firstStepFactor(systemA, moveKindA, energyFirstStepA.value(), deletionA) +
      firstStepFactor(systemB, moveKindB, energyFirstStepB.value(), deletionB) +
      boundaryA.logAcceptanceFactor + boundaryB.logAcceptanceFactor;
  // (Capped at one after 'boundedExp', which rejects an exponent that is not a number: 'std::min(0.0, NaN)' is 0.0,
  // and with the cap on the exponent a move without an acceptance probability, opposite infinities of the two boxes,
  // was recorded and accepted with a probability of one.)
  const double physicalAcceptance = std::min(1.0, MC_Moves::boundedExp(logPhysicalAcceptance));
  const double logLambdaBias = (biasNewA - biasOldA) + (biasNewB - biasOldB);
  if (!tmmcTrial.transitionsAreInBounds(deltaA, deltaB))
  {
    tmmcTrial.record(physicalAcceptance, deltaA, deltaB);
    restoreFractionals();
    return std::nullopt;
  }
  const std::optional<double> logTmmcBias = tmmcTrial.logBiasFactor(deltaA, deltaB);
  tmmcTrial.record(physicalAcceptance, deltaA, deltaB);

  // the total in log space, exponentiated once and held to the range of a double by 'boundedExp' (no overflow, no
  // inf * 0, and a sum that is not a number rejects); a zero TMMC bias (out of the window) rejects
  if (!logTmmcBias.has_value() ||
      !(random.uniform() < MC_Moves::boundedExp(logPhysicalAcceptance + logLambdaBias + *logTmmcBias)))
  {
    restoreFractionals();
    return std::nullopt;
  }

  componentA.mc_moves_statistics.addAccepted(move, channel);
  Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);
  Interactions::acceptEwaldMove(systemB.forceField, systemB.storedEik, systemB.trialEik);

  auto acceptBox = [&](System& system, Component& component, GibbsMoveKind moveKind, double lambdaNew,
                       std::size_t indexFractional, BoundaryTrial& boundary)
  {
    boundary.polarization.accept(system);
    if (moveKind == GibbsMoveKind::LambdaChange)
    {
      std::span<Atom> fractional = system.spanOfMolecule(selectedComponent, indexFractional);
      for (Atom& atom : fractional)
      {
        atom.setScalingToFractional(lambdaNew, component.lambdaGibbs.dUdlambdaGroupId);
      }
      system.cellListAtomsMoved(fractional);
      component.lambdaGibbs.setCurrentBin(component.lambdaGibbs.binOfLambda(lambdaNew));
      return;
    }

    if (moveKind == GibbsMoveKind::Insert)
    {
      if (useCBMC)
      {
        acceptInsertStep(system, selectedComponent, indexFractional, boundary.cbmcInsert->molecule,
                         boundary.cbmcInsert->atoms, lambdaNew);
      }
      else
      {
        acceptInsertStep(system, selectedComponent, indexFractional, boundary.conventionalInsert.first,
                         boundary.conventionalInsert.second, lambdaNew);
      }
      boundary.polarization.insert(system, selectedComponent, indexFractional);
      return;
    }
    acceptDeleteStep(system, selectedComponent, indexFractional, boundary.selectedInteger, lambdaNew);
  };

  acceptBox(systemA, componentA, moveKindA, lambdaNewA, indexFractionalA, boundaryA);
  acceptBox(systemB, componentB, moveKindB, lambdaNewB, indexFractionalB, boundaryB);

  systemA.computeTailCorrectionCounts();
  systemB.computeTailCorrectionCounts();

  // Upon a deletion the conformation of the (former) fractional molecule leaves the box, and with it its
  // intra-molecular energy.
  RunningEnergy energyDifferenceA = energyFirstStepA.value() + boundaryA.energy;
  RunningEnergy energyDifferenceB = energyFirstStepB.value() + boundaryB.energy;
  if (moveKindA == GibbsMoveKind::Delete) energyDifferenceA -= deletionA.internalEnergy;
  if (moveKindB == GibbsMoveKind::Delete) energyDifferenceB -= deletionB.internalEnergy;
  return std::make_pair(energyDifferenceA, energyDifferenceB);
}
