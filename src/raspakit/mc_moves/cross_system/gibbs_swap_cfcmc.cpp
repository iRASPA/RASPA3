module;

module mc_moves_gibbs_swap_cfcmc;

import std;

import double3;
import randomnumbers;
import running_energy;
import system;
import molecule;
import atom;
import cbmc;
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import running_energy;
import forcefield;
import component;
import simulationbox;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_polarization;
import interactions_external_field;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import mc_moves_gibbs_swap_serial_common;
import intra_molecular_potentials;

// All systems have a fractional molecule, only one of these is 'active', the others are switched off with 'lambda=0'.
// Serial CFCMC: for each component at most one simulation box has 'containsTheFractionalMolecule(component)';
// systemA must be that box for the selected component. Every component has its own flag: a move transfers the
// activity of the fractional molecule of the selected component only (see mc_moves_gibbs_swap_serial_common).
// Integer insertions use random placement.
// Implementation advantage: the number of fractional molecules per system remains constant.

using namespace MC_Moves::GibbsSwapSerialCommon;

namespace
{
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

  // A transfer attempt that exits before its acceptance probability is known (overlap, empty box) is a
  // rejected transfer for both boxes. The lambda-change and reinsertion sub-moves leave N unchanged in both
  // boxes and record nothing (see the collection-matrix policy in mc_moves.cpp).
  ~DualTMMCTrial()
  {
    if (transferAttempted_ && !recorded_)
    {
      if (systemA_.tmmcTracksIntegerSwap(selectedComponent_))
        systemA_.tmmc.updateMatrix(double3(0.0, 1.0, 0.0), oldNA_);
      if (systemB_.tmmcTracksIntegerSwap(selectedComponent_))
        systemB_.tmmc.updateMatrix(double3(0.0, 1.0, 0.0), oldNB_);
    }
  }

  void beginTransfer() { transferAttempted_ = true; }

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
  bool transferAttempted_{false};
  bool recorded_{false};
};
}  // namespace

// systemA contains the fractional molecule
std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsSwapMove_CFCMC(
    RandomNumber& random, System& systemA, System& systemB, std::size_t selectedComponent,
    [[maybe_unused]] std::size_t& fractionalMoleculeSystem)
{
  // one system paired with itself is not a pair of boxes: both ends of the move would act on the same storage
  if (&systemA == &systemB) return std::nullopt;
  if ((systemA.forceField.computePolarization && !systemA.forceField.usesEwaldFourier()) ||
      (systemB.forceField.computePolarization && !systemB.forceField.usesEwaldFourier()))
    return std::nullopt;
  Interactions::PolarizationTrial polA, polB;
  Move::Types move = Move::Types::GibbsSwapCFCMC;
  Component& componentA = systemA.components[selectedComponent];
  Component& componentB = systemB.components[selectedComponent];
  // Not a step of a transition matrix, at any number of lambda bins (the input reader refuses the mix up front;
  // System::serialGibbsCFCMCFitsTMMC): the box that holds the fractional molecule is a coordinate of the walk the
  // matrix does not see.
  if (!systemA.serialGibbsCFCMCFitsTMMC(selectedComponent) || !systemB.serialGibbsCFCMCFitsTMMC(selectedComponent))
  {
    return std::nullopt;
  }
  DualTMMCTrial tmmcTrial(systemA, systemB, selectedComponent);

  PropertyLambdaProbabilityHistogram& lambdaA = componentA.lambdaGC;
  PropertyLambdaProbabilityHistogram& lambdaB = componentB.lambdaGC;
  // The fractional molecule keeps its bin when it changes box, and the bias of both boxes is read at that bin: the
  // two histograms are of one grid. The input reader makes them from one component definition; two systems put
  // together by hand with grids of another size or spacing are held here, before a bin is read past the end.
  if (lambdaA.numberOfSamplePoints != lambdaB.numberOfSamplePoints || lambdaA.delta != lambdaB.delta ||
      lambdaA.currentBin >= lambdaA.biasFactor.size() || lambdaA.currentBin >= lambdaB.biasFactor.size())
  {
    return std::nullopt;
  }
  // (Both boxes are weighted with the beta of systemA below. The Gibbs ensemble is at one temperature, and the
  // input reader refuses a pair of boxes at two: the beta of systemB is the same number.)
  std::size_t oldBin = lambdaA.currentBin;
  double deltaLambda = lambdaA.delta;
  double oldLambda = componentA.lambdaGC.lambdaValue();

  double maxChange = componentA.mc_moves_statistics.getMaxChange(move, 2);
  std::make_signed_t<std::size_t> selectedNewBin = lambdaA.selectNewBin(random, maxChange);

  double switchValue = random.uniform();

  if (!systemA.containsTheFractionalMolecule(selectedComponent) ||
      systemB.containsTheFractionalMolecule(selectedComponent))
  {
    return std::nullopt;
  }
  // both boxes must hold the slot of the shared fractional molecule (the input reader and the driver refuse a pair
  // of which one box does not enable the move for this component; a system built in code is held here)
  if (systemA.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0uz ||
      systemB.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0uz)
  {
    return std::nullopt;
  }

  if (switchValue < 0.25)
  {
    // Swap move:
    // Changing the fractional molecule into a whole molecule, keeping its position fixed
    // Changing a randomly selected molecule in the other simulation box into a fractional molecule (at same lambda)

    componentA.mc_moves_statistics.addTrial(move, 0);
    tmmcTrial.beginTransfer();

    if (systemB.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0) return std::nullopt;

    std::size_t indexFractionalMoleculeA =
        systemA.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
    std::size_t indexFractionalMoleculeB =
        systemB.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
    std::span<Atom> fractionalMoleculeA = systemA.spanOfMolecule(selectedComponent, indexFractionalMoleculeA);
    std::span<Atom> fractionalMoleculeB = systemB.spanOfMolecule(selectedComponent, indexFractionalMoleculeB);

    // make copy of old fractional molecules for reference and restoring
    const std::vector<Atom> oldFractionalMoleculeA(fractionalMoleculeA.begin(), fractionalMoleculeA.end());
    const std::vector<Atom> oldFractionalMoleculeB(fractionalMoleculeB.begin(), fractionalMoleculeB.end());
    const FractionalSnapshot snapshotA = saveFractionalMolecules(systemA, selectedComponent);
    const FractionalSnapshot snapshotB = saveFractionalMolecules(systemB, selectedComponent);

    // Snapshot effective tail-correction counts for both systems; threaded through the sequential sub-steps.
    std::vector<double> tailEffA = systemA.effectiveNumberOfPseudoAtomsVDW;
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupA =
        systemA.fractionalPseudoAtomCountsPerGroup;
    std::vector<double> tailEffB = systemB.effectiveNumberOfPseudoAtomsVDW;
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupB =
        systemB.fractionalPseudoAtomCountsPerGroup;
    // Coulomb-scaled net charge of each box, threaded across the chained Ewald sub-steps like the tail counts.
    double netChargeA = systemA.ewaldMoveNetCharge();
    double netChargeB = systemB.ewaldMoveNetCharge();

    // System A: the fractional slot takes the inactive placeholder of B and switches off
    //=============================================================================================================

    std::copy(oldFractionalMoleculeB.begin(), oldFractionalMoleculeB.end(), fractionalMoleculeA.begin());
    for (Atom& atom : fractionalMoleculeA)
    {
      atom.moleculeId =
          static_cast<std::uint32_t>(systemA.moleculeIndexOfComponent(selectedComponent, indexFractionalMoleculeA));
    }

    // Intra-molecular bookkeeping (zero for rigid molecules): the placeholder conformation enters A, the old
    // fractional conformation stays in A as the new integer molecule.
    RunningEnergy intraFractionalDifferenceA = componentA.intraMolecularPotentials.computeInternalEnergies(
        systemA.forceField, systemA.simulationBox, fractionalMoleculeA);

    // Flag-swap energy of the fractional slot of A (the placeholder, switched off), applied to memory so the
    // remainder of the move sees the post-flag-swap background.
    std::optional<RunningEnergy> flagSwapFractionalDifferenceA =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return computeFlagSwapFractionalEnergyDifference(systemA, tailEffA, tailGroupA, netChargeA, snapshotA,
                                                                 false, oldLambda);
              });
    if (!flagSwapFractionalDifferenceA.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    applyFlagSwapScaling(systemA, selectedComponent, false, oldLambda);

    // System A, step 2: the old fractional molecule becomes an integer molecule at its position
    std::vector<Atom> newMolecule(oldFractionalMoleculeA.begin(), oldFractionalMoleculeA.end());
    for (Atom& atom : newMolecule)
    {
      atom.setScalingToInteger();
      atom.moleculeId = static_cast<std::uint32_t>(systemA.numberOfMolecules());
    }

    if (systemA.insideBlockedPockets(componentA, newMolecule))
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    std::optional<RunningEnergy> externalFieldDifferenceA2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&] { return computeExternalFieldEnergyDifference(systemA, newMolecule, {}); });
    if (!externalFieldDifferenceA2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    std::optional<RunningEnergy> frameworkDifferenceA2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    systemA.forceField, systemA.simulationBox, systemA.interpolationGrids, systemA.framework,
                    systemA.frameworkCellList(), systemA.spanOfFrameworkAtoms(), newMolecule, {});
              });

    if (!frameworkDifferenceA2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    std::optional<RunningEnergy> moleculeDifferenceA2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(
                    systemA.forceField, systemA.simulationBox, systemA.cellList(), systemA.spanOfMoleculeAtoms(), newMolecule, {});
              });

    if (!moleculeDifferenceA2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    RunningEnergy EwaldFourierDifferenceA2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeEwald,
              [&]
              {
                return Interactions::energyDifferenceEwaldFourier(
                    systemA.eik_x, systemA.eik_y, systemA.eik_z, systemA.eik_xy, systemA.trialEik, systemA.trialEik,
                    systemA.forceField, systemA.simulationBox, systemA.components, newMolecule, {}, netChargeA,
                    systemA.ewaldMoveChargeDerivative({}));
              });
    if (systemA.hasBondDipoles())
      EwaldFourierDifferenceA2 += systemA.bondDipoleRealDifference(newMolecule, {});
    // the old fractional conformation stays in A as a whole molecule: its intramolecular Coulomb kernel changes
    // from lambda to one with the Fourier term (its other internal energies are unchanged)
    EwaldFourierDifferenceA2 += systemA.intraCoulombRescaleDifference(newMolecule, oldFractionalMoleculeA);
    if (!systemA.forceField.omitInterInteractions)
      netChargeA += Interactions::scaledNetChargeDifference(newMolecule, {});

    RunningEnergy tailEnergyDifferenceA2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeTail,
              [&] { return computeTailEnergyDifference(systemA, tailEffA, tailGroupA, newMolecule, {}); });

    RunningEnergy energyDifferenceA = intraFractionalDifferenceA + flagSwapFractionalDifferenceA.value() +
                                      externalFieldDifferenceA2.value() + frameworkDifferenceA2.value() +
                                      moleculeDifferenceA2.value() + EwaldFourierDifferenceA2 + tailEnergyDifferenceA2;

    // System B: Changing a randomly selected molecule in the other simulation box into a fractional molecule
    // (at the same lambda)
    //================================================================================================================

    std::size_t indexSelectedIntegerMoleculeB = systemB.randomIntegerMoleculeOfComponent(random, selectedComponent);

    // A cross-linked molecule can not become the fractional molecule (it leaves the box when lambda reaches zero,
    // and only integer molecules carry links).
    if (systemB.crossLinks.moleculeIsLinked(selectedComponent, indexSelectedIntegerMoleculeB))
    {
      restoreFractionalMolecules(systemA, snapshotA);
      return std::nullopt;
    }

    std::span<Atom> selectedIntegerMoleculeB = systemB.spanOfMolecule(selectedComponent, indexSelectedIntegerMoleculeB);

    // make copy of selected molecule for reference and restoring
    const std::vector<Atom> oldSelectedIntegerMoleculeB(selectedIntegerMoleculeB.begin(),
                                                        selectedIntegerMoleculeB.end());

    auto restoreB = [&]()
    {
      std::copy(oldFractionalMoleculeB.begin(), oldFractionalMoleculeB.end(), fractionalMoleculeB.begin());
      systemB.cellListAtomsMoved(fractionalMoleculeB);
      std::copy(oldSelectedIntegerMoleculeB.begin(), oldSelectedIntegerMoleculeB.end(),
                selectedIntegerMoleculeB.begin());
      systemB.cellListAtomsMoved(selectedIntegerMoleculeB);
    };

    // The cell list of B caches the scaling of every atom: the switched-off molecule and the fractional slot below
    // are refreshed in it, or the copy in the slot meets its own original at zero distance as a coupled molecule.
    for (Atom& atom : selectedIntegerMoleculeB)
    {
      atom.setScalingOff();
    }
    systemB.cellListAtomsMoved(selectedIntegerMoleculeB);

    std::optional<RunningEnergy> externalFieldDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return computeExternalFieldEnergyDifference(systemB, selectedIntegerMoleculeB,
                                                            oldSelectedIntegerMoleculeB);
              });
    if (!externalFieldDifferenceB.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    std::optional<RunningEnergy> frameworkDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    systemB.forceField, systemB.simulationBox, systemB.interpolationGrids, systemB.framework,
                    systemB.frameworkCellList(), systemB.spanOfFrameworkAtoms(), selectedIntegerMoleculeB,
                    oldSelectedIntegerMoleculeB);
              });
    if (!frameworkDifferenceB.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    std::optional<RunningEnergy> moleculeDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(
                    systemB.forceField, systemB.simulationBox, systemB.cellList(), systemB.spanOfMoleculeAtoms(), selectedIntegerMoleculeB,
                    oldSelectedIntegerMoleculeB);
              });
    if (!moleculeDifferenceB.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    RunningEnergy EwaldFourierDifferenceB = timed(
        systemA, componentA, move, Move::Timing::LambdaInterchangeEwald,
        [&]
        {
          return Interactions::energyDifferenceEwaldFourier(
              systemB.eik_x, systemB.eik_y, systemB.eik_z, systemB.eik_xy, systemB.storedEik, systemB.trialEik,
              systemB.forceField, systemB.simulationBox, systemB.components, selectedIntegerMoleculeB,
              oldSelectedIntegerMoleculeB, netChargeB, systemB.ewaldMoveChargeDerivative(selectedIntegerMoleculeB));
        });
    if (systemB.hasBondDipoles())
      EwaldFourierDifferenceB += systemB.bondDipoleRealDifference(selectedIntegerMoleculeB, oldSelectedIntegerMoleculeB);
    if (!systemB.forceField.omitInterInteractions)
      netChargeB += Interactions::scaledNetChargeDifference(selectedIntegerMoleculeB, oldSelectedIntegerMoleculeB);

    RunningEnergy tailEnergyDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeTail,
              [&]
              {
                return computeTailEnergyDifference(systemB, tailEffB, tailGroupB, selectedIntegerMoleculeB,
                                                   oldSelectedIntegerMoleculeB);
              });

    std::copy(oldSelectedIntegerMoleculeB.begin(), oldSelectedIntegerMoleculeB.end(), fractionalMoleculeB.begin());
    for (Atom& atom : fractionalMoleculeB)
    {
      atom.moleculeId =
          static_cast<std::uint32_t>(systemB.moleculeIndexOfComponent(selectedComponent, indexFractionalMoleculeB));
      atom.setScalingToFractional(oldLambda, componentB.lambdaGC.dUdlambdaGroupId);
    }
    systemB.cellListAtomsMoved(fractionalMoleculeB);

    // Intra-molecular bookkeeping (zero for rigid molecules): the placeholder conformation leaves B, the selected
    // conformation stays in B as the new fractional molecule.
    RunningEnergy intraFractionalDifferenceB = -componentB.intraMolecularPotentials.computeInternalEnergies(
        systemB.forceField, systemB.simulationBox, oldFractionalMoleculeB);

    std::optional<RunningEnergy> externalFieldDifferenceB2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&] { return computeExternalFieldEnergyDifference(systemB, fractionalMoleculeB, oldFractionalMoleculeB); });
    if (!externalFieldDifferenceB2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    std::optional<RunningEnergy> frameworkDifferenceB2 = timed(
        systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
        [&]
        {
          return Interactions::computeFrameworkMoleculeEnergyDifference(
              systemB.forceField, systemB.simulationBox, systemB.interpolationGrids, systemB.framework,
              systemB.frameworkCellList(), systemB.spanOfFrameworkAtoms(), fractionalMoleculeB, oldFractionalMoleculeB);
        });
    if (!frameworkDifferenceB2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    std::optional<RunningEnergy> moleculeDifferenceB2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeNonEwald,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(systemB.forceField, systemB.simulationBox, systemB.cellList(), systemB.spanOfMoleculeAtoms(),
                                                                           fractionalMoleculeB, oldFractionalMoleculeB);
              });
    if (!moleculeDifferenceB2.has_value())
    {
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }

    RunningEnergy EwaldFourierDifferenceB2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeEwald,
              [&]
              {
                return Interactions::energyDifferenceEwaldFourier(
                    systemB.eik_x, systemB.eik_y, systemB.eik_z, systemB.eik_xy, systemB.trialEik, systemB.trialEik,
                    systemB.forceField, systemB.simulationBox, systemB.components, fractionalMoleculeB,
                    oldFractionalMoleculeB, netChargeB, systemB.ewaldMoveChargeDerivative(fractionalMoleculeB));
              });
    if (systemB.hasBondDipoles())
      EwaldFourierDifferenceB2 += systemB.bondDipoleRealDifference(fractionalMoleculeB, oldFractionalMoleculeB);
    // the selected conformation stays in B, now the fractional molecule at lambda instead of a whole one: its
    // intramolecular Coulomb kernel changes with the Fourier term (from scaling one to lambda)
    EwaldFourierDifferenceB2 += systemB.intraCoulombRescaleDifference(fractionalMoleculeB, oldSelectedIntegerMoleculeB);
    if (!systemB.forceField.omitInterInteractions)
      netChargeB += Interactions::scaledNetChargeDifference(fractionalMoleculeB, oldFractionalMoleculeB);

    RunningEnergy tailEnergyDifferenceB2 =
        timed(systemA, componentA, move, Move::Timing::LambdaInterchangeTail,
              [&]
              {
                return computeTailEnergyDifference(systemB, tailEffB, tailGroupB, fractionalMoleculeB,
                                                   oldFractionalMoleculeB);
              });

    RunningEnergy energyDifferenceB = externalFieldDifferenceB.value() + frameworkDifferenceB.value() +
                                      moleculeDifferenceB.value() + EwaldFourierDifferenceB + tailEnergyDifferenceB +
                                      externalFieldDifferenceB2.value() + frameworkDifferenceB2.value() +
                                      moleculeDifferenceB2.value() + EwaldFourierDifferenceB2 + tailEnergyDifferenceB2 +
                                      intraFractionalDifferenceB;

    double biasTerm = lambdaB.biasFactor[oldBin] - lambdaA.biasFactor[oldBin];

    double preFactor = static_cast<double>(systemB.numberOfIntegerMoleculesPerComponent[selectedComponent]) /
                       (1.0 + static_cast<double>(systemA.numberOfIntegerMoleculesPerComponent[selectedComponent]));

    const auto [polarizationChangeA, polarizationChangeB] = interchangePolarization(
        systemA, systemB, polA, polB, oldFractionalMoleculeA, newMolecule, oldFractionalMoleculeB,
        oldSelectedIntegerMoleculeB, fractionalMoleculeB);
    energyDifferenceA.polarization += polarizationChangeA;
    energyDifferenceB.polarization += polarizationChangeB;

    componentA.mc_moves_statistics.addConstructed(move, 0);

    // The intra-molecular terms are bookkeeping only (conformations are neither created nor destroyed here).
    // The logarithm of the physical acceptance is kept: the lambda bias compensates it, and each of the two can be
    // far beyond the range of an exponential while their sum is of order one. An exponential clamped first lost
    // the part beyond the clamp (a transfer never accepted in one direction, too rarely in the other).
    const double logPhysicalAcceptance =
        std::log(preFactor) -
        systemA.beta * (energyDifferenceA.potentialEnergy() + energyDifferenceB.potentialEnergy() -
                        intraFractionalDifferenceA.potentialEnergy() - intraFractionalDifferenceB.potentialEnergy());
    const MC_Moves::BiasedAcceptance acceptance = MC_Moves::biasedAcceptance(logPhysicalAcceptance, biasTerm);
    const double physicalAcceptance = acceptance.physical;
    if (!tmmcTrial.transferIsInBounds())
    {
      tmmcTrial.recordTransfer(physicalAcceptance);
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();
      return std::nullopt;
    }
    const double tmmcBias = tmmcTrial.biasFactor();
    tmmcTrial.recordTransfer(physicalAcceptance);

    // apply acceptance/rejection rule
    // (the bias is added to the exponent: the product with an exponential of its own can overflow)
    if (MC_Moves::acceptedWithBias(random.uniform(), tmmcBias, acceptance.sampling))
    {
      componentA.mc_moves_statistics.addAccepted(move, 0);
      polA.accept(systemA);
      polB.accept(systemB);

      // restore
      restoreFractionalMolecules(systemA, snapshotA);
      restoreB();

      transferFractionalMoleculeOwnership(systemA, systemB, selectedComponent);
      std::swap(componentA.lambdaGC.currentBin, componentB.lambdaGC.currentBin);

      // A: the fractional molecule becomes an integer molecule in place (its atoms keep their tags, dynamics and
      // field); the placeholder of B enters as a new molecule and is swapped into the fractional slot
      for (Atom& atom : fractionalMoleculeA)
      {
        atom.setScalingToInteger();
      }
      Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);
      systemA.insertMolecule(
          selectedComponent,
          systemB.moleculeData[systemB.moleculeIndexOfComponent(selectedComponent, indexFractionalMoleculeB)],
          oldFractionalMoleculeB);
      polA.insert(systemA, selectedComponent, systemA.numberOfMoleculesPerComponent[selectedComponent] - 1);
      systemA.swapMolecules(selectedComponent, indexFractionalMoleculeA,
                            systemA.numberOfMoleculesPerComponent[selectedComponent] - 1);

      // B: the selected integer molecule becomes the fractional molecule in place and is swapped into the
      // fractional slot; the placeholder leaves from the slot of the selected molecule (the scalings of both
      // fractional slots are set below)
      Interactions::acceptEwaldMove(systemB.forceField, systemB.storedEik, systemB.trialEik);
      systemB.swapMolecules(selectedComponent, indexSelectedIntegerMoleculeB, indexFractionalMoleculeB);
      systemB.deleteMolecule(selectedComponent, indexSelectedIntegerMoleculeB, selectedIntegerMoleculeB);

      // the fractional slots of the component take the scaling of their box's new activity state
      const double activeLambda = componentB.lambdaGC.lambdaValue();
      applyFlagSwapScaling(systemA, selectedComponent, false, activeLambda);
      applyFlagSwapScaling(systemB, selectedComponent, true, activeLambda);
      // the placeholder now in A came with the coordinates of the other box: its image inside the box of A
      parkInactiveFractionalMolecule(systemA, selectedComponent);

      systemA.computeTailCorrectionCounts();
      systemB.computeTailCorrectionCounts();

      return std::make_pair(energyDifferenceA, energyDifferenceB);
    }

    restoreFractionalMolecules(systemA, snapshotA);
    restoreB();

    return std::nullopt;
  }
  else if (switchValue < 0.5)
  {
    // Move fractional molecule to the other box (from A to a random position in B)

    componentA.mc_moves_statistics.addTrial(move, 1);

    std::size_t indexFractionalMoleculeA =
        systemA.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
    std::size_t indexFractionalMoleculeB =
        systemB.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
    std::span<Atom> fractionalMoleculeA = systemA.spanOfMolecule(selectedComponent, indexFractionalMoleculeA);
    std::span<Atom> fractionalMoleculeB = systemB.spanOfMolecule(selectedComponent, indexFractionalMoleculeB);

    // make copy of old fractional molecule for reference and restoring
    const std::vector<Atom> oldFractionalMoleculeA(fractionalMoleculeA.begin(), fractionalMoleculeA.end());
    const std::vector<Atom> oldFractionalMoleculeB(fractionalMoleculeB.begin(), fractionalMoleculeB.end());
    const FractionalSnapshot snapshotA = saveFractionalMolecules(systemA, selectedComponent);
    const FractionalSnapshot snapshotB = saveFractionalMolecules(systemB, selectedComponent);

    // Snapshot effective tail-correction counts for both systems; threaded through the sequential sub-steps.
    std::vector<double> tailEffA = systemA.effectiveNumberOfPseudoAtomsVDW;
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupA =
        systemA.fractionalPseudoAtomCountsPerGroup;
    std::vector<double> tailEffB = systemB.effectiveNumberOfPseudoAtomsVDW;
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupB =
        systemB.fractionalPseudoAtomCountsPerGroup;
    // Coulomb-scaled net charge of each box, threaded across the chained Ewald sub-steps like the tail counts.
    double netChargeA = systemA.ewaldMoveNetCharge();
    double netChargeB = systemB.ewaldMoveNetCharge();

    // swap the active and the inactive fractional molecule
    exchangeTrialMolecules(systemA, systemB, selectedComponent, indexFractionalMoleculeA, indexFractionalMoleculeB);

    // System A becomes inactive: its fractional must not contribute dUdlambda (groupId 0).
    for (Atom& atom : fractionalMoleculeA)
    {
      atom.isFractional = true;
      atom.groupId = std::uint8_t{0};
    }
    for (Atom& atom : fractionalMoleculeB)
    {
      atom.isFractional = true;
      atom.groupId = componentB.lambdaGC.dUdlambdaGroupId;
    }
    systemA.cellListAtomsMoved(fractionalMoleculeA);
    systemB.cellListAtomsMoved(fractionalMoleculeB);

    // Rejection: the molecules back to their systems, then the pre-move state of the fractional slots.
    auto undoExchange = [&]()
    {
      exchangeTrialMolecules(systemA, systemB, selectedComponent, indexFractionalMoleculeA, indexFractionalMoleculeB);
      restoreFractionalMolecules(systemA, snapshotA);
      std::copy(oldFractionalMoleculeB.begin(), oldFractionalMoleculeB.end(), fractionalMoleculeB.begin());
      systemB.cellListAtomsMoved(fractionalMoleculeB);
    };

    // Intra-molecular bookkeeping (zero for rigid molecules): the placeholder conformation of B replaces the old
    // fractional conformation in A.
    RunningEnergy intraEnergyDifferenceA =
        componentA.intraMolecularPotentials.computeInternalEnergies(systemA.forceField, systemA.simulationBox,
                                                                    fractionalMoleculeA) -
        componentA.intraMolecularPotentials.computeInternalEnergies(systemA.forceField, systemA.simulationBox,
                                                                    oldFractionalMoleculeA);

    // Flag-swap energy of the fractional slot of A (the placeholder, switched off), applied to memory so the
    // remainder of the move sees the post-flag-swap background.
    std::optional<RunningEnergy> flagSwapFractionalDifferenceA =
        timed(systemA, componentA, move, Move::Timing::LambdaShuffleNonEwald,
              [&]
              {
                return computeFlagSwapFractionalEnergyDifference(systemA, tailEffA, tailGroupA, netChargeA, snapshotA,
                                                                 false, oldLambda);
              });
    if (!flagSwapFractionalDifferenceA.has_value())
    {
      undoExchange();
      return std::nullopt;
    }

    RunningEnergy energyDifferenceA = intraEnergyDifferenceA + flagSwapFractionalDifferenceA.value();

    applyFlagSwapScaling(systemA, selectedComponent, false, oldLambda);

    // System B: the fractional molecule arrives at a random position (with an ideal-gas conformation)
    std::pair<Molecule, std::vector<Atom>> trialMolecule =
        systemB.equilibratedIdealGasMoleculeRandomInBox(random, selectedComponent);

    std::transform(fractionalMoleculeB.begin(), fractionalMoleculeB.end(), trialMolecule.second.begin(),
                   fractionalMoleculeB.begin(),
                   [](const Atom& a, const Atom& b)
                   {
                     return Atom(b.position, a.charge, a.scalingVDW, a.scalingCoulomb, a.moleculeId, a.type,
                                 a.componentId, a.groupId, a.isFractional);
                   });

    // Random (non-CBMC) placement: reject a position inside a blocked pocket of B before any energy is evaluated
    if (systemB.insideBlockedPockets(componentB, fractionalMoleculeB))
    {
      undoExchange();
      return std::nullopt;
    }

    // Intra-molecular bookkeeping (zero for rigid molecules): the ideal-gas conformation replaces the placeholder
    // conformation in B. It is drawn from the ideal-gas Boltzmann distribution, so it does not enter the acceptance.
    RunningEnergy intraEnergyDifferenceB =
        componentB.intraMolecularPotentials.computeInternalEnergies(systemB.forceField, systemB.simulationBox,
                                                                    fractionalMoleculeB) -
        componentB.intraMolecularPotentials.computeInternalEnergies(systemB.forceField, systemB.simulationBox,
                                                                    oldFractionalMoleculeB);

    std::optional<RunningEnergy> externalFieldDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaShuffleNonEwald,
              [&] { return computeExternalFieldEnergyDifference(systemB, fractionalMoleculeB, oldFractionalMoleculeB); });
    if (!externalFieldDifferenceB.has_value())
    {
      undoExchange();
      return std::nullopt;
    }

    std::optional<RunningEnergy> frameworkDifferenceB = timed(
        systemA, componentA, move, Move::Timing::LambdaShuffleNonEwald,
        [&]
        {
          return Interactions::computeFrameworkMoleculeEnergyDifference(
              systemB.forceField, systemB.simulationBox, systemB.interpolationGrids, systemB.framework,
              systemB.frameworkCellList(), systemB.spanOfFrameworkAtoms(), fractionalMoleculeB, oldFractionalMoleculeB);
        });

    if (!frameworkDifferenceB.has_value())
    {
      undoExchange();
      return std::nullopt;
    }

    std::optional<RunningEnergy> moleculeDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaShuffleNonEwald,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(systemB.forceField, systemB.simulationBox, systemB.cellList(), systemB.spanOfMoleculeAtoms(),
                                                                           fractionalMoleculeB, oldFractionalMoleculeB);
              });

    if (!moleculeDifferenceB.has_value())
    {
      undoExchange();
      return std::nullopt;
    }

    RunningEnergy EwaldEnergyDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaShuffleEwald,
              [&]
              {
                return Interactions::energyDifferenceEwaldFourier(
                    systemB.eik_x, systemB.eik_y, systemB.eik_z, systemB.eik_xy, systemB.storedEik, systemB.trialEik,
                    systemB.forceField, systemB.simulationBox, systemB.components, fractionalMoleculeB,
                    oldFractionalMoleculeB, netChargeB, systemB.ewaldMoveChargeDerivative(fractionalMoleculeB));
              });
    if (systemB.hasBondDipoles())
      EwaldEnergyDifferenceB += systemB.bondDipoleRealDifference(fractionalMoleculeB, oldFractionalMoleculeB);
    // (the intramolecular Coulomb energy of both conformations is in 'intraEnergyDifferenceB')
    if (!systemB.forceField.omitInterInteractions)
      netChargeB += Interactions::scaledNetChargeDifference(fractionalMoleculeB, oldFractionalMoleculeB);

    RunningEnergy tailEnergyDifferenceB =
        timed(systemA, componentA, move, Move::Timing::LambdaShuffleTail,
              [&]
              {
                return computeTailEnergyDifference(systemB, tailEffB, tailGroupB, fractionalMoleculeB,
                                                   oldFractionalMoleculeB);
              });

    RunningEnergy energyDifferenceB = externalFieldDifferenceB.value() + frameworkDifferenceB.value() +
                                      moleculeDifferenceB.value() + EwaldEnergyDifferenceB + tailEnergyDifferenceB +
                                      intraEnergyDifferenceB;

    const auto polarizationChangeA = polA.evaluate(systemA, fractionalMoleculeA, oldFractionalMoleculeA);
    const auto polarizationChangeB = polB.evaluate(systemB, fractionalMoleculeB, oldFractionalMoleculeB);
    energyDifferenceA.polarization += polarizationChangeA;
    energyDifferenceB.polarization += polarizationChangeB;

    componentA.mc_moves_statistics.addConstructed(move, 1);

    double biasTerm = lambdaB.biasFactor[oldBin] - lambdaA.biasFactor[oldBin];

    double preFactor = systemB.simulationBox.volume / systemA.simulationBox.volume;

    // The ideal-gas conformation arriving in B was drawn at full coupling and ends at the fractional scaling of the
    // molecule (lambda is unchanged); the conformation leaving A has that scaling, and the reverse move draws it at
    // full coupling. The change of the intramolecular Coulomb kernel with the scaling is not part of the generation
    // probabilities (see 'System::intraCoulombScalingEnergy').
    // (The atoms as they are in the slot of B, with the trial positions: those of the trial molecule itself carry
    // the component id the reference atoms of the component were made with and no molecule id, which the kernel
    // of the excluded pairs reads; they were right only where that id was the index of the component in B.)
    std::vector<Atom> arrivingB(fractionalMoleculeB.begin(), fractionalMoleculeB.end());
    for (std::size_t k = 0; k < arrivingB.size(); ++k)
      arrivingB[k].scalingCoulomb = oldFractionalMoleculeA[k].scalingCoulomb;
    const double intraCoulombScaling =
        systemB.intraCoulombScalingEnergy(arrivingB) - systemA.intraCoulombScalingEnergy(oldFractionalMoleculeA);

    // apply acceptance/rejection rule (the intra-molecular terms are bookkeeping only, see above)
    // (the volume factor in the exponent with the rest: outside it, it met an exponential already clamped)
    if (random.uniform() <
        MC_Moves::boundedExp(std::log(preFactor) -
                             systemA.beta * (energyDifferenceA.potentialEnergy() + energyDifferenceB.potentialEnergy() -
                                             intraEnergyDifferenceA.potentialEnergy() -
                                             intraEnergyDifferenceB.potentialEnergy() + intraCoulombScaling) +
                             biasTerm))
    {
      componentA.mc_moves_statistics.addAccepted(move, 1);
      polA.accept(systemA);
      polB.accept(systemB);

      Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);
      Interactions::acceptEwaldMove(systemB.forceField, systemB.storedEik, systemB.trialEik);

      // the trial record carries the new center of mass and orientation; the slot keeps its atom index
      Molecule& fractionalRecordB =
          systemB.moleculeData[systemB.moleculeIndexOfComponent(selectedComponent, indexFractionalMoleculeB)];
      trialMolecule.first.atomIndex = fractionalRecordB.atomIndex;
      fractionalRecordB = trialMolecule.first;

      transferFractionalMoleculeOwnership(systemA, systemB, selectedComponent);
      std::swap(componentA.lambdaGC.currentBin, componentB.lambdaGC.currentBin);

      // the fractional slots of the component take the scaling of their box's new activity state
      const double activeLambda = componentB.lambdaGC.lambdaValue();
      applyFlagSwapScaling(systemA, selectedComponent, false, activeLambda);
      applyFlagSwapScaling(systemB, selectedComponent, true, activeLambda);
      // the placeholder now in A came with the coordinates of the other box: its image inside the box of A
      parkInactiveFractionalMolecule(systemA, selectedComponent);

      systemA.computeTailCorrectionCounts();
      systemB.computeTailCorrectionCounts();

      return std::make_pair(energyDifferenceA, energyDifferenceB);
    }

    // reject, set fractional molecules back to old state
    undoExchange();

    return std::nullopt;
  }
  else  // lambda move
  {
    componentA.mc_moves_statistics.addTrial(move, 2);

    if (selectedNewBin < 0) return std::nullopt;
    if (selectedNewBin >= std::make_signed_t<std::size_t>(lambdaA.numberOfSamplePoints)) return std::nullopt;

    std::size_t newBin = static_cast<std::size_t>(selectedNewBin);
    double newLambda = deltaLambda * static_cast<double>(newBin);

    std::size_t indexFractionalMoleculeA =
        systemA.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
    std::span<Atom> fractionalMoleculeA = systemA.spanOfMolecule(selectedComponent, indexFractionalMoleculeA);

    std::vector<Atom> trialPositions(fractionalMoleculeA.begin(), fractionalMoleculeA.end());
    std::transform(fractionalMoleculeA.begin(), fractionalMoleculeA.end(), trialPositions.begin(),
                   [&](Atom a)
                   {
                     a.setScaling(newLambda);
                     return a;
                   });

    if (systemA.insideBlockedPockets(componentA, trialPositions)) return std::nullopt;

    // Snapshot effective tail-correction counts; threaded through the sub-step.
    std::vector<double> tailEffA = systemA.effectiveNumberOfPseudoAtomsVDW;
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> tailGroupA =
        systemA.fractionalPseudoAtomCountsPerGroup;

    std::optional<RunningEnergy> externalFieldEnergyDifference =
        timed(systemA, componentA, move, Move::Timing::LambdaChangeNonEwald,
              [&] { return computeExternalFieldEnergyDifference(systemA, trialPositions, fractionalMoleculeA); });
    if (!externalFieldEnergyDifference.has_value()) return std::nullopt;

    std::optional<RunningEnergy> frameworkEnergyDifference =
        timed(systemA, componentA, move, Move::Timing::LambdaChangeNonEwald,
              [&]
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    systemA.forceField, systemA.simulationBox, systemA.interpolationGrids, systemA.framework,
                    systemA.frameworkCellList(), systemA.spanOfFrameworkAtoms(), trialPositions, fractionalMoleculeA);
              });

    if (!frameworkEnergyDifference.has_value()) return std::nullopt;

    std::optional<RunningEnergy> interEnergyDifference =
        timed(systemA, componentA, move, Move::Timing::LambdaChangeNonEwald,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(systemA.forceField, systemA.simulationBox, systemA.cellList(), systemA.spanOfMoleculeAtoms(),
                                                                           trialPositions, fractionalMoleculeA);
              });

    if (!interEnergyDifference.has_value()) return std::nullopt;

    RunningEnergy EwaldFourierDifference =
        timed(systemA, componentA, move, Move::Timing::LambdaChangeEwald,
              [&]
              {
                return Interactions::energyDifferenceEwaldFourier(
                    systemA.eik_x, systemA.eik_y, systemA.eik_z, systemA.eik_xy, systemA.storedEik, systemA.trialEik,
                    systemA.forceField, systemA.simulationBox, systemA.components, trialPositions, fractionalMoleculeA,
                    systemA.ewaldMoveNetCharge(), systemA.ewaldMoveChargeDerivative(fractionalMoleculeA));
              });
    if (systemA.hasBondDipoles())
      EwaldFourierDifference += systemA.bondDipoleRealDifference(trialPositions, fractionalMoleculeA);
    EwaldFourierDifference += systemA.intraCoulombRescaleDifference(trialPositions, fractionalMoleculeA);
    EwaldFourierDifference.polarization += polA.evaluate(systemA, trialPositions, fractionalMoleculeA);

    RunningEnergy tailEnergyDifference = timed(
        systemA, componentA, move, Move::Timing::LambdaChangeTail, [&]
        { return computeTailEnergyDifference(systemA, tailEffA, tailGroupA, trialPositions, fractionalMoleculeA); });

    RunningEnergy energyDifference = externalFieldEnergyDifference.value() + frameworkEnergyDifference.value() +
                                     interEnergyDifference.value() + EwaldFourierDifference + tailEnergyDifference;

    componentA.mc_moves_statistics.addConstructed(move, 2);

    double biasTerm = lambdaA.biasFactor[newBin] - lambdaA.biasFactor[oldBin];

    // apply acceptance/rejection rule
    if (random.uniform() < MC_Moves::boundedExp(-systemA.beta * energyDifference.potentialEnergy() + biasTerm))
    {
      Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);

      componentA.mc_moves_statistics.addAccepted(move, 2);
      polA.accept(systemA);

      std::copy(trialPositions.begin(), trialPositions.end(), fractionalMoleculeA.begin());
      systemA.cellListAtomsMoved(fractionalMoleculeA);
      systemA.computeTailCorrectionCounts();

      componentA.lambdaGC.setCurrentBin(newBin);

      return std::make_pair(energyDifference, RunningEnergy());
    };

    return std::nullopt;
  }

  return std::nullopt;
}
