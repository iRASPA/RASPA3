module;

module mc_moves_gibbs_swap_cbmc;

import std;

import double3;
import randomnumbers;
import running_energy;
import system;
import atom;
import cbmc;
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import forcefield;
import component;
import simulationbox;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;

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

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsSwapMove_CBMC(RandomNumber& random,
                                                                                    System& systemA, System& systemB,
                                                                                    std::size_t selectedComponent)
{
  // the transfers move molecules between the boxes without the induced-dipole terms (the input reader refuses the
  // mix up front; a system built in code is held here)
  if (systemA.forceField.computePolarization || systemB.forceField.computePolarization) return std::nullopt;
  // with one system the pair is that system twice: the insertion into A reallocates the molecule storage that the
  // deletion out of B then reads through stale references
  if (&systemA == &systemB) return std::nullopt;
  Move::Types move = Move::Types::GibbsSwapCBMC;
  Component& componentA = systemA.components[selectedComponent];
  Component& componentB = systemB.components[selectedComponent];
  DualTMMCTrial tmmcTrial(systemA, systemB, selectedComponent);

  // Update move counts statistics for both systems. An attempt out of an empty box B is an attempt too: it is
  // counted here, as the transition matrix records it (a rejected transfer) and as the grand-canonical deletion
  // counts an attempt on an empty component.
  componentA.mc_moves_statistics.addTrial(move);
  componentB.mc_moves_statistics.addTrial(move);

  // Return if there are no molecules of the selected component in system B
  if (systemB.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0) return std::nullopt;

  // Index for the new molecule in system A
  std::size_t newMoleculeIndex = systemA.numberOfMolecules();

  const CBMC::GrowContext growContext = systemA.makeGrowContext();

  // Attempt to grow a new molecule in system A using CBMC insertion
  std::optional<CBMC::GrowResult> growData =
      timed(systemA, componentA, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(random, growContext, componentA,
                                           {.componentId = selectedComponent, .moleculeId = newMoleculeIndex});
            });

  if (!growData) return std::nullopt;  // Insertion failed, return

  // Get new molecule atoms
  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  // Update statistics for successfully constructed molecules in system A
  componentA.mc_moves_statistics.addConstructed(move);

  // Compute Ewald Fourier energy difference for system A
  RunningEnergy energyFourierDifferenceA =
      timed(systemA, componentA, move, Move::Timing::Ewald,
            [&]
            {
              return Interactions::energyDifferenceEwaldFourier(
                  systemA.eik_x, systemA.eik_y, systemA.eik_z, systemA.eik_xy, systemA.storedEik, systemA.trialEik,
                  systemA.forceField, systemA.simulationBox, systemA.components, newMolecule, {},
                  systemA.ewaldMoveNetCharge(), systemA.ewaldMoveChargeDerivative({}));
            });

  // Compute tail energy difference for system A
  [[maybe_unused]] RunningEnergy tailEnergyDifferenceA =
      timed(systemA, componentA, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifference(
                         systemA.forceField, systemA.simulationBox, systemA.spanOfMoleculeAtoms(), newMolecule, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         systemA.forceField, systemA.simulationBox, systemA.spanOfFrameworkAtoms(), newMolecule, {});
            });

  // Ewald and tail energy differences of system A in log space (the Boltzmann factor of the Fourier/self
  // terms of charged molecules overflows or underflows on its own)
  double logCorrectionFactorEwaldA =
      -systemA.beta * (energyFourierDifferenceA.potentialEnergy() + tailEnergyDifferenceA.potentialEnergy());

  // Select a random molecule of the selected component from system B
  std::size_t selectedMolecule = systemB.randomIntegerMoleculeOfComponent(random, selectedComponent);

  // A cross-linked molecule can not leave the system while it is bonded to another molecule.
  if (systemB.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule)) return std::nullopt;

  std::span<Atom> molecule = systemB.spanOfMolecule(selectedComponent, selectedMolecule);

  const CBMC::GrowContext retraceContext = systemB.makeGrowContext();

  // Retrace the selected molecule in system B for deletion using CBMC
  CBMC::RetraceResult retraceData =
      timed(systemA, componentA, move, Move::Timing::NonEwald,
            [&] { return CBMC::retraceMolecule(random, retraceContext, componentB, molecule); });

  // Compute Ewald Fourier energy difference for system B
  RunningEnergy energyFourierDifferenceB =
      timed(systemA, componentA, move, Move::Timing::Ewald,
            [&]
            {
              return Interactions::energyDifferenceEwaldFourier(
                  systemB.eik_x, systemB.eik_y, systemB.eik_z, systemB.eik_xy, systemB.storedEik, systemB.trialEik,
                  systemB.forceField, systemB.simulationBox, systemB.components, {}, molecule,
                  systemB.ewaldMoveNetCharge(), systemB.ewaldMoveChargeDerivative(molecule));
            });

  // Compute tail energy difference for system B
  [[maybe_unused]] RunningEnergy tailEnergyDifferenceB =
      timed(systemA, componentA, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifference(
                         systemB.forceField, systemB.simulationBox, systemB.spanOfMoleculeAtoms(), {}, molecule) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         systemB.forceField, systemB.simulationBox, systemB.spanOfFrameworkAtoms(), {}, molecule);
            });

  // Update statistics for retraced molecules in system B
  componentB.mc_moves_statistics.addConstructed(move);

  // Ewald and tail energy differences of system B in log space
  double logCorrectionFactorEwaldB =
      systemB.beta * (energyFourierDifferenceB.potentialEnergy() + tailEnergyDifferenceB.potentialEnergy());

  // Rosenbluth weights through their exact logarithms: the raw weights of long chains underflow to
  // zero, which would turn this cross-box ratio into 0/0 (NaN) or x/0 (inf).
  // The energy a finite-cutoff charge method gives the isolated molecule (its self term and excluded pairs) is in
  // the Fourier differences of both boxes and belongs to the ideal-gas reference: it cancels between boxes of one
  // Coulomb cut-off, and with different cut-offs (an automatic cut-off follows each box) it was left in as a shift
  // of the chemical potential between the boxes ('System::logIsolatedChargeWeightOfRigidComponent').
  const double logIsolatedChargeWeight = systemB.logIsolatedChargeWeightOfRigidComponent(selectedComponent) -
                                         systemA.logIsolatedChargeWeightOfRigidComponent(selectedComponent);
  const double physicalAcceptance = MC_Moves::boundedExp(
      logCorrectionFactorEwaldA - logCorrectionFactorEwaldB + growData->logRosenbluthWeight -
      retraceData.logRosenbluthWeight + logIsolatedChargeWeight +
      std::log((static_cast<double>(systemB.numberOfIntegerMoleculesPerComponent[selectedComponent]) *
                systemA.simulationBox.volume) /
               ((1.0 + static_cast<double>(systemA.numberOfIntegerMoleculesPerComponent[selectedComponent])) *
                systemB.simulationBox.volume)));

  // Bounds must be checked before evaluating a TMMC bias, whose lookup assumes
  // both macrostates are representable.
  if (!tmmcTrial.transferIsInBounds())
  {
    tmmcTrial.recordTransfer(physicalAcceptance);
    return std::nullopt;
  }

  const double tmmcBias = tmmcTrial.biasFactor();
  tmmcTrial.recordTransfer(physicalAcceptance);

  // Apply Metropolis acceptance criterion.  The collection matrix above sees
  // only the unbiased physical probability.
  if (MC_Moves::acceptedWithBias(random.uniform(), tmmcBias, physicalAcceptance))
  {
    // Update accepted move statistics for system A
    componentA.mc_moves_statistics.addAccepted(move);

    // Accept Ewald updates and insert the new molecule into system A
    Interactions::acceptEwaldMove(systemA.forceField, systemA.storedEik, systemA.trialEik);
    systemA.insertMolecule(selectedComponent, growData->molecule, growData->atoms);

    // Update accepted move statistics for system B
    componentB.mc_moves_statistics.addAccepted(move);

    // Accept Ewald updates and delete the selected molecule from system B
    Interactions::acceptEwaldMove(systemB.forceField, systemB.storedEik, systemB.trialEik);
    systemB.deleteMolecule(selectedComponent, selectedMolecule, molecule);

    // Return the energy differences for both systems
    return std::make_pair(growData->energies + energyFourierDifferenceA + tailEnergyDifferenceA,
                          -(retraceData.energies - energyFourierDifferenceB - tailEnergyDifferenceB));
  };

  return std::nullopt;
}
