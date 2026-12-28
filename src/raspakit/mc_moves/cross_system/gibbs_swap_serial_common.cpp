module;

module mc_moves_gibbs_swap_serial_common;

import std;

import double3;
import molecule;

import running_energy;
import atom;
import system;
import component;
import property_lambda_probability_histogram;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_polarization;
import interactions_external_field;
import mc_moves_move_types;

namespace MC_Moves::GibbsSwapSerialCommon
{

void exchangeTrialMolecules(System& a, System& b, std::size_t component, std::size_t indexA, std::size_t indexB)
{
  a.exchangeMolecule(b, component, indexA, indexB);
  // exchangeMolecule swaps electricField too. Undo just that swap so each trial subtracts its own old field.
  if (a.forceField.computePolarization || b.forceField.computePolarization)
    std::ranges::swap_ranges(a.spanElectricFieldOld(component, indexA), b.spanElectricFieldOld(component, indexB));
}

std::pair<double, double> interchangePolarization(
    System& a, System& b, Interactions::PolarizationTrial& polA, Interactions::PolarizationTrial& polB,
    std::span<const Atom> oldFractionalA, std::span<const Atom> integerA, std::span<const Atom> oldFractionalB,
    std::span<const Atom> oldIntegerB, std::span<const Atom> fractionalB)
{
  double deltaA{}, deltaB{};
  if (a.forceField.computePolarization)
  {
    // The integer replaces A's fractional molecule. B's placeholder is inserted before the swap.
    std::vector<Atom> added(integerA.begin(), integerA.end());
    for (Atom& atom : added) atom.moleculeId = oldFractionalA.front().moleculeId;
    for (Atom atom : oldFractionalB)
    {
      atom.moleculeId = static_cast<std::uint32_t>(a.numberOfMolecules());
      added.push_back(atom);
    }
    deltaA = polA.evaluate(a, added, oldFractionalA);
  }
  if (b.forceField.computePolarization)
  {
    std::vector<Atom> removed(oldFractionalB.begin(), oldFractionalB.end());
    removed.append_range(oldIntegerB);
    std::vector<Atom> added(fractionalB.begin(), fractionalB.end());
    for (Atom& atom : added) atom.moleculeId = oldIntegerB.front().moleculeId;
    deltaB = polB.evaluate(b, added, removed);
  }
  return {deltaA, deltaB};
}

FractionalSnapshot saveFractionalMolecules(const System& system, std::size_t selectedComponent)
{
  FractionalSnapshot snapshot;
  if (system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0)
  {
    return snapshot;
  }
  const std::size_t index = system.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
  std::span<const Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, index);
  snapshot.emplace_back(std::make_pair(selectedComponent, index),
                        std::vector<Atom>(fractionalMolecule.begin(), fractionalMolecule.end()));
  return snapshot;
}

void restoreFractionalMolecules(System& system, const FractionalSnapshot& snapshot)
{
  for (const auto& [indices, moleculeAtoms] : snapshot)
  {
    const auto& [componentId, index] = indices;
    std::span<Atom> fractionalMolecule = system.spanOfMolecule(componentId, index);
    std::copy(moleculeAtoms.begin(), moleculeAtoms.end(), fractionalMolecule.begin());
    system.cellListAtomsMoved(fractionalMolecule);
  }
}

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

std::optional<RunningEnergy> computeExternalFieldEnergyDifference(const System& system, std::span<const Atom> newAtoms,
                                                                  std::span<const Atom> oldAtoms) noexcept
{
  if (!system.hasExternalField) return RunningEnergy{};
  return Interactions::computeExternalFieldEnergyDifference(system.hasExternalField, system.forceField,
                                                            system.simulationBox, system.externalFieldInterpolationGrid,
                                                            newAtoms, oldAtoms);
}

namespace
{
// 'chainedOnTrialEik': this is not the first Ewald sub-step of the move in 'system'; the difference then starts
// from the structure factor the preceding sub-steps left in 'trialEik' (otherwise their update would be discarded).
std::optional<RunningEnergy> computeFractionalMoleculesEnergyDifference(
    System& system, std::vector<double>& tailEffectiveCounts,
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, double& runningNetCharge,
    std::span<const Atom> newAtomsCombined, std::span<const Atom> oldAtomsCombined, bool chainedOnTrialEik) noexcept
{
  std::optional<RunningEnergy> externalFieldDifference =
      computeExternalFieldEnergyDifference(system, newAtomsCombined, oldAtomsCombined);
  if (!externalFieldDifference.has_value())
  {
    return std::nullopt;
  }

  std::optional<RunningEnergy> frameworkDifference = Interactions::computeFrameworkMoleculeEnergyDifference(
      system.forceField, system.simulationBox, system.interpolationGrids, system.framework, system.frameworkCellList(),
      system.spanOfFrameworkAtoms(), newAtomsCombined, oldAtomsCombined);
  if (!frameworkDifference.has_value())
  {
    return std::nullopt;
  }

  // The molecules of the batch change together: their pairs with the other molecules against a background
  // without the batch (the difference kernel would meet a pair inside the batch from both sides, each against
  // the stored state of the other), and the pairs inside the batch exact, new against new and old against old.
  std::unordered_set<std::uint32_t> batchMoleculeIds;
  for (const Atom& atom : oldAtomsCombined) batchMoleculeIds.insert(atom.moleculeId);
  std::vector<Atom> background;
  background.reserve(system.spanOfMoleculeAtoms().size());
  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (!batchMoleculeIds.contains(atom.moleculeId)) background.push_back(atom);
  }
  std::optional<RunningEnergy> moleculeDifference = Interactions::computeInterMolecularEnergyDifference(
      system.forceField, system.simulationBox, background, newAtomsCombined, oldAtomsCombined);
  if (!moleculeDifference.has_value())
  {
    return std::nullopt;
  }
  // an overlap inside the new batch refuses the move like an overlap with the background
  std::optional<RunningEnergy> newBatchEnergy = Interactions::computeInterMolecularEnergyWithOverlapCheck(
      system.forceField, system.simulationBox, newAtomsCombined);
  if (!newBatchEnergy.has_value())
  {
    return std::nullopt;
  }
  moleculeDifference.value() +=
      newBatchEnergy.value() -
      Interactions::computeInterMolecularEnergy(system.forceField, system.simulationBox, oldAtomsCombined);

  // the dU/dlambda-tagged charge outside the batch (see 'System::ewaldMoveChargeDerivative')
  std::array<double, maximumNumberOfDUDlambdaGroups> chargeDerivativeOutsideBatch{};
  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (atom.groupId != 0 && !batchMoleculeIds.contains(atom.moleculeId))
    {
      chargeDerivativeOutsideBatch[atom.groupId - 1] += atom.charge;
    }
  }
  RunningEnergy ewaldDifference = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, chainedOnTrialEik ? system.trialEik : system.storedEik,
      system.trialEik, system.forceField, system.simulationBox, system.components, newAtomsCombined, oldAtomsCombined,
      runningNetCharge, chargeDerivativeOutsideBatch);
  if (system.hasBondDipoles())
    ewaldDifference += system.bondDipoleRealDifference(newAtomsCombined, oldAtomsCombined, background);
  // (no 'intraCoulombRescaleDifference' here: the slot changes its conformation, and the callers take the internal
  // energies of the two conformations, the Coulomb ones included, themselves)
  // under 'omitInterInteractions' the handed-over charge is the framework's and stays fixed
  if (!system.forceField.omitInterInteractions)
    runningNetCharge += Interactions::scaledNetChargeDifference(newAtomsCombined, oldAtomsCombined);

  RunningEnergy tailDifference =
      computeTailEnergyDifference(system, tailEffectiveCounts, tailGroupCounts, newAtomsCombined, oldAtomsCombined);

  return externalFieldDifference.value() + frameworkDifference.value() + moleculeDifference.value() + ewaldDifference +
         tailDifference;
}

void setTargetScaling(Atom& atom, const System& system, std::size_t componentId, bool systemBecomesActive,
                      double activeLambda)
{
  if (systemBecomesActive)
  {
    atom.setScalingToFractional(activeLambda, system.components[componentId].lambdaGC.dUdlambdaGroupId);
  }
  else
  {
    // inactive fractional molecules must not contribute dUdlambda
    atom.setScalingToInactiveFractional();
  }
}
}  // namespace

std::optional<RunningEnergy> computeFlagSwapFractionalEnergyDifference(
    System& system, std::vector<double>& tailEffectiveCounts,
    std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups>& tailGroupCounts, double& runningNetCharge,
    const FractionalSnapshot& beforeSnapshot, bool systemBecomesActive, double activeLambda) noexcept
{
  std::vector<Atom> oldAtomsCombined;
  // trial state: the fractional molecule takes the scaling of the target activity state
  std::vector<Atom> newAtomsCombined;
  for (const auto& [indices, moleculeAtoms] : beforeSnapshot)
  {
    const auto& [componentId, index] = indices;
    oldAtomsCombined.insert(oldAtomsCombined.end(), moleculeAtoms.begin(), moleculeAtoms.end());

    std::span<const Atom> fractionalMolecule = system.spanOfMolecule(componentId, index);
    std::vector<Atom> trialMolecule(fractionalMolecule.begin(), fractionalMolecule.end());
    for (Atom& atom : trialMolecule)
    {
      setTargetScaling(atom, system, componentId, systemBecomesActive, activeLambda);
    }

    // A switched-off fractional molecule (pocket radius zero) may be inside a blocked pocket; it can not be
    // switched on there.
    if (system.insideBlockedPockets(system.components[componentId], trialMolecule))
    {
      return std::nullopt;
    }
    newAtomsCombined.insert(newAtomsCombined.end(), trialMolecule.begin(), trialMolecule.end());
  }

  return computeFractionalMoleculesEnergyDifference(system, tailEffectiveCounts, tailGroupCounts, runningNetCharge,
                                                    newAtomsCombined, oldAtomsCombined, false);
}

void applyFlagSwapScaling(System& system, std::size_t selectedComponent, bool systemBecomesActive,
                          double activeLambda)
{
  if (system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0)
  {
    return;
  }

  const std::size_t indexFractionalMolecule =
      system.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
  std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);
  for (Atom& atom : fractionalMolecule)
  {
    setTargetScaling(atom, system, selectedComponent, systemBecomesActive, activeLambda);
  }
  // The cell list caches the position, scaling, and group id of every atom: refresh the edited molecule, or a
  // CBMC grow/retrace later in the move sees the fractional molecule at its old position and scaling.
  system.cellListAtomsMoved(fractionalMolecule);
}

void transferFractionalMoleculeOwnership(System& systemBecomingInactive, System& systemBecomingActive,
                                         std::size_t selectedComponent)
{
  systemBecomingInactive.containsTheFractionalMoleculeOfComponent[selectedComponent] = std::uint8_t{0};
  systemBecomingActive.containsTheFractionalMoleculeOfComponent[selectedComponent] = std::uint8_t{1};
}

void parkInactiveFractionalMolecule(System& system, std::size_t selectedComponent)
{
  if (system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent] == 0)
  {
    return;
  }

  const std::size_t indexFractionalMolecule =
      system.indexOfFractionalMoleculeForMove(Move::Types::GibbsSwapCFCMC, selectedComponent);
  std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);
  if (fractionalMolecule.empty())
  {
    return;
  }

  double3 centre(0.0, 0.0, 0.0);
  for (const Atom& atom : fractionalMolecule)
  {
    centre += atom.position;
  }
  centre /= static_cast<double>(fractionalMolecule.size());

  const double3 s = system.simulationBox.inverseCell * centre;
  const double3 images(std::floor(s.x), std::floor(s.y), std::floor(s.z));
  if (images.x == 0.0 && images.y == 0.0 && images.z == 0.0)
  {
    return;
  }
  const double3 shift = system.simulationBox.cell * images;

  for (Atom& atom : fractionalMolecule)
  {
    atom.position -= shift;
  }
  system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, indexFractionalMolecule)]
      .centerOfMassPosition -= shift;
  const Component& component = system.components[selectedComponent];
  if (!system.groupData.empty() && component.isSemiFlexible())
  {
    const std::size_t offset = system.groupDataOffsetOfMolecule(selectedComponent, indexFractionalMolecule);
    for (std::size_t g = 0; g != component.numberOfRigidFragments(); ++g)
    {
      system.groupData[offset + g].centerOfMassPosition -= shift;
    }
  }
  system.cellListAtomsMoved(fractionalMolecule);
}

}  // namespace MC_Moves::GibbsSwapSerialCommon
