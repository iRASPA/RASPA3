module;

module mc_moves_reaction_common;

import std;

import finite_value;

import mc_moves_acceptance;

import ewald_structure_factor;

import component;
import atom;
import molecule;
import double3;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import forcefield;
import units;
import potential_coulomb_real_space;
import running_energy;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_polarization;
import property_lambda_probability_histogram;
import interactions_external_field;
import reaction;
import mc_moves_move_types;

namespace MC_Moves::ReactionCommon
{

[[nodiscard]] std::vector<std::vector<Atom>> splitAtomsByMoleculeId(std::span<const Atom> atoms)
{
  std::unordered_map<std::uint32_t, std::vector<Atom>> groups;
  groups.reserve(atoms.size());
  for (const Atom& atom : atoms)
  {
    groups[atom.moleculeId].push_back(atom);
  }

  std::vector<std::vector<Atom>> molecules;
  molecules.reserve(groups.size());
  for (auto& [moleculeId, moleculeAtoms] : groups)
  {
    (void)moleculeId;
    molecules.push_back(std::move(moleculeAtoms));
  }
  return molecules;
}

// Atoms of molecules (possibly of several components) rescaled in place: true when any of them lies inside a
// blocked pocket of its component at the new scaling. The pockets do not act on a decoupled molecule, so one that
// lies inside a pocket at lambda = 0 cannot couple there.
[[nodiscard]] static bool anyInsideBlockedPockets(const System& system, std::span<const Atom> atoms) noexcept
{
  for (const Atom& atom : atoms)
  {
    const Component& component = system.components[static_cast<std::size_t>(atom.componentId)];
    if (system.insideBlockedPockets(component, std::span<const Atom>(&atom, 1)))
    {
      return true;
    }
  }
  return false;
}

// The trial structure factor of 'computeChargedGroupEwaldDifference' holds the accepted state: the exchange with
// the stored one is the whole update (no recomputation over every atom of the system).
void acceptChargedEwaldMove(System& system) noexcept
{
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
}

// The Ewald Fourier, self and net-charge difference of replacing the molecules 'oldAtoms' by 'newAtoms', with
// the trial structure factor left as the state after the replacement. The combined difference matches the
// exclusion pairs on moleculeId, so multi-molecule spans yield the intra-molecular exclusion terms directly, and
// its trial sums are the stored ones plus the change of every moved atom: no molecule-by-molecule replay is
// needed to arrive at them.
//
// 'externalChargeDerivative' is the dU/dlambda-group charge of the atoms outside the move
// ('System::ewaldMoveChargeDerivative' of 'oldAtoms'). It is read from the atoms of the system, which must then
// still be the old ones: a move that has already written its new scalings and groups into the system passes the
// value it took before it did so.
[[nodiscard]] RunningEnergy computeChargedGroupEwaldDifference(
    System& system, std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms,
    std::optional<std::array<double, maximumNumberOfDUDlambdaGroups>> externalChargeDerivative) noexcept
{
  RunningEnergy difference = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, newAtoms, oldAtoms, system.ewaldMoveNetCharge(),
      externalChargeDerivative.has_value() ? *externalChargeDerivative : system.ewaldMoveChargeDerivative(oldAtoms));
  if (system.hasBondDipoles())
  {
    // Includes CBMC crossings where the promoted and demoted molecules are already rescaled in place.
    std::unordered_set<std::uint32_t> replaced;
    for (const Atom& atom : oldAtoms) replaced.insert(atom.moleculeId);
    std::vector<Atom> background;
    for (const Atom& atom : system.spanOfMoleculeAtoms())
      if (!replaced.contains(atom.moleculeId)) background.push_back(atom);
    difference += system.bondDipoleRealDifference(newAtoms, oldAtoms, background);
  }
  return difference;
}

// Molecule-molecule tail-correction change of replacing 'oldAtoms' by 'newAtoms' against the background of the
// present molecules not in 'excludedMoleculeIds': U(background + newAtoms) - U(background + oldAtoms), evaluated
// from the scaled (scalingVDW) per-type composition (Brick-CFCMC-style aggregated accounting). Identical to the
// pairwise computeInterMolecularTailEnergyDifference over the background, including the dU/dlambda of the
// fractional molecules, but O(types^2) instead of O(N * M) and without copying the background.
[[nodiscard]] static RunningEnergy computeAggregatedTailEnergyDifference(
    const System& system, const std::unordered_set<std::size_t>& excludedMoleculeIds, std::span<const Atom> newAtoms,
    std::span<const Atom> oldAtoms) noexcept
{
  const std::size_t numberOfPseudoAtomTypes = system.forceField.pseudoAtoms.size();
  std::vector<double> effectiveTypeCounts(numberOfPseudoAtomTypes, 0.0);
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> groupCounts;
  for (std::vector<double>& counts : groupCounts)
  {
    counts.assign(numberOfPseudoAtomTypes, 0.0);
  }

  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (excludedMoleculeIds.contains(static_cast<std::size_t>(atom.moleculeId)))
    {
      continue;
    }
    const std::size_t type = static_cast<std::size_t>(atom.type);
    effectiveTypeCounts[type] += atom.scalingVDW;
    if (atom.groupId != 0)
    {
      groupCounts[static_cast<std::size_t>(atom.groupId) - 1][type] += 1.0;
    }
  }

  // the "old" state is the background plus the replaced molecules as passed in 'oldAtoms'
  Interactions::updateEffectiveTypeCounts(effectiveTypeCounts, groupCounts, oldAtoms, std::span<const Atom>{});

  return Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
      system.forceField, system.simulationBox, effectiveTypeCounts, groupCounts, newAtoms, oldAtoms);
}

void applyLinearReactionScaling(std::span<Atom> atoms, bool isReactant, double lambda,
                                std::uint8_t dUdlambdaGroupId) noexcept
{
  // staged schedule from scaling.ixx: VDW switches on for lambda in [0, 0.5], Coulomb in [0.5, 1].
  // Reactants are coupled with (1 - lambda) so that their electrostatics vanish first.
  const double effectiveLambda = isReactant ? (1.0 - lambda) : lambda;
  for (Atom& atom : atoms)
  {
    atom.setScalingToFractional(effectiveLambda, dUdlambdaGroupId);
  }
}

[[nodiscard]] std::size_t totalStoichiometry(std::span<const std::size_t> stoichiometry) noexcept
{
  std::size_t total{0};
  for (const std::size_t count : stoichiometry)
  {
    total += count;
  }
  return total;
}

[[nodiscard]] bool selectRandomIntegerMolecules(RandomNumber& random, System& system,
                                                std::span<const std::size_t> stoichiometry,
                                                std::vector<std::pair<std::size_t, std::size_t>>& selected) noexcept
{
  selected.clear();
  for (std::size_t componentId = 0; componentId < stoichiometry.size(); ++componentId)
  {
    const std::size_t count = stoichiometry[componentId];
    if (count == 0)
    {
      continue;
    }

    if (count > system.numberOfIntegerMoleculesPerComponent[componentId])
    {
      return false;
    }

    // Drawn uniformly without replacement from every whole molecule, so that the proposal probability of a
    // tuple is (N - nu)! / N!, the factor the acceptance rules divide out. A cross-linked molecule can not
    // leave the system while it is bonded to another molecule: a draw that meets one refuses the move (leaving
    // the linked molecules out of the draw would raise the probability of every other tuple).
    std::vector<std::size_t> available(system.numberOfIntegerMoleculesPerComponent[componentId]);
    std::iota(available.begin(), available.end(), system.numberOfFractionalMoleculesPerComponent[componentId]);
    for (std::size_t k = 0; k < count; ++k)
    {
      const std::size_t pick = random.uniform_integer(0, available.size() - 1);
      if (system.crossLinks.moleculeIsLinked(componentId, available[pick]))
      {
        return false;
      }
      selected.emplace_back(componentId, available[pick]);
      available.erase(available.begin() + static_cast<std::ptrdiff_t>(pick));
    }
  }
  return true;
}

[[nodiscard]] std::optional<MoleculeGroupGrowData> growMoleculeGroupInsertion(
    RandomNumber& random, System& system, std::span<const std::size_t> stoichiometry,
    std::span<const std::pair<std::size_t, std::size_t>> excludeMolecules, double scaling, bool isFractional,
    std::uint8_t dUdlambdaGroupId, bool useCBMC)
{
  MoleculeGroupGrowData result;

  std::unordered_set<std::size_t> excludedGlobalMoleculeIds;
  excludedGlobalMoleculeIds.reserve(excludeMolecules.size());
  for (const auto& [componentId, moleculeId] : excludeMolecules)
  {
    excludedGlobalMoleculeIds.insert(system.moleculeIndexOfComponent(componentId, moleculeId));
  }

  std::vector<Atom> background;
  background.reserve(system.spanOfMoleculeAtoms().size());
  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (!excludedGlobalMoleculeIds.contains(static_cast<std::size_t>(atom.moleculeId)))
    {
      background.push_back(atom);
    }
  }

  for (std::size_t componentId = 0; componentId < stoichiometry.size(); ++componentId)
  {
    for (std::size_t n = 0; n < stoichiometry[componentId]; ++n)
    {
      Component& component = system.components[componentId];
      const std::size_t selectedMolecule = system.numberOfMolecules() + result.molecules.size();

      std::optional<CBMC::GrowResult> growData;
      if (useCBMC)
      {
        const CBMC::GrowContext growContext = system.makeGrowContext(background);
        growData = CBMC::growNewMolecule(random, growContext, component,
                                         {.componentId = componentId,
                                          .moleculeId = selectedMolecule,
                                          .scaling = scaling,
                                          .groupId = dUdlambdaGroupId,
                                          .isFractional = isFractional});
      }
      else
      {
        // Non-CBMC path (ReactionCFCMC / ReactionConventionalCFCMC), same as SwapCFCMC:
        // rigid reference geometry or an ideal-gas Boltzmann conformation, then random COM/orientation.
        auto [molecule, atoms] = system.equilibratedIdealGasMoleculeRandomInBox(random, componentId);
        for (Atom& atom : atoms)
        {
          atom.moleculeId = static_cast<std::uint32_t>(selectedMolecule);
          atom.componentId = static_cast<std::uint8_t>(componentId);
          if (isFractional)
          {
            atom.setScalingToFractional(scaling, dUdlambdaGroupId);
          }
          else
          {
            atom.setScalingToInteger();
          }
        }
        // Random placement: a position inside a blocked pocket rejects the whole group insertion (the CBMC path
        // performs this check inside the trial-position selection).
        if (system.insideBlockedPockets(component, atoms))
        {
          return std::nullopt;
        }
        // Unit Rosenbluth weight (log 0), no stored 'r'.
        growData.emplace(molecule, std::move(atoms), RunningEnergy{}, 0.0);
      }

      if (!growData)
      {
        return std::nullopt;
      }

      result.logRosenbluthWeight += growData->logRosenbluthWeight;
      result.energies += growData->energies;

      for (const Atom& atom : growData->atoms)
      {
        background.push_back(atom);
      }
      result.molecules.push_back(std::move(*growData));
    }
  }

  return result;
}

[[nodiscard]] std::optional<MoleculeGroupRetraceData> retraceMoleculeGroupDeletion(
    RandomNumber& random, System& system, std::span<const std::pair<std::size_t, std::size_t>> selectedMolecules,
    std::span<const std::pair<std::size_t, std::size_t>> excludeMolecules, bool useCBMC)
{
  MoleculeGroupRetraceData result;

  std::vector<std::size_t> groupGlobalMoleculeIds;
  groupGlobalMoleculeIds.reserve(selectedMolecules.size());
  for (const auto& [componentId, moleculeId] : selectedMolecules)
  {
    groupGlobalMoleculeIds.push_back(system.moleculeIndexOfComponent(componentId, moleculeId));
  }

  std::unordered_set<std::size_t> extraExcludedGlobalMoleculeIds;
  extraExcludedGlobalMoleculeIds.reserve(excludeMolecules.size());
  for (const auto& [componentId, moleculeId] : excludeMolecules)
  {
    extraExcludedGlobalMoleculeIds.insert(system.moleculeIndexOfComponent(componentId, moleculeId));
  }

  // Detailed balance: the reverse move grows the group sequentially in the order of 'selectedMolecules'
  // (growMoleculeGroupInsertion), where molecule k only sees the group members 0..k-1. The retrace must
  // reproduce these nested environments: molecule k is retraced with the members k+1..m-1 excluded from
  // the background. This is equivalent to retracing in the opposite order of growth and removing each
  // molecule from the background after its weight has been computed. The intra-group interactions are
  // thereby contained once in the Rosenbluth weights and retrace energies.
  for (std::size_t k = 0; k < selectedMolecules.size(); ++k)
  {
    const auto& [componentId, moleculeId] = selectedMolecules[k];

    std::unordered_set<std::size_t> excludedGlobalMoleculeIds = extraExcludedGlobalMoleculeIds;
    excludedGlobalMoleculeIds.insert(groupGlobalMoleculeIds.begin() + static_cast<std::ptrdiff_t>(k) + 1,
                                     groupGlobalMoleculeIds.end());

    std::vector<Atom> background;
    background.reserve(system.spanOfMoleculeAtoms().size());
    for (const Atom& atom : system.spanOfMoleculeAtoms())
    {
      if (!excludedGlobalMoleculeIds.contains(static_cast<std::size_t>(atom.moleculeId)))
      {
        background.push_back(atom);
      }
    }

    const Component& component = system.components[componentId];
    std::span<Atom> moleculeAtoms = system.spanOfMolecule(componentId, moleculeId);

    // Unit Rosenbluth weight (log 0) for the non-CBMC path, matching the grow.
    CBMC::RetraceResult retraceData{RunningEnergy{}, 0.0};
    if (useCBMC)
    {
      const CBMC::GrowContext retraceContext = system.makeGrowContext(background);
      try
      {
        retraceData = CBMC::retraceMolecule(random, retraceContext, component, moleculeAtoms);
      }
      catch (const std::runtime_error&)
      {
        return std::nullopt;
      }
    }

    result.logRosenbluthWeight += retraceData.logRosenbluthWeight;
    result.energies += retraceData.energies;
    result.molecules.push_back(std::move(retraceData));
  }

  // A vanishing retrace weight means the current configuration itself is in (near-)overlap: the
  // acceptance ratio would force-accept a move whose retrace energy does not describe the actual
  // state (overlapping trials are discarded), corrupting the running energies. Reject instead.
  // The test uses the exact log-weight (an overlap drives it to -inf/NaN); the raw product
  // legitimately underflows to zero for long chains, so it cannot be thresholded directly.
  if (!isFiniteValue(result.logRosenbluthWeight))
  {
    return std::nullopt;
  }

  return result;
}

[[nodiscard]] double logIdealGasRosenbluthWeightProduct(const System& system,
                                                        std::span<const std::size_t> stoichiometry) noexcept
{
  // reference ideal-gas Rosenbluth weights: with W/W_IG ratios the full ideal-gas partition functions
  // q_i can be used in the acceptance rules of reaction moves (Rosch and Maginn, eqs. 18-24). The logarithm of the
  // product: the product itself of a few small weights underflows to zero where each of them is representable.
  double logWeight = 0.0;
  for (std::size_t componentId = 0; componentId < stoichiometry.size(); ++componentId)
  {
    if (stoichiometry[componentId] == 0uz) continue;
    logWeight += static_cast<double>(stoichiometry[componentId]) *
                 system.components[componentId].logIdealGasRosenbluthWeight();
  }
  return logWeight;
}

void setReactionFractionalScaling(System& system, Reaction& reaction, double lambda) noexcept
{
  for (std::size_t componentId = 0; componentId < reaction.reactantFractionalMoleculeIds.size(); ++componentId)
  {
    for (const std::size_t moleculeId : reaction.reactantFractionalMoleculeIds[componentId])
    {
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      applyLinearReactionScaling(molecule, true, lambda, reaction.dUdlambdaGroup(true));
      system.cellListAtomsMoved(molecule);
    }
    for (const std::size_t moleculeId : reaction.productFractionalMoleculeIds[componentId])
    {
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      applyLinearReactionScaling(molecule, false, lambda, reaction.dUdlambdaGroup(false));
      system.cellListAtomsMoved(molecule);
    }
  }
}

[[nodiscard]] double computeReactionEquilibriumLogTerm(const System& system, const Reaction& reaction,
                                                       ReactionMoveKind moveKind) noexcept
{
  // Rosch and Maginn eq. 24 / eq. 27: prod_i [N_i! / (N_i + nu_i delta)!] q_i^(nu_i delta), evaluated
  // with the whole-molecule counts N_i of the current (old) configuration and the full ideal-gas
  // molecular partition function q_i (proportional to the volume).
  if (moveKind == ReactionMoveKind::LambdaChange)
  {
    return 0.0;
  }

  const bool forward = (moveKind == ReactionMoveKind::ForwardInsert);
  const std::vector<std::size_t>& removeStoichiometry =
      forward ? reaction.reactantStoichiometry : reaction.productStoichiometry;
  const std::vector<std::size_t>& insertStoichiometry =
      forward ? reaction.productStoichiometry : reaction.reactantStoichiometry;

  double term = 0.0;
  const double logVolume = std::log(system.simulationBox.volume);

  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    const Component& component = system.components[componentId];
    const std::size_t N = system.numberOfIntegerMoleculesPerComponent[componentId];

    // side losing whole molecules: N! / (N - nu)! divided by (q V)^nu
    for (std::size_t j = 0; j < removeStoichiometry[componentId]; ++j)
    {
      term += std::log(static_cast<double>(N - j));
    }
    term -= static_cast<double>(removeStoichiometry[componentId]) * (component.lnPartitionFunction + logVolume);

    // side gaining whole molecules: (q V)^nu times N! / (N + nu)!
    const std::size_t NAfterRemoval = N - removeStoichiometry[componentId];
    for (std::size_t j = 0; j < insertStoichiometry[componentId]; ++j)
    {
      term -= std::log(static_cast<double>(NAfterRemoval + j + 1));
    }
    term += static_cast<double>(insertStoichiometry[componentId]) * (component.lnPartitionFunction + logVolume);
  }

  return term;
}

[[nodiscard]] std::optional<RunningEnergy> computeGroupSwapEnergyDifference(
    System& system, std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms, bool includeTailCorrections,
    bool includeEwaldCorrections, std::span<const Atom> excludeFromBackground) noexcept
{
  RunningEnergy energyDifference;

  std::unordered_set<std::size_t> oldGlobalMoleculeIds;
  oldGlobalMoleculeIds.reserve(oldAtoms.size() + excludeFromBackground.size());
  for (const Atom& atom : oldAtoms)
  {
    oldGlobalMoleculeIds.insert(static_cast<std::size_t>(atom.moleculeId));
  }
  for (const Atom& atom : excludeFromBackground)
  {
    oldGlobalMoleculeIds.insert(static_cast<std::size_t>(atom.moleculeId));
  }

  std::vector<Atom> background;
  background.reserve(system.spanOfMoleculeAtoms().size());
  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (!oldGlobalMoleculeIds.contains(static_cast<std::size_t>(atom.moleculeId)))
    {
      background.push_back(atom);
    }
  }

  if (system.hasExternalField)
  {
    std::optional<RunningEnergy> externalFieldDifference = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid,
        newAtoms, oldAtoms);
    if (!externalFieldDifference)
    {
      return std::nullopt;
    }
    energyDifference += externalFieldDifference.value();
  }

  std::optional<RunningEnergy> frameworkDifference = Interactions::computeFrameworkMoleculeEnergyDifference(
      system.forceField, system.simulationBox, system.interpolationGrids, system.framework, system.frameworkCellList(),
      system.spanOfFrameworkAtoms(), newAtoms, oldAtoms);
  if (!frameworkDifference)
  {
    return std::nullopt;
  }
  energyDifference += frameworkDifference.value();

  std::optional<RunningEnergy> moleculeDifference = Interactions::computeInterMolecularEnergyDifference(
      system.forceField, system.simulationBox, background, newAtoms, oldAtoms);
  if (!moleculeDifference)
  {
    return std::nullopt;
  }
  energyDifference += moleculeDifference.value();
  // the pairs inside the group, new against new and old against old: the difference kernel sees only the pairs
  // with the background, and an overlap between two molecules of the trial group (two randomly placed molecules
  // of a conventional insertion, or two ghosts that drifted onto each other and are coupled) refuses the move
  // like an overlap with the background
  std::optional<RunningEnergy> newGroupEnergy =
      Interactions::computeInterMolecularEnergyWithOverlapCheck(system.forceField, system.simulationBox, newAtoms);
  if (!newGroupEnergy)
  {
    return std::nullopt;
  }
  energyDifference += newGroupEnergy.value() -
                      Interactions::computeInterMolecularEnergy(system.forceField, system.simulationBox, oldAtoms);

  if (includeEwaldCorrections)
  {
    RunningEnergy ewaldDifference = Interactions::energyDifferenceEwaldFourier(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
        system.simulationBox, system.components, newAtoms, oldAtoms, system.ewaldMoveNetCharge(),
        system.ewaldMoveChargeDerivative(oldAtoms));
    if (system.hasBondDipoles()) ewaldDifference += system.bondDipoleRealDifference(newAtoms, oldAtoms, background);
    energyDifference += ewaldDifference;
  }

  if (includeTailCorrections)
  {
    energyDifference += computeAggregatedTailEnergyDifference(system, oldGlobalMoleculeIds, newAtoms, oldAtoms) +
                        Interactions::computeFrameworkMoleculeTailEnergyDifference(
                            system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newAtoms, oldAtoms);
  }

  return energyDifference;
}

[[nodiscard]] RunningEnergy computeGroupSwapTailEnergyDifference(System& system, std::span<const Atom> newAtoms,
                                                                 std::span<const Atom> oldAtoms) noexcept
{
  std::unordered_set<std::size_t> oldGlobalMoleculeIds;
  oldGlobalMoleculeIds.reserve(oldAtoms.size());
  for (const Atom& atom : oldAtoms)
  {
    oldGlobalMoleculeIds.insert(static_cast<std::size_t>(atom.moleculeId));
  }

  return computeAggregatedTailEnergyDifference(system, oldGlobalMoleculeIds, newAtoms, oldAtoms) +
         Interactions::computeFrameworkMoleculeTailEnergyDifference(system.forceField, system.simulationBox,
                                                                    system.spanOfFrameworkAtoms(), newAtoms, oldAtoms);
}

void deleteSelectedMolecules(System& system,
                             std::span<const std::pair<std::size_t, std::size_t>> selectedMolecules) noexcept
{
  std::vector<std::pair<std::size_t, std::size_t>> sorted(selectedMolecules.begin(), selectedMolecules.end());
  std::ranges::sort(sorted,
                    [](const auto& a, const auto& b)
                    {
                      if (a.first != b.first)
                      {
                        return a.first < b.first;
                      }
                      return a.second > b.second;
                    });

  // deleteMolecule erases the slot in place (atoms, dynamics, electric field, molecule data, cross-link table);
  // deleting in descending order per component keeps the remaining indices of that component valid.
  for (const auto& [componentId, moleculeId] : sorted)
  {
    system.deleteMolecule(componentId, moleculeId, system.spanOfMolecule(componentId, moleculeId));
  }
}

void insertGrownMolecules(System& system, std::span<const CBMC::GrowResult> growData,
                          std::span<const std::size_t> productStoichiometry,
                          Interactions::PolarizationTrial& polarization) noexcept
{
  std::size_t growIndex = 0;
  for (std::size_t componentId = 0; componentId < productStoichiometry.size(); ++componentId)
  {
    for (std::size_t n = 0; n < productStoichiometry[componentId]; ++n)
    {
      const CBMC::GrowResult& data = growData[growIndex++];
      std::vector<Atom> acceptedAtoms(data.atoms.begin(), data.atoms.end());
      for (Atom& atom : acceptedAtoms)
      {
        atom.componentId = static_cast<std::uint8_t>(componentId);
      }
      Molecule acceptedMolecule = data.molecule;
      acceptedMolecule.componentId = componentId;
      system.insertMolecule(componentId, acceptedMolecule, acceptedAtoms);
      polarization.insert(system, componentId, system.numberOfMoleculesPerComponent[componentId] - 1);
    }
  }
}

void applySerialFractionalScaling(std::span<Atom> atoms, double lambda, std::uint8_t dUdlambdaGroupId) noexcept
{
  // staged schedule from scaling.ixx: VDW switches on for lambda in [0, 0.5], Coulomb in [0.5, 1]
  for (Atom& atom : atoms)
  {
    atom.setScalingToFractional(lambda, dUdlambdaGroupId);
  }
}

void setSerialReactionFractionalScaling(System& system, Reaction& reaction, double lambda) noexcept
{
  std::vector<std::vector<std::size_t>>& activeIds = reaction.fractionalSideIsReactants
                                                         ? reaction.reactantFractionalMoleculeIds
                                                         : reaction.productFractionalMoleculeIds;
  for (std::size_t componentId = 0; componentId < activeIds.size(); ++componentId)
  {
    for (const std::size_t moleculeId : activeIds[componentId])
    {
      // serial mode: both sides share one dU/dlambda group (only one side is fractional at a time)
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      applySerialFractionalScaling(molecule, lambda, reaction.lambda.dUdlambdaGroupId);
      system.cellListAtomsMoved(molecule);
    }
  }
}

void shiftStoredFractionalIds(System& system, std::size_t componentId, std::size_t removedMoleculeId) noexcept
{
  for (Reaction& reaction : system.reactions.list)
  {
    if (reaction.reactantFractionalMoleculeIds.size() != system.components.size())
    {
      continue;
    }
    for (std::size_t& moleculeId : reaction.reactantFractionalMoleculeIds[componentId])
    {
      if (moleculeId > removedMoleculeId)
      {
        --moleculeId;
      }
    }
    for (std::size_t& moleculeId : reaction.productFractionalMoleculeIds[componentId])
    {
      if (moleculeId > removedMoleculeId)
      {
        --moleculeId;
      }
    }
  }
}

void deleteReactionSideFractionalMolecules(System& system, Reaction& reaction, bool reactantSide) noexcept
{
  std::vector<std::vector<std::size_t>>& sideIds =
      reactantSide ? reaction.reactantFractionalMoleculeIds : reaction.productFractionalMoleculeIds;

  std::vector<std::pair<std::size_t, std::size_t>> toDelete;
  for (std::size_t componentId = 0; componentId < sideIds.size(); ++componentId)
  {
    for (const std::size_t moleculeId : sideIds[componentId])
    {
      toDelete.emplace_back(componentId, moleculeId);
    }
  }

  std::ranges::sort(toDelete,
                    [](const auto& a, const auto& b)
                    {
                      if (a.first != b.first)
                      {
                        return a.first < b.first;
                      }
                      return a.second > b.second;
                    });

  for (const auto& [componentId, moleculeId] : toDelete)
  {
    std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
    system.deleteFractionalMolecule(componentId, moleculeId, molecule);
    shiftStoredFractionalIds(system, componentId, moleculeId);
  }

  for (std::size_t componentId = 0; componentId < sideIds.size(); ++componentId)
  {
    sideIds[componentId].clear();
  }
  system.syncReactionFractionalMoleculeIndices();
}

void insertSerialSideFractionalMolecules(System& system, Reaction& reaction, std::span<const CBMC::GrowResult> growData,
                                         std::span<const std::size_t> stoichiometry, double lambda,
                                         std::vector<std::vector<std::size_t>>& targetIds,
                                         Interactions::PolarizationTrial& polarization) noexcept
{
  for (std::size_t componentId = 0; componentId < targetIds.size(); ++componentId)
  {
    targetIds[componentId].clear();
  }

  std::size_t growIndex = 0;
  for (std::size_t componentId = 0; componentId < stoichiometry.size(); ++componentId)
  {
    for (std::size_t n = 0; n < stoichiometry[componentId]; ++n)
    {
      const CBMC::GrowResult& data = growData[growIndex++];
      const std::size_t moleculeIndex = system.serialReactionFractionalMoleculeIndex(reaction.id, componentId, n);
      system.insertSerialReactionFractionalMolecule(componentId, moleculeIndex, data.molecule, data.atoms, lambda,
                                                    reaction.lambda.dUdlambdaGroupId);
      polarization.insert(system, componentId, moleculeIndex);
      targetIds[componentId].push_back(moleculeIndex);
    }
  }
  system.syncReactionFractionalMoleculeIndices();
}

[[nodiscard]] std::vector<Atom> collectActiveSerialFractionalAtoms(System& system, Reaction& reaction) noexcept
{
  std::vector<Atom> atoms;
  std::vector<std::vector<std::size_t>>& activeIds = reaction.fractionalSideIsReactants
                                                         ? reaction.reactantFractionalMoleculeIds
                                                         : reaction.productFractionalMoleculeIds;
  for (std::size_t componentId = 0; componentId < activeIds.size(); ++componentId)
  {
    for (const std::size_t moleculeId : activeIds[componentId])
    {
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      atoms.insert(atoms.end(), molecule.begin(), molecule.end());
    }
  }
  return atoms;
}

[[nodiscard]] PropertyLambdaProbabilityHistogram& activeSerialLambdaHistogram(Reaction& reaction) noexcept
{
  return reaction.fractionalSideIsReactants ? reaction.lambda : reaction.lambdaProductSide;
}

[[nodiscard]] PropertyLambdaProbabilityHistogram& inactiveSerialLambdaHistogram(Reaction& reaction) noexcept
{
  return reaction.fractionalSideIsReactants ? reaction.lambdaProductSide : reaction.lambda;
}

[[nodiscard]] double serialBiasFactor(const PropertyLambdaProbabilityHistogram& histogram, double lambda) noexcept
{
  return histogram.biasFactor[histogram.binOfLambda(lambda)];
}

// The lambda step of a Rx/CFC move in grid points of the bias histogram (the lambda of the fractional molecules is
// always that of a bin): 'maximumChange' is the maximum change of lambda, as for the other CFCMC moves.
[[nodiscard]] int reactionLambdaStepInBins(RandomNumber& random, const PropertyLambdaProbabilityHistogram& histogram,
                                           double maximumChange) noexcept
{
  // at most one period of the grid (its number of points), so that a step crosses at most one end of the path
  const int numberOfBins = static_cast<int>(histogram.numberOfSamplePoints);
  const int step = histogram.selectNewBin(random, maximumChange) - static_cast<int>(histogram.currentBin);
  return std::clamp(step, -numberOfBins, numberOfBins);
}

// sum of intramolecular energies, one molecule per distinct moleculeId in 'atoms'
[[nodiscard]] RunningEnergy internalEnergyFromAtomGroups(System& system, std::span<const Atom> atoms) noexcept
{
  RunningEnergy internal;
  for (const std::vector<Atom>& molecule : splitAtomsByMoleculeId(atoms))
  {
    const std::size_t componentId = static_cast<std::size_t>(molecule.front().componentId);
    internal += system.components[componentId].intraMolecularPotentials.computeInternalEnergies(system.forceField, system.simulationBox, molecule);
  }
  return internal;
}

// The intramolecular Coulomb energy of the molecules in 'atoms' at their own Coulomb scaling minus that at full
// coupling (see 'System::intraCoulombScalingEnergy'), one molecule per distinct moleculeId. A non-CBMC move
// places conformations drawn at full coupling as fractional molecules at s(lambda): the change of their Ewald
// compensation kernel -s^2 C q_A q_B erf(alpha r)/r with the scaling is not part of the generation probability
// and belongs in the acceptance, where it cancels the molecule's own share of the Fourier difference.
[[nodiscard]] double intraCoulombScalingFromAtomGroups(const System& system, std::span<const Atom> atoms)
{
  double energy = 0.0;
  for (const std::vector<Atom>& molecule : splitAtomsByMoleculeId(atoms))
  {
    energy += system.intraCoulombScalingEnergy(molecule);
  }
  return energy;
}

// Monolithic serial Rx/CFC move (Rosch and Maginn): one function containing the three sub-moves.
// The sub-move is chosen randomly based on the lambda switch point, or forced via 'forcedKind'
// (used by the tests to exercise a specific sub-move deterministically).
[[nodiscard]] std::optional<RunningEnergy> serialReactionMove(RandomNumber& random, System& system, Reaction& reaction,
                                                              Move::Types move, bool useCBMC,
                                                              std::optional<SerialMoveKind> forcedKind)
{
  // the active fractional side must have molecules to operate on
  const std::vector<std::size_t>& activeStoichiometry =
      reaction.fractionalSideIsReactants ? reaction.reactantStoichiometry : reaction.productStoichiometry;
  if (totalStoichiometry(activeStoichiometry) == 0)
  {
    return std::nullopt;
  }

  // sub-move selection (paper section 3.3): below the switch point mix lambda-changes with
  // fractional reactions, above it with whole-molecule reactions
  SerialMoveKind kind = SerialMoveKind::LambdaChange;
  if (forcedKind.has_value())
  {
    kind = forcedKind.value();
  }
  else if (reaction.lambdaSwitchPoint <= 1.0)
  {
    if (reaction.currentLambda < reaction.lambdaSwitchPoint)
    {
      kind = random.uniform() < 0.5 ? SerialMoveKind::LambdaChange : SerialMoveKind::FractionalReaction;
    }
    else
    {
      kind = random.uniform() < 0.5 ? SerialMoveKind::LambdaChange : SerialMoveKind::WholeMoleculeReaction;
    }
  }

  //================================================================================================================
  // Sub-move 1: lambda change of the active fractional molecules (paper eq. S26)
  //================================================================================================================
  if (kind == SerialMoveKind::LambdaChange)
  {
    PropertyLambdaProbabilityHistogram& lambdaHistogram = activeSerialLambdaHistogram(reaction);
    const double lambdaOld = reaction.currentLambda;
    const std::size_t oldBin = lambdaHistogram.binOfLambda(lambdaOld);
    const double biasOld = lambdaHistogram.biasFactor[oldBin];

    const double maximumChange =
        reaction.fractionalSideIsReactants ? reaction.maximumLambdaChange : reaction.maximumLambdaChangeProducts;
    // the step along the lambda grid; the serial move does not cross the ends of the path here
    const int newBinSigned =
        static_cast<int>(oldBin) + reactionLambdaStepInBins(random, lambdaHistogram, maximumChange);
    if (newBinSigned < 0 || newBinSigned >= static_cast<int>(lambdaHistogram.numberOfSamplePoints))
    {
      return std::nullopt;
    }

    const std::size_t newBin = static_cast<std::size_t>(newBinSigned);
    const double lambdaNew = static_cast<double>(newBin) * lambdaHistogram.delta;
    const double biasNew = lambdaHistogram.biasFactor[newBin];

    // energy difference of rescaling the active fractional molecules to the new lambda
    Interactions::PolarizationTrial polarization;
    std::optional<RunningEnergy> scalingDifference = RunningEnergy{};
    const std::vector<Atom> oldAtoms = collectActiveSerialFractionalAtoms(system, reaction);
    if (!oldAtoms.empty())
    {
      std::vector<Atom> newAtoms = oldAtoms;
      applySerialFractionalScaling(newAtoms, lambdaNew, reaction.lambda.dUdlambdaGroupId);

      if (anyInsideBlockedPockets(system, newAtoms))
      {
        return std::nullopt;
      }

      const bool useChargedEwald = system.forceField.useCharge;
      scalingDifference = computeGroupSwapEnergyDifference(system, newAtoms, oldAtoms, true, !useChargedEwald);
      if (!scalingDifference)
      {
        return std::nullopt;
      }
      if (useChargedEwald)
      {
        scalingDifference = scalingDifference.value() + computeChargedGroupEwaldDifference(system, newAtoms, oldAtoms);
      }
      // the fractional molecules are rescaled in place: their intramolecular Coulomb kernels change with the
      // Fourier term (the other sub-moves add the full internal-energy difference of the molecules they change)
      *scalingDifference += system.intraCoulombRescaleDifference(newAtoms, oldAtoms);
      scalingDifference->polarization += polarization.evaluate(system, newAtoms, oldAtoms);
    }

    const double acceptanceProbability =
        MC_Moves::boundedExp(-system.beta * scalingDifference->potentialEnergy() + biasNew - biasOld);

    // the trial configuration has been constructed; counted before the Metropolis test
    system.mc_moves_statistics.addConstructed(move);

    if (random.uniform() >= acceptanceProbability)
    {
      return std::nullopt;
    }

    system.mc_moves_statistics.addAccepted(move);
    polarization.accept(system);
    setSerialReactionFractionalScaling(system, reaction, lambdaNew);
    // the effective (scaling-weighted) pseudo-atom counts used by the tail corrections follow the new lambda
    system.computeTailCorrectionCounts();
    reaction.currentLambda = lambdaNew;
    lambdaHistogram.setCurrentBin(newBin);
    // The trial structure factor is that of this move only where there were fractional molecules to rescale.
    // Without any (a side of the reaction without molecules) nothing was computed, and the exchange put the
    // structure factor of an earlier, possibly rejected, trial in place of the stored one.
    if (!oldAtoms.empty()) acceptChargedEwaldMove(system);

    return scalingDifference.value();
  }

  //================================================================================================================
  // Sub-move 2: reaction for fractional molecules (paper eq. S29 / eq. 7): remove the fractional
  // molecules of the current side and insert fractional molecules of the other side at the same
  // coupling lambda; delta flips while lambda, the number of whole molecules, and all other positions
  // stay the same. The new molecules are grown with the Rosenbluth scheme (allowed by the paper for
  // the internal configuration), so detailed balance requires the ratio W_new / W_old where W_old
  // comes from retracing the removed fractional molecules. The V^(+/-nu) q^(+/-nu) factors are part
  // of the acceptance rule (equilibriumTerm below).
  //================================================================================================================
  if (kind == SerialMoveKind::FractionalReaction)
  {
    const bool reactantsToProducts = reaction.fractionalSideIsReactants;
    const std::vector<std::size_t>& newStoichiometry =
        reactantsToProducts ? reaction.productStoichiometry : reaction.reactantStoichiometry;

    if (totalStoichiometry(newStoichiometry) == 0)
    {
      return std::nullopt;
    }

    // the fractional molecules of the current side that will be removed
    std::vector<std::pair<std::size_t, std::size_t>> removedMolecules;
    const std::vector<std::vector<std::size_t>>& activeIds =
        reactantsToProducts ? reaction.reactantFractionalMoleculeIds : reaction.productFractionalMoleculeIds;
    for (std::size_t componentId = 0; componentId < activeIds.size(); ++componentId)
    {
      for (const std::size_t moleculeId : activeIds[componentId])
      {
        removedMolecules.emplace_back(componentId, moleculeId);
      }
    }

    std::vector<Atom> oldAtoms = collectActiveSerialFractionalAtoms(system, reaction);

    // grow the new fractional molecules at coupling lambda (staged scaling applied via Atom::setScaling)
    std::optional<MoleculeGroupGrowData> growData =
        growMoleculeGroupInsertion(random, system, newStoichiometry, removedMolecules, reaction.currentLambda, true,
                                   reaction.lambda.dUdlambdaGroupId, useCBMC);
    if (!growData)
    {
      return std::nullopt;
    }

    // retrace the removed fractional molecules at their current coupling
    std::optional<MoleculeGroupRetraceData> retraceData =
        retraceMoleculeGroupDeletion(random, system, removedMolecules, {}, useCBMC);
    if (!retraceData)
    {
      return std::nullopt;
    }

    std::vector<Atom> newAtoms;
    for (const CBMC::GrowResult& data : growData->molecules)
    {
      newAtoms.insert(newAtoms.end(), data.atoms.begin(), data.atoms.end());
    }

    const bool useChargedEwald = system.forceField.useCharge;
    RunningEnergy tailDifference{};
    RunningEnergy fourierDifference{};
    RunningEnergy energyDifference{};
    // Non-CBMC path: the conformations of the new molecules are drawn from the ideal-gas Boltzmann
    // distribution exp(-beta U_intra) (and the removed ones were generated the same way), so the
    // intra-molecular energy difference cancels against the generation probabilities and must not
    // enter the acceptance rule. It does enter the returned energy difference, which updates the
    // running energies (same convention as the conventional swap/CFCMC moves).
    RunningEnergy internalDifference{};
    if (useCBMC)
    {
      tailDifference = computeGroupSwapTailEnergyDifference(system, newAtoms, oldAtoms);
      if (useChargedEwald)
      {
        fourierDifference = computeChargedGroupEwaldDifference(system, newAtoms, oldAtoms);
      }
      energyDifference =
          (growData->energies - retraceData->energies) + fourierDifference + tailDifference;
    }
    else
    {
      std::optional<RunningEnergy> completeDifference =
          computeGroupSwapEnergyDifference(system, newAtoms, oldAtoms, true, !useChargedEwald);
      if (!completeDifference)
      {
        return std::nullopt;
      }
      internalDifference =
          internalEnergyFromAtomGroups(system, newAtoms) - internalEnergyFromAtomGroups(system, oldAtoms);
      energyDifference = completeDifference.value() + internalDifference;
      if (useChargedEwald)
      {
        energyDifference += computeChargedGroupEwaldDifference(system, newAtoms, oldAtoms);
      }
    }

    Interactions::PolarizationTrial polarization;
    const auto polarizationChange = polarization.evaluate(system, newAtoms, oldAtoms);
    energyDifference.polarization += polarizationChange;
    fourierDifference.polarization += polarizationChange;

    // V^(+/-nu) q^(+/-nu) equilibrium factors: the disappearing side loses, the appearing side gains
    double equilibriumTerm = 0.0;
    {
      const double logVolume = std::log(system.simulationBox.volume);
      const std::vector<std::size_t>& lostStoichiometry =
          reactantsToProducts ? reaction.reactantStoichiometry : reaction.productStoichiometry;
      const std::vector<std::size_t>& gainedStoichiometry =
          reactantsToProducts ? reaction.productStoichiometry : reaction.reactantStoichiometry;
      for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
      {
        const Component& component = system.components[componentId];
        equilibriumTerm -=
            static_cast<double>(lostStoichiometry[componentId]) * (component.lnPartitionFunction + logVolume);
        equilibriumTerm +=
            static_cast<double>(gainedStoichiometry[componentId]) * (component.lnPartitionFunction + logVolume);
      }
    }

    // biased sampling: exp[W(lambda, delta_new) - W(lambda, delta_old)] (paper section 3.3)
    const double biasOld = serialBiasFactor(activeSerialLambdaHistogram(reaction), reaction.currentLambda);
    const double biasNew = serialBiasFactor(inactiveSerialLambdaHistogram(reaction), reaction.currentLambda);

    double acceptanceProbability;
    if (useCBMC)
    {
      // Ewald and tail energy differences in log space (the Boltzmann factor overflows or underflows on its
      // own for charged molecules)
      const double logCorrectionFactor =
          -system.beta * (fourierDifference.potentialEnergy() + tailDifference.potentialEnergy());
      // grow and retrace referenced to the ideal-gas Rosenbluth weights, so that the full ideal-gas
      // partition functions q_i can be used in the equilibrium term
      const std::vector<std::size_t>& oldStoichiometry =
          reactantsToProducts ? reaction.reactantStoichiometry : reaction.productStoichiometry;
      const double logIdealGasNew = logIdealGasRosenbluthWeightProduct(system, newStoichiometry);
      const double logIdealGasOld = logIdealGasRosenbluthWeightProduct(system, oldStoichiometry);
      // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero).
      acceptanceProbability =
          MC_Moves::boundedExp(growData->logRosenbluthWeight - logIdealGasNew - retraceData->logRosenbluthWeight +
                   logIdealGasOld + logCorrectionFactor + equilibriumTerm + biasNew - biasOld);
    }
    else
    {
      // the conformations were drawn at full coupling and are fractional molecules at lambda: the change of
      // their intramolecular Coulomb kernel with the scaling stays in the acceptance
      const double intraCoulombScaling =
          intraCoulombScalingFromAtomGroups(system, newAtoms) - intraCoulombScalingFromAtomGroups(system, oldAtoms);
      acceptanceProbability =
          MC_Moves::boundedExp(-system.beta * (energyDifference.potentialEnergy() - internalDifference.potentialEnergy() +
                                   intraCoulombScaling) +
                   equilibriumTerm + biasNew - biasOld);
    }

    // the trial configuration has been constructed; counted before the Metropolis test
    system.mc_moves_statistics.addConstructed(move);

    if (random.uniform() >= acceptanceProbability)
    {
      return std::nullopt;
    }

    system.mc_moves_statistics.addAccepted(move);
    polarization.accept(system);

    deleteReactionSideFractionalMolecules(system, reaction, reaction.fractionalSideIsReactants);
    // flip delta before inserting so that syncReactionFractionalMoleculeIndices assigns the ids of the new side
    reaction.fractionalSideIsReactants = !reaction.fractionalSideIsReactants;
    std::vector<std::vector<std::size_t>>& targetIds =
        reactantsToProducts ? reaction.productFractionalMoleculeIds : reaction.reactantFractionalMoleculeIds;
    insertSerialSideFractionalMolecules(system, reaction, growData->molecules, newStoichiometry, reaction.currentLambda,
                                        targetIds, polarization);
    system.syncReactionLambdaBin(reaction);
    acceptChargedEwaldMove(system);

    return energyDifference;
  }

  //================================================================================================================
  // Sub-move 3: reaction for whole molecules (paper eq. S36 / eq. 9): all positions and lambda stay
  // the same. The fractional molecules of the current side are transformed in place into whole
  // molecules, and randomly selected whole molecules of the other side are transformed in place into
  // the new fractional molecules at the same lambda; delta flips. The acceptance rule contains only
  // the factorial terms and exp(-beta dU); ideal-gas partition functions do not appear because the
  // total number of (whole + fractional) molecules of each component is unchanged.
  //================================================================================================================
  const bool fractionalsAreReactants = reaction.fractionalSideIsReactants;
  const std::vector<std::size_t>& promoteStoichiometry =
      fractionalsAreReactants ? reaction.reactantStoichiometry : reaction.productStoichiometry;
  const std::vector<std::size_t>& demoteStoichiometry =
      fractionalsAreReactants ? reaction.productStoichiometry : reaction.reactantStoichiometry;

  if (totalStoichiometry(promoteStoichiometry) == 0 || totalStoichiometry(demoteStoichiometry) == 0)
  {
    return std::nullopt;
  }

  // automatically rejected when there are not enough whole molecules to turn into fractional molecules
  std::vector<std::pair<std::size_t, std::size_t>> selectedMolecules;
  if (!selectRandomIntegerMolecules(random, system, demoteStoichiometry, selectedMolecules))
  {
    return std::nullopt;
  }

  std::vector<Atom> oldFractionalAtoms = collectActiveSerialFractionalAtoms(system, reaction);
  std::vector<Atom> oldIntegerAtoms;
  for (const auto& [componentId, moleculeId] : selectedMolecules)
  {
    std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
    oldIntegerAtoms.insert(oldIntegerAtoms.end(), molecule.begin(), molecule.end());
  }

  // new state: identical positions, only the coupling changes
  std::vector<Atom> newIntegerAtoms = oldFractionalAtoms;
  for (Atom& atom : newIntegerAtoms)
  {
    atom.setScalingToInteger();
  }
  // the promoted molecules take the full pocket radius (the demoted ones only shrink theirs)
  if (anyInsideBlockedPockets(system, newIntegerAtoms))
  {
    return std::nullopt;
  }
  std::vector<Atom> newFractionalAtoms = oldIntegerAtoms;
  applySerialFractionalScaling(newFractionalAtoms, reaction.currentLambda, reaction.lambda.dUdlambdaGroupId);

  std::vector<Atom> oldAtoms = oldFractionalAtoms;
  oldAtoms.insert(oldAtoms.end(), oldIntegerAtoms.begin(), oldIntegerAtoms.end());
  std::vector<Atom> newAtoms = newIntegerAtoms;
  newAtoms.insert(newAtoms.end(), newFractionalAtoms.begin(), newFractionalAtoms.end());

  const bool useChargedEwald = system.forceField.useCharge;
  std::optional<RunningEnergy> swapDifference =
      computeGroupSwapEnergyDifference(system, newAtoms, oldAtoms, true, !useChargedEwald);
  if (!swapDifference)
  {
    return std::nullopt;
  }

  const RunningEnergy internalDifference =
      internalEnergyFromAtomGroups(system, newAtoms) - internalEnergyFromAtomGroups(system, oldAtoms);
  RunningEnergy energyDifference = swapDifference.value() + internalDifference;

  if (useChargedEwald)
  {
    energyDifference += computeChargedGroupEwaldDifference(system, newAtoms, oldAtoms);
  }

  Interactions::PolarizationTrial polarization;
  energyDifference.polarization += polarization.evaluate(system, newAtoms, oldAtoms);

  // factorial terms of eq. S36: the demoted side loses nu whole molecules, the promoted side gains nu
  double factorialTerm = 0.0;
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    const std::size_t N = system.numberOfIntegerMoleculesPerComponent[componentId];
    for (std::size_t k = 0; k < demoteStoichiometry[componentId]; ++k)
    {
      factorialTerm += std::log(static_cast<double>(N - k));
    }
    const std::size_t NAfterDemote = N - demoteStoichiometry[componentId];
    for (std::size_t k = 0; k < promoteStoichiometry[componentId]; ++k)
    {
      factorialTerm -= std::log(static_cast<double>(NAfterDemote + k + 1));
    }
  }

  // biased sampling: exp[W(lambda, delta_new) - W(lambda, delta_old)] (paper section 3.3)
  const double biasOld = serialBiasFactor(activeSerialLambdaHistogram(reaction), reaction.currentLambda);
  const double biasNew = serialBiasFactor(inactiveSerialLambdaHistogram(reaction), reaction.currentLambda);

  const double acceptanceProbability =
      MC_Moves::boundedExp(factorialTerm + biasNew - biasOld - system.beta * energyDifference.potentialEnergy());

  // the trial configuration has been constructed; counted before the Metropolis test
  system.mc_moves_statistics.addConstructed(move);

  if (random.uniform() >= acceptanceProbability)
  {
    return std::nullopt;
  }

  system.mc_moves_statistics.addAccepted(move);
  polarization.accept(system);

  // Nothing is created, destroyed or moved: every molecule keeps its atoms, dynamics, field and tags. The fractional
  // molecules of the old side become whole molecules in place, each leaving its slot for the end of its component
  // (descending slots per component, so that the remaining slots stay valid).
  std::vector<std::vector<std::size_t>>& activeIds =
      fractionalsAreReactants ? reaction.reactantFractionalMoleculeIds : reaction.productFractionalMoleculeIds;
  std::vector<std::size_t> promotedCount(system.components.size(), 0);
  for (std::size_t componentId = 0; componentId < activeIds.size(); ++componentId)
  {
    std::vector<std::size_t> slots = activeIds[componentId];
    std::ranges::sort(slots, std::ranges::greater());
    for (const std::size_t moleculeId : slots)
    {
      for (Atom& atom : system.spanOfMolecule(componentId, moleculeId))
      {
        atom.setScalingToInteger();
      }
      // The cell list holds copies of the atoms with their scalings, and follows every write. The move below
      // invalidates it only when the molecule changes its place: one that is at the end of its component already
      // (no whole molecules of it) stays, and a list that was current kept its fractional scalings.
      system.cellListAtomsMoved(system.spanOfMolecule(componentId, moleculeId));
      system.makeFractionalMoleculeWhole(componentId, moleculeId);
      shiftStoredFractionalIds(system, componentId, moleculeId);
    }
    promotedCount[componentId] = slots.size();
    activeIds[componentId].clear();
  }

  // the selected whole molecules sat above the slots their component lost
  for (auto& [componentId, moleculeId] : selectedMolecules)
  {
    moleculeId -= promotedCount[componentId];
  }

  // The selected whole molecules become the fractional molecules of the new side in place, each moving from its
  // position to a slot of that side (ascending positions per component, so that the remaining positions stay
  // valid). Delta flips first, so that the slots are those of the new side.
  reaction.fractionalSideIsReactants = !reaction.fractionalSideIsReactants;
  std::vector<std::vector<std::size_t>>& targetIds =
      fractionalsAreReactants ? reaction.productFractionalMoleculeIds : reaction.reactantFractionalMoleculeIds;
  std::ranges::sort(selectedMolecules);
  std::size_t selectedIndex = 0;
  for (std::size_t componentId = 0; componentId < demoteStoichiometry.size(); ++componentId)
  {
    for (std::size_t n = 0; n < demoteStoichiometry[componentId]; ++n)
    {
      const std::size_t moleculeId = selectedMolecules[selectedIndex++].second;
      const std::size_t slotIndex = system.serialReactionFractionalMoleculeIndex(reaction.id, componentId, n);
      applySerialFractionalScaling(system.spanOfMolecule(componentId, moleculeId), reaction.currentLambda,
                                   reaction.lambda.dUdlambdaGroupId);
      // (the cell list is told here as well: a molecule that is in its slot already is not moved, and a list that
      // was current kept the scalings of the whole molecule)
      system.cellListAtomsMoved(system.spanOfMolecule(componentId, moleculeId));
      system.makeWholeMoleculeFractional(componentId, moleculeId, slotIndex);
      targetIds[componentId].push_back(slotIndex);
    }
  }
  system.syncReactionFractionalMoleculeIndices();
  // the scalings changed in place: the effective pseudo-atom counts and the net charge follow
  system.computeTailCorrectionCounts();
  system.syncReactionLambdaBin(reaction);
  acceptChargedEwaldMove(system);

  return energyDifference;
}

// Boundary-crossing chemical reaction of parallel Rx/CFC (Rosch and Maginn, eq. 27). Following the
// paper, the transformation happens in place: the (nearly fully coupled) fractional molecules of the
// promoted side are turned into whole molecules, randomly selected whole molecules of the other side
// are turned into the new fractional molecules at the wrapped lambda, the nearly decoupled fractional
// molecules of the demoted side are deleted, and new nearly decoupled fractional molecules of the
// promoted side are grown. All couplings follow the staged schedule of scaling.ixx via
// Atom::setScaling: products are coupled with lambda, reactants with (1 - lambda).
[[nodiscard]] static std::optional<RunningEnergy> parallelReactionBoundaryMove(RandomNumber& random, System& system,
                                                                               Reaction& reaction, Move::Types move,
                                                                               double lambdaNew, bool forward,
                                                                               bool useCBMC) noexcept
{
  const std::vector<std::size_t>& demoteStoichiometry =
      forward ? reaction.reactantStoichiometry : reaction.productStoichiometry;
  const std::vector<std::size_t>& growStoichiometry =
      forward ? reaction.productStoichiometry : reaction.reactantStoichiometry;
  const std::vector<std::vector<std::size_t>>& promotedIds =
      forward ? reaction.productFractionalMoleculeIds : reaction.reactantFractionalMoleculeIds;
  const std::vector<std::vector<std::size_t>>& ghostIds =
      forward ? reaction.reactantFractionalMoleculeIds : reaction.productFractionalMoleculeIds;

  if (totalStoichiometry(demoteStoichiometry) == 0 || totalStoichiometry(growStoichiometry) == 0)
  {
    return std::nullopt;
  }

  // automatically rejected when there are not enough whole molecules to demote
  std::vector<std::pair<std::size_t, std::size_t>> selectedMolecules;
  if (!selectRandomIntegerMolecules(random, system, demoteStoichiometry, selectedMolecules))
  {
    return std::nullopt;
  }

  std::vector<std::pair<std::size_t, std::size_t>> ghostMolecules;
  std::vector<std::pair<std::size_t, std::size_t>> promotedMoleculeIds;
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    for (const std::size_t moleculeId : ghostIds[componentId])
    {
      ghostMolecules.emplace_back(componentId, moleculeId);
    }
    for (const std::size_t moleculeId : promotedIds[componentId])
    {
      promotedMoleculeIds.emplace_back(componentId, moleculeId);
    }
  }

  auto collectAtoms = [&system](const std::vector<std::pair<std::size_t, std::size_t>>& molecules)
  {
    std::vector<Atom> atoms;
    for (const auto& [componentId, moleculeId] : molecules)
    {
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      atoms.insert(atoms.end(), molecule.begin(), molecule.end());
    }
    return atoms;
  };
  const std::vector<Atom> promotedOldAtoms = collectAtoms(promotedMoleculeIds);
  const std::vector<Atom> ghostOldAtoms = collectAtoms(ghostMolecules);
  const std::vector<Atom> demotedOldAtoms = collectAtoms(selectedMolecules);

  // retrace of the deleted ghost fractional molecules against the unmodified old configuration; this
  // provides the Rosenbluth weight of the reverse move
  std::optional<MoleculeGroupRetraceData> retraceData =
      retraceMoleculeGroupDeletion(random, system, ghostMolecules, {}, useCBMC);
  if (!retraceData)
  {
    return std::nullopt;
  }

  // in-place transformations: promoted fractional molecules become whole; the selected whole molecules
  // become the new fractional molecules of the demoted side at the wrapped lambda
  std::vector<Atom> promotedNewAtoms = promotedOldAtoms;
  for (Atom& atom : promotedNewAtoms)
  {
    atom.setScalingToInteger();
  }
  // the promoted molecules take the full pocket radius (the demoted ones only shrink theirs)
  if (anyInsideBlockedPockets(system, promotedNewAtoms))
  {
    return std::nullopt;
  }
  // forward demotes whole reactant molecules into reactant fractionals, backward demotes products
  std::vector<Atom> demotedNewAtoms = demotedOldAtoms;
  applyLinearReactionScaling(demotedNewAtoms, forward, lambdaNew, reaction.dUdlambdaGroup(forward));

  std::vector<Atom> rescaleNewAtoms = promotedNewAtoms;
  rescaleNewAtoms.insert(rescaleNewAtoms.end(), demotedNewAtoms.begin(), demotedNewAtoms.end());
  std::vector<Atom> rescaleOldAtoms = promotedOldAtoms;
  rescaleOldAtoms.insert(rescaleOldAtoms.end(), demotedOldAtoms.begin(), demotedOldAtoms.end());

  // energy difference of the in-place transformations; the deleted ghost molecules are excluded from
  // the background because their removal is accounted for by the retrace Rosenbluth weight
  std::optional<RunningEnergy> rescaleDifference =
      computeGroupSwapEnergyDifference(system, rescaleNewAtoms, rescaleOldAtoms, false, false, ghostOldAtoms);
  if (!rescaleDifference)
  {
    return std::nullopt;
  }
  // the promoted and the demoted molecules are rescaled in place: the Ewald compensation kernels of their
  // intramolecular pairs follow the scaled Fourier term (their internal energies themselves are unscaled)
  const RunningEnergy rescaleIntraCoulomb = system.intraCoulombRescaleDifference(rescaleNewAtoms, rescaleOldAtoms);
  *rescaleDifference += rescaleIntraCoulomb;

  auto writeAtomsToSpans =
      [&system](const std::vector<std::pair<std::size_t, std::size_t>>& molecules, std::span<const Atom> source)
  {
    std::size_t offset = 0;
    for (const auto& [componentId, moleculeId] : molecules)
    {
      std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
      std::copy_n(source.begin() + static_cast<std::ptrdiff_t>(offset), molecule.size(), molecule.begin());
      // The cell list holds copies of the atoms with their scalings, and follows every write. Without this a list
      // that was current kept the old scalings under the growth of the new molecules, and one that was built
      // during the trial (by the growth, or by the induced dipoles of a polarizable force field) kept the trial
      // scalings after a rejection: the moves that followed took the energies of molecules that were not there.
      system.cellListAtomsMoved(molecule);
      offset += molecule.size();
    }
  };
  auto restoreOldScalings = [&]()
  {
    writeAtomsToSpans(promotedMoleculeIds, promotedOldAtoms);
    writeAtomsToSpans(selectedMolecules, demotedOldAtoms);
  };

  // The dU/dlambda-group charge of the atoms outside the move, for the Ewald difference below. It is the charge of
  // the tagged atoms of the system less that of the atoms the move replaces, and is taken here, while the system
  // still holds the old groups: after the write below the promoted molecules have lost their group and the
  // demoted ones have gained theirs, and the difference taken then was off by the charge of both, which went
  // into the running dU/dlambda of the net-charge term at every accepted boundary move that changed the net
  // charge.
  std::array<double, maximumNumberOfDUDlambdaGroups> externalChargeDerivative{};
  {
    std::vector<Atom> replacedAtoms = rescaleOldAtoms;
    replacedAtoms.insert(replacedAtoms.end(), ghostOldAtoms.begin(), ghostOldAtoms.end());
    externalChargeDerivative = system.ewaldMoveChargeDerivative(replacedAtoms);
  }

  // apply the new scalings in memory so that the CBMC growth of the new ghost fractional molecules
  // sees the final configuration
  writeAtomsToSpans(promotedMoleculeIds, promotedNewAtoms);
  writeAtomsToSpans(selectedMolecules, demotedNewAtoms);

  const double growScaling = forward ? lambdaNew : (1.0 - lambdaNew);
  // forward grows product-side ghost fractionals, backward grows reactant-side ones
  std::optional<MoleculeGroupGrowData> growData =
      growMoleculeGroupInsertion(random, system, growStoichiometry, ghostMolecules, growScaling, true,
                                 reaction.dUdlambdaGroup(!forward), useCBMC);
  if (!growData)
  {
    restoreOldScalings();
    return std::nullopt;
  }

  std::vector<Atom> grownAtoms;
  for (const CBMC::GrowResult& data : growData->molecules)
  {
    grownAtoms.insert(grownAtoms.end(), data.atoms.begin(), data.atoms.end());
  }

  std::vector<Atom> fullNewAtoms = rescaleNewAtoms;
  fullNewAtoms.insert(fullNewAtoms.end(), grownAtoms.begin(), grownAtoms.end());
  std::vector<Atom> fullOldAtoms = rescaleOldAtoms;
  fullOldAtoms.insert(fullOldAtoms.end(), ghostOldAtoms.begin(), ghostOldAtoms.end());

  RunningEnergy tailDifference{};
  RunningEnergy fourierDifference{};
  RunningEnergy energyDifference{};
  // Non-CBMC path: the grown ghost molecules are drawn from the ideal-gas Boltzmann distribution (and the
  // deleted ones were generated the same way), so their intra-molecular energy difference cancels against the
  // generation probabilities and is kept out of the acceptance rule; it only updates the running energies. The
  // promoted and demoted molecules keep their internal energies (the scaling is of the external energies), but
  // the Ewald compensation kernel of their intramolecular pairs follows the scaled Fourier term: that part
  // stays in the acceptance.
  RunningEnergy ghostInternalDifference{};
  if (useCBMC)
  {
    tailDifference = computeGroupSwapTailEnergyDifference(system, fullNewAtoms, fullOldAtoms);
    if (system.forceField.useCharge)
    {
      fourierDifference =
          computeChargedGroupEwaldDifference(system, fullNewAtoms, fullOldAtoms, externalChargeDerivative);
    }
    energyDifference =
        rescaleDifference.value() + (growData->energies - retraceData->energies) + tailDifference + fourierDifference;
  }
  else
  {
    std::optional<RunningEnergy> completeDifference = computeGroupSwapEnergyDifference(
        system, fullNewAtoms, fullOldAtoms, true, !system.forceField.useCharge);
    if (!completeDifference)
    {
      restoreOldScalings();
      return std::nullopt;
    }
    ghostInternalDifference =
        internalEnergyFromAtomGroups(system, grownAtoms) - internalEnergyFromAtomGroups(system, ghostOldAtoms);
    energyDifference = completeDifference.value() + ghostInternalDifference + rescaleIntraCoulomb;
    if (system.forceField.useCharge)
    {
      energyDifference +=
          computeChargedGroupEwaldDifference(system, fullNewAtoms, fullOldAtoms, externalChargeDerivative);
    }
  }

  Interactions::PolarizationTrial polarization;
  const auto polarizationChange = polarization.evaluate(system, fullNewAtoms, fullOldAtoms);
  energyDifference.polarization += polarizationChange;
  fourierDifference.polarization += polarizationChange;

  const ReactionMoveKind moveKind = forward ? ReactionMoveKind::ForwardInsert : ReactionMoveKind::BackwardDelete;
  const double equilibriumTerm = computeReactionEquilibriumLogTerm(system, reaction, moveKind);

  // one-dimensional weight function eta(lambda) of parallel Rx/CFC
  const double biasOld = serialBiasFactor(reaction.lambda, reaction.currentLambda);
  const double biasNew = serialBiasFactor(reaction.lambda, lambdaNew);

  double acceptanceProbability;
  if (useCBMC)
  {
    // grow and retrace referenced to the ideal-gas Rosenbluth weights, so that the full ideal-gas
    // partition functions q_i can be used in the acceptance rule
    const double logIdealGasGrow = logIdealGasRosenbluthWeightProduct(system, growStoichiometry);
    const double logIdealGasGhost = logIdealGasRosenbluthWeightProduct(system, demoteStoichiometry);
    // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero).
    acceptanceProbability =
        MC_Moves::boundedExp(growData->logRosenbluthWeight - logIdealGasGrow - retraceData->logRosenbluthWeight +
                 logIdealGasGhost + equilibriumTerm + biasNew - biasOld -
                 system.beta * (rescaleDifference->potentialEnergy() + tailDifference.potentialEnergy() +
                                fourierDifference.potentialEnergy()));
  }
  else
  {
    // the ghost conformations were drawn at full coupling and are fractional molecules at their lambda: the
    // change of their intramolecular Coulomb kernel with the scaling stays in the acceptance
    const double ghostIntraCoulombScaling = intraCoulombScalingFromAtomGroups(system, grownAtoms) -
                                            intraCoulombScalingFromAtomGroups(system, ghostOldAtoms);
    acceptanceProbability =
        MC_Moves::boundedExp(equilibriumTerm + biasNew - biasOld -
                 system.beta * (energyDifference.potentialEnergy() - ghostInternalDifference.potentialEnergy() +
                                ghostIntraCoulombScaling));
  }

  // the trial configuration has been constructed; counted before the Metropolis test
  system.mc_moves_statistics.addConstructed(move);

  if (random.uniform() >= acceptanceProbability)
  {
    restoreOldScalings();
    return std::nullopt;
  }

  system.mc_moves_statistics.addAccepted(move);
  polarization.accept(system);

  // The promoted and the demoted molecules were transformed in place above and keep their atoms, dynamics, field
  // and tags; only the ghost molecules leave and only the grown ones enter. The slots of the promoted side: the
  // promoted molecule leaves its slot for the end of its component and the grown ghost molecule (in slot order)
  // takes the slot, through an insertion and an exchange of the two.
  const double grownLambda = forward ? lambdaNew : (1.0 - lambdaNew);
  std::size_t grownIndex = 0;
  for (const auto& [componentId, slotIndex] : promotedMoleculeIds)
  {
    const CBMC::GrowResult& grown = growData->molecules[grownIndex++];
    std::vector<Atom> slotAtoms(grown.atoms.begin(), grown.atoms.end());
    for (Atom& atom : slotAtoms)
    {
      atom.setScalingToFractional(grownLambda, reaction.dUdlambdaGroup(!forward));
    }
    system.insertMolecule(componentId, grown.molecule, std::move(slotAtoms));
    polarization.insert(system, componentId, system.numberOfMoleculesPerComponent[componentId] - 1);
    system.swapMolecules(componentId, slotIndex, system.numberOfMoleculesPerComponent[componentId] - 1);
  }

  // The slots of the demoted side: the demoted molecule takes the slot of the ghost molecule (in slot order)
  // and the ghost is deleted from the demoted molecule's position, through an exchange of the two and a deletion
  // (descending positions per component, so that the remaining positions stay valid).
  std::vector<std::tuple<std::size_t, std::size_t, std::size_t>> demotions;  // component, position, slot
  for (std::size_t k = 0; k < selectedMolecules.size(); ++k)
  {
    demotions.emplace_back(selectedMolecules[k].first, selectedMolecules[k].second, ghostMolecules[k].second);
  }
  std::ranges::sort(demotions,
                    [](const auto& a, const auto& b)
                    {
                      if (std::get<0>(a) != std::get<0>(b))
                      {
                        return std::get<0>(a) < std::get<0>(b);
                      }
                      return std::get<1>(a) > std::get<1>(b);
                    });
  for (const auto& [componentId, moleculeId, slotIndex] : demotions)
  {
    system.swapMolecules(componentId, moleculeId, slotIndex);
    system.deleteMolecule(componentId, moleculeId, system.spanOfMolecule(componentId, moleculeId));
  }

  system.syncReactionFractionalMoleculeIndices();
  // The in-place rescaling above changed the scalings of molecules that were still counted with their old
  // scaling; rebuild the effective pseudo-atom counts of the tail corrections from the final configuration.
  system.computeTailCorrectionCounts();
  reaction.currentLambda = lambdaNew;
  system.syncReactionLambdaBin(reaction);
  acceptChargedEwaldMove(system);

  return energyDifference;
}

[[nodiscard]] std::optional<RunningEnergy> parallelReactionMove(RandomNumber& random, System& system,
                                                                Move::Types move, bool useCBMC)
{
  if (system.reactions.list.empty())
  {
    return std::nullopt;
  }

  system.mc_moves_statistics.addTrial(move);

  std::vector<Reaction*> parallelReactions;
  parallelReactions.reserve(system.reactions.list.size());
  for (Reaction& candidate : system.reactions.list)
  {
    if (candidate.reactionMove == move &&
        candidate.reactantFractionalMoleculeIds.size() == system.components.size())
    {
      parallelReactions.push_back(&candidate);
    }
  }
  if (parallelReactions.empty())
  {
    return std::nullopt;
  }

  Reaction& reaction = *parallelReactions[random.uniform_integer(0, parallelReactions.size() - 1)];

  const double lambdaOld = reaction.currentLambda;
  // the step along the lambda grid of the bias histogram
  const int numberOfBins = static_cast<int>(reaction.lambda.numberOfSamplePoints);
  const int newBinSigned = static_cast<int>(reaction.lambda.binOfLambda(lambdaOld)) +
                           reactionLambdaStepInBins(random, reaction.lambda, reaction.maximumLambdaChange);

  // boundary crossing: attempt a chemical reaction with the wrapped lambda (Rosch and Maginn). The grid has
  // 'numberOfBins' live states per reaction count, the bins 0 and numberOfBins - 1 both among them, so the bin
  // wraps by the number of bins (as in the CFCMC swap moves) and not by the lambda period numberOfBins - 1:
  // a step +d out of the last bin lands in bin d - 1, and the step -d from there crosses back into the last bin.
  // Wrapped by numberOfBins - 1 the step back would end in bin 0 of the same reaction count, and the crossing
  // had no reverse.
  if (newBinSigned >= numberOfBins)
  {
    return parallelReactionBoundaryMove(random, system, reaction, move,
                                        static_cast<double>(newBinSigned - numberOfBins) * reaction.lambda.delta,
                                        true, useCBMC);
  }
  if (newBinSigned < 0)
  {
    return parallelReactionBoundaryMove(random, system, reaction, move,
                                        static_cast<double>(newBinSigned + numberOfBins) * reaction.lambda.delta,
                                        false, useCBMC);
  }
  const double lambdaNew = static_cast<double>(newBinSigned) * reaction.lambda.delta;

  // lambda change within [0, 1] (Rosch and Maginn, eq. 26)
  const double biasOld = serialBiasFactor(reaction.lambda, lambdaOld);
  const double biasNew = serialBiasFactor(reaction.lambda, lambdaNew);

  // energy difference of rescaling all reaction fractional molecules to the new lambda:
  // reactants are coupled with (1 - lambda), products with lambda
  Interactions::PolarizationTrial polarization;
  std::optional<RunningEnergy> scalingDifference = RunningEnergy{};
  bool rescaled = false;
  {
    std::vector<Atom> oldAtoms;
    std::vector<Atom> newAtoms;
    for (std::size_t componentId = 0; componentId < reaction.reactantFractionalMoleculeIds.size(); ++componentId)
    {
      for (const std::size_t moleculeId : reaction.reactantFractionalMoleculeIds[componentId])
      {
        std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
        oldAtoms.insert(oldAtoms.end(), molecule.begin(), molecule.end());
        std::vector<Atom> trialMolecule(molecule.begin(), molecule.end());
        applyLinearReactionScaling(trialMolecule, true, lambdaNew, reaction.dUdlambdaGroup(true));
        newAtoms.insert(newAtoms.end(), trialMolecule.begin(), trialMolecule.end());
      }
      for (const std::size_t moleculeId : reaction.productFractionalMoleculeIds[componentId])
      {
        std::span<Atom> molecule = system.spanOfMolecule(componentId, moleculeId);
        oldAtoms.insert(oldAtoms.end(), molecule.begin(), molecule.end());
        std::vector<Atom> trialMolecule(molecule.begin(), molecule.end());
        applyLinearReactionScaling(trialMolecule, false, lambdaNew, reaction.dUdlambdaGroup(false));
        newAtoms.insert(newAtoms.end(), trialMolecule.begin(), trialMolecule.end());
      }
    }

    if (!oldAtoms.empty())
    {
      // reactants and products are coupled in opposite directions: one side always grows its pocket radius
      if (anyInsideBlockedPockets(system, newAtoms))
      {
        return std::nullopt;
      }

      scalingDifference = computeGroupSwapEnergyDifference(system, newAtoms, oldAtoms, true, true);
      if (!scalingDifference)
      {
        return std::nullopt;
      }
      // the fractional molecules are rescaled in place: their intramolecular Coulomb kernels change with the
      // Fourier term
      *scalingDifference += system.intraCoulombRescaleDifference(newAtoms, oldAtoms);
      scalingDifference->polarization += polarization.evaluate(system, newAtoms, oldAtoms);
      rescaled = true;
    }
  }

  const double acceptanceProbability =
      MC_Moves::boundedExp(-system.beta * scalingDifference->potentialEnergy() + biasNew - biasOld);

  // the trial configuration has been constructed; counted before the Metropolis test
  system.mc_moves_statistics.addConstructed(move);

  if (random.uniform() >= acceptanceProbability)
  {
    return std::nullopt;
  }

  system.mc_moves_statistics.addAccepted(move);
  polarization.accept(system);

  // (only where the trial structure factor was computed: a reaction without fractional molecules rescales nothing,
  // and the exchange took the structure factor of an earlier trial for the accepted one)
  if (rescaled) Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  setReactionFractionalScaling(system, reaction, lambdaNew);
  // the effective (scaling-weighted) pseudo-atom counts used by the tail corrections follow the new lambda
  system.computeTailCorrectionCounts();
  reaction.currentLambda = lambdaNew;
  system.syncReactionLambdaBin(reaction);

  return scalingDifference;
}

}  // namespace MC_Moves::ReactionCommon
