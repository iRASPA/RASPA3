module;

module system;

import std;

import randomnumbers;
import atom;
import component;
import reaction;
import reactions;
import mc_moves_move_types;
import mc_moves_probabilities;
import property_lambda_probability_histogram;
import running_energy;
import forcefield;
import simulationbox;
import framework;
import cbmc;
import cbmc_external_energy;
import interpolation_energy_grid;
import interactions_external_field;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_polarization;
import scaling;

// System fractional molecules: CFCMC slots, lambda histograms, and reaction bookkeeping.

[[nodiscard]] std::optional<RunningEnergy> conventionalReactionInitializationEnergy(
    System& system, std::size_t componentId, std::span<const Atom> atoms) noexcept
{
  std::optional<RunningEnergy> external = Interactions::computeExternalFieldEnergyDifference(
      system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid, atoms,
      {});
  std::optional<RunningEnergy> framework = Interactions::computeFrameworkMoleculeEnergyDifference(
      system.forceField, system.simulationBox, system.interpolationGrids, system.framework, system.frameworkCellList(),
      system.spanOfFrameworkAtoms(), atoms, {});
  std::optional<RunningEnergy> intermolecular = Interactions::computeInterMolecularEnergyDifference(
      system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), atoms, {});
  if (!external || !framework || !intermolecular)
  {
    return std::nullopt;
  }
  return external.value() + framework.value() + intermolecular.value() +
         system.components[componentId].intraMolecularPotentials.computeInternalEnergies(system.forceField, system.simulationBox, atoms);
}

// The fractional molecules created so far sit in the system decoupled (or nearly so) and are invisible to
// the overlap check of the next candidate; 'placed' holds their copies at full coupling, and a candidate
// (itself at full coupling) that overlaps one of them is grown again.
[[nodiscard]] static bool overlapsPlacedFractionalMolecules(const System& system, std::span<const Atom> placed,
                                                            std::span<const Atom> candidate) noexcept
{
  if (placed.empty()) return false;
  const std::optional<RunningEnergy> energy = Interactions::computeInterMolecularEnergyDifference(
      system.forceField, system.simulationBox, placed, candidate, {});
  return !energy.has_value() || energy->potentialEnergy() > system.forceField.energyOverlapCriteria;
}

static void appendAtFullCoupling(std::vector<Atom>& placed, std::span<const Atom> atoms)
{
  for (Atom atom : atoms)
  {
    atom.setScaling(1.0);
    placed.push_back(atom);
  }
}

// Whether the component pins the given lambda coordinate at a fixed bin (fixed-lambda
// thermodynamic integration, "SimulationType": "ThermodynamicIntegration"). The corresponding
// fractional molecules then exist without any lambda-changing move being enabled.
static bool pinsFixedLambda(const Component &component, Component::FixedLambdaCoordinate coordinate)
{
  return component.fixedLambdaBin.has_value() && component.fixedLambdaCoordinate == coordinate;
}

// The drivers of thermodynamic integration pin the lambda of one component and have no biasing: a component of the bath
// with a move of its own fractional molecule has a lambda that is walked without its bias being built or its histogram
// being kept, and that takes part in no average at lambda = 1. The input was accepted, and the integrand was that of a
// bath with a partly coupled molecule in it. (In the bath the moves that insert whole molecules do the same.)
void System::requireWithoutLambdaMoves(std::span<const System> systems, std::string_view driver)
{
  using enum Move::Types;
  static constexpr std::array lambdaMoves{SwapCFCMC,
                                          SwapCBCFCMC,
                                          WidomCFCMC,
                                          WidomCBCFCMC,
                                          GibbsSwapCFCMC,
                                          GibbsSwapCBCFCMC,
                                          GibbsConventionalCFCMC,
                                          GibbsConventionalCBCFCMC,
                                          PairSwapCFCMC,
                                          PairSwapCBCFCMC,
                                          GroupSwapCFCMC,
                                          GroupSwapCBCFCMC,
                                          ReactionCFCMC,
                                          ReactionCBCFCMC,
                                          ReactionConventionalCFCMC,
                                          ReactionConventionalCBCFCMC};
  for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
  {
    const System &system = systems[systemId];
    const auto check = [&](const MCMoveProbabilities &moves, const std::string &owner)
    {
      for (const Move::Types move : lambdaMoves)
      {
        if (moves.getProbability(move) > 0.0)
        {
          throw std::runtime_error(std::format(
              "[{}]: the move '{}' of {} (system {}) changes the lambda of a fractional molecule, and this driver "
              "keeps the one lambda it has pinned and has no biasing for another; use a move without a fractional "
              "molecule (such as 'SwapProbability' or 'SwapCBMCProbability')\n",
              driver, Move::moveNames[std::to_underlying(move)], owner, systemId));
        }
      }
    };
    check(system.mc_moves_probabilities, "the system");
    for (const Component &component : system.components)
    {
      check(component.mc_moves_probabilities, std::format("component '{}'", component.name));
    }
  }
}

std::optional<std::string> System::missingFractionalMoleculeReason() const
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    const MCMoveProbabilities &moves = components[i].mc_moves_probabilities;
    auto enabled = [&](Move::Types move) { return moves.getProbability(move) > 0.0; };
    const bool missingGC = (enabled(Move::Types::SwapCFCMC) || enabled(Move::Types::WidomCFCMC) ||
                            enabled(Move::Types::SwapCBCFCMC) || enabled(Move::Types::WidomCBCFCMC)) &&
                           numberOfGCFractionalMoleculesPerComponent_CFCMC[i] == 0;
    const bool missingGibbsSwap = (enabled(Move::Types::GibbsSwapCFCMC) || enabled(Move::Types::GibbsSwapCBCFCMC)) &&
                                  numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[i] == 0;
    const bool missingGibbs =
        (enabled(Move::Types::GibbsConventionalCFCMC) || enabled(Move::Types::GibbsConventionalCBCFCMC)) &&
        numberOfGibbsFractionalMoleculesPerComponent_CFCMC[i] == 0;
    // the pair and group moves: the slots of the component that drives the move and of its partners
    const bool missingPair =
        (enabled(Move::Types::PairSwapCFCMC) && numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[i] == 0) ||
        (enabled(Move::Types::PairSwapCBCFCMC) && numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[i] == 0);
    const auto missingAmong = [&](const std::vector<std::size_t> &counts, std::span<const std::size_t> partners)
    {
      return counts[i] == 0 || std::ranges::any_of(partners, [&](std::size_t partner)
                                                   { return partner >= components.size() || counts[partner] == 0; });
    };
    const std::vector<std::size_t> pairPartner =
        components[i].pairComponentId.has_value() ? std::vector<std::size_t>{components[i].pairComponentId.value()}
                                                  : std::vector<std::size_t>{};
    const bool missingPairPartner =
        (enabled(Move::Types::PairSwapCFCMC) &&
         missingAmong(numberOfPairSwapFractionalMoleculesPerComponent_CFCMC, pairPartner)) ||
        (enabled(Move::Types::PairSwapCBCFCMC) &&
         missingAmong(numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC, pairPartner));
    const bool missingGroup =
        (enabled(Move::Types::GroupSwapCFCMC) &&
         missingAmong(numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC, components[i].groupComponentIds)) ||
        (enabled(Move::Types::GroupSwapCBCFCMC) &&
         missingAmong(numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC, components[i].groupComponentIds));
    if (missingGC || missingGibbsSwap || missingGibbs || missingPair || missingPairPartner || missingGroup)
    {
      return std::format(
          "component '{}' enables a fractional-molecule (CFCMC) move, but the system was built without its "
          "fractional molecule: set the move probabilities of a component before the system is created",
          components[i].name);
    }
  }
  // the reaction moves: the fractional molecules of every participant of every reaction, as
  // 'precomputeReactionFractionalLayout' lays them out for the moves that are enabled now
  const bool useSerial = usesSerialReactionCFCMC();
  const bool useParallel = usesParallelReactionCFCMC();
  for (std::size_t reactionId = 0; (useSerial || useParallel) && reactionId < reactions.list.size(); ++reactionId)
  {
    const Reaction &reaction = reactions.list[reactionId];
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (componentId >= reaction.reactantStoichiometry.size() || componentId >= reaction.productStoichiometry.size())
        continue;
      std::size_t count = 0;
      if (reaction.isSerialRxCFC() && useSerial)
        count = std::max(reaction.reactantStoichiometry[componentId], reaction.productStoichiometry[componentId]);
      else if (reaction.isParallelRxCFC() && useParallel)
        count = reaction.reactantStoichiometry[componentId] + reaction.productStoichiometry[componentId];
      const bool laidOut = reactionId < numberOfReactionFractionalMoleculesPerComponent_CFCMC.size() &&
                           componentId < numberOfReactionFractionalMoleculesPerComponent_CFCMC[reactionId].size() &&
                           numberOfReactionFractionalMoleculesPerComponent_CFCMC[reactionId][componentId] >= count;
      if (count > 0 && !laidOut)
      {
        return std::format(
            "reaction {} enables a fractional-molecule (CFCMC) reaction move, but the system was built without "
            "the fractional molecules of component '{}': set the reaction moves before the system is created",
            reactionId, components[componentId].name);
      }
    }
  }
  return std::nullopt;
}

void System::determineFractionalComponents()
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    numberOfFractionalMoleculesPerComponent[i] = 0;
    numberOfGCFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfPairGCFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfGibbsFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC[i] = 0;
    numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC[i] = 0;

    // fixed-lambda thermodynamic integration pins a fractional molecule in the GC slot without
    // any lambda-changing move being enabled.
    // The CFCMC and the CB/CFCMC swaps (and their Widom moves) are two ways of moving along the one coordinate
    // 'lambdaGC' of the component: they share its fractional molecule, as GibbsSwapCFCMC and GibbsSwapCBCFCMC
    // share theirs. With both enabled each used to get a molecule of its own while reading and writing the same
    // 'lambdaGC.currentBin': one move left its molecule coupled at lambda > 0, the other put the bin back to
    // zero for a molecule at scaling zero, and what was then sampled as an integer state at lambda = 0 carried
    // the interactions of the first.
    const bool needsGCSlot = components[i].mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
                             components[i].mc_moves_probabilities.getProbability(Move::Types::WidomCFCMC) > 0.0 ||
                             components[i].mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0 ||
                             components[i].mc_moves_probabilities.getProbability(Move::Types::WidomCBCFCMC) > 0.0 ||
                             pinsFixedLambda(components[i], Component::FixedLambdaCoordinate::GC);
    if (needsGCSlot)
    {
      numberOfGCFractionalMoleculesPerComponent_CFCMC[i] = 1;
      components[i].hasFractionalMolecule = true;
    }

    if (components[i].mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCFCMC) > 0.0 ||
        components[i].mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCBCFCMC) > 0.0)
    {
      // The Gibbs swap moves along 'lambdaGC' too, with a fractional molecule that is in one of the two boxes.
      // Next to a grand-canonical CFCMC swap the component had two fractional molecules on the one bin and the
      // one bias: after either move changed the bin the other's molecule kept the scaling of the old one.
      if (needsGCSlot)
      {
        throw std::runtime_error(std::format(
            "[System]: component '{}' enables both a grand-canonical CFCMC swap (or a fixed lambda) and a Gibbs "
            "CFCMC swap; both move along the same lambda of the component and can not be combined.\n",
            components[i].name));
      }
      numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[i] = 1;
      components[i].hasFractionalMolecule = true;
    }

    if (components[i].mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCFCMC) > 0.0 ||
        components[i].mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCBCFCMC) > 0.0)
    {
      numberOfGibbsFractionalMoleculesPerComponent_CFCMC[i] = 1;
      components[i].hasFractionalMolecule = true;
    }
  }

  // ion-pair CFCMC moves need a fractional molecule on both components of the pair
  // (done in a separate pass because a component allocates the slot of its pair partner)
  //
  // A component holds one pair fractional molecule of each kind, and the pair moves address it as sub-slot 0. Two
  // pairs through one component (NaCl and KCl sharing one Cl component) would rescale, insert and delete the same
  // fractional molecule at two lambdas: the system is refused, each pair takes a component of its own.
  std::vector<std::optional<std::size_t>> pairSlotOwner(components.size());
  std::vector<std::optional<std::size_t>> pairCBSlotOwner(components.size());
  const auto claimPairSlot = [&](std::vector<std::optional<std::size_t>>& owner, std::size_t member,
                                 std::size_t driver, std::string_view move)
  {
    if (owner[member].has_value() && owner[member].value() != driver)
    {
      throw std::runtime_error(std::format(
          "[System]: component '{}' is in the {} pairs of both '{}' and '{}'; the pairs would share its one "
          "fractional molecule. Give each pair a component of its own (the same molecule defined twice).\n",
          components[member].name, move, components[owner[member].value()].name, components[driver].name));
    }
    owner[member] = driver;
  };
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (!components[i].pairComponentId.has_value() || components[i].pairComponentId.value() >= components.size())
    {
      continue;
    }
    const std::size_t partner = components[i].pairComponentId.value();
    if (partner == i)
    {
      continue;
    }
    const bool wantsPairSwap = components[i].mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
                               pinsFixedLambda(components[i], Component::FixedLambdaCoordinate::PairSwap);
    const bool wantsPairSwapCB = components[i].mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0;

    // The pair moves along the lambda of its lower-index member, and only that member performs the move. With
    // the probability on both members the higher one used to claim the slots as a second driver, which was
    // refused as two pairs sharing a fractional molecule; with the probability on the higher member alone the
    // slots were made and the move never ran. The higher member is now a second mention of the same pair, and
    // on its own it is refused by name. That holds for the pair swaps of whole molecules as well: named on the
    // higher member alone they returned at once, and a salt that was to be exchanged was never inserted.
    if (i > partner)
    {
      const bool lowerDrives =
          components[partner].pairComponentId.has_value() && components[partner].pairComponentId.value() == i;
      const bool lowerWantsPairSwap =
          lowerDrives && (components[partner].mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
                          pinsFixedLambda(components[partner], Component::FixedLambdaCoordinate::PairSwap));
      const bool lowerWantsPairSwapCB =
          lowerDrives && components[partner].mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0;
      const auto inert = [&](Move::Types move)
      {
        return components[i].mc_moves_probabilities.getProbability(move) > 0.0 &&
               !(lowerDrives && components[partner].mc_moves_probabilities.getProbability(move) > 0.0);
      };
      if ((wantsPairSwap && !lowerWantsPairSwap) || (wantsPairSwapCB && !lowerWantsPairSwapCB) ||
          inert(Move::Types::PairSwap) || inert(Move::Types::PairSwapCBMC))
      {
        throw std::runtime_error(std::format(
            "[System]: component '{}' enables a pair swap with '{}', but the pair is moved by its first "
            "(lowest-index) component: set 'PairComponent' and the pair-swap probability on '{}'.\n",
            components[i].name, components[partner].name, components[partner].name));
      }
      continue;
    }

    if (wantsPairSwap)
    {
      claimPairSlot(pairSlotOwner, i, i, "PairSwapCFCMC");
      claimPairSlot(pairSlotOwner, partner, i, "PairSwapCFCMC");
      numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[i] = 1;
      numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[partner] = 1;
      components[i].hasFractionalMolecule = true;
      components[partner].hasFractionalMolecule = true;
    }

    if (wantsPairSwapCB)
    {
      claimPairSlot(pairCBSlotOwner, i, i, "PairSwapCBCFCMC");
      claimPairSlot(pairCBSlotOwner, partner, i, "PairSwapCBCFCMC");
      numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[i] = 1;
      numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[partner] = 1;
      components[i].hasFractionalMolecule = true;
      components[partner].hasFractionalMolecule = true;
    }
  }

  // group CFCMC moves need one fractional molecule for the central component plus one per satellite
  // occurrence (a component occurring twice among the satellites, e.g. Cl of CaCl2, gets two slots)
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (components[i].groupComponentIds.empty())
    {
      continue;
    }

    if (components[i].mc_moves_probabilities.getProbability(Move::Types::GroupSwapCFCMC) > 0.0 ||
        pinsFixedLambda(components[i], Component::FixedLambdaCoordinate::GroupSwap))
    {
      numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC[i] += 1;
      components[i].hasFractionalMolecule = true;
      for (std::size_t satelliteComponentId : components[i].groupComponentIds)
      {
        if (satelliteComponentId < components.size())
        {
          numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC[satelliteComponentId] += 1;
          components[satelliteComponentId].hasFractionalMolecule = true;
        }
      }
    }

    if (components[i].mc_moves_probabilities.getProbability(Move::Types::GroupSwapCBCFCMC) > 0.0)
    {
      numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC[i] += 1;
      components[i].hasFractionalMolecule = true;
      for (std::size_t satelliteComponentId : components[i].groupComponentIds)
      {
        if (satelliteComponentId < components.size())
        {
          numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC[satelliteComponentId] += 1;
          components[satelliteComponentId].hasFractionalMolecule = true;
        }
      }
    }
  }

  numberOfReactionFractionalMoleculesPerComponent_CFCMC.assign(
      reactions.list.size(), std::vector<std::size_t>(components.size(), 0));
}

std::size_t System::indexOfGCFractionalMoleculesPerComponent_CFCMC(
    [[maybe_unused]] std::size_t selectedComponent) const noexcept
{
  return 0;
}

std::size_t System::indexOfPairGCFractionalMoleculesPerComponent_CFCMC(std::size_t selectedComponent) const noexcept
{
  return numberOfGCFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(std::size_t selectedComponent) const noexcept
{
  return numberOfGCFractionalMoleculesPerComponent_CFCMC[selectedComponent] +
         numberOfPairGCFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(std::size_t selectedComponent) const noexcept
{
  return indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(std::size_t selectedComponent) const noexcept
{
  return indexOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(
    std::size_t selectedComponent) const noexcept
{
  return indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(std::size_t selectedComponent) const noexcept
{
  return indexOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfParallelReactionFractionalMoleculesPerComponent_CFCMC(
    std::size_t selectedComponent) const noexcept
{
  return indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

std::size_t System::indexOfSerialReactionFractionalMoleculesPerComponent_CFCMC(
    std::size_t selectedComponent) const noexcept
{
  return indexOfParallelReactionFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC[selectedComponent];
}

// The serial-reaction fractional molecules physically present for a component: the active side of every
// serial reaction (numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC is the capacity, the larger
// side of each reaction, and overstates the count whenever the two sides differ).
std::size_t System::numberOfPresentSerialReactionFractionalMolecules(std::size_t selectedComponent) const noexcept
{
  if (!usesSerialReactionCFCMC()) return 0uz;
  std::size_t count = 0uz;
  for (std::size_t r = 0; r < reactions.list.size(); ++r)
  {
    const Reaction& reaction = reactions.list[r];
    if (!reaction.isSerialRxCFC() || r >= numberOfReactionFractionalMoleculesPerComponent_CFCMC.size() ||
        numberOfReactionFractionalMoleculesPerComponent_CFCMC[r][selectedComponent] == 0)
    {
      continue;
    }
    count += reaction.fractionalSideIsReactants ? reaction.reactantStoichiometry[selectedComponent]
                                                : reaction.productStoichiometry[selectedComponent];
  }
  return count;
}

std::size_t System::indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(
    std::size_t selectedComponent) const noexcept
{
  // the region follows the serial-reaction molecules that are present, not the capacity: with a capacity
  // offset the Gibbs-conventional slot pointed past the fractional molecules into the integer ones
  // whenever a serial reaction's two sides differ in stoichiometry
  return indexOfSerialReactionFractionalMoleculesPerComponent_CFCMC(selectedComponent) +
         numberOfPresentSerialReactionFractionalMolecules(selectedComponent);
}

std::size_t System::indexOfFractionalMoleculeForMove(Move::Types move, std::size_t selectedComponent,
                                                     std::size_t subIndex) const noexcept
{
  switch (move)
  {
    case Move::Types::SwapCFCMC:
    case Move::Types::WidomCFCMC:
    case Move::Types::SwapCBCFCMC:
    case Move::Types::WidomCBCFCMC:
      // one molecule for the coordinate 'lambdaGC', whichever of the moves changes it (a restart of a run with
      // the CB move alone has its molecule in the same first slot, counted in the other array)
      return indexOfGCFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::PairSwapCFCMC:
      return indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::PairSwapCBCFCMC:
      return indexOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::GroupSwapCFCMC:
      return indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::GroupSwapCBCFCMC:
      return indexOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::GibbsSwapCFCMC:
    case Move::Types::GibbsSwapCBCFCMC:
      return indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    case Move::Types::GibbsConventionalCFCMC:
    case Move::Types::GibbsConventionalCBCFCMC:
      return indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
    default:
      return indexOfGCFractionalMoleculesPerComponent_CFCMC(selectedComponent) + subIndex;
  }
}

std::size_t System::parallelReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                            bool isProduct, std::size_t localIndex) const noexcept
{
  std::size_t index = indexOfParallelReactionFractionalMoleculesPerComponent_CFCMC(componentId);
  for (std::size_t r = 0; r < reactionId; ++r)
  {
    if (!reactions.list[r].isParallelRxCFC())
    {
      continue;
    }
    index += reactions.list[r].reactantStoichiometry[componentId] +
             reactions.list[r].productStoichiometry[componentId];
  }

  const Reaction& reaction = reactions.list[reactionId];
  if (isProduct)
  {
    index += reaction.reactantStoichiometry[componentId] + localIndex;
  }
  else
  {
    index += localIndex;
  }
  return index;
}

std::size_t System::serialReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                          std::size_t localIndex) const noexcept
{
  // the number of physically present serial-reaction fractional molecules depends on which side of
  // each reaction is currently fractional, so the offset must use the active-side stoichiometry
  std::size_t index = indexOfSerialReactionFractionalMoleculesPerComponent_CFCMC(componentId);
  for (std::size_t r = 0; r < reactionId; ++r)
  {
    const Reaction& reaction = reactions.list[r];
    if (!reaction.isSerialRxCFC() || numberOfReactionFractionalMoleculesPerComponent_CFCMC[r][componentId] == 0)
    {
      continue;
    }
    index += reaction.fractionalSideIsReactants ? reaction.reactantStoichiometry[componentId]
                                                : reaction.productStoichiometry[componentId];
  }
  return index + localIndex;
}

void System::precomputeReactionFractionalLayout() noexcept
{
  numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC.assign(components.size(), 0);
  numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC.assign(components.size(), 0);
  numberOfReactionFractionalMoleculesPerComponent_CFCMC.assign(
      reactions.list.size(), std::vector<std::size_t>(components.size(), 0));

  const bool useSerial = usesSerialReactionCFCMC();
  const bool useParallel = usesParallelReactionCFCMC();

  if (!useParallel && !useSerial)
  {
    return;
  }

  for (std::size_t reactionId = 0; reactionId < reactions.list.size(); ++reactionId)
  {
    const Reaction& reaction = reactions.list[reactionId];
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (reaction.isSerialRxCFC())
      {
        if (!useSerial)
        {
          continue;
        }
        const std::size_t count = std::max(reaction.reactantStoichiometry[componentId],
                                           reaction.productStoichiometry[componentId]);
        numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC[componentId] += count;
        numberOfReactionFractionalMoleculesPerComponent_CFCMC[reactionId][componentId] = count;
      }
      else if (reaction.isParallelRxCFC())
      {
        if (!useParallel)
        {
          continue;
        }
        const std::size_t count = reaction.reactantStoichiometry[componentId] +
                                  reaction.productStoichiometry[componentId];
        numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC[componentId] += count;
        numberOfReactionFractionalMoleculesPerComponent_CFCMC[reactionId][componentId] = count;
      }
    }
  }
}

void System::syncReactionFractionalMoleculeIndices() noexcept
{
  const bool useSerial = usesSerialReactionCFCMC();
  const bool useParallel = usesParallelReactionCFCMC();
  for (std::size_t reactionId = 0; reactionId < reactions.list.size(); ++reactionId)
  {
    Reaction& reaction = reactions.list[reactionId];
    reaction.reactantFractionalMoleculeIds.assign(components.size(), {});
    reaction.productFractionalMoleculeIds.assign(components.size(), {});

    if (reaction.isSerialRxCFC() && useSerial)
    {
      std::vector<std::vector<std::size_t>>& activeIds =
          reaction.fractionalSideIsReactants ? reaction.reactantFractionalMoleculeIds
                                           : reaction.productFractionalMoleculeIds;
      const std::vector<std::size_t>& stoichiometry =
          reaction.fractionalSideIsReactants ? reaction.reactantStoichiometry : reaction.productStoichiometry;
      for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
      {
        for (std::size_t k = 0; k < stoichiometry[componentId]; ++k)
        {
          activeIds[componentId].push_back(serialReactionFractionalMoleculeIndex(reactionId, componentId, k));
        }
      }
      continue;
    }

    if (!reaction.isParallelRxCFC() || !useParallel)
    {
      continue;
    }

    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      for (std::size_t k = 0; k < reaction.reactantStoichiometry[componentId]; ++k)
      {
        reaction.reactantFractionalMoleculeIds[componentId].push_back(
            parallelReactionFractionalMoleculeIndex(reactionId, componentId, false, k));
      }
      for (std::size_t k = 0; k < reaction.productStoichiometry[componentId]; ++k)
      {
        reaction.productFractionalMoleculeIds[componentId].push_back(
            parallelReactionFractionalMoleculeIndex(reactionId, componentId, true, k));
      }
    }
  }
}

bool System::usesReactionConventionalCFCMC() const noexcept
{
  return usesParallelReactionCFCMC() || usesSerialReactionCFCMC();
}

bool System::usesParallelReactionCFCMC() const noexcept
{
  return mc_moves_probabilities.getProbability(Move::Types::ReactionConventionalCFCMC) > 0.0 ||
         mc_moves_probabilities.getProbability(Move::Types::ReactionConventionalCBCFCMC) > 0.0;
}

bool System::usesSerialReactionCFCMC() const noexcept
{
  return mc_moves_probabilities.getProbability(Move::Types::ReactionCFCMC) > 0.0 ||
         mc_moves_probabilities.getProbability(Move::Types::ReactionCBCFCMC) > 0.0;
}

bool System::usesGibbsSwapCFCMC() const noexcept
{
  for (const Component& component : components)
  {
    if (component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCBCFCMC) > 0.0)
    {
      return true;
    }
  }
  return false;
}

bool System::usesGibbsConventionalCFCMC() const noexcept
{
  for (const Component& component : components)
  {
    if (component.mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCBCFCMC) > 0.0)
    {
      return true;
    }
  }
  return false;
}

void System::initializeGibbsConventionalFractionalMolecules(bool complementaryBox) noexcept
{
  if (!usesGibbsConventionalCFCMC())
  {
    return;
  }

  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (numberOfGibbsFractionalMoleculesPerComponent_CFCMC[componentId] == 0)
    {
      continue;
    }

    const std::size_t fractionalMoleculeIndex =
        indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(componentId);
    std::span<Atom> fractionalMolecule = spanOfMolecule(componentId, fractionalMoleculeIndex);
    const std::uint8_t groupId = components[componentId].lambdaGibbs.dUdlambdaGroupId;
    PropertyLambdaProbabilityHistogram& lambdaGibbs = components[componentId].lambdaGibbs;

    // The two fractional molecules of a conventional Gibbs transfer share one lambda: lambda_A + lambda_B = 1, in
    // grid points bin_A + bin_B = points - 1. The first box starts at the middle grid point, the other box at the
    // complementary one (they coincide at 1/2 for an odd number of points only); the atoms carry the lambda of the
    // grid point, not a 1/2 that may lie between two points. A grid of a single point has the lambda of that point
    // (zero: every step of the move is then a crossing that transfers a whole molecule, and both fractional
    // molecules stay switched off); at 1/2 the two molecules were half a molecule each, which the first step of
    // the move, reading its lambdas from the grid, switched off without counting it.
    const std::size_t lastBin = std::max(lambdaGibbs.numberOfSamplePoints, 1uz) - 1;
    lambdaGibbs.setCurrentBin(complementaryBox ? lastBin - lastBin / 2 : lastBin / 2);
    const double lambda = lambdaGibbs.lambdaValue();
    for (Atom& atom : fractionalMolecule)
    {
      atom.setScalingToFractional(lambda, groupId);
    }
  }
  // the fractional molecules were created switched off: the effective pseudo-atom counts of the tail corrections and
  // the net charge (refreshed with them) follow their scaling; so do the copies of the atoms in the cell list, which
  // held them at the scaling they were created with
  computeTailCorrectionCounts();
  moleculeCellList.invalidate();
}

// Fixed-lambda thermodynamic integration: pin the fractional molecule(s) of each component with a
// 'fixedLambdaBin' at lambda = bin * delta. Depending on the pinned coordinate this is the single
// GC fractional molecule, both molecules of an ion-pair, or all members of a CFCMC group. The bin
// never changes during the simulation, so all dU/dlambda samples accumulate in this single bin.
void System::initializeFixedLambdaFractionalMolecules()
{
  auto rescale = [this](std::size_t componentId, std::size_t slotIndex, double lambda, std::uint8_t groupId)
  {
    std::span<Atom> molecule = spanOfMolecule(componentId, slotIndex);
    for (Atom& atom : molecule)
    {
      atom.setScalingToFractional(lambda, groupId);
    }

    // The slot was created switched off ('createInitialMolecules' grows every fractional molecule at scaling
    // zero, where it feels nothing, the pockets included), or pinned before at a smaller lambda: at the
    // pinned lambda the molecule may lie inside a blocked pocket, or overlap with the framework or another
    // molecule (above lambda = 0.5 the soft core is gone and the overlap is the full repulsion). Grow it anew at
    // that scaling; the grow filters every trial position against the pockets and refuses overlaps, so the result
    // needs no further check.
    const Component& component = components[componentId];
    if (!insideBlockedPockets(component, molecule) &&
        CBMC::computeExternalNonOverlappingEnergy(makeGrowContext(CBMC::CutOffMode::Full), component, molecule)
            .has_value())
    {
      return;
    }

    RandomNumber random(1200 + componentId + slotIndex);
    const std::size_t globalMoleculeIndex = moleculeIndexOfComponent(componentId, slotIndex);
    const CBMC::NewMoleculeIdentity identity{.componentId = componentId,
                                             .moleculeId = globalMoleculeIndex,
                                             .scaling = lambda,
                                             .groupId = groupId,
                                             .isFractional = true};

    // The molecule is regrown under its own id, so it is excluded from its own background by the grow. Retried until
    // it is placed, but not for ever (as 'createInitialMolecules'): a solute pinned at a lambda that fits nowhere in
    // a dense or narrow pore kept the start of the run in this loop.
    constexpr std::size_t maximumNumberOfAttempts = 1'000'000uz;
    std::optional<CBMC::GrowResult> growData = std::nullopt;
    for (std::size_t attempt = 0uz;
         !growData.has_value() || growData->energies.potentialEnergy() > forceField.energyOverlapCriteria; ++attempt)
    {
      if (attempt == maximumNumberOfAttempts)
      {
        throw std::runtime_error(std::format(
            "[System]: no room was found for the fractional molecule of component '{}' at its fixed lambda {} in {} "
            "attempts\n",
            component.name, lambda, maximumNumberOfAttempts));
      }
      growData = CBMC::growNewMolecule(
          random,
          makeGrowContext(CBMC::CutOffMode::Full)
              .withChainScheme(CBMC::ChainScheme::ConfigurationalBias)
              .forPlacement(),
          component, identity);
    }

    std::copy(growData->atoms.begin(), growData->atoms.end(), molecule.begin());
    for (Atom& atom : molecule)
    {
      atom.setScalingToFractional(lambda, groupId);
    }
    // the grown record carries the centre of mass and orientation; the atom range is refilled below
    moleculeData[globalMoleculeIndex] = growData->molecule;
    updateMoleculeAtomInformation();
  };

  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    Component& component = components[componentId];
    if (!component.fixedLambdaBin.has_value())
    {
      continue;
    }

    PropertyLambdaProbabilityHistogram& histogram = component.fixedLambdaHistogram();
    histogram.setCurrentBin(component.fixedLambdaBin.value());
    const double lambda = histogram.lambdaValue();

    forEachFixedLambdaMolecule(componentId, [&](std::size_t member, std::size_t slot)
                               { rescale(member, slot, lambda, histogram.dUdlambdaGroupId); });
  }
  // the pinned scalings and group ids of the slots: the copies of their atoms in the cell list held the switched-off
  // ones they were created with, and the effective pseudo-atom counts of the tail corrections (and the net charge
  // refreshed with them) were those of the switched-off slots, as the other initializers of the fractional
  // molecules recount them
  computeTailCorrectionCounts();
  moleculeCellList.invalidate();
}

// Serial Gibbs CFCMC: only the system that owns the active fractional molecule contributes dUdlambda.
// Fractional molecules in inactive systems are switched off (lambda=0) and must have groupId=0,
// otherwise the soft-core derivative still yields a spurious dUdlambda contribution.
void System::initializeGibbsSwapFractionalMoleculeGroupIds() noexcept
{
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] == 0)
    {
      continue;
    }

    const std::size_t fractionalMoleculeIndex = indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(componentId);
    std::span<Atom> fractionalMolecule = spanOfMolecule(componentId, fractionalMoleculeIndex);
    const std::uint8_t groupId =
        containsTheFractionalMolecule(componentId) ? components[componentId].lambdaGC.dUdlambdaGroupId : std::uint8_t{0};
    for (Atom& atom : fractionalMolecule)
    {
      atom.groupId = groupId;
    }
  }
  // The tail-correction counts per dU/dlambda group follow the group ids. Left as they were, the inactive box kept
  // the counts of the group its placeholder was created in, and its total energy started with a tail dU/dlambda of
  // a fractional molecule it does not hold (until the first accepted transfer recounted them). The copies of the
  // atoms in the cell list carry the group ids as well.
  computeTailCorrectionCounts();
  moleculeCellList.invalidate();
}

void System::shareGibbsConventionalState(System& first, System& second)
{
  if (&first == &second) return;
  const auto share = [](System& box, const System& other)
  {
    GibbsConventionalPartner& partner = box.gibbsConventionalPartner;
    if (!box.usesGibbsConventionalCFCMC() || !other.usesGibbsConventionalCFCMC() ||
        box.components.size() != other.components.size())
    {
      partner.integerMolecules.clear();
      partner.complementaryBias.clear();
      partner.volume = 0.0;
      return;
    }
    partner.integerMolecules = other.numberOfIntegerMoleculesPerComponent;
    partner.volume = other.simulationBox.volume;
    partner.complementaryBias.resize(other.components.size());
    for (std::size_t i = 0; i < other.components.size(); ++i)
    {
      const std::vector<double>& bias = other.components[i].lambdaGibbs.biasFactor;
      partner.complementaryBias[i].assign(bias.rbegin(), bias.rend());
    }
  };
  share(first, second);
  share(second, first);
}

void System::shareGibbsState(System& first, System& second)
{
  if (&first == &second) return;
  shareGibbsConventionalState(first, second);
  // (first the volume exchange of both, which 'volumeFluctuates' of the other box reads below)
  const bool volumeExchange = first.mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0 ||
                              second.mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0;
  first.gibbsPair.volumeExchange = volumeExchange;
  second.gibbsPair.volumeExchange = volumeExchange;
  for (const auto& [box, other] : {std::pair{&first, &second}, std::pair{&second, &first}})
  {
    box->gibbsPair.coupledInPartner = false;
    box->gibbsPair.partnerSlotVolumeWeight = 1.0;
    box->addGibbsPartner(*other);
  }
}

void System::shareGibbsState(std::span<System> systems)
{
  // (one shared lambda of the conventional moves pairs two boxes only, see the drivers)
  if (systems.size() == 2uz) shareGibbsConventionalState(systems[0], systems[1]);
  // first the volume exchange of all, which 'volumeFluctuates' of the other boxes reads below
  shareGibbsVolumeExchange(systems);
  for (std::size_t i = 0; i < systems.size(); ++i)
  {
    systems[i].gibbsPair.coupledInPartner = false;
    systems[i].gibbsPair.partnerSlotVolumeWeight = 1.0;
    for (std::size_t j = 0; j < systems.size(); ++j)
    {
      if (j != i) systems[i].addGibbsPartner(systems[j]);
    }
  }
}

void System::shareGibbsVolumeExchange(std::span<System> systems)
{
  // the volume move of a box scales that box and the neighbour it is paired with (as 'scaledByGibbsVolume' of the
  // input reader)
  for (std::size_t i = 0; i < systems.size(); ++i)
  {
    bool volumeExchange = false;
    for (std::size_t j : {i - 1uz, i, i + 1uz})
    {
      if (j < systems.size() && systems[j].mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0)
      {
        volumeExchange = true;
      }
    }
    systems[i].gibbsPair.volumeExchange = volumeExchange;
  }
}

void System::addGibbsPartner(const System& other)
{
  std::size_t slots = 0;
  for (std::size_t componentId = 0;
       componentId <
       std::min(other.components.size(), other.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size());
       ++componentId)
  {
    const std::size_t count = other.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId];
    const Component& component = other.components[componentId];
    // the fractional molecules of the swaps that are in the other box (those of this box are its own slots)
    if (count == 0uz || !component.hasFractionalMolecule || !other.containsTheFractionalMolecule(componentId))
    {
      continue;
    }
    // (a pinned lambda is the state asked for, and its molecule no slot: as in the box that holds it)
    if (component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &component.lambdaGC) continue;
    slots += count;
    if (component.lambdaGC.currentBin != 0uz) gibbsPair.coupledInPartner = true;
  }
  if (slots > 0uz && other.volumeFluctuates())
  {
    gibbsPair.partnerSlotVolumeWeight *= std::pow(other.simulationBox.volume, -static_cast<double>(slots));
  }
}

std::vector<std::size_t> System::coupledReactionFractionalMoleculesPerComponent(
    const PropertyLambdaProbabilityHistogram* excluded) const
{
  std::vector<std::size_t> coupled(components.size(), 0uz);
  if (!usesParallelReactionCFCMC()) return coupled;
  for (const Reaction& reaction : reactions.list)
  {
    if (!reaction.isParallelRxCFC() || &reaction.lambda == excluded) continue;
    const std::size_t bin = reaction.lambda.currentBin;
    // (the molecules that are there: a reaction whose fractional molecules were not created has none)
    const std::vector<std::vector<std::size_t>>* side =
        bin == 0uz ? &reaction.reactantFractionalMoleculeIds
                   : (bin + 1uz == reaction.lambda.numberOfSamplePoints ? &reaction.productFractionalMoleculeIds
                                                                        : nullptr);
    if (side == nullptr) continue;
    for (std::size_t i = 0; i < std::min(coupled.size(), side->size()); ++i) coupled[i] += (*side)[i].size();
  }
  return coupled;
}

std::vector<std::size_t> System::numberOfSampledMoleculesPerComponent() const
{
  std::vector<std::size_t> molecules = numberOfIntegerMoleculesPerComponent;
  const std::vector<std::size_t> coupled = coupledReactionFractionalMoleculesPerComponent();
  for (std::size_t i = 0; i < std::min(molecules.size(), coupled.size()); ++i) molecules[i] += coupled[i];
  for (std::size_t i = 0; i < std::min(molecules.size(), components.size()); ++i)
  {
    if (gibbsConventionalFractionalMoleculeIsWhole(i)) ++molecules[i];
  }
  return molecules;
}

std::span<const Atom> System::sampledMoleculeAtoms(std::vector<Atom>& storage) const
{
  const std::span<const Atom> atoms = spanOfMoleculeAtoms();
  bool copied = false;
  // (the fractional molecule of the conventional Gibbs CFCMC moves at the end of its lambda where it is whole)
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (!gibbsConventionalFractionalMoleculeIsWhole(componentId)) continue;
    const std::span<const Atom> molecule = spanOfMolecule(
        componentId, indexOfFractionalMoleculeForMove(Move::Types::GibbsConventionalCFCMC, componentId));
    if (molecule.empty()) continue;
    if (!copied)
    {
      storage.assign(atoms.begin(), atoms.end());
      copied = true;
    }
    const std::size_t first = static_cast<std::size_t>(molecule.data() - atoms.data());
    for (std::size_t i = 0; i < molecule.size() && first + i < storage.size(); ++i) storage[first + i].isFractional = 0;
  }
  if (!usesParallelReactionCFCMC()) return copied ? std::span<const Atom>(storage) : atoms;
  for (const Reaction& reaction : reactions.list)
  {
    if (!reaction.isParallelRxCFC()) continue;
    const std::size_t bin = reaction.lambda.currentBin;
    const std::vector<std::vector<std::size_t>>* side =
        bin == 0uz ? &reaction.reactantFractionalMoleculeIds
                   : (bin + 1uz == reaction.lambda.numberOfSamplePoints ? &reaction.productFractionalMoleculeIds
                                                                        : nullptr);
    if (side == nullptr) continue;
    for (std::size_t componentId = 0; componentId < std::min(components.size(), side->size()); ++componentId)
    {
      for (const std::size_t moleculeId : (*side)[componentId])
      {
        const std::span<const Atom> molecule = spanOfMolecule(componentId, moleculeId);
        if (molecule.empty()) continue;
        if (!copied)
        {
          storage.assign(atoms.begin(), atoms.end());
          copied = true;
        }
        const std::size_t first = static_cast<std::size_t>(molecule.data() - atoms.data());
        for (std::size_t i = 0; i < molecule.size() && first + i < storage.size(); ++i)
          storage[first + i].isFractional = 0;
      }
    }
  }
  return copied ? std::span<const Atom>(storage) : atoms;
}

double System::parallelReactionEndpointWeight(const PropertyLambdaProbabilityHistogram* excluded) const
{
  if (!usesParallelReactionCFCMC()) return 1.0;

  // the two sides of every parallel reaction that has fractional molecules, as molecules per component
  struct Sides
  {
    std::array<std::vector<std::size_t>, 2> molecules;
    /// whether the lambda has two ends (one bin is the end of the reactants only)
    bool twoEnds{true};
  };
  std::vector<Sides> reactionsAtAnEnd;
  double logWeight = 0.0;
  // The ideal-gas partition function of a molecule as the moves sample it. A finite-cutoff charge method gives
  // every coupled molecule an energy of its own in the box (its self term and its excluded pairs), which the
  // ideal-gas molecule of q_i does not have: the boundary move takes it off (with the ideal-gas Rosenbluth weights
  // of the molecules it grows and deletes, or with their energy in isolation where it places them:
  // 'intraCoulombScalingEnergy'), so that the whole molecules are sampled with q_i exp(beta F_i) and the
  // equilibrium is that of q_i. The coupled fractional molecules carry the same energy and were weighed with q_i
  // alone: the two ends of the path were then weighed against each other with exp(-beta (F_products -
  // F_reactants)), and the compositions that one end only reaches with it.
  std::vector<std::optional<double>> logPartitionFunctions(components.size());
  const auto logPartitionFunction = [&](std::size_t i)
  {
    if (!logPartitionFunctions[i])
    {
      logPartitionFunctions[i] = components[i].lnPartitionFunction + beta * isolatedChargeFreeEnergy(i);
    }
    return *logPartitionFunctions[i];
  };
  for (const Reaction& reaction : reactions.list)
  {
    if (!reaction.isParallelRxCFC() || &reaction.lambda == excluded) continue;
    Sides sides{{std::vector<std::size_t>(components.size(), 0uz), std::vector<std::size_t>(components.size(), 0uz)}};
    std::size_t fractionalMolecules = 0;
    for (std::size_t i = 0; i < components.size(); ++i)
    {
      if (i < reaction.reactantFractionalMoleculeIds.size())
        sides.molecules[0][i] = reaction.reactantFractionalMoleculeIds[i].size();
      if (i < reaction.productFractionalMoleculeIds.size())
        sides.molecules[1][i] = reaction.productFractionalMoleculeIds[i].size();
      fractionalMolecules += sides.molecules[0][i] + sides.molecules[1][i];
    }
    if (fractionalMolecules == 0uz) continue;

    const std::size_t bin = reaction.lambda.currentBin;
    if (bin != 0uz && bin + 1uz != reaction.lambda.numberOfSamplePoints) return 0.0;
    logWeight -= reaction.lambda.biasFactor[bin];
    // A constant of the run, taken off so that the weights of the two ends are of the size of one where the
    // partition functions are not: half of what the two ends have of them together.
    for (std::size_t i = 0; i < components.size(); ++i)
    {
      if (sides.molecules[0][i] + sides.molecules[1][i] == 0uz) continue;
      logWeight -=
          0.5 * static_cast<double>(sides.molecules[0][i] + sides.molecules[1][i]) * logPartitionFunction(i);
    }
    sides.twoEnds = reaction.lambda.numberOfSamplePoints > 1uz;
    reactionsAtAnEnd.push_back(std::move(sides));
  }
  if (reactionsAtAnEnd.empty()) return 1.0;

  const std::vector<std::size_t> coupled = coupledReactionFractionalMoleculesPerComponent(excluded);
  const double logVolume = std::log(simulationBox.volume);
  std::vector<std::size_t> molecules(components.size(), 0uz);
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    const std::size_t whole = numberOfIntegerMoleculesPerComponent[i];
    molecules[i] = whole + coupled[i];
    if (coupled[i] == 0uz) continue;
    logWeight += static_cast<double>(coupled[i]) * (logPartitionFunction(i) + logVolume);
    for (std::size_t j = 1; j <= coupled[i]; ++j) logWeight -= std::log(static_cast<double>(whole + j));
  }

  // The ends that reach this composition: every choice of a side per reaction whose coupled molecules are no more
  // than the molecules there are. (The present one is among them. Beyond a number of reactions that is not met,
  // all are taken to.) A lambda of one bin has one end, at which the reactants are coupled
  // ('coupledReactionFractionalMoleculesPerComponent'): its other side is never a state of the box, and counted
  // as an end it halved the weight of the compositions that have the molecules of the products.
  double reaching = 1.0;
  if (reactionsAtAnEnd.size() <= 16uz)
  {
    std::size_t count = 0;
    std::vector<std::size_t> needed(components.size());
    for (std::size_t choice = 0; choice < (1uz << reactionsAtAnEnd.size()); ++choice)
    {
      std::ranges::fill(needed, 0uz);
      bool reached = true;
      for (std::size_t r = 0; r < reactionsAtAnEnd.size(); ++r)
      {
        const std::size_t end = (choice >> r) & 1uz;
        if (end == 1uz && !reactionsAtAnEnd[r].twoEnds) reached = false;
        const std::vector<std::size_t>& side = reactionsAtAnEnd[r].molecules[end];
        for (std::size_t i = 0; i < components.size(); ++i) needed[i] += side[i];
      }
      for (std::size_t i = 0; i < components.size() && reached; ++i) reached = needed[i] <= molecules[i];
      if (reached) ++count;
    }
    reaching = static_cast<double>(std::max(count, 1uz));
  }
  else
  {
    reaching = std::ldexp(1.0, static_cast<int>(std::ranges::count_if(
                                   reactionsAtAnEnd, [](const Sides& sides) { return sides.twoEnds; })));
  }

  return std::exp(logWeight) / reaching;
}

bool System::hasReactionFractionalMolecules() const noexcept
{
  for (const std::vector<std::size_t>& perReaction : numberOfReactionFractionalMoleculesPerComponent_CFCMC)
  {
    for (std::size_t count : perReaction)
    {
      if (count > 0)
      {
        return true;
      }
    }
  }
  return false;
}

PropertyLambdaProbabilityHistogram& System::activeReactionLambdaHistogram(Reaction& reaction) noexcept
{
  if (!reaction.isSerialRxCFC())
  {
    return reaction.lambda;
  }
  return reaction.fractionalSideIsReactants ? reaction.lambda : reaction.lambdaProductSide;
}

const PropertyLambdaProbabilityHistogram& System::activeReactionLambdaHistogram(const Reaction& reaction) const noexcept
{
  if (!reaction.isSerialRxCFC())
  {
    return reaction.lambda;
  }
  return reaction.fractionalSideIsReactants ? reaction.lambda : reaction.lambdaProductSide;
}

// dU/dlambda of a reaction lambda coordinate. Serial Rx/CFC couples the active side directly at
// lambda, so the plain per-group derivative applies. Parallel Rx/CFC couples products at lambda
// and reactants at (1 - lambda); the chain rule d(1 - lambda)/dlambda = -1 makes the reactant
// contribution enter with a minus sign, evaluated at the reactant coupling (1 - lambda).
double System::reactionDUdlambda(const Reaction& reaction) const noexcept
{
  const double lambda = reaction.currentLambda;
  if (reaction.isParallelRxCFC())
  {
    return currentDUdlambda(lambda, reaction.dUdlambdaGroup(false)) -
           currentDUdlambda(1.0 - lambda, reaction.dUdlambdaGroup(true));
  }
  const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
  return currentDUdlambda(lambda, histogram.dUdlambdaGroupId);
}

double System::currentDUdlambda(double lambda, std::size_t groupId) const noexcept
{
  double value = runningEnergies.dudlambda(lambda, groupId);
  if (forceField.computePolarization && groupId != 0)
  {
    const double derivative = Scaling::scalingCoulombDerivative(lambda);
    if (derivative != 0.0) value += derivative * Interactions::computePolarizationDUdlambda(*this, groupId);
  }
  return value;
}

void System::refreshPolarizationCachesForDUdlambda()
{
  if (!forceField.computePolarization) return;
  // a scaling of the charges strictly between its ends is where its derivative with lambda is not zero
  const std::span<const Atom> atoms = spanOfMoleculeAtoms();
  const bool sampled = std::ranges::any_of(
      atoms, [](const Atom& atom) { return atom.groupId != 0 && atom.scalingCoulomb > 0.0 && atom.scalingCoulomb < 1.0; });
  if (!sampled) return;
  // (the energies are not kept: those of the dynamics, with its kinetic and conserved terms, stay as they are)
  invalidateCellList();
  static_cast<void>(computeTotalEnergies());
}

void System::initializeReactionLambdaHistograms(std::size_t numberOfBlocks, std::size_t numberOfLambdaBins)
{
  for (Reaction& reaction : reactions.list)
  {
    reaction.lambda = PropertyLambdaProbabilityHistogram(numberOfBlocks, numberOfLambdaBins);
    reaction.lambdaProductSide = PropertyLambdaProbabilityHistogram(numberOfBlocks, numberOfLambdaBins);
    reaction.lambda.computeDUdlambda = true;
    reaction.lambdaProductSide.computeDUdlambda = true;
  }
}

void System::syncReactionLambdaBin(Reaction& reaction) noexcept
{
  auto setBinFromLambda = [](PropertyLambdaProbabilityHistogram& histogram, double lambda)
  { histogram.setCurrentBin(histogram.binOfLambda(lambda)); };

  if (!reaction.isSerialRxCFC())
  {
    setBinFromLambda(reaction.lambda, reaction.currentLambda);
    return;
  }

  setBinFromLambda(reaction.lambda, reaction.fractionalSideIsReactants ? reaction.currentLambda : 0.0);
  setBinFromLambda(reaction.lambdaProductSide, reaction.fractionalSideIsReactants ? 0.0 : reaction.currentLambda);
}

void System::syncReactionLambdaBins() noexcept
{
  for (Reaction& reaction : reactions.list)
  {
    syncReactionLambdaBin(reaction);
  }
}

void System::reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept
{
  if (reactions.list.empty() || !usesReactionConventionalCFCMC())
  {
    return;
  }

  const bool hasFractionals = hasReactionFractionalMolecules();

  for (Reaction& reaction : reactions.list)
  {
    // (a reaction of the ReactionCBMC move has no fractional molecules and no lambda coordinate)
    if (!reaction.isSerialRxCFC() && !reaction.isParallelRxCFC()) continue;
    if (phase == PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample)
    {
      syncReactionLambdaBin(reaction);
      activeReactionLambdaHistogram(reaction).WangLandauIteration(phase, hasFractionals);
      continue;
    }

    // The fractional molecules of a serial reaction are on the lambda of one side at a time, and walk the bins of
    // both: flat is the histogram of the two together, and the scaling factor is halved for both at once
    // ('wangLandauHistogramsAreFlat').
    if (reaction.isSerialRxCFC() &&
        phase == PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactorsWhenFlat)
    {
      if (!PropertyLambdaProbabilityHistogram::wangLandauHistogramsAreFlat(reaction.lambda, reaction.lambdaProductSide))
      {
        continue;
      }
      reaction.lambda.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors,
                                          hasFractionals);
      reaction.lambdaProductSide.WangLandauIteration(
          PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors, hasFractionals);
      continue;
    }

    reaction.lambda.WangLandauIteration(phase, hasFractionals);
    if (reaction.isSerialRxCFC())
    {
      reaction.lambdaProductSide.WangLandauIteration(phase, hasFractionals);
    }
  }
}

void System::reactionLambdaSampleOccupancy() noexcept
{
  if (reactions.list.empty() || !usesReactionConventionalCFCMC())
  {
    return;
  }

  const bool hasFractionals = hasReactionFractionalMolecules();
  for (Reaction& reaction : reactions.list)
  {
    // (a reaction of the ReactionCBMC move has no fractional molecules and no lambda coordinate)
    if (!reaction.isSerialRxCFC() && !reaction.isParallelRxCFC()) continue;
    if (reaction.isSerialRxCFC())
    {
      // sample both sides so that each histogram's occupancy measures the fraction of samples for
      // which that side held the fractional molecules
      reaction.lambda.sampleOccupancy(hasFractionals && reaction.fractionalSideIsReactants);
      reaction.lambdaProductSide.sampleOccupancy(hasFractionals && !reaction.fractionalSideIsReactants);
      continue;
    }
    activeReactionLambdaHistogram(reaction).sampleOccupancy(hasFractionals);
  }
}

void System::reactionLambdaClearBookkeeping() noexcept
{
  for (Reaction& reaction : reactions.list)
  {
    reaction.lambda.clear();
    if (reaction.isSerialRxCFC())
    {
      reaction.lambdaProductSide.clear();
    }
  }
}

void System::reactionLambdaFinalize() noexcept
{
  if (reactions.list.empty() || !usesReactionConventionalCFCMC())
  {
    return;
  }

  const bool hasFractionals = hasReactionFractionalMolecules();
  for (Reaction& reaction : reactions.list)
  {
    reaction.lambda.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize, hasFractionals);
    if (reaction.isSerialRxCFC())
    {
      reaction.lambdaProductSide.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize,
                                                     hasFractionals);
    }
  }
}

double System::reactionLambdaMinBias() const noexcept
{
  double minBias = std::numeric_limits<double>::max();
  auto includeHistogram = [&minBias](const PropertyLambdaProbabilityHistogram& histogram)
  {
    if (!histogram.biasFactor.empty())
    {
      const double currentMinBias =
          *std::min_element(histogram.biasFactor.cbegin(), histogram.biasFactor.cend());
      minBias = currentMinBias < minBias ? currentMinBias : minBias;
    }
  };

  // must cover the same histograms that reactionLambdaNormalize shifts: both sides for serial Rx/CFC,
  // whichever one currently holds the fractional molecules
  for (const Reaction& reaction : reactions.list)
  {
    includeHistogram(reaction.lambda);
    if (reaction.isSerialRxCFC())
    {
      includeHistogram(reaction.lambdaProductSide);
    }
  }
  return minBias;
}

void System::reactionLambdaNormalize(double minBias) noexcept
{
  for (Reaction& reaction : reactions.list)
  {
    reaction.lambda.normalize(minBias);
    if (reaction.isSerialRxCFC())
    {
      reaction.lambdaProductSide.normalize(minBias);
    }
  }
}

// Serial Rx/CFC has one histogram per side and the side-switch acceptance uses both, so each gets its
// own file. The side holding the fractional molecules plays no role in what is written.
void System::reactionLambdaWriteBiasingFiles(std::size_t systemId)
{
  for (Reaction& reaction : reactions.list)
  {
    if (reaction.isSerialRxCFC())
    {
      reaction.lambda.writeBiasingFile(
          std::format("bias_factors/lambda_bias_reaction_{}_reactants.s{}.json", reaction.id, systemId));
      reaction.lambdaProductSide.writeBiasingFile(
          std::format("bias_factors/lambda_bias_reaction_{}_products.s{}.json", reaction.id, systemId));
    }
    else
    {
      reaction.lambda.writeBiasingFile(
          std::format("bias_factors/lambda_bias_reaction_{}.s{}.json", reaction.id, systemId));
    }
  }
}

// A component "drives" a pair-swap lambda histogram if it is the lower-index component of an
// ion-pair and the corresponding CFCMC pair move is enabled. The partner's histogram stays unused;
// both fractional molecules of the pair are coupled to the driving component's histogram.
bool System::componentDrivesPairSwapLambda(std::size_t componentId, Move::Types move) const noexcept
{
  const Component& component = components[componentId];
  if (!component.pairComponentId.has_value())
  {
    return false;
  }
  const std::size_t partner = component.pairComponentId.value();
  if (partner >= components.size() || componentId >= partner)
  {
    return false;
  }
  // a fixed lambda-bin (thermodynamic integration at constant lambda) drives the conventional
  // pair-swap histogram without any move being enabled
  return component.mc_moves_probabilities.getProbability(move) > 0.0 ||
         (move == Move::Types::PairSwapCFCMC &&
          pinsFixedLambda(component, Component::FixedLambdaCoordinate::PairSwap));
}

// A component "drives" a group-swap lambda histogram if it has a group definition (GroupComponents)
// and the corresponding group CFCMC move is enabled. All fractional molecules of the group (central
// and satellites) are coupled to the driving component's histogram.
bool System::componentDrivesGroupSwapLambda(std::size_t componentId, Move::Types move) const noexcept
{
  const Component& component = components[componentId];
  if (component.groupComponentIds.empty())
  {
    return false;
  }
  // a fixed lambda-bin (thermodynamic integration at constant lambda) drives the conventional
  // group-swap histogram without any move being enabled
  return component.mc_moves_probabilities.getProbability(move) > 0.0 ||
         (move == Move::Types::GroupSwapCFCMC &&
          pinsFixedLambda(component, Component::FixedLambdaCoordinate::GroupSwap));
}

// The group fractional sub-slots of a component are allocated (determineFractionalComponents) driver by
// driver in component order: for each driving component, one slot when the component is the driver itself,
// then one per occurrence of the component among that driver's satellites. A component may be in several
// groups (a counter-ion shared by two salts), so a sub-slot belongs to one driver and a driver owns a
// contiguous range of sub-slots; reading every group through sub-slot 0, as was done, had two groups move
// the same fractional molecule and left the other one orphaned at its initial lambda.
std::pair<std::size_t, std::size_t> System::groupSwapFractionalSubSlotRange(std::size_t componentId,
                                                                            std::size_t driverComponentId,
                                                                            Move::Types move) const noexcept
{
  auto slotsOfDriver = [&](std::size_t driver) -> std::size_t
  {
    const std::vector<std::size_t>& satellites = components[driver].groupComponentIds;
    return (driver == componentId ? 1uz : 0uz) +
           static_cast<std::size_t>(std::count(satellites.begin(), satellites.end(), componentId));
  };
  std::size_t first = 0;
  for (std::size_t i = 0; i < components.size() && i < driverComponentId; ++i)
  {
    if (componentDrivesGroupSwapLambda(i, move)) first += slotsOfDriver(i);
  }
  const std::size_t count =
      (driverComponentId < components.size() && componentDrivesGroupSwapLambda(driverComponentId, move))
          ? slotsOfDriver(driverComponentId)
          : 0uz;
  return {first, count};
}

std::optional<std::size_t> System::groupSwapLambdaDriverOfSubSlot(std::size_t componentId, std::size_t subIndex,
                                                                  Move::Types move) const noexcept
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (!componentDrivesGroupSwapLambda(i, move)) continue;
    const auto [first, count] = groupSwapFractionalSubSlotRange(componentId, i, move);
    if (count > 0 && subIndex >= first && subIndex < first + count) return i;
  }
  return std::nullopt;
}

// The driving component of the first group fractional sub-slot of 'componentId'.
std::optional<std::size_t> System::groupSwapLambdaDriver(std::size_t componentId, Move::Types move) const noexcept
{
  return groupSwapLambdaDriverOfSubSlot(componentId, 0uz, move);
}

// Assigns sequential 1-based thermodynamic-integration group ids to all lambda histograms with
// computeDUdlambda enabled. Atoms of the corresponding fractional molecules carry this id in
// Atom::groupId, and RunningEnergy accumulates dU/dlambda separately per group, so up to
// maximumNumberOfDUDlambdaGroups lambda coordinates can be followed simultaneously.
void System::assignDUdlambdaGroups()
{
  std::uint8_t nextGroupId = 1;
  auto assign = [&nextGroupId](PropertyLambdaProbabilityHistogram& histogram)
  {
    histogram.dUdlambdaGroupId = 0;
    if (!histogram.computeDUdlambda) return;
    if (nextGroupId > maximumNumberOfDUDlambdaGroups)
    {
      throw std::runtime_error(
          std::format("Too many thermodynamic integrations: at most {} lambda coordinates can be "
                      "followed simultaneously (Atom::groupId slots)\n",
                      maximumNumberOfDUDlambdaGroups));
    }
    histogram.dUdlambdaGroupId = nextGroupId;
    ++nextGroupId;
  };

  for (std::size_t i = 0; i < components.size(); ++i)
  {
    // only histograms that actually drive a fractional molecule consume a group slot
    const bool hasGCStyleSlot = numberOfGCFractionalMoleculesPerComponent_CFCMC[i] > 0 ||
                                numberOfPairGCFractionalMoleculesPerComponent_CFCMC[i] > 0 ||
                                numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[i] > 0;
    if (hasGCStyleSlot)
    {
      assign(components[i].lambdaGC);
    }
    else
    {
      components[i].lambdaGC.dUdlambdaGroupId = 0;
    }

    if (numberOfGibbsFractionalMoleculesPerComponent_CFCMC[i] > 0)
    {
      assign(components[i].lambdaGibbs);
    }
    else
    {
      components[i].lambdaGibbs.dUdlambdaGroupId = 0;
    }

    // the pair-swap histograms live on the driving (lower-index) component of the pair
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      assign(components[i].lambdaPairSwap);
    }
    else
    {
      components[i].lambdaPairSwap.dUdlambdaGroupId = 0;
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      assign(components[i].lambdaPairSwapCB);
    }
    else
    {
      components[i].lambdaPairSwapCB.dUdlambdaGroupId = 0;
    }

    // the group-swap histograms live on the driving component of the group
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      assign(components[i].lambdaGroupSwap);
    }
    else
    {
      components[i].lambdaGroupSwap.dUdlambdaGroupId = 0;
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      assign(components[i].lambdaGroupSwapCB);
    }
    else
    {
      components[i].lambdaGroupSwapCB.dUdlambdaGroupId = 0;
    }
  }

  // Reaction lambda coordinates. Serial Rx/CFC has one fractional side at a time, coupled directly
  // at lambda, so one group shared between both side histograms suffices. Parallel Rx/CFC couples
  // reactants at (1 - lambda) and products at lambda simultaneously; the two opposite chain-rule
  // factors require separate groups (combined at sampling time in reactionDUdlambda()).
  for (Reaction& reaction : reactions.list)
  {
    reaction.lambda.dUdlambdaGroupId = 0;
    reaction.lambdaProductSide.dUdlambdaGroupId = 0;
    if (!reaction.lambda.computeDUdlambda)
    {
      continue;
    }
    if (reaction.isSerialRxCFC())
    {
      assign(reaction.lambda);
      reaction.lambdaProductSide.dUdlambdaGroupId = reaction.lambda.dUdlambdaGroupId;
    }
    else if (reaction.isParallelRxCFC())
    {
      assign(reaction.lambda);
      assign(reaction.lambdaProductSide);
    }
  }
}

// The 1-based dU/dlambda group id carried by the fractional molecule in the given slot (0 when the
// slot is not tracked). The pair-swap slots follow the histogram of the driving (lower-index)
// component of the pair; the GC, pair-GC, and Gibbs-swap slots follow the component's lambdaGC
// histogram; the Gibbs-conventional slot follows lambdaGibbs.
std::uint8_t System::fractionalSlotDUdlambdaGroupId(std::size_t componentId, std::size_t slotIndex) const noexcept
{
  const std::size_t pairSwapBegin = indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(componentId);
  const std::size_t pairSwapEnd = pairSwapBegin + numberOfPairSwapFractionalMoleculesPerComponent_CFCMC[componentId];
  const std::size_t pairSwapCBEnd = pairSwapEnd + numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC[componentId];

  if (slotIndex >= pairSwapBegin && slotIndex < pairSwapCBEnd)
  {
    const auto move = slotIndex < pairSwapEnd ? Move::Types::PairSwapCFCMC : Move::Types::PairSwapCBCFCMC;
    for (std::size_t i = 0; i < components.size(); ++i)
      if (componentDrivesPairSwapLambda(i, move) && (i == componentId || components[i].pairComponentId == componentId))
        return (slotIndex < pairSwapEnd ? components[i].lambdaPairSwap : components[i].lambdaPairSwapCB).dUdlambdaGroupId;
    return 0;
  }

  const std::size_t groupSwapBegin = indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(componentId);
  const std::size_t groupSwapEnd = groupSwapBegin + numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC[componentId];
  const std::size_t groupSwapCBEnd =
      groupSwapEnd + numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC[componentId];

  if (slotIndex >= groupSwapBegin && slotIndex < groupSwapEnd)
  {
    const std::optional<std::size_t> groupDriver =
        groupSwapLambdaDriverOfSubSlot(componentId, slotIndex - groupSwapBegin, Move::Types::GroupSwapCFCMC);
    return groupDriver.has_value() ? components[groupDriver.value()].lambdaGroupSwap.dUdlambdaGroupId
                                   : std::uint8_t{0};
  }
  if (slotIndex >= groupSwapEnd && slotIndex < groupSwapCBEnd)
  {
    const std::optional<std::size_t> groupDriver =
        groupSwapLambdaDriverOfSubSlot(componentId, slotIndex - groupSwapEnd, Move::Types::GroupSwapCBCFCMC);
    return groupDriver.has_value() ? components[groupDriver.value()].lambdaGroupSwapCB.dUdlambdaGroupId
                                   : std::uint8_t{0};
  }

  const std::size_t gibbsConventionalBegin =
      indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(componentId);
  const std::size_t gibbsConventionalEnd =
      gibbsConventionalBegin + numberOfGibbsFractionalMoleculesPerComponent_CFCMC[componentId];
  if (slotIndex >= gibbsConventionalBegin && slotIndex < gibbsConventionalEnd)
  {
    return components[componentId].lambdaGibbs.dUdlambdaGroupId;
  }

  return components[componentId].lambdaGC.dUdlambdaGroupId;
}

std::optional<double> System::largestLambdaWangLandauFactor() const
{
  std::optional<double> largest{};
  const auto include = [&largest](const PropertyLambdaProbabilityHistogram& histogram)
  { largest = std::max(largest.value_or(0.0), histogram.WangLandauScalingFactor); };

  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const Component& component = components[componentId];
    const auto includeUnlessPinned = [&](const PropertyLambdaProbabilityHistogram& histogram)
    {
      if (component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &histogram) return;
      include(histogram);
    };
    if (usesGCLambda(componentId) && !tmmcOwnsGCLambda(componentId)) includeUnlessPinned(component.lambdaGC);
    if (component.usesGibbsConventionalCFCMC()) includeUnlessPinned(component.lambdaGibbs);
    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
      includeUnlessPinned(component.lambdaPairSwap);
    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
      includeUnlessPinned(component.lambdaPairSwapCB);
    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
      includeUnlessPinned(component.lambdaGroupSwap);
    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
      includeUnlessPinned(component.lambdaGroupSwapCB);
  }
  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      if (!reaction.isSerialRxCFC() && !reaction.isParallelRxCFC()) continue;
      include(reaction.lambda);
      if (reaction.isSerialRxCFC()) include(reaction.lambdaProductSide);
    }
  }
  return largest;
}

// The pairSwapLambda* bookkeeping functions cover both the ion-pair and the group CFCMC lambda
// histograms (they share the same lifecycle: Wang-Landau, occupancy, normalization, biasing files).
void System::pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      components[i].lambdaPairSwap.WangLandauIteration(phase, true);
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      components[i].lambdaPairSwapCB.WangLandauIteration(phase, true);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      components[i].lambdaGroupSwap.WangLandauIteration(phase, true);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      components[i].lambdaGroupSwapCB.WangLandauIteration(phase, true);
    }
  }
}

void System::pairSwapLambdaSampleOccupancy() noexcept
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      components[i].lambdaPairSwap.sampleOccupancy(true);
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      components[i].lambdaPairSwapCB.sampleOccupancy(true);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      components[i].lambdaGroupSwap.sampleOccupancy(true);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      components[i].lambdaGroupSwapCB.sampleOccupancy(true);
    }
  }
}

void System::pairSwapLambdaClearBookkeeping() noexcept
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      components[i].lambdaPairSwap.clear();
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      components[i].lambdaPairSwapCB.clear();
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      components[i].lambdaGroupSwap.clear();
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      components[i].lambdaGroupSwapCB.clear();
    }
  }
}

double System::pairSwapLambdaMinBias() const noexcept
{
  double minBias = std::numeric_limits<double>::max();
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      minBias = std::min(minBias, *std::min_element(components[i].lambdaPairSwap.biasFactor.cbegin(),
                                                    components[i].lambdaPairSwap.biasFactor.cend()));
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      minBias = std::min(minBias, *std::min_element(components[i].lambdaPairSwapCB.biasFactor.cbegin(),
                                                    components[i].lambdaPairSwapCB.biasFactor.cend()));
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      minBias = std::min(minBias, *std::min_element(components[i].lambdaGroupSwap.biasFactor.cbegin(),
                                                    components[i].lambdaGroupSwap.biasFactor.cend()));
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      minBias = std::min(minBias, *std::min_element(components[i].lambdaGroupSwapCB.biasFactor.cbegin(),
                                                    components[i].lambdaGroupSwapCB.biasFactor.cend()));
    }
  }
  return minBias;
}

void System::pairSwapLambdaNormalize(double minBias) noexcept
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      components[i].lambdaPairSwap.normalize(minBias);
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      components[i].lambdaPairSwapCB.normalize(minBias);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      components[i].lambdaGroupSwap.normalize(minBias);
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      components[i].lambdaGroupSwapCB.normalize(minBias);
    }
  }
}

void System::normalizeLambdaBiasFactors() noexcept
{
  for (Component& component : components)
  {
    component.lambdaGC.normalizeToMinimum();
    component.lambdaGibbs.normalizeToMinimum();
    component.lambdaPairSwap.normalizeToMinimum();
    component.lambdaPairSwapCB.normalizeToMinimum();
    component.lambdaGroupSwap.normalizeToMinimum();
    component.lambdaGroupSwapCB.normalizeToMinimum();
  }
  for (Reaction& reaction : reactions.list)
  {
    double minBias = std::numeric_limits<double>::max();
    auto include = [&minBias](const PropertyLambdaProbabilityHistogram& histogram)
    {
      if (!histogram.biasFactor.empty())
      {
        minBias = std::min(minBias, *std::min_element(histogram.biasFactor.cbegin(), histogram.biasFactor.cend()));
      }
    };
    include(reaction.lambda);
    if (reaction.isSerialRxCFC()) include(reaction.lambdaProductSide);
    if (minBias == std::numeric_limits<double>::max()) continue;
    reaction.lambda.normalize(minBias);
    if (reaction.isSerialRxCFC()) reaction.lambdaProductSide.normalize(minBias);
  }
}

void System::normalizeLambdaBiasFactors(std::span<System> systems) noexcept
{
  if (systems.empty()) return;
  auto minimum = [](const PropertyLambdaProbabilityHistogram& histogram)
  {
    return histogram.biasFactor.empty()
               ? 0.0
               : *std::min_element(histogram.biasFactor.cbegin(), histogram.biasFactor.cend());
  };
  // the components whose GC histograms are coupled between the boxes, with the minimum of each box
  const std::size_t numberOfComponents = systems.front().components.size();
  std::vector<std::vector<double>> ownMinimum(numberOfComponents);
  for (std::size_t componentId = 0; componentId < numberOfComponents; ++componentId)
  {
    const bool coupled =
        systems.size() > 1uz &&
        std::ranges::all_of(systems, [&](const System& system) { return componentId < system.components.size(); }) &&
        std::ranges::any_of(systems, [&](const System& system)
                            { return system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz; });
    if (!coupled) continue;
    for (const System& system : systems) ownMinimum[componentId].push_back(minimum(system.components[componentId].lambdaGC));
  }

  for (System& system : systems) system.normalizeLambdaBiasFactors();

  // back from the minimum of the box to the minimum over the boxes
  for (std::size_t componentId = 0; componentId < numberOfComponents; ++componentId)
  {
    if (ownMinimum[componentId].empty()) continue;
    const double sharedMinimum = *std::ranges::min_element(ownMinimum[componentId]);
    for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
    {
      systems[systemId].components[componentId].lambdaGC.normalize(sharedMinimum - ownMinimum[componentId][systemId]);
    }
  }
}

void System::pairSwapLambdaWriteBiasingFiles(std::size_t systemId)
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCFCMC))
    {
      components[i].lambdaPairSwap.writeBiasingFile(
          std::format("bias_factors/lambda_pair_bias_{}.s{}.json", components[i].name, systemId));
    }
    if (componentDrivesPairSwapLambda(i, Move::Types::PairSwapCBCFCMC))
    {
      components[i].lambdaPairSwapCB.writeBiasingFile(
          std::format("bias_factors/lambda_pair_cb_bias_{}.s{}.json", components[i].name, systemId));
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCFCMC))
    {
      components[i].lambdaGroupSwap.writeBiasingFile(
          std::format("bias_factors/lambda_group_bias_{}.s{}.json", components[i].name, systemId));
    }
    if (componentDrivesGroupSwapLambda(i, Move::Types::GroupSwapCBCFCMC))
    {
      components[i].lambdaGroupSwapCB.writeBiasingFile(
          std::format("bias_factors/lambda_group_cb_bias_{}.s{}.json", components[i].name, systemId));
    }
  }
}

void System::reactionLambdaSampleProductionHistograms(std::size_t blockIndex) noexcept
{
  if (reactions.list.empty() || !usesReactionConventionalCFCMC())
  {
    return;
  }

  const bool hasFractionals = hasReactionFractionalMolecules();
  // The lambda path of a reaction gives the excess part of its reaction free energy, sum_i nu_i mu_ex,i: the ideal
  // part is sum_i nu_i k_B T ln rho_i over its participants, not k_B T ln of the density of the whole box (inert
  // spectators included), so the histogram is sampled without a density and reports no total chemical potential or
  // fugacity.
  const double totalDensity = 0.0;

  for (Reaction& reaction : reactions.list)
  {
    // (a reaction of the ReactionCBMC move has no fractional molecules and no lambda coordinate)
    if (!reaction.isSerialRxCFC() && !reaction.isParallelRxCFC()) continue;
    PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
    syncReactionLambdaBin(reaction);
    const double dudlambda = reactionDUdlambda(reaction);
    auto reference = [&](const auto& counts)
    {
      double energy = 0.0;
      for (std::size_t i = 0; i < counts.size(); ++i)
        if (counts[i]) energy += static_cast<double>(counts[i]) * isolatedChargeFreeEnergy(i);
      return energy;
    };
    const double reactants = reference(reaction.reactantStoichiometry);
    const double products = reference(reaction.productStoichiometry);
    reaction.lambda.isolatedMoleculeEnergy = reaction.isParallelRxCFC() ? products - reactants : reactants;
    if (reaction.isSerialRxCFC()) reaction.lambdaProductSide.isolatedMoleculeEnergy = products;
    // (without the factor V of the slots of the other lambdas, as for the histograms of the components: the
    // fractional molecules of a serial reaction are those of one side, of a parallel reaction those of both)
    const auto moleculesOf = [](const std::vector<std::size_t>& stoichiometry)
    { return std::accumulate(stoichiometry.begin(), stoichiometry.end(), 0uz); };
    const bool parallel = reaction.isParallelRxCFC();
    const std::size_t ownSlots =
        (parallel || reaction.fractionalSideIsReactants ? moleculesOf(reaction.reactantStoichiometry) : 0uz) +
        (parallel || !reaction.fractionalSideIsReactants ? moleculesOf(reaction.productStoichiometry) : 0uz);
    const double volumeWeight = fractionalSlotVolumeWeight(ownSlots);
    histogram.sampleHistogram(blockIndex, totalDensity, dudlambda, hasFractionals,
                              decoupledWeight(&histogram) * volumeWeight, decoupledWeight(nullptr) * volumeWeight,
                              decoupledMoleculesOutsidePockets(
                                  {reaction.lambda.dUdlambdaGroupId, reaction.lambdaProductSide.dUdlambdaGroupId}));
  }
}

void System::createReactionFractionalMolecules()
{
  if (reactions.list.empty())
  {
    return;
  }

  if (!components.empty())
  {
    initializeReactionLambdaHistograms(components.front().lambdaGC.numberOfBlocks,
                                     components.front().lambdaGC.numberOfSamplePoints);
  }

  // the histograms above are fresh objects: (re-)assign the thermodynamic-integration group ids
  // before any fractional molecule is inserted (insertion tags the atoms with these ids)
  assignDUdlambdaGroups();

  const bool useParallel = usesParallelReactionCFCMC();
  const bool useSerial = usesSerialReactionCFCMC();

  precomputeReactionFractionalLayout();

  if (useParallel)
  {
    createParallelReactionFractionalMolecules();
  }
  if (useSerial)
  {
    createSerialReactionFractionalMolecules();
  }

  syncReactionFractionalMoleculeIndices();
  syncReactionLambdaBins();
}

void System::incrementReactionFractionalMoleculeIds(std::size_t componentId) noexcept
{
  for (Reaction& otherReaction : reactions.list)
  {
    if (otherReaction.reactantFractionalMoleculeIds.size() != components.size())
    {
      continue;
    }
    for (std::size_t& moleculeId : otherReaction.reactantFractionalMoleculeIds[componentId])
    {
      ++moleculeId;
    }
    for (std::size_t& moleculeId : otherReaction.productFractionalMoleculeIds[componentId])
    {
      ++moleculeId;
    }
  }
}

void System::createParallelReactionFractionalMolecules()
{
  if (reactions.list.empty())
  {
    return;
  }

  if (!usesParallelReactionCFCMC())
  {
    return;
  }

  RandomNumber random(1200);

  // copies at full coupling of the fractional molecules placed so far (see createSerialReactionFractionalMolecules)
  std::vector<Atom> placedAtFullCoupling;

  for (std::size_t reactionId = 0; reactionId < reactions.list.size(); ++reactionId)
  {
    Reaction& reaction = reactions.list[reactionId];
    if (!reaction.isParallelRxCFC())
    {
      continue;
    }

    reaction.reactantFractionalMoleculeIds.assign(components.size(), {});
    reaction.productFractionalMoleculeIds.assign(components.size(), {});
    const bool useCBMC = reaction.reactionMove == Move::Types::ReactionConventionalCBCFCMC;

    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      // Grow at full coupling, whatever the initial coupling (reactants: 1 - lambda, products: lambda), so that
      // the overlap and the blocked-pocket checks below are meaningful, as for the serial moves: at its actual
      // coupling a decoupled molecule (the products at lambda = 0) has no energy and a pocket radius of zero, and
      // could be placed inside a framework atom or a blocked pocket, where every later move that raises its
      // lambda is refused until it has been displaced out. 'insertReactionFractionalMolecule' sets the actual
      // coupling.
      const double reactantScaling = 1.0;
      for (std::size_t k = 0; k < reaction.reactantStoichiometry[componentId]; ++k)
      {
        std::optional<CBMC::GrowResult> growData = std::nullopt;
        // (bounded, as the creation of the initial molecules: a reactant that fits nowhere looped forever)
        std::size_t placementAttempts = 0;
        do
        {
          if (++placementAttempts > 100000uz)
          {
            throw std::runtime_error(std::format(
                "[System]: no place was found for the fractional molecule of component '{}' in 100000 "
                "attempts (the box is too full or too small)\n",
                components[componentId].name));
          }
          if (useCBMC)
          {
            growData = CBMC::growNewMolecule(random, makeGrowContext(CBMC::CutOffMode::Full).forPlacement(),
                                             components[componentId],
                                             {.componentId = componentId,
                                              .moleculeId = numberOfMolecules(),
                                              .scaling = reactantScaling,
                                              .groupId = reaction.dUdlambdaGroup(true),
                                              .isFractional = true});
          }
          else
          {
            auto [molecule, atoms] = equilibratedIdealGasMoleculeRandomInBox(random, componentId);
            for (Atom& atom : atoms)
            {
              atom.moleculeId = static_cast<std::uint32_t>(numberOfMolecules());
              atom.componentId = static_cast<std::uint8_t>(componentId);
              atom.setScalingToFractional(reactantScaling, reaction.dUdlambdaGroup(true));
            }
            if (std::optional<RunningEnergy> energy =
                    conventionalReactionInitializationEnergy(*this, componentId, atoms))
            {
              growData.emplace(molecule, std::move(atoms), energy.value(), 1.0, 0.0);
            }
          }
        } while (!growData || growData->energies.potentialEnergy() > forceField.energyOverlapCriteria ||
                 insideBlockedPockets(components[componentId], growData->atoms) ||
                 overlapsPlacedFractionalMolecules(*this, placedAtFullCoupling, growData->atoms));

        appendAtFullCoupling(placedAtFullCoupling, growData->atoms);
        const std::size_t moleculeIndex =
            parallelReactionFractionalMoleculeIndex(reactionId, componentId, false, k);
        insertReactionFractionalMolecule(componentId, moleculeIndex, growData->molecule, growData->atoms, true,
                                         reaction.currentLambda, reaction.dUdlambdaGroup(true));
      }

      const double productScaling = 1.0;
      for (std::size_t k = 0; k < reaction.productStoichiometry[componentId]; ++k)
      {
        std::optional<CBMC::GrowResult> growData = std::nullopt;
        // (bounded, as the creation of the initial molecules: a reactant that fits nowhere looped forever)
        std::size_t placementAttempts = 0;
        do
        {
          if (++placementAttempts > 100000uz)
          {
            throw std::runtime_error(std::format(
                "[System]: no place was found for the fractional molecule of component '{}' in 100000 "
                "attempts (the box is too full or too small)\n",
                components[componentId].name));
          }
          if (useCBMC)
          {
            growData = CBMC::growNewMolecule(random, makeGrowContext(CBMC::CutOffMode::Full).forPlacement(),
                                             components[componentId],
                                             {.componentId = componentId,
                                              .moleculeId = numberOfMolecules(),
                                              .scaling = productScaling,
                                              .groupId = reaction.dUdlambdaGroup(false),
                                              .isFractional = true});
          }
          else
          {
            auto [molecule, atoms] = equilibratedIdealGasMoleculeRandomInBox(random, componentId);
            for (Atom& atom : atoms)
            {
              atom.moleculeId = static_cast<std::uint32_t>(numberOfMolecules());
              atom.componentId = static_cast<std::uint8_t>(componentId);
              atom.setScalingToFractional(productScaling, reaction.dUdlambdaGroup(false));
            }
            if (std::optional<RunningEnergy> energy =
                    conventionalReactionInitializationEnergy(*this, componentId, atoms))
            {
              growData.emplace(molecule, std::move(atoms), energy.value(), 1.0, 0.0);
            }
          }
        } while (!growData || growData->energies.potentialEnergy() > forceField.energyOverlapCriteria ||
                 insideBlockedPockets(components[componentId], growData->atoms) ||
                 overlapsPlacedFractionalMolecules(*this, placedAtFullCoupling, growData->atoms));

        appendAtFullCoupling(placedAtFullCoupling, growData->atoms);
        const std::size_t moleculeIndex = parallelReactionFractionalMoleculeIndex(reactionId, componentId, true, k);
        insertReactionFractionalMolecule(componentId, moleculeIndex, growData->molecule, growData->atoms, false,
                                         reaction.currentLambda, reaction.dUdlambdaGroup(false));
      }
    }
  }
}

void System::createSerialReactionFractionalMolecules()
{
  if (reactions.list.empty())
  {
    return;
  }

  if (!usesSerialReactionCFCMC())
  {
    return;
  }

  RandomNumber random(1200);

  // The molecules placed so far sit in the system at lambda = 0, invisible to the overlap check of the next
  // candidate; their copies at full coupling are kept here so that no candidate is grown on top of one of
  // them (which produced an astronomically high energy as soon as lambda was raised).
  std::vector<Atom> placedAtFullCoupling;

  for (std::size_t reactionId = 0; reactionId < reactions.list.size(); ++reactionId)
  {
    Reaction& reaction = reactions.list[reactionId];
    if (!reaction.isSerialRxCFC())
    {
      continue;
    }

    reaction.fractionalSideIsReactants = true;
    reaction.currentLambda = 0.0;
    reaction.reactantFractionalMoleculeIds.assign(components.size(), {});
    reaction.productFractionalMoleculeIds.assign(components.size(), {});
    const bool useCBMC = reaction.reactionMove == Move::Types::ReactionCBCFCMC;

    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      for (std::size_t k = 0; k < reaction.reactantStoichiometry[componentId]; ++k)
      {
        std::optional<CBMC::GrowResult> growData = std::nullopt;
        // (bounded, as the creation of the initial molecules: a reactant that fits nowhere looped forever)
        std::size_t placementAttempts = 0;
        do
        {
          if (++placementAttempts > 100000uz)
          {
            throw std::runtime_error(std::format(
                "[System]: no place was found for the fractional molecule of component '{}' in 100000 "
                "attempts (the box is too full or too small)\n",
                components[componentId].name));
          }
          // grow at full coupling so that the overlap check below is meaningful: at the actual initial
          // coupling (lambda = 0) the molecule is invisible and could be placed on top of another
          // molecule, which produces an astronomically high energy as soon as lambda is raised
          if (useCBMC)
          {
            growData = CBMC::growNewMolecule(random, makeGrowContext(CBMC::CutOffMode::Full).forPlacement(),
                                             components[componentId],
                                             {.componentId = componentId,
                                              .moleculeId = numberOfMolecules(),
                                              .scaling = 1.0,
                                              .groupId = reaction.lambda.dUdlambdaGroupId,
                                              .isFractional = true});
          }
          else
          {
            auto [molecule, atoms] = equilibratedIdealGasMoleculeRandomInBox(random, componentId);
            for (Atom& atom : atoms)
            {
              atom.moleculeId = static_cast<std::uint32_t>(numberOfMolecules());
              atom.componentId = static_cast<std::uint8_t>(componentId);
              atom.setScalingToFractional(1.0, reaction.lambda.dUdlambdaGroupId);
            }
            if (std::optional<RunningEnergy> energy =
                    conventionalReactionInitializationEnergy(*this, componentId, atoms))
            {
              growData.emplace(molecule, std::move(atoms), energy.value(), 1.0, 0.0);
            }
          }
        } while (!growData || growData->energies.potentialEnergy() > forceField.energyOverlapCriteria ||
                 insideBlockedPockets(components[componentId], growData->atoms) ||
                 overlapsPlacedFractionalMolecules(*this, placedAtFullCoupling, growData->atoms));

        appendAtFullCoupling(placedAtFullCoupling, growData->atoms);
        const std::size_t moleculeIndex = serialReactionFractionalMoleculeIndex(reactionId, componentId, k);
        insertSerialReactionFractionalMolecule(componentId, moleculeIndex, growData->molecule, growData->atoms, 0.0,
                                               reaction.lambda.dUdlambdaGroupId);
      }
    }
  }
}
