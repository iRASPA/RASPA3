module;

module mc_moves_identity_switch;

import std;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import double3;
import simd_quatd;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import running_energy;
import forcefield;
import interactions_framework_molecule;
import interactions_intermolecular;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::identitySwitchMove(RandomNumber &random, System &system,
                                                          std::size_t selectedComponent)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  const Move::Types move = Move::Types::IdentitySwitchCBMC;

  Component &componentAData = system.components[selectedComponent];
  if (componentAData.identitySwitches.empty())
  {
    return std::nullopt;
  }

  const std::size_t componentA = selectedComponent;
  const std::size_t componentB =
      componentAData.identitySwitches[random.uniform_integer(0, componentAData.identitySwitches.size() - 1)];

  if (componentB >= system.components.size() || componentB == componentA)
  {
    return std::nullopt;
  }

  Component &componentBData = system.components[componentB];
  if (componentBData.type != componentAData.type)
  {
    return std::nullopt;
  }

  // An attempt on an empty component is an attempt: it is counted before it is turned down, as the swap moves
  // count theirs (the acceptance ratio was taken over the attempts that found a molecule only).
  // The statistics are those of the component the move was drawn for (the partner is a parameter of the move),
  // as the dispatcher's overall count and total time are; counting the partner too would double the trials in
  // the sum over the components.
  componentAData.mc_moves_statistics.addTrial(move);

  // Composition is conserved (one A and one B are exchanged), so picking one molecule of each
  // uniformly gives identical proposal probabilities for the forward and reverse moves.
  if (system.numberOfIntegerMoleculesPerComponent[componentA] == 0 ||
      system.numberOfIntegerMoleculesPerComponent[componentB] == 0)
  {
    return std::nullopt;
  }


  const std::size_t moleculeA = system.randomIntegerMoleculeOfComponent(random, componentA);
  const std::size_t moleculeB = system.randomIntegerMoleculeOfComponent(random, componentB);

  // A cross-linked molecule can not change identity while it is bonded to another molecule.
  if (system.crossLinks.moleculeIsLinked(componentA, moleculeA) || system.crossLinks.moleculeIsLinked(componentB, moleculeB))
  {
    return std::nullopt;
  }

  std::span<Atom> atomsA = system.spanOfMolecule(componentA, moleculeA);
  std::span<Atom> atomsB = system.spanOfMolecule(componentB, moleculeB);

  // One snapshot serves the reverse growth and the joint Ewald correction.
  std::vector<Atom> oldAtoms;
  oldAtoms.reserve(atomsA.size() + atomsB.size());
  oldAtoms.append_range(atomsA);
  oldAtoms.append_range(atomsB);
  const auto oldA = std::span<const Atom>(oldAtoms).first(atomsA.size());
  const auto oldB = std::span<const Atom>(oldAtoms).subspan(atomsA.size());
  const Atom startingBeadA = oldA[componentAData.startingBead];
  const Atom startingBeadB = oldB[componentBData.startingBead];

  // Distinct trial ids that cannot collide with any existing molecule (global ids are 0..N-1), so
  // that the molecule grown second sees the one grown before it in the background.
  const std::size_t trialIdNewB = system.numberOfMolecules();
  const std::size_t trialIdNewA = system.numberOfMolecules() + 1;

  const std::span<Atom> allMoleculeAtoms = system.spanOfMoleculeAtoms();

  // Background of the CBMC phase: every molecule (fractional ones as well) except the two that
  // exchange identities.  Both exchanged molecules are absent from the storage-backed background,
  // so no molecule needs to be excluded by id and the CBMC helpers are called with their default
  // (no) skip.  The first molecule of the pair is appended in place for the second operation; the
  // reserve below covers that append (the pair is not part of 'backgroundWithoutPair'), so the
  // vector never reallocates.
  std::vector<Atom> backgroundWithoutPair;
  backgroundWithoutPair.reserve(allMoleculeAtoms.size());
  // Both spans belong to the same contiguous atom array. Copy the three
  // surviving ranges in storage order, including all fractional slots.
  const auto first = atomsA.data() < atomsB.data() ? atomsA : atomsB;
  const auto last = atomsA.data() < atomsB.data() ? atomsB : atomsA;
  const auto begin = allMoleculeAtoms.data();
  const auto middle = first.data() + first.size();
  const auto end = last.data() + last.size();
  backgroundWithoutPair.append_range(std::span(begin, first.data()));
  backgroundWithoutPair.append_range(std::span(middle, last.data()));
  backgroundWithoutPair.append_range(std::span(end, begin + allMoleculeAtoms.size()));
  const std::size_t backgroundWithoutPairSize = backgroundWithoutPair.size();

  auto makeContext = [&](std::span<const Atom> background)
  {
    return system.makeGrowContext(background);
  };

  // One side of the exchange: the existing molecule (retraced at its own site) together with the
  // new molecule of the same component, which is grown at the *other* molecule's starting bead.
  struct Exchange
  {
    Component *component;
    std::size_t componentId;
    std::span<Atom> oldAtoms;    // the existing molecule, in system storage
    std::span<const Atom> oldCopy;  // pristine copy of the same molecule
    Atom growStartingBead;       // starting bead of the other molecule: where the new one is grown
    std::size_t trialMoleculeId;
    std::optional<CBMC::GrowResult> grown;
    CBMC::RetraceResult retraced;
  };

  Exchange exchangeA{&componentAData, componentA, atomsA, oldA, startingBeadB, trialIdNewA, std::nullopt, {}};
  Exchange exchangeB{&componentBData, componentB, atomsB, oldB, startingBeadA, trialIdNewB, std::nullopt, {}};

  // Rather than hiding both molecules from all four CBMC operations and adding their mutual
  // interaction back by hand, the pair is grown and retraced in a nested background: the first
  // molecule against 'backgroundWithoutPair' and the second against that background plus the
  // first.  Every intra-pair interaction then sits inside exactly one Rosenbluth weight on each
  // side of the move, at the full cut-offs and with the dual cut-off correction applied to it.
  //
  // The nesting order must be the same in the forward and the reverse move, otherwise the retrace
  // of a configuration no longer reproduces the weight that its growth produced and the Rosenbluth
  // acceptance is not exact.  Ordering by role ("the selected molecule first") does not qualify:
  // the exchange moves each component to the other site, so the reverse move would assign the
  // roles the other way around.  The component index is invariant under the exchange and under
  // which of the two components triggered the move, so it is used as the ordering key.
  Exchange *const ordered[2] = {componentA < componentB ? &exchangeA : &exchangeB,
                                componentA < componentB ? &exchangeB : &exchangeA};

  time_begin = std::chrono::steady_clock::now();
  bool constructed = true;
  for (std::size_t step = 0; step != 2 && constructed; ++step)
  {
    Exchange &exchange = *ordered[step];
    const CBMC::GrowContext growContext = makeContext(backgroundWithoutPair);

    exchange.grown = CBMC::growNewMolecule(
        random, growContext, *exchange.component,
        {.componentId = exchange.componentId, .moleculeId = exchange.trialMoleculeId},
        {.firstBead = CBMC::FirstBeadScheme::Pinned, .firstBeadPosition = exchange.growStartingBead.position});
    if (!exchange.grown)
    {
      constructed = false;
      break;
    }

    if (step == 0)
    {
      backgroundWithoutPair.insert(backgroundWithoutPair.end(), exchange.grown->atoms.begin(),
                                   exchange.grown->atoms.end());
    }
  }
  backgroundWithoutPair.resize(backgroundWithoutPairSize);

  for (std::size_t step = 0; step != 2 && constructed; ++step)
  {
    Exchange &exchange = *ordered[step];
    const CBMC::GrowContext retraceContext = makeContext(backgroundWithoutPair);

    exchange.retraced = CBMC::retraceMolecule(random, retraceContext, *exchange.component, exchange.oldAtoms,
                                              {.firstBead = CBMC::FirstBeadScheme::Pinned});

    if (step == 0)
    {
      backgroundWithoutPair.append_range(exchange.oldCopy);
    }
  }
  backgroundWithoutPair.resize(backgroundWithoutPairSize);
  time_end = std::chrono::steady_clock::now();
  componentAData.mc_moves_cputime[move][Move::Timing::NonEwald] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::NonEwald] += (time_end - time_begin);

  if (!constructed)
  {
    return std::nullopt;
  }

  componentAData.mc_moves_statistics.addConstructed(move);

  // Combined Ewald Fourier difference for the simultaneous change of both molecules
  // (single call so the cross terms between the two exchanged molecules are handled exactly).
  std::vector<Atom> newAtoms;
  newAtoms.reserve(exchangeB.grown->atoms.size() + exchangeA.grown->atoms.size());
  newAtoms.insert(newAtoms.end(), exchangeB.grown->atoms.begin(), exchangeB.grown->atoms.end());
  newAtoms.insert(newAtoms.end(), exchangeA.grown->atoms.begin(), exchangeA.grown->atoms.end());

  ElectrostaticTrial electrostatics;
  const auto correction = electrostatics.replace(system, newAtoms, oldAtoms,
                                                  EwaldTiming{system, componentAData, move}, backgroundWithoutPair);

  // Tail corrections cancel exactly: the multiset of atom types in the box is unchanged
  // (one A and one B on both sides of the move), for both molecule-molecule and
  // framework-molecule contributions.  Likewise the Ewald net-charge correction vanishes.

  // Canonical acceptance: composition is conserved, so fugacities, ideal-gas Rosenbluth weights and
  // the N_old/(N_new+1) factors of the semi-grand move all cancel identically.  What remains is the
  // Rosenbluth ratio of the two grows over the two retraces, corrected for the energy terms that the
  // CBMC weights do not contain (Ewald, permanent dipoles and polarization).
  // Kept in log space: the Boltzmann factor of the Fourier/self terms of charged molecules overflows or
  // underflows on its own.
  const double logCorrectionFactor =
      -system.beta * correction.potentialEnergy();

  // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero).
  const double acceptanceProbability =
      MC_Moves::boundedExp(logCorrectionFactor + exchangeB.grown->logRosenbluthWeight +
                           exchangeA.grown->logRosenbluthWeight - exchangeA.retraced.logRosenbluthWeight -
                           exchangeB.retraced.logRosenbluthWeight);

  if (random.uniform() < acceptanceProbability)
  {
    componentAData.mc_moves_statistics.addAccepted(move);

    auto& acceptedAtomsNewB = exchangeB.grown->atoms;
    for (Atom &atom : acceptedAtomsNewB)
    {
      atom.componentId = static_cast<std::uint8_t>(componentB);
    }
    Molecule acceptedMoleculeNewB = exchangeB.grown->molecule;
    acceptedMoleculeNewB.componentId = componentB;

    auto& acceptedAtomsNewA = exchangeA.grown->atoms;
    for (Atom &atom : acceptedAtomsNewA)
    {
      atom.componentId = static_cast<std::uint8_t>(componentA);
    }
    Molecule acceptedMoleculeNewA = exchangeA.grown->molecule;
    acceptedMoleculeNewA.componentId = componentA;

    electrostatics.accept(system);

    // Replace A first, then B.  Deleting a molecule of component A shifts atom storage but leaves
    // component B's per-component molecule index unchanged (insertions append at the end of a
    // component's block), so 'moleculeB' still refers to the original molecule; its span, however,
    // must be re-fetched because the underlying atom vector has been modified.
    system.deleteMolecule(componentA, moleculeA, atomsA);
    system.insertMolecule(componentB, acceptedMoleculeNewB, acceptedAtomsNewB);
    electrostatics.insertField(system, componentB);

    std::span<Atom> refetchedAtomsB = system.spanOfMolecule(componentB, moleculeB);
    system.deleteMolecule(componentB, moleculeB, refetchedAtomsB);
    system.insertMolecule(componentA, acceptedMoleculeNewA, acceptedAtomsNewA);
    electrostatics.insertField(system, componentA);

    const RunningEnergy energyDifference = (exchangeB.grown->energies + exchangeA.grown->energies) -
                                           (exchangeA.retraced.energies + exchangeB.retraced.energies) +
                                           correction;

    return energyDifference;
  }

  return std::nullopt;
}
