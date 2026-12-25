module;

module mc_moves_reptation;

import std;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import double3;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import running_energy;
import forcefield;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::reptationMove(RandomNumber &random, System &system,
                                                     std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  Move::Types move = Move::Types::Reptation;
  Component &component = system.components[selectedComponent];

  // Restriction: the molecule must declare at least two validated repeat units ('RepeatUnits' in
  // the molecule JSON). This does not change during a simulation, so the attempts are not counted
  // as trials.
  const std::vector<std::vector<std::size_t>> &units = component.repeatUnits;
  if (units.size() < 2)
  {
    return std::nullopt;
  }

  // A cross-linked molecule can not reptate: the move relabels the repeat units along the chain, which would
  // silently move the linked reactive site to another atom (the cross-link table refers to atom indices).
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    return std::nullopt;
  }

  component.mc_moves_statistics.addTrial(move);

  const std::size_t numberOfUnits = units.size();
  const std::size_t numberOfBeads = molecule_atoms.size();

  // Choose the reptation direction with equal probability: forward removes the head unit
  // (units[0]) and grows a new unit at the tail, backward is the mirror image. The reverse of a
  // forward step is a backward step, so the direction choice keeps the proposal symmetric.
  bool forward = random.uniform() < 0.5;
  const std::size_t direction = forward ? 0uz : 1uz;
  component.mc_moves_statistics.addSubTrial(move, direction, 2);
  const std::vector<std::size_t> &vacatedUnit = forward ? units.front() : units.back();
  const std::vector<std::size_t> &grownUnit = forward ? units.back() : units.front();

  // Placed sets for the CBMC growth plans (sorted, so the cached plans are shared between calls):
  // the retrace sees the current molecule with the vacated unit removable, the grow sees the
  // shifted molecule with the arriving unit's slots empty.
  std::vector<bool> isVacated(numberOfBeads, false);
  for (std::size_t atom : vacatedUnit) isVacated[atom] = true;
  std::vector<bool> isGrown(numberOfBeads, false);
  for (std::size_t atom : grownUnit) isGrown[atom] = true;
  std::vector<std::size_t> placedForRetrace{};
  std::vector<std::size_t> placedForGrow{};
  placedForRetrace.reserve(numberOfBeads - vacatedUnit.size());
  placedForGrow.reserve(numberOfBeads - grownUnit.size());
  for (std::size_t atom = 0; atom != numberOfBeads; ++atom)
  {
    if (!isVacated[atom]) placedForRetrace.push_back(atom);
    if (!isGrown[atom]) placedForGrow.push_back(atom);
  }

  // Construct the shifted fixed configuration: the surviving units move one block toward the
  // vacated end, so that after the move the molecule is again in canonical labeling. The
  // shift-periodicity validated at parse time guarantees that every atom keeps its type, charge
  // and topological role under this relabeling. The arriving unit's slots hold stale positions;
  // they are regrown below.
  std::vector<Atom> shiftedAtoms(molecule_atoms.begin(), molecule_atoms.end());
  if (forward)
  {
    for (std::size_t k = 1; k != numberOfUnits; ++k)
    {
      for (std::size_t j = 0; j != units[k].size(); ++j)
      {
        shiftedAtoms[units[k - 1][j]].position = molecule_atoms[units[k][j]].position;
      }
    }
  }
  else
  {
    for (std::size_t k = numberOfUnits - 1; k != 0; --k)
    {
      for (std::size_t j = 0; j != units[k].size(); ++j)
      {
        shiftedAtoms[units[k][j]].position = molecule_atoms[units[k - 1][j]].position;
      }
    }
  }

  // Grow the arriving unit attached to the shifted chain.
  const CBMC::GrowContext context = system.makeGrowContext();

  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::regrowMolecule(
                  random, context, component, molecule, shiftedAtoms,
                  {.firstBead = CBMC::FirstBeadScheme::AlreadyPlaced, .beadsAlreadyPlaced = placedForGrow});
            });

  if (!growData) return std::nullopt;
  // the growth keeps every declared stereocentre (a junction's parity is a hard constraint on its spin); a
  // conformation that lost one is refused all the same
  if (!component.intraMolecularPotentials.preservesChiralCenters(growData->atoms)) return std::nullopt;

  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  component.mc_moves_statistics.addConstructed(move);
  component.mc_moves_statistics.addSubConstructed(move, direction);

  // Retrace the departing unit in the current configuration.
  CBMC::RetraceResult retraceData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::retraceMolecule(
                  random, context, component, molecule_atoms,
                  {.firstBead = CBMC::FirstBeadScheme::AlreadyPlaced, .beadsAlreadyPlaced = placedForRetrace});
            });

  ElectrostaticTrial electrostatics{ElectrostaticTrial::Test::Delayed};
  auto correction = electrostatics.displace(system, component, move, newMolecule, molecule_atoms);

  // The grow and retrace plans belong to opposite chain ends and may partition the bonded terms
  // differently between the base samplers and the Rosenbluth weights (a branched unit grows its
  // side group as a sibling of the backbone at one end but sequentially at the other). The exact
  // base samplers make the base densities Boltzmann, but their normalizations are plan-dependent,
  // and the weight ratio below is only a valid acceptance up to the ratio of those normalizations:
  // correct by exp(logZ_growPlan - logZ_retracePlan). (For same-plan moves such as reinsertion this
  // factor is identically one.)
  const std::vector<CBMC::GrowStep> &growPlan = component.growthPlan(placedForGrow);
  const std::vector<CBMC::GrowStep> &retracePlan = component.growthPlan(placedForRetrace);
  const double logBaseNormalizationCorrection =
      CBMC::logBaseSamplerNormalization(system.beta, component, growPlan) -
      CBMC::logBaseSamplerNormalization(system.beta, component, retracePlan);

  // Metropolis acceptance with the configurational-bias weight ratio evaluated in log space.
  double logAcceptance =
      -system.beta * correction.potentialEnergy() +
      growData->logRosenbluthWeight - retraceData.logRosenbluthWeight + logBaseNormalizationCorrection;

  if (random.uniform() < MC_Moves::boundedExp(logAcceptance) &&
      electrostatics.secondStage(random, system, correction))
  {
    component.mc_moves_statistics.addAccepted(move);
    component.mc_moves_statistics.addSubAccepted(move, direction);

    std::copy(newMolecule.begin(), newMolecule.end(), molecule_atoms.begin());
    // The surviving units did not move: the chain was relabelled around them, so their atoms now sit one unit
    // closer to the vacated end, and the atoms of the vacated unit were placed anew in the slots of the arriving
    // unit. The persistent tags (and dynamics) follow the atoms through this rotation of the slots.
    const std::size_t first = static_cast<std::size_t>(molecule_atoms.data() - system.atomData.data());
    for (std::size_t j = 0; j != units.front().size(); ++j)
    {
      if (forward)
      {
        for (std::size_t k = 0; k + 1 != numberOfUnits; ++k)
        {
          system.exchangeAtomTags(first + units[k][j], first + units[k + 1][j]);
        }
      }
      else
      {
        for (std::size_t k = numberOfUnits - 1; k != 0; --k)
        {
          system.exchangeAtomTags(first + units[k][j], first + units[k - 1][j]);
        }
      }
    }
    system.cellListAtomsMoved(molecule_atoms);

    // The trial fields already follow the new slots after the tag exchange.
    electrostatics.accept(system);

    // the grown record carries the new orientation; the position of the molecule in the atom array is unchanged
    // and is not part of a grow result
    const std::size_t atomIndex = molecule.atomIndex;
    molecule = growData->molecule;
    molecule.atomIndex = atomIndex;
    molecule.centerOfMassPosition = component.computeCenterOfMass(molecule_atoms);

    return (growData->energies - retraceData.energies) + correction;
  }

  return std::nullopt;
}
