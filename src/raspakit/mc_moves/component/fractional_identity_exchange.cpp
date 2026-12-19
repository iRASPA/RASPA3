module;

module mc_moves;

import std;
import atom;
import component;
import cross_links;
import double3;
import forcefield;
import interactions_ewald;
import interactions_external_field;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_polarization;
import mc_cell_list;
import potential_pair_coulomb;
import potential_pair_derivatives;
import simulationbox;
import mc_moves_acceptance;
import mc_moves_cputime;
import mc_moves_move_types;
import mc_moves_statistics;
import randomnumbers;
import running_energy;
import system;

namespace
{
constexpr auto exchangeMove = Move::Types::FractionalIdentityExchange;

// Rescale the two configurations in place. The pair between them has the
// same product of couplings in either order. The tail corrections depend
// only on the multiset of scalings, which is also unchanged.
std::optional<RunningEnergy> exchangeRealSpace(System& system, std::span<const Atom> fractional,
                                               std::span<const Atom> integer, std::span<const Atom> trial,
                                               std::span<const Atom> old)
{
  RunningEnergy delta{};
  const auto size = fractional.size();
  for (auto offset : {0uz, size})
  {
    const auto after = trial.subspan(offset, size);
    const auto before = old.subspan(offset, size);
    auto host = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.frameworkCellList(), system.spanOfFrameworkAtoms(), after, before);
    if (!host) return std::nullopt;
    auto field = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid, after,
        before);
    if (!field) return std::nullopt;
    delta += *host + *field;
  }

  // Fractional slots precede all integer molecules within a component.
  const auto all = system.spanOfMoleculeAtoms();
  const auto a = static_cast<std::size_t>(fractional.data() - all.data());
  const auto b = static_cast<std::size_t>(integer.data() - all.data());
  for (const auto background : {all.first(a), all.subspan(a + size, b - a - size), all.subspan(b + size)})
  {
    if (background.empty()) continue;
    auto pair = Interactions::computeInterMolecularEnergyDifference(system.forceField, system.simulationBox, background,
                                                                    trial, old);
    if (!pair) return std::nullopt;
    delta += *pair;
  }
  return delta;
}

// All changes are evaluated at the original positions, before the slot swap.
// First change the two polarization couplings at fixed field, then change
// the fields at the trial couplings. This includes the mutual field even
// though the ordinary pair energy of the two molecules is invariant.
RunningEnergy exchangePolarization(System& system, std::span<Atom> fractional, std::span<Atom> integer,
                                   std::span<Atom> trial, std::span<const Atom> old, std::vector<std::size_t>& changed)
{
  if (std::ranges::equal(trial, old, {}, &Atom::scalingCoulomb, &Atom::scalingCoulomb)) return {};
  const auto& ff = system.forceField;
  const auto all = system.spanOfMoleculeAtoms();
  const auto fields = system.spanOfMoleculeElectricField();
  const auto a = static_cast<std::size_t>(fractional.data() - all.data());
  const auto b = static_cast<std::size_t>(integer.data() - all.data());
  const auto size = fractional.size();
  const auto fieldA = fields.subspan(a, size);
  const auto fieldB = fields.subspan(b, size);
  auto delta = Interactions::computePolarizationEnergyDifference(ff, fieldA, fieldA, trial.last(size), fractional) +
               Interactions::computePolarizationEnergyDifference(ff, fieldB, fieldB, trial.first(size), integer);
  if (!ff.useCharge || ff.omitInterInteractions || ff.omitInterPolarization) return delta;

  // Only the changed charges contribute. The reciprocal part of the stored
  // polarization field comes from the fixed framework.
  const auto chargeChange = [&](std::size_t j)
  { return (trial[j].scalingCoulomb - old[j].scalingCoulomb) * trial[j].charge; };
  if (std::ranges::none_of(old, [](const Atom& atom) { return atom.charge != 0.0; })) return delta;
  const auto& box = system.simulationBox;
  const auto& cells = system.cellList();
  const auto scratch = system.spanOfMoleculeElectricFieldNew();
  const double cutoff = ff.cutOffCoulomb;
  const auto visit = [&](std::size_t index)
  {
    const auto& target = all[index];
    double3 dField{};
    for (std::size_t j = 0; j < trial.size(); ++j)
    {
      const auto& source = trial[j];
      if (target.moleculeId == source.moleculeId) continue;
      const double dq = chargeChange(j);
      if (dq == 0.0) continue;
      const auto dr = box.applyPeriodicBoundaryConditions(target.position - source.position);
      const double rr = double3::dot(dr, dr);
      if (rr >= cutoff * cutoff) continue;
      const auto gradient = Potentials::potentialCoulomb<1>(ff, 1.0, 1.0, std::sqrt(rr), 1.0, 1.0);
      dField -= dq * gradient.firstDerivativeFactor * dr;
    }
    if (dField.x == 0.0 && dField.y == 0.0 && dField.z == 0.0) return;
    // Square the field only after accumulating both sources, retaining
    // the cross term for neighbours shared by the two molecules.
    auto atom = all.subspan(index, 1);
    if (index >= a && index < a + size) atom = trial.subspan(size + index - a, 1);
    if (index >= b && index < b + size) atom = trial.subspan(index - b, 1);
    delta += Interactions::computePolarizationEnergyNeighborDifference(ff, fields.subspan(index, 1),
                                                                       std::span(&dField, 1), atom);
    scratch[index] = fields[index] + dField;
    changed.push_back(index);
  };
  if (cells.enabled && cells.valid)
  {
    std::vector<std::size_t> candidates;
    for (std::size_t j = 0; j < trial.size(); ++j)
    {
      if (chargeChange(j) == 0.0) continue;
      cells.forEachRecordWithin(box, trial[j].position, cutoff,
                                [&](const auto& entry, const auto&) { candidates.push_back(entry.atomIndex); });
    }
    std::ranges::sort(candidates);
    candidates.erase(std::ranges::unique(candidates).begin(), candidates.end());
    for (const auto i : candidates) visit(i);
  }
  else
  {
    for (std::size_t i = 0; i < all.size(); ++i) visit(i);
  }
  return delta;
}
}  // namespace

std::optional<RunningEnergy> MC_Moves::fractionalIdentityExchangeMove(RandomNumber& random, System& system,
                                                                      std::size_t selectedComponent)
{
  const auto count = system.numberOfFractionalMoleculesPerComponent[selectedComponent];
  if (!count) return std::nullopt;
  const auto slot = count == 1uz ? 0uz : system.randomFractionalMoleculeOfComponent(random, selectedComponent);
  // Only the serial Gibbs slot can be an inactive placeholder. Other
  // fractional coordinates in the same box still participate.
  if (!system.gcFractionalMoleculeIsActive(selectedComponent) &&
      slot == system.indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(selectedComponent))
    return std::nullopt;
  auto& component = system.components[selectedComponent];
  component.mc_moves_statistics.addTrial(exchangeMove);
  if (!system.numberOfIntegerMoleculesPerComponent[selectedComponent]) return std::nullopt;
  const auto partner = system.randomIntegerMoleculeOfComponent(random, selectedComponent);
  if (system.crossLinks.moleculeIsLinked(selectedComponent, slot) ||
      system.crossLinks.moleculeIsLinked(selectedComponent, partner))
    return std::nullopt;

  auto fractional = system.spanOfMolecule(selectedComponent, slot);
  auto integer = system.spanOfMolecule(selectedComponent, partner);
  const auto size = fractional.size();
  // One joint Ewald update, including the intramolecular exclusion terms of
  // both conformations. Keep the common monatomic case allocation-free.
  std::array<Atom, 4> local;
  std::vector<Atom> storage;
  if (size > 1uz) storage.resize(4 * size);
  auto buffer = size == 1uz ? std::span<Atom>(local) : std::span<Atom>(storage);
  auto old = buffer.first(2 * size);
  auto trial = buffer.last(2 * size);
  std::ranges::copy(integer, old.begin());
  std::ranges::copy(fractional, old.last(size).begin());
  for (std::size_t i = 0; i < size; ++i)
  {
    trial[i] = integer[i];
    trial[i].scalingVDW = fractional[i].scalingVDW;
    trial[i].scalingCoulomb = fractional[i].scalingCoulomb;
    trial[i].groupId = fractional[i].groupId;
    trial[i].isFractional = fractional[i].isFractional;
    trial[size + i] = fractional[i];
    trial[size + i].setScalingToInteger();
  }
  if (system.insideBlockedPockets(component, trial.first(size)) ||
      system.insideBlockedPockets(component, trial.last(size)))
    return std::nullopt;

  std::vector<std::size_t> changedFields;
  auto real = timed(system, component, exchangeMove, Move::Timing::NonEwald,
                    [&]
                    {
                      auto energy = exchangeRealSpace(system, fractional, integer, trial, old);
                      if (energy && system.forceField.computePolarization)
                        *energy += exchangePolarization(system, fractional, integer, trial, old, changedFields);
                      return energy;
                    });
  if (!real) return std::nullopt;
  RunningEnergy delta = *real;
  if (system.forceField.useCharge)
  {
    delta += timed(system, component, exchangeMove, Move::Timing::Ewald,
                   [&]
                   {
                     return Interactions::energyDifferenceEwaldFourier(
                                system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik,
                                system.trialEik, system.forceField, system.simulationBox, system.components, trial, old,
                                system.ewaldMoveNetCharge(), system.ewaldMoveChargeDerivative(old)) +
                            system.intraCoulombRescaleDifference(trial, old);
                   });
  }

  // The reverse proposal selects the same two slots with the same probability.
  // N, lambda, composition, and hence the expanded-ensemble bias all cancel.
  component.mc_moves_statistics.addConstructed(exchangeMove);
  const double probability = MC_Moves::boundedExp(-system.beta * delta.potentialEnergy());
  if (!(random.uniform() < probability)) return std::nullopt;

  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  if (!changedFields.empty())
  {
    const auto fields = system.spanOfMoleculeElectricField();
    const auto scratch = system.spanOfMoleculeElectricFieldNew();
    for (const auto i : changedFields) fields[i] = scratch[i];
  }
  std::ranges::copy(trial.first(size), integer.begin());
  std::ranges::copy(trial.last(size), fractional.begin());
  // Restore the fractional slot ordering, moving the entire molecule,
  // rigid fragments, tags, electric fields and cell-list entries together.
  system.swapMolecules(selectedComponent, slot, partner);
  component.mc_moves_statistics.addAccepted(exchangeMove);
  if (system.writeEnergyLog)
    system.writeAcceptedEnergyLog("fractional identity exchange", selectedComponent, system.runningEnergies + delta, {},
                                  delta.potentialEnergy(), probability);
  return delta;
}
