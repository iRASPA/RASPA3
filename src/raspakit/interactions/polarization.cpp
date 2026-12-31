module;

module interactions_polarization;

import std;

import int3;
import double3;
import double3x3;
import atom;
import molecule;
import ewald_structure_factor;
import potential_pair_derivatives;
import potential_pair_coulomb;
import simulationbox;
import energy_status;
import energy_status_inter;
import units;
import running_energy;
import framework;
import component;
import forcefield;
import interactions_polarization_damping;
import interactions_polarization_energy;
import system;
import mc_cell_list;
import interactions_bond_dipole;
import interactions_direct_polarization;
import interactions_mutual_polarization;
import interactions_ewald;
import interactions_framework_molecule;
import interactions_intermolecular;

#include "field_profile.inc"

// The polarization coupling of an atom is scaled by its Coulomb scaling factor: a fractional (CFCMC)
// molecule decouples smoothly from the field as lambda decreases and feels no polarization at all below
// lambda = 1/2 -- where the VDW interaction is still (partially) off and the atom could approach a charge
// singularity where |E|^2 diverges. For integer molecules scalingCoulomb == 1 and nothing changes.
RunningEnergy Interactions::computePolarizationEnergyDifference(const ForceField &forceField,
                                                                std::span<double3> electricFieldNew,
                                                                std::span<double3> electricField,
                                                                std::span<Atom> moleculeAtomPositions)
{
  const auto old = moleculeAtomPositions.first(std::min(moleculeAtomPositions.size(), electricField.size()));
  return computePolarizationEnergyDifference(forceField, electricFieldNew, electricField, moleculeAtomPositions, old);
}

RunningEnergy Interactions::computePolarizationEnergyDifference(const ForceField &forceField,
                                                                std::span<double3> electricFieldNew,
                                                                std::span<double3> electricField,
                                                                std::span<Atom> moleculeAtomPositionsNew,
                                                                std::span<Atom> moleculeAtomPositionsOld)
{
  RunningEnergy energy;

  for (std::size_t i = 0; i < moleculeAtomPositionsNew.size(); ++i)
    energy.polarization += polarizationEnergy(forceField, moleculeAtomPositionsNew[i], electricFieldNew[i]);

  for (std::size_t i = 0; i < moleculeAtomPositionsOld.size(); ++i)
    energy.polarization -= polarizationEnergy(forceField, moleculeAtomPositionsOld[i], electricField[i]);

  return energy;
}

RunningEnergy Interactions::computePolarizationEnergyNeighborDifference(const ForceField &forceField,
                                                                       std::span<const double3> electricField,
                                                                       std::span<const double3> electricFieldDelta,
                                                                       std::span<const Atom> moleculeAtoms,
                                                                       std::span<double3> updated)
{
  thread_local FieldProfile reduction{profileStage("neighbor_energy")};
  const auto begin = reduction.start();
  RunningEnergy energy;

  for (std::size_t i = 0; i < moleculeAtoms.size(); ++i)
  {
    const double polarizability = scaledPolarizability(forceField, moleculeAtoms[i]);
    double3 electricFieldOld = electricField[i];
    const double3 electricFieldNew = electricFieldOld + electricFieldDelta[i];
    if (!updated.empty()) updated[i] = electricFieldNew;
    if (polarizability == 0.0) continue;  // (see 'polarizationEnergy')
    energy.polarization -= 0.5 * polarizability *
                           (double3::dot(electricFieldNew, electricFieldNew) -
                            double3::dot(electricFieldOld, electricFieldOld));
  }

  reduction.finish(begin);
  return energy;
}

namespace
{
// One whole source molecule at fixed geometry. A scale of one gives dE/ds even at zero coupling.
// Search directly around the midpoint for dipoles, since either endpoint can be outside the cutoff.
template <typename Add>
void visitMolecularField(const System& system, std::span<const Atom> source, double scale,
                         std::span<const Atom> targets, const MCCellList* cells, Add add,
                         std::span<const std::uint8_t> excluded = {}, std::span<const Atom> otherState = {})
{
  namespace BD = Interactions::BondDipoles;
  if (scale == 0.0) return;
  const auto& ff = system.forceField;
  const auto& box = system.simulationBox;
  const double cutoff = ff.cutOffCoulomb;
  const auto visit = [&](double3 position, auto field)
  {
    const auto probe = [&](std::size_t i)
    {
      const auto& atom = targets[i];
      if (!excluded.empty() && excluded[atom.moleculeId]) return;
      if (cells && atom.moleculeId == source.front().moleculeId && atom.componentId == source.front().componentId)
        return;
      const double3 r = box.applyPeriodicBoundaryConditions(atom.position - position);
      if (r.length_squared() < cutoff * cutoff) add(i, field(atom, r));
    };
    if (cells && cells->enabled && cells->valid)
      cells->forEachRecordWithin(box, position, cutoff,
                                 [&](const auto& entry, const auto&) { probe(entry.atomIndex); });
    else
      for (std::size_t i = 0; i < targets.size(); ++i) probe(i);
  };
  const auto stationary = [&](std::size_t i)
  { return !otherState.empty() && source[i].position == otherState[i].position; };
  for (std::size_t i = 0; i < source.size(); ++i)
  {
    const Atom& atom = source[i];
    if (atom.charge == 0.0 || stationary(i)) continue;
    visit(atom.position, [&](const Atom& probe, double3 r)
    {
      const auto f = Interactions::Polarization::fieldFactors<1>(ff, r.length_squared(), probe, atom, atom);
      return (-scale * atom.charge * f.firstDerivativeFactor) * r;
    });
  }
  for (const auto& bond : system.components[source.front().componentId].bondDipoles)
  {
    if (stationary(bond.A) && stationary(bond.B)) continue;
    const auto d = BD::site(source, 0, bond);
    visit(d.position, [&](const Atom& probe, double3 r)
    {
      const auto f = Interactions::Polarization::fieldFactors<2>(ff, r.length_squared(), probe, source[d.a], source[d.b]);
      return scale * BD::momentField(f.firstDerivativeFactor, f.secondDerivativeFactor, d.moment, r);
    });
  }
}

// Energy-only probes and dU/dlambda never commit these fields. A site with
// zero target coupling can still be a source, so retain the entire spectrum.
//
// 'rescaled' are the atoms of the molecules of 'atoms' whose coupling a trial changes at fixed positions, with the
// coupling of the trial. A site that the trial couples has no polarizability in 'atoms' while these hold the old
// coupling, and its field was not gathered: the energy of the trial was then taken with the new polarizability and
// a field that had the real-space change of the sources and not the reciprocal one. (No caller has such a trial
// with these fields at present: the energy-only trials are the Widom insertions.)
void gatherPolarizable(const System& system, std::span<const Atom> atoms, std::span<double3> field,
                       const EwaldStructureFactor& total, const EwaldStructureFactor& subtract, std::size_t group = 0,
                       std::span<const Atom> rescaled = {})
{
  const auto& ff = system.forceField;
  thread_local std::vector<std::uint8_t> coupledByTrial;
  coupledByTrial.clear();
  if (!rescaled.empty())
  {
    coupledByTrial.assign(atoms.size(), 0);
    for (std::size_t i = 0; i < rescaled.size();)
    {
      const std::size_t count = system.components[rescaled[i].componentId].definedAtoms.size();
      const std::size_t first = system.moleculeData[rescaled[i].moleculeId].atomIndex;
      for (std::size_t k = 0; k < count && i + k < rescaled.size() && first + k < atoms.size(); ++k)
      {
        if (Interactions::scaledPolarizability(ff, rescaled[i + k]) != 0.0) coupledByTrial[first + k] = 1;
      }
      i += count;
    }
  }
  const auto active = [&](std::size_t i)
  {
    return Interactions::scaledPolarizability(ff, atoms[i]) != 0.0 ||
           (!coupledByTrial.empty() && coupledByTrial[i] != 0);
  };
  if (std::ranges::all_of(std::views::iota(0uz, atoms.size()), active))
    return Interactions::addEwaldFieldFromSums(ff, system.simulationBox, atoms, field, total, subtract, group);

  auto& probes = Interactions::BondDipoles::realScratch().probes;
  probes.clear();
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    if (active(i)) probes.push_back(atoms[i]);
  }
  if (probes.empty()) return;
  auto compact = field.first(probes.size());
  Interactions::addEwaldFieldFromSums(ff, system.simulationBox, probes, compact, total, subtract, group);
  // Expand in reverse so a destination cannot overwrite an unread entry.
  auto n = probes.size();
  for (std::size_t i = atoms.size(); i-- > 0;)
    field[i] = active(i) ? compact[--n] : double3{};
}
}  // namespace

double Interactions::PolarizationTrial::evaluate(System& system, std::span<const Atom> added,
                                                 std::span<const Atom> removed,
                                                 const EwaldStructureFactor* original, std::uint8_t rescaledGroup,
                                                 bool energyOnly, bool directScreen)
{
  const auto& ff = system.forceField;
  staged = false;
  if (!ff.computePolarization) return 0.0;
  if (ff.mutualPolarization() && (rescaledGroup || original))
    throw std::runtime_error("Mutual polarization does not support fractional or composite electrostatic trials");
  // Multiple-try growth reuses the same scratch space for successive candidates.
  next = 0;
  if (!inserted.values().empty()) inserted.reset(0);
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto stored = system.spanOfMoleculeElectricField();
  const auto scratch = system.spanOfMoleculeElectricFieldNew();
  const auto& box = system.simulationBox;
  const bool inter = ff.useCharge && !ff.omitInterInteractions && !ff.omitInterPolarization;
  double difference{};
  if (inter) std::ranges::fill(scratch, double3{});
  // A lambda step changes only source strengths (see below).
  const bool sourceStrengthsOnly =
      std::ranges::equal(added, removed, [](const Atom& a, const Atom& b)
                         { return a.moleculeId == b.moleculeId && a.componentId == b.componentId &&
                                  a.type == b.type && a.charge == b.charge && a.position == b.position; });
  // A lambda step is a fractional trial as well, also when it comes without a group or an original spectrum. The
  // branch for it below ends with the difference of the direct polarization and never reaches the solve for the
  // induced moments: with mutual polarization that difference was returned as the change of the energy of the
  // self-consistent moments, which the running energies hold. (A trial that leaves every coupling as it is changes
  // no source and no polarizability, and is not refused.)
  if (ff.mutualPolarization() && sourceStrengthsOnly &&
      !std::ranges::equal(added, removed, {}, &Atom::scalingCoulomb, &Atom::scalingCoulomb))
    throw std::runtime_error("Mutual polarization does not support fractional or composite electrostatic trials");
  if (ff.useEwaldGuestPolarization)
  {
    const auto& reference = original ? *original : system.storedEik;
    if (rescaledGroup)
      addRescaledGroupField(ff, box, atoms, scratch, reference, rescaledGroup,
                            added.front().scalingCoulomb - removed.front().scalingCoulomb);
    else if (energyOnly)
      gatherPolarizable(system, atoms, scratch, system.trialEik, reference, 0,
                        sourceStrengthsOnly ? added : std::span<const Atom>{});
    else
      addEwaldFieldFromSums(ff, box, atoms, scratch, system.trialEik, reference);
  }

  // The live slots may already hold trial coordinates or scalings. Only their original
  // atom offsets and the stored fields are authoritative until the move is accepted.
  const auto eachMolecule = [&](std::span<const Atom> batch, auto visit)
  {
    for (std::size_t i = 0; i < batch.size();)
    {
      const auto count = system.components[batch[i].componentId].definedAtoms.size();
      visit(batch.subspan(i, count), i);
      i += count;
    }
  };
  // A lambda step changes only source strengths. Reuse the old fields and visit
  // nearby targets once per changed source, with one reciprocal gather for the batch.
  if (sourceStrengthsOnly)
  {
    eachMolecule(added, [&](auto molecule, std::size_t offset)
    {
      accumulateRescaledField(system, molecule, removed.subspan(offset, molecule.size()), scratch);
    });
    if (inter)
      difference += computePolarizationEnergyNeighborDifference(ff, stored, scratch, atoms, scratch).polarization;
    eachMolecule(added, [&](auto molecule, std::size_t offset)
    {
      const auto first = system.moleculeData[molecule.front().moleculeId].atomIndex;
      for (std::size_t i = 0; i < molecule.size(); ++i)
      {
        // The neighbour sum used the live coupling, which may already be the trial value.
        const double oldScale = removed[offset + i].scalingCoulomb;
        const double liveScale = inter ? atoms[first + i].scalingCoulomb : oldScale;
        const auto& field = inter ? scratch[first + i] : stored[first + i];
        // (a site without polarizability, or one whose coupling does not change, has no such energy, whatever its
        // field is: as in 'polarizationEnergy')
        const double polarizability = scaledPolarizability(ff, molecule[i], molecule[i].scalingCoulomb - liveScale);
        if (polarizability != 0.0) difference -= 0.5 * polarizability * field.length_squared();
        if (liveScale != oldScale)
        {
          const double livePolarizability = scaledPolarizability(ff, molecule[i], liveScale - oldScale);
          if (livePolarizability != 0.0) difference -= 0.5 * livePolarizability * stored[first + i].length_squared();
        }
      }
    });
    staged = inter && !energyOnly;
    return difference;
  }

  // These buffers are used only during evaluation. Pending trials retain their
  // fields in the box and their inserted molecules in the trial object.
  auto& replaced = Interactions::BondDipoles::realScratch().replaced;
  auto& incoming = Interactions::BondDipoles::realScratch().incoming;
  replaced.assign(system.moleculeData.size(), 0);
  incoming.assign(added.size(), double3{});
  const bool single = !added.empty() && added.size() == system.components[added.front().componentId].definedAtoms.size();
  const bool partial = single && BondDipoles::partialDisplacement(added, removed);
  eachMolecule(removed, [&](auto molecule, auto)
  {
    const auto id = molecule.front().moleculeId;
    replaced[id] = true;
    const auto field = stored.subspan(system.moleculeData[id].atomIndex, molecule.size());
    for (std::size_t i = 0; i < molecule.size(); ++i)
      difference -= polarizationEnergy(ff, molecule[i], field[i]);
  });

  // Combine all changes before squaring the field, including the cross terms of different sources.
  if (inter)
  {
    const auto change = [&](std::span<const Atom> batch, std::span<const Atom> other, double sign)
    {
      eachMolecule(batch, [&](auto source, auto)
      {
        visitMolecularField(system, source, sign * source.front().scalingCoulomb, atoms, &system.cellList(),
                            [&](std::size_t i, double3 value) { scratch[i] += value; }, replaced,
                            partial ? other : std::span<const Atom>{});
      });
    };
    change(removed, added, -1.0);
    change(added, removed, 1.0);

    // Direct guest fields exclude the probe's own molecule. A stationary probe
    // therefore keeps its field, except when reciprocal images also contribute.
    auto& probes = Interactions::BondDipoles::realScratch().probes;
    auto& slots = Interactions::BondDipoles::realScratch().slots;
    const bool reuse = partial && !ff.useEwaldGuestPolarization && system.numberOfFrameworkAtoms == 0;
    if (reuse)
    {
      probes.clear();
      slots.clear();
      const auto offset = system.moleculeData[added.front().moleculeId].atomIndex;
      for (std::size_t i = 0; i < added.size(); ++i)
      {
        if (added[i].position == removed[i].position)
          incoming[i] = stored[offset + i];
        else
        {
          probes.push_back(added[i]);
          slots.push_back(i);
        }
      }
    }
    const auto targets = reuse ? std::span<const Atom>(probes) : added;
    const auto& cells = system.cellList();
    if (cells.enabled && cells.valid)
    {
      // Gather the stationary sources in one search per probe. The first endpoint may
      // lie just outside the Coulomb sphere even when its midpoint lies inside it.
      const double cutoff = ff.cutOffCoulomb;
      const double reach = cutoff + 0.5 * std::sqrt(system.maxDipoleBondLengthSquared);
      for (std::size_t i = 0; i < targets.size(); ++i)
      {
        const auto position = targets[i].position;
        auto& value = incoming[reuse ? slots[i] : i];
        cells.forEachRecordWithin(box, position, reach, [&](const auto& entry, const auto&)
        {
          if (replaced[entry.moleculeId]) return;
          const auto& source = atoms[entry.atomIndex];
          if (source.scalingCoulomb == 0.0) return;
          if (source.charge != 0.0)
          {
            const double3 r = box.applyPeriodicBoundaryConditions(position - source.position);
            if (r.length_squared() < cutoff * cutoff)
            {
              const auto f = Polarization::fieldFactors<1>(ff, r.length_squared(), targets[i], source, source);
              value -= (source.scalingCoulomb * source.charge * f.firstDerivativeFactor) * r;
            }
          }
          if (system.dipoleIndices.empty()) return;
          const auto start = system.moleculeData[entry.moleculeId].atomIndex;
          for (const auto& bond : system.dipoleIndices[source.componentId].startingAt(entry.atomIndex - start))
          {
            const auto d = BondDipoles::site(atoms, start, bond);
            const double3 r = box.applyPeriodicBoundaryConditions(position - d.position);
            if (r.length_squared() >= cutoff * cutoff) continue;
            const auto f = Polarization::fieldFactors<2>(ff, r.length_squared(), targets[i], atoms[d.a], atoms[d.b]);
            value +=
                d.scaling * BondDipoles::momentField(f.firstDerivativeFactor, f.secondDerivativeFactor, d.moment, r);
          }
        });
      }
    }
    else if (!targets.empty())
      eachMolecule(atoms, [&](auto source, auto)
      {
        if (replaced[source.front().moleculeId]) return;
        visitMolecularField(system, source, source.front().scalingCoulomb, targets, nullptr,
                            [&](std::size_t i, double3 value) { incoming[reuse ? slots[i] : i] += value; });
      });
    if (!single) computeInterMolecularElectricField(ff, box, incoming, added);
  }
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    if (!inter)
    {
      scratch[i] = stored[i];
      continue;
    }
    if (replaced[atoms[i].moleculeId]) continue;
    scratch[i] += stored[i];
    // (a site without polarizability has no such energy, whatever its field is: as in 'polarizationEnergy')
    const double polarizability = scaledPolarizability(ff, atoms[i]);
    if (polarizability == 0.0) continue;
    difference -= 0.5 * polarizability * (scratch[i].length_squared() - stored[i].length_squared());
  }

  if (!added.empty())
  {
    const auto host = system.spanOfFrameworkAtoms();
    if (!host.empty()) computeFrameworkMoleculeElectricField(ff, box, incoming, host, added);
    if ((!single || !host.empty()) && system.hasBondDipoles())
      BondDipoles::fullReal(ff, box, system.components, host, added, nullptr, {}, &system.frameworkCellList(), nullptr,
                            system.frameworkWithBondDipoles(), incoming);
    if (ff.useEwaldGuestPolarization)
    {
      addTrialGuestField(system, added, incoming);
    }
    else if (!host.empty() && ff.useCharge && ff.usesEwaldFourier())
      addEwaldFieldFromSums(ff, box, added, incoming, system.frameworkFieldEik(), {});
    std::span<double3> pending;
    eachMolecule(added, [&](auto molecule, std::size_t offset)
    {
      const auto id = molecule.front().moleculeId;
      const auto field = std::span(incoming).subspan(offset, molecule.size());
      if (id < replaced.size())
        std::ranges::copy(field, scratch.subspan(system.moleculeData[id].atomIndex).begin());
      else
      {
        if (pending.empty()) pending = inserted.reset(added.size() - offset);
        std::ranges::copy(field, pending.begin());
        pending = pending.subspan(field.size());
      }
      for (std::size_t i = 0; i < molecule.size(); ++i)
        difference += polarizationEnergy(ff, molecule[i], field[i]);
    });
  }
  staged = !energyOnly;
  if (ff.mutualPolarization() && !directScreen)
    return mutualTrialDifference(system, added, removed, inserted.values());
  return difference;
}

double Interactions::mutualTrialDifference(System& system, std::span<const Atom> added,
                                            std::span<const Atom> removed, std::span<const double3> inserted)
{
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto staged = system.spanOfMoleculeElectricFieldNew();
  // Preserve the accepted layout, structure factors and fields even on solver failure.
  // Displacements use the staged field directly. Only swaps need a compact field.
  auto& trial = BondDipoles::realScratch().probes;
  auto& compact = BondDipoles::realScratch().reciprocal;
  std::span<const double3> field = staged;
  if (added.size() == removed.size())
  {
    trial.assign(atoms.begin(), atoms.end());
    for (std::size_t i = 0; i < added.size();)
    {
      const auto& m = system.moleculeData.at(added[i].moleculeId);
      if (added[i].moleculeId != removed[i].moleculeId || added[i].componentId != m.componentId ||
          !m.numberOfAtoms || m.numberOfAtoms > added.size() - i)
        throw std::invalid_argument("Mutual displacement requires complete molecules with unchanged identities");
      std::ranges::copy(added.subspan(i, m.numberOfAtoms), trial.begin() + static_cast<std::ptrdiff_t>(m.atomIndex));
      i += m.numberOfAtoms;
    }
  }
  else
  {
    const auto changed = added.empty() ? removed : added;
    if ((!added.empty() && !removed.empty()) || inserted.size() != added.size() ||
        changed.size() != system.components.at(changed.front().componentId).definedAtoms.size() ||
        (!removed.empty() && removed.size() != system.moleculeData.at(removed.front().moleculeId).numberOfAtoms))
      throw std::invalid_argument("Mutual swap requires one complete insertion or deletion");
    const auto first = removed.empty() ? atoms.size() : system.moleculeData.at(removed.front().moleculeId).atomIndex;
    const auto end = first + removed.size();
    trial.assign_range(atoms.first(first));
    trial.append_range(added);
    trial.append_range(atoms.subspan(end));
    compact.assign_range(staged.first(first));
    compact.append_range(inserted);
    compact.append_range(staged.subspan(end));
    field = compact;
  }
  const auto solution = Polarization::solve(system.forceField, system.simulationBox, trial, field, system.components);
  return solution.energy - system.runningEnergies.polarization;
}

void Interactions::acceptGuestField(System& system)
{
  // Both vectors have the current layout. Only guest entries were staged.
  // Preserve the framework field and copy at most the smaller partition.
  const auto host = system.numberOfFrameworkAtoms;
  if (host < system.spanOfMoleculeElectricField().size())
  {
    std::copy_n(system.electricField.begin(), host, system.electricFieldNew.begin());
    system.electricField.swap(system.electricFieldNew);
  }
  else
    std::ranges::copy(system.spanOfMoleculeElectricFieldNew(), system.spanOfMoleculeElectricField().begin());
}

void Interactions::PolarizationTrial::accept(System& system) const
{
  if (staged) acceptGuestField(system);
}

void Interactions::PolarizationTrial::insert(System& system, std::size_t component, std::size_t slot)
{
  if (!staged) return;
  auto field = system.spanElectricFieldOld(component, slot);
  std::ranges::copy(inserted.values().subspan(next, field.size()), field.begin());
  next += field.size();
}

void Interactions::addTrialGuestField(const System& system, std::span<const Atom> atoms, std::span<double3> field)
{
  if (atoms.empty()) return;
  // The permanent trial sum already contains all fixed and mobile framework sources.
  addEwaldFieldFromSums(system.forceField, system.simulationBox, atoms, field, system.trialEik, {});
  Interactions::Polarization::permanentExclusions(system.forceField, system.components, atoms, field);
}

void Interactions::addReciprocalNeighborDelta(const System& system, std::span<double3> delta)
{
  if (system.forceField.useEwaldGuestPolarization)
    addEwaldFieldFromSums(system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), delta,
                          system.trialEik, system.storedEik);
}

void Interactions::accumulateRescaledField(const System& system, std::span<const Atom> newAtoms,
                                            std::span<const Atom> oldAtoms, std::span<double3> delta,
                                            std::vector<std::size_t>* touched)
{
  const auto& ff = system.forceField;
  if (!ff.useCharge || ff.omitInterInteractions || ff.omitInterPolarization || newAtoms.empty()) return;
  const double scale = newAtoms.front().scalingCoulomb - oldAtoms.front().scalingCoulomb;
  if (scale == 0.0) return;
  if (ff.useEwaldGuestPolarization)
  {
    const auto offset = system.moleculeData[oldAtoms.front().moleculeId].atomIndex;
    Interactions::Polarization::permanentExclusions(ff, system.components, newAtoms, delta.subspan(offset, newAtoms.size()),
                                              scale);
  }
  visitMolecularField(system, newAtoms, scale, system.spanOfMoleculeAtoms(), &system.cellList(),
                      [&](std::size_t i, double3 field)
                      {
                        if (touched) touched->push_back(i);
                        delta[i] += field;
                      });
}

std::span<double3> Interactions::fractionalNeighborDelta(System& system)
{
  if (system.forceField.omitInterPolarization) return {};
  const auto delta = system.spanOfMoleculeElectricFieldNew();
  std::ranges::fill(delta, double3{});
  if (!system.forceField.omitInterInteractions) addReciprocalNeighborDelta(system, delta);
  return delta;
}

void Interactions::acceptFractionalField(System& system, std::span<const double3> neighborDelta)
{
  if (neighborDelta.empty()) return;
  auto field = system.spanOfMoleculeElectricField();
  for (std::size_t i = 0; i < neighborDelta.size(); ++i) field[i] += neighborDelta[i];
}

RunningEnergy Interactions::fractionalRescalePolarization(System& system, std::span<const FractionalRescaling> rescaled,
                                                          std::span<double3>& neighborDelta,
                                                          std::span<const FractionalRescaling> removed)
{
  const auto& ff = system.forceField;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto stored = system.spanOfMoleculeElectricField();
  const auto slot = [&](std::span<double3> field, std::span<Atom> molecule)
  { return field.subspan(static_cast<std::size_t>(molecule.data() - atoms.data()), molecule.size()); };

  // First change the couplings at the old field. Keep outgoing and rescaled
  // contributions separate to preserve the summation order of paired moves.
  RunningEnergy difference, coupling;
  for (const auto& [current, previous] : removed)
    difference += computePolarizationEnergyDifference(ff, {}, slot(stored, current), {}, previous);
  for (const auto& [current, previous] : rescaled)
  {
    const auto field = slot(stored, current);
    coupling += computePolarizationEnergyDifference(ff, field, field, current, previous);
  }
  difference += coupling;
  neighborDelta = fractionalNeighborDelta(system);
  if (neighborDelta.empty()) return difference;

  // Combine all source changes before squaring the field. The removed
  // molecules have already lost their entire polarization energy above.
  for (const auto& [current, previous] : removed) accumulateRescaledField(system, current, previous, neighborDelta);
  for (const auto& [current, previous] : rescaled) accumulateRescaledField(system, current, previous, neighborDelta);
  for (const auto& change : removed) std::ranges::fill(slot(neighborDelta, change.current), double3{});
  difference += computePolarizationEnergyNeighborDifference(ff, stored, neighborDelta, atoms);
  return difference;
}

RunningEnergy Interactions::fractionalInsertionPolarization(System& system,
                                                            std::span<const FractionalInsertion> insertions,
                                                            std::span<double3>& neighborDelta)
{
  const auto& ff = system.forceField;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto stored = system.spanOfMoleculeElectricField();
  const bool inter = !ff.omitInterPolarization && !ff.omitInterInteractions;
  neighborDelta = fractionalNeighborDelta(system);
  RunningEnergy difference;
  for (const auto& [integer, previous, trial, storage] : insertions)
  {
    // First change the coupling at fixed field. The neighbor term below uses the new couplings.
    const auto oldField = stored.subspan(static_cast<std::size_t>(integer.data() - atoms.data()), integer.size());
    difference += computePolarizationEnergyDifference(ff, oldField, oldField, integer, previous);
    auto field = storage.reset(trial.size());
    if (system.numberOfFrameworkAtoms != 0)
    {
      computeFrameworkMoleculeElectricFieldDifference(ff, system.simulationBox, system.spanOfFrameworkAtoms(),
                                                       field, {}, trial, {});
      if (!ff.useEwaldGuestPolarization && ff.useCharge && ff.usesEwaldFourier())
        addEwaldFieldFromSums(ff, system.simulationBox, trial, field, system.frameworkFieldEik(), {});
    }
    if (inter)
    {
      accumulateRescaledField(system, integer, previous, neighborDelta);
      (void)computeInterMolecularPolarizationElectricFieldDifference(
          ff, system.simulationBox, neighborDelta, field, {}, atoms, trial, {});
      // Other trials have not been placed in the system yet.
      for (const auto& other : insertions)
        if (other.trial.data() != trial.data() && ff.useCharge)
          visitMolecularField(system, other.trial, other.trial.front().scalingCoulomb, trial, nullptr,
                              [&](std::size_t i, double3 contribution) { field[i] += contribution; });
    }
    if (system.hasBondDipoles())
      (void)system.bondDipoleRealDifference(trial, {}, std::nullopt, field, {}, neighborDelta);
    if (ff.useEwaldGuestPolarization) addTrialGuestField(system, trial, field);
    difference += computePolarizationEnergyDifference(ff, field, {}, trial, {});
  }
  // Square the combined field once to include cross terms from every member of the group.
  if (inter) difference += computePolarizationEnergyNeighborDifference(ff, stored, neighborDelta, atoms);
  return difference;
}

double Interactions::computePolarizationDUdlambda(const System& system, std::size_t groupId)
{
  const auto& forceField = system.forceField;
  const auto moleculeAtoms = system.spanOfMoleculeAtoms();
  const auto electricField = system.spanOfMoleculeElectricField();
  if (!forceField.computePolarization || groupId == 0) return 0.0;

  double value = 0.0;

  // Differentiate the explicit target coupling at fixed field first.
  for (std::size_t i = 0; i < moleculeAtoms.size(); ++i)
  {
    if (static_cast<std::size_t>(moleculeAtoms[i].groupId) != groupId) continue;
    const double polarizability = scaledPolarizability(forceField, moleculeAtoms[i], 1.0);
    if (polarizability == 0.0) continue;  // (see 'polarizationEnergy')
    value -= 0.5 * polarizability * double3::dot(electricField[i], electricField[i]);
  }

  // The unscaled group sum is dS/ds even at zero coupling. Remove the group's own
  // primary-cell fields and keep its periodic images.
  if (!forceField.useCharge || forceField.omitInterInteractions || forceField.omitInterPolarization) return value;

  auto& reciprocal = Interactions::BondDipoles::realScratch().reciprocal;
  reciprocal.clear();
  if (forceField.useEwaldGuestPolarization)
  {
    reciprocal.resize(moleculeAtoms.size());
    gatherPolarizable(system, moleculeAtoms, reciprocal, system.storedEik, {}, groupId);
  }
  for (std::size_t start = 0; start < moleculeAtoms.size();)
  {
    const auto& first = moleculeAtoms[start];
    const auto count = system.components[first.componentId].definedAtoms.size();
    if (first.groupId == groupId)
    {
      if (!reciprocal.empty())
        Interactions::Polarization::permanentExclusions(forceField, system.components, moleculeAtoms.subspan(start, count),
                                                  std::span(reciprocal).subspan(start, count), 1.0);
      visitMolecularField(system, moleculeAtoms.subspan(start, count), 1.0, moleculeAtoms, &system.cellList(),
                          [&](std::size_t j, double3 field)
                          {
                            const auto& atom = moleculeAtoms[j];
                            const double polarizability = scaledPolarizability(forceField, atom);
                            if (polarizability == 0.0) return;  // (see 'polarizationEnergy')
                            value -= polarizability * double3::dot(electricField[j], field);
                          });
    }
    start += count;
  }
  for (std::size_t i = 0; i < reciprocal.size(); ++i)
  {
    const auto& atom = moleculeAtoms[i];
    const double polarizability = scaledPolarizability(forceField, atom);
    if (polarizability == 0.0) continue;  // (see 'polarizationEnergy')
    value -= polarizability * double3::dot(electricField[i], reciprocal[i]);
  }
  return value;
}
