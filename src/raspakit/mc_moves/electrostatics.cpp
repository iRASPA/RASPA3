module;

module mc_moves_electrostatics;

import std;
import randomnumbers;
import mc_moves_acceptance;
import atom;
import atom_dynamics;
import molecule;
import ewald_structure_factor;
import interactions_bond_dipole;
import interactions_framework_molecule;
import interactions_external_field;
import interactions_polarization_energy;
import component;
import double3;
import running_energy;
import system;
import forcefield;
import interactions_ewald;
import interactions_intermolecular;
import interactions_polarization;
import interactions_mutual_polarization;
import mc_moves_cputime;
import mc_moves_move_types;

MC_Moves::FractionalElectrostatics::FractionalElectrostatics(EwaldTiming owner, Move::Timing label)
    : timing(owner), stage(label), netCharge(owner.system.ewaldMoveNetCharge())
{
}

RunningEnergy MC_Moves::FractionalElectrostatics::step(std::span<const Atom> added, std::span<const Atom> removed)
{
  System& system = timing.system;
  RunningEnergy energy = timed(system, timing.component, timing.move, stage, [&]
  {
    // The box already contains the rescaled atoms. Exclude their current
    // derivatives, or the retraced molecule for an outright removal.
    const auto replaced = added.empty() || removed.empty() ? removed : added;
    return Interactions::energyDifferenceEwaldFourier(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, continuing ? system.trialEik : system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, system.components, added, removed, netCharge,
        system.ewaldMoveChargeDerivative(replaced));
  });
  if (system.hasBondDipoles()) energy += system.bondDipoleRealDifference(added, removed);
  // With guest interactions omitted the reference charge is the fixed framework charge.
  if (!continuing && !system.forceField.omitInterInteractions)
    netCharge += Interactions::scaledNetChargeDifference(added, removed);
  continuing = true;
  return energy;
}

RunningEnergy MC_Moves::FractionalElectrostatics::insertionPolarization(
    std::span<Atom> integer, std::span<Atom> previous, std::span<Atom> trial, Interactions::TrialField& field)
{
  if (!timing.system.forceField.computePolarization) return {};
  const std::array insertions{Interactions::FractionalInsertion{integer, previous, trial, field}};
  return Interactions::fractionalInsertionPolarization(timing.system, insertions, neighborDelta);
}

RunningEnergy MC_Moves::FractionalElectrostatics::deletionPolarization(
    std::size_t component, std::size_t fractional, std::size_t selected, std::span<Atom> previous,
    std::span<Atom> oldInteger)
{
  System& system = timing.system;
  if (!system.forceField.computePolarization) return {};
  const std::array removed{Interactions::FractionalRescaling{system.spanOfMolecule(component, fractional), previous}};
  const std::array rescaled{Interactions::FractionalRescaling{system.spanOfMolecule(component, selected), oldInteger}};
  return Interactions::fractionalRescalePolarization(system, rescaled, neighborDelta, removed);
}

void MC_Moves::FractionalElectrostatics::accept() const
{
  System& system = timing.system;
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  Interactions::acceptFractionalField(system, neighborDelta);
}

RunningEnergy MC_Moves::ElectrostaticTrial::displace(System& system, Component& component, Move::Types move,
                                                     std::span<const Atom> trial, std::span<const Atom> old,
                                                     std::optional<std::span<const std::size_t>> moved)
{
  const auto fourier = timed(system, component, move, Move::Timing::Ewald, [&]
  {
    if (moved)
      return Interactions::energyDifferenceEwaldFourierMovedAtoms(
          system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
          system.forceField, system.simulationBox, system.components, trial, old, *moved);
    return Interactions::energyDifferenceEwaldFourier(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
        system.forceField, system.simulationBox, system.components, trial, old);
  });
  return finish(system, fourier, trial, old, std::nullopt, EwaldTiming{system, component, move});
}

static RunningEnergy replacementFourier(System& system, std::span<const Atom> added, std::span<const Atom> removed,
                                        std::uint8_t rescaledGroup = 0)
{
  return Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
      system.forceField, system.simulationBox, system.components, added, removed, system.ewaldMoveNetCharge(),
      system.ewaldMoveChargeDerivative(removed), {}, rescaledGroup);
}

RunningEnergy MC_Moves::ElectrostaticTrial::replace(System& system, std::span<const Atom> added,
                                                    std::span<const Atom> removed, std::optional<EwaldTiming> timing,
                                                    std::optional<std::span<const Atom>> background)
{
  const auto fourier = [&] { return replacementFourier(system, added, removed); };
  const auto energy = timing ? timed(timing->system, timing->component, timing->move, Move::Timing::Ewald, fourier)
                             : fourier();
  return finish(system, energy, added, removed, background, timing);
}

RunningEnergy MC_Moves::ElectrostaticTrial::finish(System& system, RunningEnergy energy, std::span<const Atom> added,
                                                   std::span<const Atom> removed,
                                                   std::optional<std::span<const Atom>> background,
                                                   std::optional<EwaldTiming> timing,
                                                   std::chrono::duration<double>* polarizationTime,
                                                   std::uint8_t rescaledGroup)
{
  unchanged = false;
  if (system.hasBondDipoles()) energy += system.bondDipoleRealDifference(added, removed, background);
  // Reciprocal polarization needs the trial sums including the changed dipoles.
  if (!system.forceField.computePolarization) return energy;
  if (delayed && system.forceField.mutualPolarization())
  {
    screenedMove = timing ? timing->move : Move::Types::SwapCBMC;
    ++system.mutualMC.screens;
    incoming = added;
    outgoing = removed;
  }
  const auto evaluatePolarization = [&]
  {
    return polarization.evaluate(system, added, removed, nullptr, rescaledGroup,
                                 timing && timing->move == Move::Types::Widom, delayed);
  };
  const bool measure = polarizationTime != nullptr;
  const auto start = measure ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
  energy.polarization +=
      timing ? timed(timing->system, timing->component, timing->move, Move::Timing::Polarization, evaluatePolarization)
             : evaluatePolarization();
  if (measure) *polarizationTime = std::chrono::steady_clock::now() - start;
  return energy;
}

RunningEnergy MC_Moves::ElectrostaticTrial::rescale(System& system, std::span<const Atom> trial,
                                                    std::span<const Atom> current, std::chrono::duration<double>* polarizationTime)
{
  if (polarizationTime) *polarizationTime = {};
  // In the VDW half of the coupling schedule all electrostatic sources,
  // target polarizabilities and group derivatives are unchanged. In
  // particular, acceptance must not swap in a previous rejected trial.
  if (std::ranges::equal(trial, current, {}, &Atom::scalingCoulomb, &Atom::scalingCoulomb))
  {
    unchanged = true;
    return {};
  }
  // For a single tagged fractional molecule the stored group sum is its
  // entire unit-coupling spectrum. Reactions can share a group, so check
  // ownership from the live atoms, including any neutral dipole endpoints.
  std::uint8_t group = current.front().groupId;
  if (group)
  {
    const auto ds = trial.front().scalingCoulomb - current.front().scalingCoulomb;
    if (!system.storedEik.hasGroupSums || system.forceField.omitInterInteractions ||
        !std::ranges::equal(trial, current, [=](const Atom& a, const Atom& b)
        {
          return a.groupId == group && b.groupId == group && a.componentId == b.componentId &&
                 a.position == b.position && a.charge == b.charge && a.scalingCoulomb - b.scalingCoulomb == ds;
        }) ||
        std::ranges::count_if(system.spanOfMoleculeAtoms(), [group](const Atom& atom)
                              { return atom.groupId == group; }) != std::ssize(current))
      group = 0;
  }
  return finish(system, replacementFourier(system, trial, current, group), trial, current, std::nullopt,
                std::nullopt, polarizationTime, group) +
         system.intraCoulombRescaleDifference(trial, current);
}

RunningEnergy MC_Moves::ElectrostaticTrial::timedRescale(EwaldTiming timing, std::span<const Atom> trial,
                                                           std::span<const Atom> current)
{
  auto& [system, component, move] = timing;
  const auto start = std::chrono::steady_clock::now();
  std::chrono::duration<double> polarizationTime{};
  const auto result = rescale(system, trial, current, &polarizationTime);
  const auto elapsed = std::chrono::steady_clock::now() - start;
  const auto record = [&](Move::Timing key, std::chrono::duration<double> time)
  {
    component.mc_moves_cputime[move][key] += time;
    system.mc_moves_cputime[move][key] += time;
  };
  if (move == Move::Types::WidomCFCMC || move == Move::Types::WidomCBCFCMC)
    record(Move::Timing::Ewald, elapsed);
  else
  {
    record(Move::Timing::LambdaEwald, elapsed - polarizationTime);
    record(Move::Timing::LambdaPolarization, polarizationTime);
  }
  return result;
}

// The proposal ratio, Rosenbluth weights and direct polarization were included
// in the first test. Only the change of (U_mutual - U_direct) remains. Use an
// independent draw and replace the surrogate in the running energy on success.
static bool acceptMutual(RandomNumber& random, System& system, RunningEnergy& difference,
                         std::span<const Atom> added, std::span<const Atom> removed,
                         std::span<const double3> inserted, Move::Types move, double* probability)
{
  if (added.empty() && removed.empty()) return true;
  const auto component = (added.empty() ? removed : added).front().componentId;
  const double exact = MC_Moves::timed(system, system.components[component], move, Move::Timing::Polarization, [&]
  {
    return Interactions::mutualTrialDifference(system, added, removed, inserted);
  });
  Interactions::Polarization::Statistics solve;
  solve.addLastSolve();
  auto& stats = system.mutualMC;
  ++stats.solves;
  stats.iterations += solve.iterations;
  stats.maximumIterations = std::max(stats.maximumIterations, solve.iterations);
  stats.maximumRelativeResidual = std::max(stats.maximumRelativeResidual, solve.lastRelativeResidual);
  const double factor = MC_Moves::boundedExp(-system.beta * (exact - difference.polarization));
  if (probability) *probability = std::min(1.0, *probability) * std::min(1.0, factor);
  if (!(random.uniform() < factor)) return false;
  ++stats.accepted;
  difference.polarization = exact;
  return true;
}

bool MC_Moves::ElectrostaticTrial::secondStage(RandomNumber& random, System& system, RunningEnergy& difference,
                                               double* probability)
{
  if (!delayed || !system.forceField.mutualPolarization()) return true;
  return acceptMutual(random, system, difference, incoming, outgoing, polarization.insertedField(), screenedMove, probability);
}

void MC_Moves::ElectrostaticTrial::accept(System& system) const
{
  if (unchanged) return;
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  polarization.accept(system);
}

void MC_Moves::ElectrostaticTrial::insertField(System& system, std::size_t component)
{
  polarization.insert(system, component, system.numberOfMoleculesPerComponent[component] - 1);
}

MC_Moves::PairFieldTrial::PairFieldTrial(System& box, std::span<Atom> added, std::span<Atom> removed)
    : system(box), trial(added), old(removed)
{
  if (!box.forceField.computePolarization) return;
  const auto count = added.size() + removed.size();
  auto storage = fields.reset(count);
  newField = storage.first(added.size());
  oldField = storage.subspan(added.size(), removed.size());
}

std::optional<RunningEnergy> MC_Moves::PairFieldTrial::pairs(bool checkOverlap)
{
  const auto& ff = system.forceField;
  const auto atoms = system.spanOfMoleculeAtoms();
  if (ff.computePolarization && !ff.omitInterPolarization)
  {
    neighborDelta = system.spanOfMoleculeElectricFieldNew();
    std::ranges::fill(neighborDelta, double3{});
    return Interactions::computeInterMolecularPolarizationElectricFieldDifference(
        ff, system.simulationBox, neighborDelta, newField, oldField, atoms, trial, old, checkOverlap, &system.cellList());
  }
  return Interactions::computeInterMolecularEnergyDifference(
      ff, system.simulationBox, system.cellList(), atoms, trial, old, checkOverlap);
}

RunningEnergy MC_Moves::PairFieldTrial::correction(Component& component, Move::Types move)
{
  const auto& ff = system.forceField;
  const auto& box = system.simulationBox;
  const bool swap = trial.empty() || old.empty();
  const bool dipoles = system.hasBondDipoles();
  const auto real = [&]
  {
    // When the reciprocal field is included, the stored old field is authoritative.
    const auto previous = ff.useEwaldGuestPolarization ? std::span<double3>{} : oldField;
    return system.bondDipoleRealDifference(trial, old, std::nullopt, newField, previous, neighborDelta);
  };
  const bool fuse = dipoles && ff.computePolarization && ff.useEwaldGuestPolarization && trial.size() == 3;
  auto energy = timed(system, component, move, Move::Timing::Ewald, [&]
  {
    const double netCharge = swap ? system.ewaldMoveNetCharge() : 0.0;
    std::array<double, maximumNumberOfDUDlambdaGroups> derivative{};
    if (swap) derivative = system.ewaldMoveChargeDerivative(old);
    auto delta = ff.computePolarization && !ff.useEwaldGuestPolarization && system.numberOfFrameworkAtoms != 0
        ? Interactions::energyDifferenceEwaldFourier(
              system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.frameworkFieldEik(),
              system.storedEik, system.trialEik, ff, box, system.components, newField, oldField, trial, old,
              netCharge, derivative)
        : Interactions::energyDifferenceEwaldFourier(
              system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
              ff, box, system.components, trial, old, netCharge, derivative,
              fuse ? newField : std::span<double3>{});
    // Conventional swaps include the real dipole part in their Ewald timer.
    if (swap && dipoles) delta += real();
    return delta;
  });
  if (!swap && dipoles) energy += real();
  if (!ff.computePolarization) return energy;
  if (ff.mutualPolarization())
  {
    screenedMove = move;
    ++system.mutualMC.screens;
  }
  timed(system, component, move, Move::Timing::Polarization, [&]
  {
    if (ff.useEwaldGuestPolarization)
    {
      if (!fuse) Interactions::addTrialGuestField(system, trial, newField);
      Interactions::addReciprocalNeighborDelta(system, neighborDelta);
      if (!old.empty())
      {
        const auto offset = static_cast<std::size_t>(old.data() - system.spanOfMoleculeAtoms().data());
        const auto stored = system.spanOfMoleculeElectricField().subspan(offset, old.size());
        for (std::size_t i = 0; i < old.size(); ++i)
        {
          oldField[i] = -stored[i];
          neighborDelta[offset + i] = {};
        }
      }
    }
    energy += Interactions::computePolarizationEnergyDifference(ff, newField, oldField, trial, old);
    if (!ff.omitInterPolarization)
      energy += Interactions::computePolarizationEnergyNeighborDifference(
          ff, system.spanOfMoleculeElectricField(), neighborDelta, system.spanOfMoleculeAtoms(), neighborDelta);
  });
  return energy;
}

std::optional<RunningEnergy> MC_Moves::PairFieldTrial::displacement(Move::Types move, std::size_t component,
                                                                    std::size_t molecule)
{
  auto& species = system.components[component];
  const auto inter = timed(system, species, move, Move::Timing::MoleculeMolecule,
                           [&] { return pairs(!system.crossLinks.moleculeIsLinked(component, molecule)); });
  // Linked molecules require a separate overlap check which excludes the linked pairs.
  if (!inter || system.crossLinkedMoleculeOverlaps(component, molecule, trial)) return std::nullopt;
  return *inter + correction(species, move) + system.crossLinkEnergyDifference(component, molecule, trial, old);
}

bool MC_Moves::PairFieldTrial::secondStage(RandomNumber& random, RunningEnergy& difference, double* probability)
{
  if (!system.forceField.mutualPolarization()) return true;
  // The fused pair loop keeps the incoming molecule separate until acceptance.
  if (!old.empty() && !trial.empty())
  {
    const auto offset = system.moleculeData[old.front().moleculeId].atomIndex;
    std::ranges::copy(newField, system.spanOfMoleculeElectricFieldNew().subspan(offset, old.size()).begin());
  }
  return acceptMutual(random, system, difference, trial, old, newField, screenedMove, probability);
}

void MC_Moves::PairFieldTrial::accept() const
{
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  if (!system.forceField.computePolarization) return;
  if (!neighborDelta.empty()) Interactions::acceptGuestField(system);
  if (!trial.empty() && !old.empty())
  {
    const auto offset = static_cast<std::size_t>(old.data() - system.spanOfMoleculeAtoms().data());
    std::ranges::copy(newField, system.spanOfMoleculeElectricField().subspan(offset, old.size()).begin());
  }
}

std::optional<RunningEnergy> MC_Moves::PairFieldTrial::fullDisplacement(Move::Types move, std::size_t componentId,
                                                                      std::size_t molecule)
{
  auto& component = system.components[componentId];
  std::optional<RunningEnergy> externalFieldMolecule =
      timed(system, component, move, Move::Timing::ExternalFieldMolecule,
            [&]
            {
              return Interactions::computeExternalFieldEnergyDifference(
                  system.hasExternalField, system.forceField, system.simulationBox,
                  system.externalFieldInterpolationGrid, trial, old);
            });
  if (!externalFieldMolecule.has_value()) return std::nullopt;

  std::optional<RunningEnergy> frameworkMolecule =
      timed(system, component, move, Move::Timing::FrameworkMolecule,
            [&]() -> std::optional<RunningEnergy>
            {
              if (system.forceField.computePolarization)
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                    system.spanOfFrameworkAtoms(), newField, oldField,
                    trial, old);
              }
              return Interactions::computeFrameworkMoleculeEnergyDifference(
                  system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                  system.frameworkCellList(), system.spanOfFrameworkAtoms(), trial, old);
            });
  if (!frameworkMolecule.has_value()) return std::nullopt;

  const auto guest = displacement(move, componentId, molecule);
  if (!guest) return std::nullopt;
  return *externalFieldMolecule + *frameworkMolecule + *guest;
}

MC_Moves::SmartDrift MC_Moves::smartMoleculeDrift(System& system, std::span<const Atom> selected, bool linked,
                                                  const Molecule* rotating, const PairFieldTrial* trial)
{
  namespace BD = Interactions::BondDipoles;
  const auto& ff = system.forceField;
  const auto& box = system.simulationBox;
  const auto atoms = system.spanOfMoleculeAtoms();
  if (selected.empty()) return {};
  auto& scratch = BD::realScratch();
  auto& dynamics = scratch.selectedDynamics;
  dynamics.assign(selected.size(), AtomDynamics{});
  Interactions::computeFrameworkMoleculeGradient(ff, box, system.spanOfFrameworkAtoms(), selected, dynamics,
                                                 system.interpolationGrids, system.framework);
  // Excluded bonded neighbours would dominate the drift of a linked molecule.
  // Leave their pair sum out of both proposals. The energy includes the link correction.
  if (!linked) Interactions::computeInterMolecularGradientMolecule(ff, box, atoms, selected, dynamics);

  std::span<double3> field;
  std::span<const BD::Site> inducedSites;
  const EwaldStructureFactor* framework = nullptr;
  const bool dipoles = ff.useCharge && system.hasBondDipoles();
  if (dipoles || (ff.useCharge && ff.computePolarization))
  {
    auto& sites = scratch.trialSites;
    auto& others = scratch.others;
    sites.clear();
    others.clear();
    if (dipoles)
    {
      BD::append(sites, system.components, selected);
      if (!ff.omitInterInteractions) BD::append(others, system.components, atoms);
    }
    if (ff.computePolarization)
    {
      const auto offset = system.moleculeData[selected.front().moleculeId].atomIndex;
      field = trial ? trial->newField : system.spanOfMoleculeElectricField().subspan(offset, selected.size());
      if (!ff.useEwaldGuestPolarization && system.numberOfFrameworkAtoms && ff.usesEwaldFourier())
        framework = &system.frameworkFieldEik();
      // A point moment (a == b) differentiates its center only. The neighbor
      // scratch field already includes the accepted field plus the trial delta.
      const auto appendProbe = [&](auto& list, const Atom& atom, double3 value, std::size_t i)
      {
        const double alpha = Interactions::scaledPolarizability(ff, atom);
        if (alpha != 0.0) list.push_back({atom.position, alpha * value, i, i});
      };
      for (std::size_t i = 0; i < selected.size(); ++i) appendProbe(sites, selected[i], field[i], i);
      if (!ff.omitInterInteractions && !ff.omitInterPolarization)
      {
        const auto neighbors = trial ? system.spanOfMoleculeElectricFieldNew() : system.spanOfMoleculeElectricField();
        const auto first = others.size();
        // Preserve global source order across moves, even when the next
        // proposal selects another molecule. The real pass skips self pairs.
        for (std::size_t i = 0; i < offset; ++i) appendProbe(others, atoms[i], neighbors[i], i);
        if (ff.useEwaldGuestPolarization)
          for (std::size_t i = 0; i < selected.size(); ++i) appendProbe(others, selected[i], field[i], offset + i);
        for (std::size_t i = offset + selected.size(); i < atoms.size(); ++i)
          appendProbe(others, atoms[i], neighbors[i], i);
        if (ff.useEwaldGuestPolarization) inducedSites = std::span(others).subspan(first);
      }
    }
    BD::real<true>(ff, box, system.spanOfFrameworkAtoms(), selected, sites, atoms, others,
                   nullptr, &system.frameworkCellList(), &system.cellList(), dynamics, system.frameworkWithBondDipoles());
  }
  Interactions::computeEwaldFourierGradientSingleMolecule(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, trial ? system.trialEik : system.storedEik,
      ff, box, system.components, selected, dynamics, field, inducedSites, framework);
  SmartDrift drift;
  for (const auto& atom : dynamics) drift.force -= atom.gradient;
  if (rotating)
  {
    const auto& component = system.components[selected.front().componentId];
    const auto pivot = component.rigid ? rotating->centerOfMassPosition : selected[component.startingBead].position;
    for (std::size_t i = 0; i < selected.size(); ++i)
      drift.torque -= double3::cross(selected[i].position - pivot, dynamics[i].gradient);
  }
  return drift;
}
