module;

module polymerization;

import std;

import archive;
import double3;
import double3x3;
import atom;
import molecule;
import system;
import simulationbox;
import component;
import running_energy;
import input_reader;
import randomnumbers;
import json;
import units;
import polymer_links;
import reactive_group;
import polymer_reactions;
import polymerization_settings;
import property_radical_waiting_times;
import property_polymer_chains;
import molecular_dynamics_spatial_decomposition;
import force_engine;
import lammps_io;
import lammps_topology;
import atom_dynamics;
import integrators_update;
import integrators_compute;

namespace
{
using ReactionEvent = Polymerization::ReactionEvent;

/// Whether 'value' is NaN or infinite. The build uses -ffast-math, under which the compiler folds std::isfinite,
/// 'value != value' and even an integer test of the bit pattern to a constant; the volatile copy keeps the test.
bool nonFinite(double value)
{
  volatile std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
  const std::uint64_t copy = bits;
  return ((copy >> 52) & 0x7FFu) == 0x7FFu;
}
bool nonFinite(const double3& value) { return nonFinite(value.x) || nonFinite(value.y) || nonFinite(value.z); }

/// Records the current types of the atoms of the molecule of 'group' in the event (before the reaction).
void snapshotTypes(const PolymerLinkTable& table, std::span<const Atom> atoms, std::size_t group, ReactionEvent& event)
{
  const PolymerAtomRef r = table.groupRef(group);
  const std::size_t start = table.layout.moleculeStart(r.componentId, r.moleculeIndex);
  const std::size_t end = start + table.layout.atomsPerMolecule[r.componentId];
  for (std::size_t g = start; g < end; ++g)
  {
    // (both groups of a reaction within one molecule list the molecule once)
    const bool present = std::ranges::any_of(event.retyped, [&](const auto& t) { return std::get<0>(t) == g; });
    if (!present) event.retyped.emplace_back(static_cast<std::uint32_t>(g), atoms[g].type, atoms[g].type);
  }
}

/// After the reaction: keeps the atoms whose type changed, with the type they have now.
void completeRetyping(std::span<const Atom> atoms, ReactionEvent& event)
{
  for (auto& [g, before, after] : event.retyped) after = atoms[g].type;
  std::erase_if(event.retyped, [](const auto& t) { return std::get<1>(t) == std::get<2>(t); });
}

std::string optionalText(const std::optional<double>& value, std::string_view format)
{
  return value.has_value() ? std::vformat(format, std::make_format_args(value.value())) : std::string("-");
}
}  // namespace

Polymerization::Polymerization(InputReader& reader) : md(reader), settings(reader.polymerizationSettings)
{
  reactionsFinished.assign(md.systems.size(), 0);
  numberOfScans.assign(md.systems.size(), 0);
  activationCycle.assign(md.systems.size(), 0);
  stereoRejections.assign(md.systems.size(), 0);
  orientationRejections.assign(md.systems.size(), 0);
  acceptedStrain.assign(md.systems.size(), 0.0);
  acceptedStrainCount.assign(md.systems.size(), 0);
  reactionsStoppedStep.assign(md.systems.size(), 0);
  eventFrames.assign(md.systems.size(), 0);

  for (std::size_t systemId = 0; const System& system : md.systems)
  {
    if (!system.crossLinks.bondTypes.empty())
    {
      throw std::runtime_error(std::format(
          "Polymerization: system {} defines 'CrossLinkBonds' (the equilibrium cross-link moves); they cannot be "
          "combined with the polymerization\n",
          systemId));
    }
    bool anyGroup = false;
    for (const Component& component : system.components) anyGroup |= !component.reactiveGroups.empty();
    if (!anyGroup)
    {
      throw std::runtime_error(std::format(
          "Polymerization: no component of system {} declares 'ReactiveGroups' in its molecule file\n", systemId));
    }
    if (system.polymerLinks.templates.empty())
    {
      throw std::runtime_error(std::format(
          "Polymerization: system {} has no 'Polymerization' block with the bonded tables of the product\n",
          systemId));
    }
    if (!system.polymerLinks.scheme.resolved || system.polymerLinks.scheme.empty())
    {
      throw std::runtime_error(std::format(
          "Polymerization: system {} has no 'Reactions' in its 'Polymerization' block\n", systemId));
    }
    if (settings.tacticity != Tacticity::None && !system.polymerLinks.scheme.hasStereo())
    {
      throw std::runtime_error(std::format(
          "Polymerization: 'Tacticity' is set but no reaction of system {} declares a stereocentre ('Stereo')\n",
          systemId));
    }
    ++systemId;
  }
}

void Polymerization::createOutputFiles()
{
  // restart: the MD driver's streams are reopened in append mode (a fresh run opens them in setup())
  md.createOutputFiles();
  openBondLogs();
}

void Polymerization::openBondLogs()
{
  if (!md.outputToFiles) return;
  const std::ios::openmode mode =
      (md.simulationStage != MolecularDynamicsSpatialDecomposition::SimulationStage::Uninitialized) ? std::ios::app
                                                                                                      : std::ios::out;
  std::filesystem::create_directories("output");
  bondLogs.clear();
  eventLogs.clear();
  for (std::size_t systemId = 0; systemId < md.systems.size(); ++systemId)
  {
    if (settings.writeEventFrames)
    {
      eventLogs.emplace_back(std::format("output/polymerization_events.s{}.jsonl", systemId), mode);
    }
    if (!settings.writeBondLog) continue;
    bondLogs.emplace_back(std::format("output/polymerization_bonds.s{}.txt", systemId), mode);
    if (mode == std::ios::out)
    {
      std::print(bondLogs.back(),
                 "# step cycle reaction group_a(component molecule group) group_b(component molecule group) "
                 "distance[A] conversion active bonds stereo strain[K] wait[ps] radical\n"
                 "# group_b, distance: '-' for a unimolecular reaction\n"
                 "# stereo: per stereocentre of the reaction the configuration (+/-) and the dyad with the centre "
                 "before it in the chain (m meso, r racemo, . none); '-' no stereocentre\n"
                 "# strain: angular strain of the new bond(s) at the reaction (with an 'OrientationTemperature'); "
                 "'-' not evaluated\n"
                 "# wait: waiting time of the reacting group(s) in an active state since their last reaction "
                 "(a/b for a bimolecular reaction); '-' not active\n"
                 "# radical: the id of the radical (living chain end) on each reacting group (a/b for a bimolecular "
                 "reaction; '-' none): the id a propagation hands from group_a to group_b, '*' born in this "
                 "reaction (initiation), 'x' died in this reaction (termination); the ids are listed in "
                 "'radicals' of output/polymer_topology.s<i>.json\n");
    }
  }
}

void Polymerization::writeSettings()
{
  if (!md.outputToFiles) return;
  for (std::size_t systemId = 0; const System& system : md.systems)
  {
    std::ostream stream(md.streams[systemId].rdbuf());
    const double scanTime = static_cast<double>(settings.scanEvery) * system.timeStep;
    std::print(stream, "Polymerization settings\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "    reaction scan every:             {} MD steps ({:g} ps)\n", settings.scanEvery, scanTime);
    std::print(stream, "    reactions start at cycle:        {}\n", settings.startCycle);
    std::print(stream, "    target conversion:               {:g}\n", settings.targetConversion);
    std::print(stream, "    maximum reactions per scan:      {}\n",
               settings.maximumReactionsPerScan == std::numeric_limits<std::size_t>::max()
                   ? std::string("unlimited")
                   : std::to_string(settings.maximumReactionsPerScan));
    std::print(stream, "    relaxation (force ramp):         {} MD steps\n", settings.relaxationSteps);
    if (system.polymerLinks.scheme.orientationWeighted())
    {
      std::print(stream, "    orientation weight:              p = p0 exp(-dU_angular / k_B T*) for the reactions with a T*\n");
    }
    else
    {
      std::print(stream, "    orientation weight:              none (distance criterion only)\n");
    }
    if (system.propertyRadicalWaitingTimes.has_value())
    {
      std::print(stream, "    waiting times:                   dt = t(next) - t(last reaction) per active group, {} bins per decade, written every {} cycles\n",
                 system.propertyRadicalWaitingTimes->binsPerDecade, system.propertyRadicalWaitingTimes->writeEvery);
    }
    if (system.propertyPolymerChains.has_value())
    {
      const PropertyPolymerChains& chains = system.propertyPolymerChains.value();
      std::print(stream, "    polymer chains:                  size and shape per chain length, {}, after the ramp plus {} steps, written every {} cycles\n",
                 chains.sampling == PropertyPolymerChains::Sampling::Periodic
                     ? std::format("sampled every {} MD steps", chains.sampleEvery)
                     : std::string("sampled before every reaction that changes a chain and at the end"),
                 chains.lagSteps, chains.writeEvery);
    }
    if (settings.tacticity != Tacticity::None)
    {
      std::print(stream, "    tacticity:                       {}{}, wrong-face candidates {}\n",
                 PolymerizationSettings::tacticityName(settings.tacticity),
                 settings.tacticity == Tacticity::Atactic
                     ? std::format(" (meso probability {:g})", settings.mesoProbability)
                     : std::string{},
                 settings.stereoSelective ? "skipped" : "accepted and driven by the restraint");
      std::print(stream, "    stereocentre restraint:          1/2 k (V - chi V_0)^2 with k/k_B {:g} [K], V_0 {:g}\n",
                 settings.chiralForceConstant, settings.chiralReferenceVolume);
    }
    else
    {
      std::print(stream, "    tacticity:                       not controlled (dyad statistics are reported)\n");
    }
    std::print(stream,
               "    engine:                          polymer overlay on the device with the device bonded kernels "
               "(resident integrator allowed), on the host otherwise\n");
    if (settings.writeEventFrames)
    {
      std::print(stream,
                 "    event frames:                    LAMMPS data file of {} in polymerization_events/s{}/ "
                 "(polymer bonds in the topology), records in output/polymerization_events.s{}.jsonl\n",
                 settings.eventFrameEvery == 1 ? std::string("every reaction frame")
                                               : std::format("one in {} reaction frames", settings.eventFrameEvery),
                 systemId, systemId);
    }
    std::print(stream, "\n");
    for (std::size_t componentId = 0; const Component& component : system.components)
    {
      for (std::size_t g = 0; const ReactiveGroup& group : component.reactiveGroups)
      {
        std::string atoms{};
        for (const auto& [role, atom] : group.atoms)
        {
          atoms += std::format("{}{} {} ({})", atoms.empty() ? "" : ", ", role, atom,
                               system.forceField.pseudoAtoms[component.atoms[atom].type].name);
        }
        std::print(stream, "    group {} of component {} ({}):   type '{}', state '{}', atoms {}\n", g, componentId,
                   component.name, group.type, group.initialState, atoms);
        ++g;
      }
      ++componentId;
    }
    std::print(stream, "\n");
    std::print(stream, "{}", system.polymerLinks.scheme.printStatus(scanTime));
    std::print(stream, "{}", system.polymerLinks.templates.printStatus());
    std::print(stream, "\n\n");
    std::flush(stream);
    ++systemId;
  }
}

void Polymerization::run()
{
  // Restarts can resume past md.setup(). Check the reaction driver before rebuilding any links.
  for (const System& system : md.systems)
    InputReader::validateElectrostatics(system, InputReader::SimulationType::Polymerization);

  md.beforeSystemStep = [this](std::size_t systemId) { beforeStep(systemId); };
  md.afterSystemStep = [this](std::size_t systemId) { afterStep(systemId); };
  md.extraStatus = [this](std::size_t systemId) { return status(systemId); };
  md.checkpointWriter = [this]() { writeBinaryRestartFile(*this); };

  // resumed from a restart: the derived caches (layout, term lists) are not archived
  for (System& system : md.systems)
  {
    if (system.polymerLinks.activated)
    {
      system.polymerLinks.activate(system.components, system.numberOfMoleculesPerComponent);
      system.polymerLinks.relaxationSteps = settings.relaxationSteps;
      system.polymerLinks.chiralForceConstant = settings.chiralForceConstant * Units::KelvinToEnergy;
      system.polymerLinks.chiralReferenceVolume = settings.chiralReferenceVolume;
      system.polymerLinks.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent,
                                  system.spanOfMoleculeAtoms());
    }
  }

  using Stage = MolecularDynamicsSpatialDecomposition::SimulationStage;
  switch (md.simulationStage)
  {
    case Stage::Uninitialized:
      md.setup();
      openBondLogs();
      writeSettings();
      [[fallthrough]];
    case Stage::PreInitialization:
      md.preInitialize();
      [[fallthrough]];
    case Stage::Initialization:
      md.initialize();
      [[fallthrough]];
    case Stage::Equilibration:
      md.equilibrate();
      [[fallthrough]];
    case Stage::Production:
      md.production();
      break;
    default:
      throw std::runtime_error("Polymerization::run(): no resume dispatch for the checkpointed simulation stage");
  }

  // with 'BeforeReaction' every chain counts once more at the end: the dead chains never react again
  for (std::size_t systemId = 0; System& system : md.systems)
  {
    if (system.propertyPolymerChains.has_value() &&
        system.propertyPolymerChains->sampling == PropertyPolymerChains::Sampling::BeforeReaction)
    {
      md.engines[systemId].downloadResidentState(system);
      system.propertyPolymerChains->sample(system.polymerLinks, system.forceField, system.components,
                                           system.simulationBox, system.spanOfMoleculeAtoms());
    }
    ++systemId;
  }

  if (md.outputToFiles)
  {
    for (std::size_t systemId = 0; System& system : md.systems)
    {
      std::ostream stream(md.streams[systemId].rdbuf());
      std::print(stream, "\n");
      std::print(stream, "Final polymerization state\n");
      std::print(stream, "========================================================================================================================\n");
      std::print(stream, "    reaction scans:                  {}\n", numberOfScans[systemId]);
      if (settings.tacticity != Tacticity::None)
      {
        std::print(stream, "    wrong-face candidates skipped:   {}\n", stereoRejections[systemId]);
      }
      std::print(stream, "{}", orientationText(systemId));
      std::print(stream, "{}", system.polymerLinks.printStatus(system.simulationBox, system.components, system.spanOfMoleculeAtoms()));
      std::print(stream, "{}", waitingTimeText(systemId));
      writeWaitingTimes(systemId, true);
      if (system.propertyPolymerChains.has_value())
      {
        std::print(stream, "{}", system.propertyPolymerChains->printStatus());
        system.propertyPolymerChains->writeOutput(systemId, md.currentCycle, system.polymerLinks, true);
      }
      std::flush(stream);
      writeTopology(systemId);
      ++systemId;
    }
  }
  md.tearDown();
}

std::string Polymerization::orientationText(std::size_t systemId) const
{
  if (!md.systems[systemId].polymerLinks.scheme.orientationWeighted()) return {};
  const std::size_t count = acceptedStrainCount[systemId];
  return std::format(
      "    orientation weight:              {} candidates rejected, mean angular strain of the accepted reactions {:.1f} [K]\n",
      orientationRejections[systemId], count > 0 ? acceptedStrain[systemId] / static_cast<double>(count) : 0.0);
}

std::string Polymerization::status(std::size_t systemId)
{
  const System& system = md.systems[systemId];
  if (!system.polymerLinks.activated) return {};
  return system.polymerLinks.printStatus(system.simulationBox, system.components, system.spanOfMoleculeAtoms()) +
         orientationText(systemId) + waitingTimeText(systemId) +
         (system.propertyPolymerChains.has_value() ? system.propertyPolymerChains->printStatus() : std::string{});
}

std::uint64_t Polymerization::waitingTimeReferenceStep(std::size_t systemId) const
{
  // (by the flag and not by a step above zero: reactions that the activation stopped were stopped at step zero)
  return reactionsFinished[systemId] ? reactionsStoppedStep[systemId] : md.systems[systemId].polymerLinks.currentStep;
}

std::string Polymerization::waitingTimeText(std::size_t systemId) const
{
  const System& system = md.systems[systemId];
  if (!system.propertyRadicalWaitingTimes.has_value()) return {};
  return system.propertyRadicalWaitingTimes->printStatus(system.polymerLinks, system.timeStep,
                                                         waitingTimeReferenceStep(systemId));
}

void Polymerization::writeWaitingTimes(std::size_t systemId, bool force) const
{
  const System& system = md.systems[systemId];
  if (!system.propertyRadicalWaitingTimes.has_value() || !md.outputToFiles) return;
  system.propertyRadicalWaitingTimes->writeOutput(systemId, md.currentCycle, system.polymerLinks, system.timeStep,
                                                  waitingTimeReferenceStep(systemId), force);
}

void Polymerization::beforeStep(std::size_t systemId)
{
  // The step is counted before it is taken: the forces that the MD step evaluates are those of the new step, so the
  // first step after a reaction (stamped with the step of its scan, at which its ramp is zero) integrates the first
  // increment of the ramp. Counted after the step, the forces of that step were evaluated at the step of the scan
  // still, and the first step after every reaction ran without any force of the new terms.
  if (md.simulationStage != MolecularDynamicsSpatialDecomposition::SimulationStage::Production) return;
  if (md.currentCycle < settings.startCycle) return;

  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;
  // The reactions are activated before the first step is counted, at step zero. Activated after that step, the step
  // ran on the monomers as they were (without the radicals of the initial events), and the first scan came in the
  // same call: with 'ScanEvery' of one the radicals reacted at a waiting time of zero, and the frame of that scan
  // was written over the files of the activation, both named after step 1.
  if (!table.activated)
  {
    // the activation retypes atoms and re-evaluates the forces on the host: the host state must be current
    md.engines[systemId].downloadResidentState(system);
    activate(systemId);
    // the initial events (or a target of zero) can meet the target conversion before the first scan
    if (!reactionsFinished[systemId] && table.conversion() >= settings.targetConversion) stopReactions(systemId);
  }
  ++table.currentStep;
}

void Polymerization::stopReactions(std::size_t systemId)
{
  const PolymerLinkTable& table = md.systems[systemId].polymerLinks;
  reactionsFinished[systemId] = 1;
  reactionsStoppedStep[systemId] = table.currentStep;
  if (md.outputToFiles)
  {
    std::ostream stream(md.streams[systemId].rdbuf());
    std::print(stream, "Polymerization: target conversion {:g} reached at cycle {} (step {}); the reactions stop\n\n",
               settings.targetConversion, md.currentCycle, table.currentStep);
  }
}

void Polymerization::afterStep(std::size_t systemId)
{
  if (md.simulationStage != MolecularDynamicsSpatialDecomposition::SimulationStage::Production) return;
  if (md.currentCycle < settings.startCycle) return;

  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;
  // (The reactions stop where the conversion has reached its target: after a scan here, and after the activation
  // in 'beforeStep'. Tested after the scan only, that scan still made its bonds past the target, and the stop was
  // stamped at the step of the scan.)

  writeWaitingTimes(systemId, false);
  if (system.propertyPolymerChains.has_value())
  {
    // sampled before the scan of the step, also after the reactions stopped (the chains keep relaxing)
    PropertyPolymerChains& chains = system.propertyPolymerChains.value();
    if (chains.sampling == PropertyPolymerChains::Sampling::Periodic && table.currentStep % chains.sampleEvery == 0)
    {
      md.engines[systemId].downloadResidentState(system);
      chains.sample(table, system.forceField, system.components, system.simulationBox, system.spanOfMoleculeAtoms());
    }
    if (md.outputToFiles) chains.writeOutput(systemId, md.currentCycle, table, false);
  }
  if (reactionsFinished[systemId]) return;
  if (table.currentStep % settings.scanEvery != 0) return;

  // the scan reads the positions (and a reaction modifies the atoms and re-evaluates the forces on the host):
  // with the resident integrator the device state is fetched first (a no-op when the host copy is current)
  md.engines[systemId].downloadResidentState(system);
  const std::vector<ReactionEvent> events = scan(systemId);
  ++numberOfScans[systemId];
  if (!events.empty())
  {
    topologyChanged(systemId);
    writeEventFrame(systemId, events);
  }

  if (table.conversion() >= settings.targetConversion) stopReactions(systemId);
}

void Polymerization::activate(std::size_t systemId)
{
  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;

  // A rigid molecule and a rigid fragment hold their masses in their body-fixed description (the centre of mass, the
  // body-fixed positions and the principal moments of inertia of the component), which a reaction does not rebuild:
  // a retyping to a pseudo atom of another mass would leave the dynamics of the body at the old masses while the
  // atoms and the molecule carry the new ones. And a FIXED term of a monomer is a constraint of the dynamics
  // (Component::distanceConstraints) that a reaction does not lift: a broken bond would stay held at its length, and
  // a retyped atom would have the template terms of its new type on top of the constraint. Refused before the first
  // reaction.
  for (const Component& component : system.components)
  {
    const auto constrained = [&](std::size_t atom)
    {
      return std::ranges::any_of(component.distanceConstraints,
                                 [&](const auto& constraint) { return constraint.a == atom || constraint.b == atom; });
    };
    for (const ReactiveGroup& group : component.reactiveGroups)
    {
      const auto type = std::ranges::find(table.scheme.types, group.type, &ReactionScheme::GroupType::name);
      if (type == table.scheme.types.end()) continue;
      const std::size_t typeIndex = static_cast<std::size_t>(std::distance(table.scheme.types.begin(), type));
      for (const ReactionRule& rule : table.scheme.rules)
      {
        for (const std::array<RoleIndex, 2>& pair : rule.breakAtoms)
        {
          if (rule.reactantType[pair[0].reactant] != typeIndex) continue;
          const std::optional<std::size_t> a = group.atomOf(type->roles[pair[0].role]);
          const std::optional<std::size_t> b = group.atomOf(type->roles[pair[1].role]);
          if (!a.has_value() || !b.has_value()) continue;
          // (a rigid molecule and a rigid fragment hold the two atoms at their distance as well, with no
          // constraint in the list to show for it, and so does a FIXED Urey-Bradley distance over an angle of
          // which the bond is an arm, together with the other arm)
          if (component.rigid ||
              (component.rigidFragmentContaining(*a).has_value() &&
               component.rigidFragmentContaining(*a) == component.rigidFragmentContaining(*b)))
          {
            throw std::runtime_error(std::format(
                "[Polymerization]: reaction '{}' breaks the bond {}-{} of component '{}' inside a rigid body, which "
                "holds the two atoms at their distance; make the atoms flexible with a stiff HARMONIC bond\n",
                rule.name, *a, *b, component.name));
          }
          const auto bonded = [&](std::size_t x, std::size_t y)
          {
            return x < component.connectivityTable.numberOfBeads &&
                   std::ranges::contains(component.connectivityTable.findAllNeighbors(x), y);
          };
          const auto overTheBond = [&](std::size_t x, std::size_t y)
          {
            for (const auto& [u, v] : {std::pair{x, y}, std::pair{y, x}})
            {
              for (const auto& [p, q] : {std::pair{*a, *b}, std::pair{*b, *a}})
              {
                if (u == p && v != q && bonded(q, v)) return true;
              }
            }
            return false;
          };
          if (std::ranges::any_of(
                  component.distanceConstraints, [&](const auto& constraint)
                  {
                    return (constraint.a == *a && constraint.b == *b) || (constraint.a == *b && constraint.b == *a) ||
                           (!bonded(constraint.a, constraint.b) && overTheBond(constraint.a, constraint.b));
                  }))
          {
            throw std::runtime_error(std::format(
                "[Polymerization]: reaction '{}' breaks the FIXED bond {}-{} of component '{}', a constraint of the "
                "dynamics that stays; use a stiff HARMONIC bond\n",
                rule.name, *a, *b, component.name));
          }
        }
        for (std::size_t i = 0; i < rule.reactants.size(); ++i)
        {
          if (rule.reactantType[i] != typeIndex) continue;
          for (const auto& [role, newType] : rule.retype[i])
          {
            const std::optional<std::size_t> atom = group.atomOf(type->roles[role]);
            if (!atom.has_value()) continue;
            if (constrained(*atom) && component.definedAtoms[*atom].first.type != newType)
            {
              throw std::runtime_error(std::format(
                  "[Polymerization]: reaction '{}' retypes atom {} of component '{}', which a FIXED term holds as a "
                  "constraint of the dynamics; use stiff potentials for its terms\n",
                  rule.name, *atom, component.name));
            }
            const bool inRigidBody =
                component.rigid ||
                std::ranges::any_of(component.fragmentGraph.fragments, [&](const auto& fragment)
                                    { return fragment.isRigidBody() && std::ranges::contains(fragment.atoms, *atom); });
            const auto& before = system.forceField.pseudoAtoms[component.definedAtoms[*atom].first.type];
            const auto& after = system.forceField.pseudoAtoms[newType];
            if (inRigidBody && before.mass != after.mass)
            {
              throw std::runtime_error(std::format(
                  "[Polymerization]: reaction '{}' retypes atom {} of component '{}' from '{}' ({} u) to '{}' ({} u), "
                  "an atom of a rigid {}; a rigid body keeps the masses it was set up with. Give the product pseudo "
                  "atom the same mass, or make the atom flexible\n",
                  rule.name, *atom, component.name, before.name, before.mass, after.name, after.mass,
                  component.rigid ? "molecule" : "fragment"));
            }
            // a flexible atom without mass takes no kick and keeps no momentum (an inverse mass of zero), the
            // site the molecular dynamics refuses at the start (System::masslessFlexibleSiteReason)
            if (!inRigidBody && !(after.mass > 0.0))
            {
              throw std::runtime_error(std::format(
                  "[Polymerization]: reaction '{}' retypes atom {} of component '{}' to '{}', a pseudo atom without "
                  "mass; a flexible atom needs a positive mass\n",
                  rule.name, *atom, component.name, after.name));
            }
          }
        }
      }
    }
  }

  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = settings.relaxationSteps;
  table.chiralForceConstant = settings.chiralForceConstant * Units::KelvinToEnergy;
  table.chiralReferenceVolume = settings.chiralReferenceVolume;
  activationCycle[systemId] = md.currentCycle;

  // the initial events of the unimolecular rules (the initial radicals): random eligible groups
  std::vector<ReactionEvent> events{};
  std::vector<std::size_t> applied(table.scheme.rules.size(), 0);
  for (std::size_t r = 0; r < table.scheme.rules.size(); ++r)
  {
    const ReactionRule& rule = table.scheme.rules[r];
    if (rule.bimolecular() || rule.initialEvents == 0) continue;
    // A group in the reactant state is eligible when the bonds that the rule breaks are still there: a bond is broken
    // once (PolymerLinkTable::apply refuses a second time), and an initial event of an earlier rule that left the
    // group in that state, or returned it there, has broken it already.
    std::vector<std::size_t> eligible{};
    for (std::size_t i = 0; i < table.numberOfGroups(); ++i)
    {
      if (table.typeOf(i) == rule.reactantType[0] && table.state(i) == rule.reactantState[0] &&
          table.canBreakBonds(rule, std::span<const std::size_t>(&i, 1), system.components))
        eligible.push_back(i);
    }
    const std::size_t count = std::min(rule.initialEvents, eligible.size());
    for (std::size_t n = 0; n < count; ++n)
    {
      const std::size_t pick =
          n + static_cast<std::size_t>(md.random.uniform() * static_cast<double>(eligible.size() - n));
      std::swap(eligible[n], eligible[std::min(pick, eligible.size() - 1)]);
      const std::size_t group = eligible[n];
      // (two groups with the atoms of the bond in common, which a molecule file cannot have and a component made in
      // a program can: the event of the first has broken it since the list was made)
      if (!table.canBreakBonds(rule, std::span<const std::size_t>(&group, 1), system.components)) continue;
      events.push_back(react(systemId, r, std::span<const std::size_t>(&group, 1), {}, {noAtom, noAtom}, 0.0, {}));
      ++applied[r];
    }
  }
  if (md.outputToFiles)
  {
    std::ostream stream(md.streams[systemId].rdbuf());
    std::string initial{};
    for (std::size_t r = 0; r < applied.size(); ++r)
    {
      if (applied[r] == 0) continue;
      initial += std::format(", {} initial '{}' event(s)", applied[r], table.scheme.rules[r].name);
    }
    std::print(stream, "Polymerization: activated at cycle {} with {} groups{}\n\n", md.currentCycle,
               table.numberOfGroups(), initial);
    std::flush(stream);
  }
  if (!events.empty())
  {
    topologyChanged(systemId);
    writeEventFrame(systemId, events);
  }
}

std::int8_t Polymerization::nextChirality(std::int8_t previous)
{
  if (previous == 0) return 0;
  switch (settings.tacticity)
  {
    case Tacticity::None:
      return 0;
    case Tacticity::Isotactic:
      return previous;
    case Tacticity::Syndiotactic:
      return static_cast<std::int8_t>(-previous);
    case Tacticity::Atactic:
      return md.random.uniform() < settings.mesoProbability ? previous : static_cast<std::int8_t>(-previous);
  }
  return 0;
}

Polymerization::ReactionEvent Polymerization::react(std::size_t systemId, std::size_t ruleIndex,
                                                    std::span<const std::size_t> groups,
                                                    std::span<const std::int8_t> chiralities,
                                                    std::array<std::uint32_t, 2> captureAtoms, double distance,
                                                    std::optional<double> strain)
{
  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;
  const std::vector<Component>& components = system.components;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const ReactionRule& rule = table.scheme.rules[ruleIndex];

  ReactionEvent event{};
  event.rule = static_cast<std::uint16_t>(ruleIndex);
  event.distance = distance;
  event.strain = strain;
  event.chirality.assign(chiralities.begin(), chiralities.end());
  for (std::size_t i = 0; i < groups.size(); ++i)
  {
    event.groups[i] = groups[i];
    event.atoms[i] = captureAtoms[i] != noAtom ? captureAtoms[i] : table.atomOf(groups[i], 0, components);
    // the waiting time of a reacting group in an active state since its last reaction, in ps
    if (table.active(groups[i]))
    {
      const std::uint64_t since = table.currentStep - std::min(table.currentStep, table.groupStep[groups[i]]);
      event.waitingTime[i] = static_cast<double>(since) * system.timeStep;
      if (system.propertyRadicalWaitingTimes.has_value())
      {
        system.propertyRadicalWaitingTimes->add(ruleIndex, event.waitingTime[i].value());
      }
    }
    snapshotTypes(table, atoms, groups[i], event);
  }

  // the stereo field of the log: per centre its configuration and the dyad with the centre before it in the chain
  // (from the geometry when the configuration is not controlled)
  std::vector<std::int8_t> nextChiralities(chiralities.size(), 0);
  if (!rule.stereoAtoms.empty())
  {
    std::string text{};
    for (std::size_t k = 0; k < rule.stereoAtoms.size(); ++k)
    {
      const std::array<std::uint32_t, 4> centreAtoms = table.stereoAtoms(rule, k, groups, components);
      const std::int8_t sign = chiralities[k] != 0
                                   ? chiralities[k]
                                   : table.geometricChirality(centreAtoms, system.simulationBox, atoms);
      const std::size_t centreGroup = groups[rule.stereoAtoms[k].centre.reactant];
      const std::size_t previous = table.previousGroup[centreGroup];
      std::int8_t before = 0;
      if (previous != PolymerLinkTable::noGroup)
      {
        const std::optional<std::size_t> centre = table.centreOf(previous);
        if (centre.has_value())
        {
          const StereoCentre& c = table.centres[centre.value()];
          before = c.chirality != 0 ? c.chirality : table.geometricChirality(c.atoms, system.simulationBox, atoms);
        }
      }
      const char dyad = before == 0 ? '.' : (before == sign ? 'm' : 'r');
      text += std::format("{}{}{}", k > 0 ? "/" : "", sign > 0 ? '+' : '-', dyad);
      if (rule.stereoAtoms[k].next.has_value()) nextChiralities[k] = nextChirality(chiralities[k]);
    }
    event.stereo = text;
  }

  // the chains of the reactants in their last configuration before the reaction changes them (a chain changed by
  // an earlier reaction of the same scan is still ramping and is skipped)
  if (system.propertyPolymerChains.has_value() &&
      system.propertyPolymerChains->sampling == PropertyPolymerChains::Sampling::BeforeReaction)
  {
    // The walks start at the atoms of the event, as they always did, and then at every atom of the reacting
    // groups: a reaction retypes, bonds and parts atoms of its groups, and a group whose own bond an earlier
    // reaction broke has them in more than one chain. Seeded with the atom of the event alone (the capture atom,
    // or the first atom of the group of a unimolecular reaction), the chain of the other piece was not measured
    // before it changed. For a group in one piece the further atoms are in the chain that is found already and
    // start no walk.
    std::vector<std::uint32_t> seeds(event.atoms.data(), event.atoms.data() + groups.size());
    for (const std::size_t group : groups)
    {
      const std::size_t numberOfRoles = table.scheme.types[table.typeOf(group)].roles.size();
      for (std::size_t role = 0; role < numberOfRoles; ++role)
      {
        seeds.push_back(table.atomOf(group, static_cast<std::uint16_t>(role), components));
      }
    }
    system.propertyPolymerChains->sample(table, system.forceField, components, system.simulationBox, atoms, seeds);
  }

  const std::size_t brokenBefore = table.brokenBonds.size();
  PolymerLinkTable::ApplyResult applied =
      table.apply(ruleIndex, groups, chiralities, nextChiralities, system.forceField, components, atoms,
                  std::span<Molecule>(system.moleculeData), system.simulationBox, table.currentStep);
  event.bonds = std::move(applied.bonds);
  event.radicalBefore = applied.radicalBefore;
  event.radicalAfter = applied.radicalAfter;
  event.radicalBorn = applied.born;
  event.radicalDied = applied.died;
  for (std::size_t i = brokenBefore; i < table.brokenBonds.size(); ++i) event.brokenBonds.push_back(i);
  completeRetyping(atoms, event);
  // A retyped atom of another mass keeps its momentum, not its velocity: kept at its velocity it changed the total
  // momentum by (m_after - m_before) v, a drift of the centre of mass the momentum constraint of the thermostat does
  // not take back (the change of kinetic energy is the thermostat's to absorb). (A rigid body refuses a change of
  // mass, see the check of the rules.)
  {
    const std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
    for (const auto& [g, before, after] : event.retyped)
    {
      const double massBefore = system.forceField.pseudoAtoms[before].mass;
      const double massAfter = system.forceField.pseudoAtoms[after].mass;
      if (g < dynamics.size() && massBefore != massAfter && massAfter > 0.0)
      {
        dynamics[g].velocity = (massBefore / massAfter) * dynamics[g].velocity;
      }
    }
  }
  logEvent(systemId, event);
  return event;
}

void Polymerization::logEvent(std::size_t systemId, const ReactionEvent& event)
{
  if (!settings.writeBondLog || systemId >= bondLogs.size()) return;
  const PolymerLinkTable& table = md.systems[systemId].polymerLinks;
  const PolymerAtomRef ra = table.groupRef(event.groups[0]);
  const std::string b = event.bimolecular()
                            ? std::format("{} {} {}", table.groupRef(event.groups[1]).componentId,
                                          table.groupRef(event.groups[1]).moleculeIndex,
                                          table.groupRef(event.groups[1]).atomIndex)
                            : std::string("- - -");
  const std::string wait = event.bimolecular()
                               ? std::format("{}/{}", optionalText(event.waitingTime[0], "{:.4g}"),
                                             optionalText(event.waitingTime[1], "{:.4g}"))
                               : optionalText(event.waitingTime[0], "{:.4g}");
  // the radical of every reactant: the one it carried into the reaction, or the one born on it ('*'); 'x' when
  // it died in the reaction
  auto radicalText = [&](std::size_t i)
  {
    const std::size_t radical = event.radicalBefore[i] != PolymerLinkTable::noRadical ? event.radicalBefore[i]
                                                                                        : event.radicalAfter[i];
    if (radical == PolymerLinkTable::noRadical) return std::string("-");
    return std::format("{}{}{}", radical, event.radicalBorn[i] ? "*" : "", event.radicalDied[i] ? "x" : "");
  };
  const std::string radical =
      event.bimolecular() ? std::format("{}/{}", radicalText(0), radicalText(1)) : radicalText(0);
  std::print(bondLogs[systemId], "{} {} {} {} {} {} {} {} {:.6f} {} {} {} {} {} {}\n", table.currentStep,
             md.currentCycle, table.scheme.rules[event.rule].name, ra.componentId, ra.moleculeIndex, ra.atomIndex, b,
             event.bimolecular() ? std::format("{:.4f}", event.distance) : std::string("-"), table.conversion(),
             table.countActive(), table.numberOfBonds(), event.stereo, optionalText(event.strain, "{:.1f}"), wait,
             radical);
}

std::vector<Polymerization::Candidate> Polymerization::reactionCandidates(const System& system, double scanTime,
                                                                          std::size_t cycle)
{
  const auto& table = system.polymerLinks;
  const auto& scheme = table.scheme;
  const auto& components = system.components;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto& box = system.simulationBox;
  const auto widths = box.volume == 0.0 ? double3{} : box.perpendicularWidths();
  if (nonFinite(widths) || widths.x <= 0.0 || widths.y <= 0.0 || widths.z <= 0.0)
    throw std::runtime_error(std::format("[Polymerization]: invalid box widths at step {} (cycle {})\n",
                                         table.currentStep, cycle));

  // Diverged dynamics show up here as NaN coordinates: under -ffast-math a NaN passes the capture-radius test
  // and breaks the ordering of the candidate sort (which then reads past its range), so stop with a message.
  auto positionOf = [&](std::uint32_t atom)
  {
    const double3 position = atoms[atom].position;
    if (nonFinite(position))
    {
      const PolymerAtomRef ref = table.layout.ref(atom);
      throw std::runtime_error(std::format(
          "[Polymerization]: the position of atom {} of molecule {} (component {}) is not finite at step {} "
          "(cycle {}); the dynamics diverged (check the time step, the relaxation of new bonds and the forces)\n",
          ref.atomIndex, ref.moleculeIndex, ref.componentId, table.currentStep, cycle));
    }
    return position;
  };

  // ---- the bimolecular rules: every pair in the reactant states within the capture radius -----------------------
  struct Reactant
  {
    std::size_t group;
    std::uint32_t atom;  // the capture atom
    double3 position;
  };
  std::vector<Candidate> candidates{};
  for (std::size_t r = 0; r < scheme.rules.size(); ++r)
  {
    const ReactionRule& rule = scheme.rules[r];
    if (!rule.bimolecular() || rule.probabilityPerScan(scanTime) <= 0.0) continue;
    std::array<std::vector<Reactant>, 2> reactants{};
    // Only identical capture roles in a symmetric rule are unordered. For distinct roles
    // build both lists once, so both assignments use their actual capture positions.
    const bool unordered = rule.symmetric() && rule.captureAtoms[0].role == rule.captureAtoms[1].role;
    for (std::size_t side = 0; side < (unordered ? 1uz : 2uz); ++side)
    {
      for (std::size_t i = 0; i < table.numberOfGroups(); ++i)
      {
        if (table.typeOf(i) != rule.reactantType[side] || table.state(i) != rule.reactantState[side]) continue;
        const std::uint32_t atom = table.atomOf(i, rule.captureAtoms[side].role, components);
        reactants[side].push_back(Reactant{i, atom, positionOf(atom)});
      }
    }
    const double radiusSquared = rule.captureRadius * rule.captureRadius;
    auto consider = [&](const Reactant& x, const Reactant& y)
    {
      if (x.group == y.group || (unordered && x.group > y.group)) return;
      if (!rule.allowIntramolecular && table.groupRef(x.group).sameMolecule(table.groupRef(y.group))) return;
      const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(x.position - y.position);
      const double rr = double3::dot(dr, dr);
      if (rr < radiusSquared)
      {
        candidates.push_back(Candidate{std::sqrt(rr), static_cast<std::uint16_t>(r), x.group, y.group, x.atom, y.atom});
      }
    };
    const auto& left = reactants[0];
    const auto& right = unordered ? left : reactants[1];
    if (left.empty() || right.empty()) continue;
    // Very few chain ends or a small population: avoid building an index for a short linear scan.
    if (std::min(left.size(), right.size()) <= 8 || left.size() <= 4096 / right.size())
    {
      for (const auto& x : left)
        for (const auto& y : right) consider(x, y);
      continue;
    }

    // Probe with the smaller population. Keep the rule's original role order when emitting a pair.
    const bool indexLeft = left.size() > right.size();
    const auto& indexed = indexLeft ? left : right;
    const auto& probes = indexLeft ? right : left;

    // Leave room for roundoff when a perpendicular width is an exact multiple of the
    // radius. The final distance test still uses the strict physical cutoff.
    const double cellWidth = rule.captureRadius * (1.0 + 1.e-9);
    std::array<std::size_t, 3> shape{};
    for (std::size_t k = 0; k < 3; ++k)
    {
      // The periodic stencil already covers every cell on axes of length three or less.
      const auto count = std::min(widths[k] / cellWidth, static_cast<double>(indexed.size()));
      shape[k] = count >= 4.0 ? static_cast<std::size_t>(count) : 1uz;
    }
    // Bound storage in dilute boxes. Coarsening only widens the cells.
    while (shape[0] > 4 * indexed.size() / shape[1] / shape[2])
    {
      auto& longest = *std::ranges::max_element(shape);
      longest = longest < 8 ? 1uz : longest / 2;
    }
    const auto cell = [&](const double3& position)
    {
      const auto s = double3::fract(box.inverseCell * position);
      std::array<std::size_t, 3> c{};
      for (std::size_t k = 0; k < 3; ++k)
        c[k] = std::min(shape[k] - 1, static_cast<std::size_t>(s[k] * static_cast<double>(shape[k])));
      return c;
    };
    const auto index = [&](std::size_t x, std::size_t y, std::size_t z)
    { return (x * shape[1] + y) * shape[2] + z; };
    std::vector<std::size_t> head(shape[0] * shape[1] * shape[2], noGroup), next(indexed.size());
    for (std::size_t j = 0; j < indexed.size(); ++j)
    {
      const auto c = cell(indexed[j].position);
      next[j] = std::exchange(head[index(c[0], c[1], c[2])], j);
    }
    for (const auto& probe : probes)
    {
      const auto c = cell(probe.position);
      std::array<std::array<std::size_t, 3>, 3> neighbours{};
      for (std::size_t k = 0; k < 3; ++k)
        neighbours[k] = {c[k], c[k] == 0 ? shape[k] - 1 : c[k] - 1, c[k] + 1 == shape[k] ? 0 : c[k] + 1};
      const auto axis = [&](std::size_t k) { return std::span(neighbours[k]).first(shape[k] == 1 ? 1uz : 3uz); };
      for (auto a : axis(0))
        for (auto b : axis(1))
          for (auto d : axis(2))
            for (auto j = head[index(a, b, d)]; j != noGroup; j = next[j])
            {
              if (indexLeft) consider(indexed[j], probe);
              else consider(probe, indexed[j]);
            }
    }
  }
  // closest pairs first; ties broken by the group indices and the rule (a deterministic order for a given random
  // stream). The rules that compete for one pair of groups are next to each other, for the scan to take them in
  // a random order. The pair is taken without the order of its groups: two rules that list the same reactants the
  // other way round ([A, B] and [B, A]) have the groups as (a, b) and as (b, a), compete for them all the same, and
  // were not next to each other.
  std::ranges::sort(candidates, [](const Candidate& x, const Candidate& y)
                    {
                      const auto key = [](const Candidate& c)
                      {
                        return std::tuple(c.distance, std::min(c.a, c.b), std::max(c.a, c.b), c.rule, c.a, c.atomA,
                                          c.atomB);
                      };
                      return key(x) < key(y);
                    });

  return candidates;
}

std::vector<Polymerization::ReactionEvent> Polymerization::scan(std::size_t systemId)
{
  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;
  const ReactionScheme& scheme = table.scheme;
  const std::vector<Component>& components = system.components;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const double scanTime = static_cast<double>(settings.scanEvery) * system.timeStep;

  auto candidates = reactionCandidates(system, scanTime, md.currentCycle);
  // Rules that compete for the same pair of groups are at the same distance, and were tried in the order of the
  // rules: the first with its probability p0, the second with (1 - p0) p1 only, twice as rare at equal
  // probabilities of one half and never at p0 = 1. They are tried in a random order. (No random number is drawn
  // where no two rules compete.) The pair is the two groups in either order, and whatever atoms the rules capture
  // at: a group reacts once, so the rules compete for it also where they measure the same distance between other
  // atoms of the two. With the atoms and the order in the comparison, three rules at one distance of which the
  // middle one, in the order of the rules, captured at other atoms were three runs of one, and not shuffled.
  for (std::size_t first = 0; first < candidates.size();)
  {
    const auto samePair = [&](const Candidate& x, const Candidate& y)
    {
      return x.distance == y.distance && std::min(x.a, x.b) == std::min(y.a, y.b) &&
             std::max(x.a, x.b) == std::max(y.a, y.b);
    };
    std::size_t last = first + 1;
    while (last < candidates.size() && samePair(candidates[last], candidates[first]))
    {
      ++last;
    }
    for (std::size_t n = first; n + 1 < last; ++n)
    {
      const std::size_t remaining = last - n;
      const std::size_t pick =
          n + std::min(static_cast<std::size_t>(md.random.uniform() * static_cast<double>(remaining)), remaining - 1);
      std::swap(candidates[n], candidates[pick]);
    }
    first = last;
  }
  std::vector<ReactionEvent> events{};
  std::unordered_set<std::size_t> reacted{};

  // The orientation weight of a candidate: exp(-dU / k_B T*) with dU the angular strain of the new bond(s) in the
  // current geometry (the atoms of the products typed as in the products), in Kelvin.
  // The adjacency that rules out the pairs that are bonded already is derived as well.
  if (!candidates.empty() && !table.derivedValid)
  {
    table.rebuild(system.forceField, components, system.numberOfMoleculesPerComponent, atoms);
  }
  auto angularStrainInKelvin = [&](const ReactionRule& rule, std::span<const std::size_t> groups) -> double
  {
    std::map<std::uint32_t, std::uint16_t> retyped{};
    for (std::size_t i = 0; i < groups.size(); ++i)
    {
      for (const auto& [role, type] : rule.retype[i]) retyped[table.atomOf(groups[i], role, components)] = type;
    }
    // (in the topology of the products: the bonds the rule breaks gone, all the bonds it forms in place)
    std::vector<std::array<std::uint32_t, 2>> formed{};
    for (const std::array<RoleIndex, 2>& bond : rule.bondAtoms)
    {
      formed.push_back({table.atomOf(groups[bond[0].reactant], bond[0].role, components),
                        table.atomOf(groups[bond[1].reactant], bond[1].role, components)});
    }
    std::vector<std::array<std::uint32_t, 2>> broken{};
    for (const std::array<RoleIndex, 2>& bond : rule.breakAtoms)
    {
      broken.push_back({table.atomOf(groups[bond[0].reactant], bond[0].role, components),
                        table.atomOf(groups[bond[1].reactant], bond[1].role, components)});
    }
    const double strain =
        table.angularStrain(formed, broken, system.simulationBox, components, atoms, retyped);
    return strain * Units::EnergyToKelvin;
  };

  // The configurations the stereocentres of 'rule' take for 'groups': the one required by the tacticity when set
  // (inherited through 'Next'), otherwise the one the geometry gives (the face of approach), or none at all when
  // the tacticity is not controlled; nullopt when a required and a geometric configuration differ and such
  // candidates are skipped.
  auto resolveChiralities = [&](const ReactionRule& rule,
                                std::span<const std::size_t> groups) -> std::optional<std::vector<std::int8_t>>
  {
    std::vector<std::int8_t> result(rule.stereoAtoms.size(), 0);
    for (std::size_t k = 0; k < rule.stereoAtoms.size(); ++k)
    {
      const std::array<std::uint32_t, 4> centreAtoms = table.stereoAtoms(rule, k, groups, components);
      const std::int8_t geometric = table.geometricChirality(centreAtoms, system.simulationBox, atoms);
      const std::int8_t required = table.chirality(groups[rule.stereoAtoms[k].centre.reactant]);
      if (required == 0)
      {
        result[k] = settings.tacticity == Tacticity::None ? std::int8_t{0} : geometric;
        continue;
      }
      if (settings.stereoSelective && required != geometric) return std::nullopt;
      result[k] = required;
    }
    return result;
  };

  for (const Candidate& candidate : candidates)
  {
    if (events.size() >= settings.maximumReactionsPerScan) break;
    if (reacted.contains(candidate.a) || reacted.contains(candidate.b)) continue;
    const ReactionRule& rule = scheme.rules[candidate.rule];

    // a symmetric rule with one capture role: the roles of the pair are assigned at random
    std::array<std::size_t, 2> groups{candidate.a, candidate.b};
    std::array<std::uint32_t, 2> captureAtoms{candidate.atomA, candidate.atomB};
    if (rule.symmetric() && rule.captureAtoms[0].role == rule.captureAtoms[1].role && md.random.uniform() < 0.5)
    {
      std::swap(groups[0], groups[1]);
      std::swap(captureAtoms[0], captureAtoms[1]);
    }
    // two groups whose atoms are bonded already (adjacent groups of a molecule, or a link of an earlier reaction)
    if (!table.canFormBonds(rule, groups, components)) continue;
    // A group whose bond the rule would break a second time: a rule that leaves the group in its reactant state, or
    // a scheme that returns it there, offers the group again after the bond is gone. The reaction refuses to break a
    // broken bond (PolymerLinkTable::apply throws), which ended the run; such a pair is no candidate.
    if (!table.canBreakBonds(rule, groups, components)) continue;

    const std::optional<std::vector<std::int8_t>> chiralities = resolveChiralities(rule, groups);
    if (!chiralities.has_value())
    {
      ++stereoRejections[systemId];
      continue;
    }

    std::optional<double> strain{};
    double weight = 1.0;
    if (rule.orientationTemperature.has_value())
    {
      strain = angularStrainInKelvin(rule, groups);
      weight = rule.orientationWeight(strain.value());
    }
    const double baseProbability = rule.probabilityPerScan(scanTime);
    const double p = baseProbability * weight;
    if (p < 1.0)
    {
      const double draw = md.random.uniform();
      if (draw >= p)
      {
        // counted as rejected by the orientation only where the weight made the difference: a draw the
        // probability of the rule refuses on its own (every draw at a weight of one) is no orientation rejection
        if (draw < baseProbability) ++orientationRejections[systemId];
        continue;
      }
    }
    if (strain.has_value())
    {
      acceptedStrain[systemId] += strain.value();
      ++acceptedStrainCount[systemId];
    }

    events.push_back(
        react(systemId, candidate.rule, groups, chiralities.value(), captureAtoms, candidate.distance, strain));
    reacted.insert(candidate.a);
    reacted.insert(candidate.b);
  }

  // ---- the unimolecular rules: every group in the reactant state that did not react in this scan ---------------
  // The groups that react are drawn first, and where 'MaximumReactionsPerScan' leaves room for fewer, those that
  // do react are chosen among them at random. Applied in the order of the group indices up to the cap, the
  // reactions of a capped scan always went to the first groups of the table (the first molecules of the first
  // component) and the last ones waited for as long as the cap held. Without a cap that binds, the draws and the
  // events are the same either way.
  const std::size_t capacity =
      settings.maximumReactionsPerScan - std::min(settings.maximumReactionsPerScan, events.size());
  //
  // Rules that act on the same state of the same type of group are channels of one decay. Drawn rule after rule,
  // the first took its probability p0 and the second what the first left, (1 - p0) p1: two channels of equal rate
  // at one half per scan reacted two to one, and the second never where the first was certain. A group that was
  // drawn and then cut by the cap had, on top of that, been taken from the rules after it. The group is now drawn
  // once, with the probability that any of its channels fires, 1 - prod (1 - p_r), and the channel is chosen in
  // proportion to its rate, -ln(1 - p_r) per scan (among the certain ones, where there are any). A state with one
  // rule is drawn as before, with the same random numbers.
  std::vector<std::pair<std::size_t, std::size_t>> drawn{};
  std::vector<std::size_t> unimolecularRules{};
  std::vector<double> probability(scheme.rules.size(), 0.0);
  for (std::size_t r = 0; r < scheme.rules.size(); ++r)
  {
    if (scheme.rules[r].bimolecular()) continue;
    probability[r] = scheme.rules[r].probabilityPerScan(scanTime);
    if (probability[r] > 0.0) unimolecularRules.push_back(r);
  }
  for (std::size_t r : unimolecularRules)
  {
    if (capacity == 0) break;
    const ReactionRule& rule = scheme.rules[r];
    std::vector<std::size_t> channels{};
    for (std::size_t q : unimolecularRules)
    {
      if (scheme.rules[q].reactantType[0] == rule.reactantType[0] &&
          scheme.rules[q].reactantState[0] == rule.reactantState[0])
        channels.push_back(q);
    }
    // (the groups of these rules are drawn with the first of them)
    if (channels.front() != r) continue;

    // what a group is drawn with for the channels 'open' to it: the probability that any of them fires, and their
    // rates
    struct Decay
    {
      double any{0.0};
      std::vector<double> rates{};
      double totalRate{0.0};
    };
    const auto decayOf = [&](std::span<const std::size_t> open)
    {
      Decay decay{};
      double none = 1.0;
      decay.rates.assign(open.size(), 0.0);
      const bool certain = std::ranges::any_of(open, [&](std::size_t q) { return probability[q] >= 1.0; });
      for (std::size_t c = 0; c < open.size(); ++c)
      {
        const double p = probability[open[c]];
        none *= std::max(0.0, 1.0 - p);
        decay.rates[c] = certain ? (p >= 1.0 ? 1.0 : 0.0) : -std::log1p(-p);
      }
      decay.any = open.size() == 1 ? probability[open.front()] : 1.0 - none;
      decay.totalRate = std::accumulate(decay.rates.begin(), decay.rates.end(), 0.0);
      return decay;
    };
    const Decay whole = decayOf(channels);
    // A channel that breaks a bond is closed to a group whose bond is broken already: a rule that leaves the group
    // in its reactant state, or a scheme that returns it there, finds the group in that state again after the bond
    // is gone, and the reaction refuses to break a broken bond (PolymerLinkTable::apply throws), which ended the
    // run. Such a group is drawn with the channels that are left to it, and not at all when there is none. (Where
    // every channel is open, which is every group of a scheme that breaks no bonds, the draws are as they were.)
    const bool breaking =
        std::ranges::any_of(channels, [&](std::size_t q) { return !scheme.rules[q].breakAtoms.empty(); });
    std::vector<std::size_t> open{};

    for (std::size_t i = 0; i < table.numberOfGroups(); ++i)
    {
      if (table.typeOf(i) != rule.reactantType[0] || table.state(i) != rule.reactantState[0]) continue;
      if (reacted.contains(i)) continue;
      if (breaking)
      {
        open.clear();
        for (std::size_t q : channels)
        {
          if (table.canBreakBonds(scheme.rules[q], std::span<const std::size_t>(&i, 1), components)) open.push_back(q);
        }
        if (open.empty()) continue;
      }
      const bool narrowed = breaking && open.size() < channels.size();
      const Decay own = narrowed ? decayOf(open) : Decay{};
      const Decay& decay = narrowed ? own : whole;
      const std::vector<std::size_t>& offered = narrowed ? open : channels;
      if (decay.any < 1.0 && md.random.uniform() >= decay.any) continue;
      std::size_t chosen = 0;
      if (offered.size() > 1)
      {
        double remaining = md.random.uniform() * decay.totalRate;
        while (chosen + 1 < offered.size() && remaining >= decay.rates[chosen])
        {
          remaining -= decay.rates[chosen];
          ++chosen;
        }
      }
      drawn.emplace_back(offered[chosen], i);
      reacted.insert(i);
    }
  }
  if (drawn.size() > capacity)
  {
    for (std::size_t n = 0; n < capacity; ++n)
    {
      const std::size_t remaining = drawn.size() - n;
      const std::size_t pick =
          n + std::min(static_cast<std::size_t>(md.random.uniform() * static_cast<double>(remaining)), remaining - 1);
      std::swap(drawn[n], drawn[pick]);
    }
    drawn.resize(capacity);
    std::ranges::sort(drawn);
  }
  for (const auto& [r, group] : drawn)
  {
    // (two groups with the atoms of the bond in common, which a molecule file cannot have and a component made in a
    // program can: the reaction of the first has broken it since the draw)
    if (!table.canBreakBonds(scheme.rules[r], std::span<const std::size_t>(&group, 1), components)) continue;
    events.push_back(react(systemId, r, std::span<const std::size_t>(&group, 1), {}, {noAtom, noAtom}, 0.0, {}));
  }
  if (!events.empty() && settings.writeBondLog && systemId < bondLogs.size()) std::flush(bondLogs[systemId]);
  return events;
}

void Polymerization::topologyChanged(std::size_t systemId)
{
  System& system = md.systems[systemId];
  PolymerLinkTable& table = system.polymerLinks;

  // the derived term lists follow the new bonds / types (an incomplete template table is reported here)
  table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent,
                system.spanOfMoleculeAtoms());

  // The reactions retype atoms (type and charge): the counts of the system per pseudo-atom, which normalize the
  // radial distribution functions and are printed in the reports, the effective counts of the tail corrections and
  // the net charge follow. A type that first appeared in a reaction kept a count of zero, and its radial
  // distribution functions were 0/0.
  system.computeNumberOfPseudoAtoms();
  system.computeTailCorrectionCounts();

  // the engine: per-type sums, list rebuild (the device types follow); the driver: tail-correction counts
  md.engines[systemId].topologyChanged(system);
  if (systemId < md.tailCorrectionCounts.size())
  {
    md.tailCorrectionCounts[systemId].numberOfAtoms = std::numeric_limits<std::size_t>::max();
  }

  // forces and potential energies of the new topology; the kinetic, thermostat and barostat parts of the step
  // are kept, and the jump of the potential (the potential is not continuous across a reaction) is booked as
  // ramp work, so that the drift report keeps measuring the integration error across the reactions
  const RunningEnergy previous = system.runningEnergies;
  md.recomputeGradients(systemId);
  // A reaction that retypes an atom changes its mass: the molecules' centre-of-mass records (position and velocity,
  // read by the MSD, the VACF and the centre-of-mass routines) are rebuilt with the new masses, and the translational
  // kinetic energy of the unchanged atom velocities is that of the new masses (the jump, 1/2 dm v^2, is booked with
  // the potential jump below instead of showing up as integration drift)
  {
    const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
    const std::span<const AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
    std::size_t groupIndex = 0;
    for (Molecule& molecule : system.moleculeData)
    {
      const Component& component = system.components[molecule.componentId];
      Integrators::syncNonRigidMoleculeCenterOfMass(molecule, atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms),
                                                    dynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms),
                                                    component, system.spanOfGroupData(), groupIndex);
      if (component.isSemiFlexible()) groupIndex += component.numberOfRigidFragments();
    }
  }
  system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
      system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  system.runningEnergies.rotationalKineticEnergy = previous.rotationalKineticEnergy;
  system.runningEnergies.NoseHooverEnergy = previous.NoseHooverEnergy;
  system.runningEnergies.thermobarostatEnergy = previous.thermobarostatEnergy;
  system.accountTopologyChange();
}

void Polymerization::writeTopology(std::size_t systemId)
{
  if (!settings.writeTopology || !md.outputToFiles) return;
  std::filesystem::create_directories("output");
  const System& system = md.systems[systemId];
  const PolymerLinkTable& table = system.polymerLinks;
  nlohmann::json topology{};
  topology["step"] = table.currentStep;
  topology["time"] = static_cast<double>(table.currentStep) * system.timeStep;
  topology["status"] = table.jsonStatus(system.simulationBox, system.components, system.spanOfMoleculeAtoms());
  // the work of the force ramps over the production stage (the model's heat of reaction) in K
  topology["rampWork"] = system.polymerRampWork * Units::EnergyToKelvin;
  topology["rampWorkAtReactions"] = system.polymerReactionJumps * Units::EnergyToKelvin;
  nlohmann::json componentsJson = nlohmann::json::array();
  for (std::size_t componentId = 0; const Component& component : system.components)
  {
    nlohmann::json entry{};
    entry["id"] = componentId;
    entry["name"] = component.name;
    entry["numberOfMolecules"] = system.numberOfMoleculesPerComponent[componentId];
    entry["numberOfAtoms"] = component.atoms.size();
    nlohmann::json groups = nlohmann::json::array();
    for (const ReactiveGroup& group : component.reactiveGroups)
    {
      nlohmann::json atomsJson = nlohmann::json::object();
      for (const auto& [role, atom] : group.atoms) atomsJson[role] = atom;
      groups.push_back({{"type", group.type}, {"initialState", group.initialState}, {"atoms", atomsJson}});
    }
    entry["groups"] = groups;
    componentsJson.push_back(entry);
    ++componentId;
  }
  topology["components"] = componentsJson;
  topology["scheme"] = table.scheme.json();
  topology["tacticity"] = PolymerizationSettings::tacticityName(settings.tacticity);
  nlohmann::json states = nlohmann::json::array();
  nlohmann::json chiralities = nlohmann::json::array();
  nlohmann::json groupRadicals = nlohmann::json::array();
  nlohmann::json groupLastRadicals = nlohmann::json::array();
  for (std::size_t i = 0; i < table.numberOfGroups(); ++i)
  {
    const PolymerAtomRef r = table.groupRef(i);
    states.push_back({r.componentId, r.moleculeIndex, r.atomIndex, table.stateName(i)});
    chiralities.push_back(static_cast<int>(table.chirality(i)));
    groupRadicals.push_back(PolymerLinkTable::jsonRadicalId(table.radicalOf(i)));
    groupLastRadicals.push_back(PolymerLinkTable::jsonRadicalId(table.lastRadicalOf(i)));
  }
  topology["groupStates"] = states;
  topology["groupChirality"] = chiralities;
  // per group (aligned with 'groupStates'): the radical sitting on it, and the last radical that passed through it
  // (the chain a dead group belongs to); the radicals themselves are the table 'radicals'
  topology["groupRadical"] = groupRadicals;
  topology["groupLastRadical"] = groupLastRadicals;
  topology["radicals"] = table.jsonRadicals();
  nlohmann::json centres = nlohmann::json::array();
  for (const StereoCentre& centre : table.centres)
  {
    centres.push_back({{"atoms", centre.atoms},
                       {"chirality", static_cast<int>(centre.chirality)},
                       {"bond", centre.bond},
                       {"group", centre.group}});
  }
  topology["stereoCentres"] = centres;
  topology["bonds"] = table.jsonTopology();
  topology["brokenBonds"] = table.jsonBrokenBonds();

  std::ofstream stream(std::format("output/polymer_topology.s{}.json", systemId));
  stream << topology.dump(2) << "\n";
}

void Polymerization::writeEventFrame(std::size_t systemId, std::span<const ReactionEvent> events)
{
  if (!settings.writeEventFrames || !md.outputToFiles || events.empty()) return;
  const System& system = md.systems[systemId];
  const PolymerLinkTable& table = system.polymerLinks;
  const std::size_t frame = eventFrames[systemId]++;

  std::string dataFile{};
  if (frame % settings.eventFrameEvery == 0)
  {
    const std::filesystem::path directory = std::format("polymerization_events/s{}", systemId);
    std::filesystem::create_directories(directory);
    const std::string stem = std::format("step_{:010d}", table.currentStep);
    std::vector<std::size_t> counts(table.scheme.rules.size(), 0);
    for (const ReactionEvent& event : events) ++counts[event.rule];
    std::string summary{};
    for (std::size_t r = 0; r < counts.size(); ++r)
    {
      if (counts[r] > 0) summary += std::format("{} {}, ", counts[r], table.scheme.rules[r].name);
    }
    LAMMPS::ExportOptions options{};
    options.dataFile = stem + ".data";
    options.tableFile = stem + ".table";
    options.pairListFile = stem + ".pairs";
    options.comment = std::format(
        "polymerization event frame: step {}, time {:.6g} ps, cycle {}, {}{} polymer bonds in total (see "
        "output/polymerization_events.s{}.jsonl)",
        table.currentStep, static_cast<double>(table.currentStep) * system.timeStep, md.currentCycle, summary,
        table.numberOfBonds(), systemId);
    const LAMMPS::ExportFiles files =
        LAMMPS::exportSystem(system.components, system.atomData, system.atomTags, system.atomDynamics,
                             system.moleculeData, system.simulationBox, system.forceField,
                             system.numberOfIntegerMoleculesPerComponent, system.framework, options, &table,
                             system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    std::ofstream(directory / options.dataFile) << files.data;
    std::ofstream(directory / (stem + ".in")) << files.input;
    if (!files.table.empty()) std::ofstream(directory / options.tableFile) << files.table;
    if (!files.pairList.empty()) std::ofstream(directory / options.pairListFile) << files.pairList;
    dataFile = (directory / options.dataFile).generic_string();
  }

  if (systemId < eventLogs.size())
  {
    eventLogs[systemId] << eventRecord(systemId, events, dataFile).dump() << "\n";
    std::flush(eventLogs[systemId]);
  }
  writeTopology(systemId);
}

nlohmann::json Polymerization::eventRecord(std::size_t systemId, std::span<const ReactionEvent> events,
                                           std::string_view dataFile) const
{
  const System& system = md.systems[systemId];
  const PolymerLinkTable& table = system.polymerLinks;
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  // the LAMMPS atom id of the global atom g of the molecule span: its persistent tag (the framework atoms come
  // first in the tag array), one-based
  const std::span<const std::uint32_t> tags =
      std::span<const std::uint32_t>(system.atomTags).subspan(system.spanOfFrameworkAtoms().size());
  auto lammpsId = [&](std::size_t g) { return static_cast<std::size_t>(tags[g]) + 1; };
  auto typeName = [&](std::uint16_t type) { return system.forceField.pseudoAtoms[type].name; };
  auto atomJson = [&](std::uint32_t g)
  {
    const PolymerAtomRef r = table.layout.ref(g);
    return nlohmann::json{{"id", g},
                          {"lammpsId", lammpsId(g)},
                          {"component", r.componentId},
                          {"molecule", r.moleculeIndex},
                          {"atom", r.atomIndex},
                          {"type", typeName(atoms[g].type)}};
  };
  auto groupJson = [&](std::size_t group)
  {
    const PolymerAtomRef r = table.groupRef(group);
    return nlohmann::json{{"index", group},
                          {"component", r.componentId},
                          {"molecule", r.moleculeIndex},
                          {"group", r.atomIndex},
                          {"state", table.stateName(group)},
                          {"radical", PolymerLinkTable::jsonRadicalId(table.radicalOf(group))}};
  };
  auto optionalNumber = [](const std::optional<double>& value)
  { return value.has_value() ? nlohmann::json(value.value()) : nlohmann::json(nullptr); };

  nlohmann::json record{};
  record["step"] = table.currentStep;
  record["time"] = static_cast<double>(table.currentStep) * system.timeStep;
  record["cycle"] = md.currentCycle;
  record["frame"] = eventFrames[systemId] > 0 ? eventFrames[systemId] - 1 : 0;
  record["dataFile"] = dataFile.empty() ? nlohmann::json(nullptr) : nlohmann::json(std::string(dataFile));
  const double3x3& cell = system.simulationBox.cell;
  record["box"] = {{cell.ax, cell.ay, cell.az}, {cell.bx, cell.by, cell.bz}, {cell.cx, cell.cy, cell.cz}};

  nlohmann::json eventsJson = nlohmann::json::array();
  nlohmann::json retyped = nlohmann::json::array();
  nlohmann::json newBonds = nlohmann::json::array();
  nlohmann::json brokenBonds = nlohmann::json::array();
  for (const ReactionEvent& event : events)
  {
    nlohmann::json entry{};
    entry["reaction"] = table.scheme.rules[event.rule].name;
    entry["a"] = groupJson(event.groups[0]);
    entry["atomA"] = atomJson(event.atoms[0]);
    if (event.bimolecular())
    {
      entry["b"] = groupJson(event.groups[1]);
      entry["atomB"] = atomJson(event.atoms[1]);
      entry["distance"] = event.distance;
    }
    entry["chirality"] = event.chirality;
    entry["stereo"] = event.stereo;
    entry["strain"] = optionalNumber(event.strain);
    entry["waitingTime"] = {optionalNumber(event.waitingTime[0]), optionalNumber(event.waitingTime[1])};
    // per reactant: the radical it carried into the reaction (or that was born on it), the one on it afterwards,
    // and whether the radical was born or died here
    entry["radical"] = {PolymerLinkTable::jsonRadicalId(event.radicalBefore[0] != PolymerLinkTable::noRadical
                                                            ? event.radicalBefore[0]
                                                            : event.radicalAfter[0]),
                        PolymerLinkTable::jsonRadicalId(event.radicalBefore[1] != PolymerLinkTable::noRadical
                                                            ? event.radicalBefore[1]
                                                            : event.radicalAfter[1])};
    entry["radicalAfter"] = {PolymerLinkTable::jsonRadicalId(event.radicalAfter[0]),
                             PolymerLinkTable::jsonRadicalId(event.radicalAfter[1])};
    entry["radicalBorn"] = {event.radicalBorn[0], event.radicalBorn[1]};
    entry["radicalDied"] = {event.radicalDied[0], event.radicalDied[1]};
    entry["bonds"] = event.bonds;
    entry["brokenBonds"] = event.brokenBonds;
    eventsJson.push_back(entry);
    for (std::size_t bondIndex : event.brokenBonds)
    {
      if (bondIndex >= table.brokenBonds.size()) continue;
      const BrokenBond& bond = table.brokenBonds[bondIndex];
      const std::uint32_t a = static_cast<std::uint32_t>(table.layout.index(bond.a));
      const std::uint32_t b = static_cast<std::uint32_t>(table.layout.index(bond.b));
      nlohmann::json bondJson{};
      bondJson["bond"] = bondIndex;
      bondJson["reaction"] = table.scheme.rules[bond.reaction].name;
      bondJson["atoms"] = {a, b};
      bondJson["lammpsIds"] = {lammpsId(a), lammpsId(b)};
      brokenBonds.push_back(bondJson);
    }
    for (const auto& [g, before, after] : event.retyped)
    {
      retyped.push_back({{"id", g}, {"lammpsId", lammpsId(g)}, {"from", typeName(before)}, {"to", typeName(after)}});
    }
    for (std::size_t bondIndex : event.bonds)
    {
      if (bondIndex >= table.bonds.size()) continue;
      const PolymerBond& bond = table.bonds[bondIndex];
      nlohmann::json bondJson{};
      bondJson["bond"] = bondIndex;
      bondJson["reaction"] = table.scheme.rules[bond.reaction].name;
      const std::size_t a = table.layout.index(bond.a);
      const std::size_t b = table.layout.index(bond.b);
      bondJson["atoms"] = {a, b};
      bondJson["lammpsIds"] = {lammpsId(a), lammpsId(b)};
      bondJson["formationDistance"] = bond.formationDistance;
      // the bonded terms the bond created (global atoms, and the same atoms by their LAMMPS ids; valid after the
      // rebuild of the table)
      nlohmann::json bends = nlohmann::json::array();
      nlohmann::json bendsLammpsIds = nlohmann::json::array();
      nlohmann::json torsions = nlohmann::json::array();
      nlohmann::json torsionsLammpsIds = nlohmann::json::array();
      for (const PolymerLinkTable::LinkBendTerm& term : table.linkBends)
      {
        if (term.endStep || term.bondId != bondIndex) continue;
        bends.push_back(term.atoms);
        bendsLammpsIds.push_back({lammpsId(term.atoms[0]), lammpsId(term.atoms[1]), lammpsId(term.atoms[2])});
      }
      for (const PolymerLinkTable::LinkTorsionTerm& term : table.linkTorsions)
      {
        if (term.endStep || term.bondId != bondIndex) continue;
        torsions.push_back(term.atoms);
        torsionsLammpsIds.push_back(
            {lammpsId(term.atoms[0]), lammpsId(term.atoms[1]), lammpsId(term.atoms[2]), lammpsId(term.atoms[3])});
      }
      bondJson["bends"] = bends;
      bondJson["bendsLammpsIds"] = bendsLammpsIds;
      bondJson["torsions"] = torsions;
      bondJson["torsionsLammpsIds"] = torsionsLammpsIds;
      newBonds.push_back(bondJson);
    }
  }
  record["events"] = eventsJson;
  record["retyped"] = retyped;
  record["newBonds"] = newBonds;
  record["brokenBonds"] = brokenBonds;
  record["totals"] = {{"bonds", table.numberOfBonds()},
                      {"brokenBonds", table.numberOfBrokenBonds()},
                      {"groups", table.jsonGroupCounts()},
                      {"active", table.countActive()},
                      {"radicals", table.numberOfRadicals()},
                      {"livingRadicals", table.countLivingRadicals()},
                      {"conversion", table.conversion()},
                      {"relaxationSteps", table.relaxationSteps},
                      {"rampsActive", table.rampsActive()}};
  return record;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const Polymerization& p)
{
  archive << p.versionNumber;
  archive << p.md;
  archive << p.settings;
  archive << p.reactionsFinished;
  archive << p.numberOfScans;
  archive << p.activationCycle;
  archive << p.stereoRejections;
  archive << p.orientationRejections;
  archive << p.acceptedStrain;
  archive << p.acceptedStrainCount;
  archive << p.reactionsStoppedStep;
  archive << p.eventFrames;
#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, Polymerization& p)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > p.versionNumber)
  {
    throw std::runtime_error(std::format("Invalid version reading 'Polymerization' at line {} in file {}\n",
                                         std::source_location::current().line(),
                                         std::source_location::current().file_name()));
  }
  archive >> p.md;
  archive >> p.settings;
  archive >> p.reactionsFinished;
  archive >> p.numberOfScans;
  archive >> p.activationCycle;
  archive >> p.stereoRejections;
  archive >> p.orientationRejections;
  archive >> p.acceptedStrain;
  archive >> p.acceptedStrainCount;
  archive >> p.reactionsStoppedStep;
  archive >> p.eventFrames;
#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(
        std::format("Polymerization: Invalid magic number {} at the end of the restart data\n", magicNumber));
  }
#endif
  return archive;
}
