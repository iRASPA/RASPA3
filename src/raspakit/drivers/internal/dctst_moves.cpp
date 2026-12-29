module;

module dctst_moves;

import std;

import atom;
import molecule;
import cbmc_results;
import forcefield;
import framework;
import mc_moves_acceptance;
import mc_moves_electrostatics;
import input_reader;
import system;
import component;
import randomnumbers;
import running_energy;
import mc_moves_move_types;
import mc_moves_translation;
import mc_moves_random_translation;
import mc_moves_rotation;
import mc_moves_random_rotation;
import mc_moves_reinsertion;
import mc_moves_reinsertion_multi_trial_cbmc;
import mc_moves_partial_reinsertion;
import mc_moves_pivot;
import mc_moves_pivot_cbmc;
import mc_moves_crankshaft;
import mc_moves_reptation;
import mc_moves_concerted_rotation;
import mc_moves_bead_displacement;
import mc_moves_bead_flip;

bool DcTSTMoves::supported(Move::Types move)
{
  switch (move)
  {
    case Move::Types::Translation:
    case Move::Types::RandomTranslation:
    case Move::Types::Rotation:
    case Move::Types::RandomRotation:
    case Move::Types::ReinsertionCBMC:
    case Move::Types::ReinsertionMultiTrialCBMC:
    case Move::Types::PartialReinsertionCBMC:
    case Move::Types::Pivot:
    case Move::Types::PivotCBMC:
    case Move::Types::Crankshaft:
    case Move::Types::Reptation:
    case Move::Types::ConcertedRotation:
    case Move::Types::BeadDisplacement:
    case Move::Types::BeadFlip:
      return true;
    default:
      return false;
  }
}

std::optional<RunningEnergy> DcTSTMoves::perform(RandomNumber& random, System& system, std::size_t selectedComponent,
                                                 std::size_t selectedMolecule, Move::Types move)
{
  switch (move)
  {
    case Move::Types::Translation:
      return MC_Moves::translationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::RandomTranslation:
      return MC_Moves::randomTranslationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::Rotation:
      return MC_Moves::rotationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::RandomRotation:
      return MC_Moves::randomRotationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::ReinsertionCBMC:
      return MC_Moves::reinsertionMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::ReinsertionMultiTrialCBMC:
      return MC_Moves::reinsertionMoveMultiTrialCBMC(random, system, selectedComponent, selectedMolecule);
    case Move::Types::PartialReinsertionCBMC:
      return MC_Moves::partialReinsertionMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::Pivot:
      return MC_Moves::pivotMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::PivotCBMC:
      return MC_Moves::pivotCBMCMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::Crankshaft:
      return MC_Moves::crankshaftMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::Reptation:
      return MC_Moves::reptationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::ConcertedRotation:
      return MC_Moves::concertedRotationMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::BeadDisplacement:
      return MC_Moves::beadDisplacementMove(random, system, selectedComponent, selectedMolecule);
    case Move::Types::BeadFlip:
      return MC_Moves::beadFlipMove(random, system, selectedComponent, selectedMolecule);
    default:
      break;
  }
  throw std::logic_error(std::format("dcTST: move '{}' is not a single-molecule move of the constrained ensemble\n",
                                     Move::moveNames[std::to_underlying(move)]));
}

void DcTSTMoves::validate(const System& system, std::size_t taggedComponent, std::string_view driverName,
                          double taggedReinsertionProbability, bool occupancyConstraint)
{
  for (const Component& component : system.components)
  {
    for (std::size_t index = 0; index < std::to_underlying(Move::Types::Count); ++index)
    {
      const Move::Types move = static_cast<Move::Types>(index);
      if (!(component.mc_moves_probabilities.getProbability(move) > 0.0)) continue;
      if (!supported(move))
      {
        throw std::runtime_error(std::format(
            "dcTST: '{}' is a fixed-loading (NVT) method with a constraint on one molecule and performs the "
            "single-molecule moves only (translation, rotation, reinsertion, partial reinsertion, pivot, crankshaft, "
            "reptation, concerted rotation, bead displacement and bead flip); remove move '{}' of component '{}'\n",
            driverName, Move::moveNames[index], component.name));
      }
      // the occupancy constraint undoes an accepted move that changes the occupancy of cage A or B by putting
      // the atoms back; a reptation also relabels its atoms, which that undo does not reverse
      if (occupancyConstraint && move == Move::Types::Reptation)
      {
        throw std::runtime_error(std::format(
            "dcTST: '{}' with 'CageOccupancies' does not support move '{}' (component '{}')\n", driverName,
            Move::moveNames[index], component.name));
      }
    }
  }
  // the system moves (volume, Gibbs volume, hybrid MC, reactions, cross-link moves) as well: run in the pilot stage
  // they rescaled the box behind the coordinate grid, moved all molecules at once or changed the molecule counts
  for (std::size_t index = 0; index < std::to_underlying(Move::Types::Count); ++index)
  {
    const Move::Types move = static_cast<Move::Types>(index);
    if (!(system.mc_moves_probabilities.getProbability(move) > 0.0) || supported(move)) continue;
    throw std::runtime_error(
        std::format("dcTST: '{}' is a fixed-loading (NVT) method with a constraint on one molecule and performs the "
                    "single-molecule moves only; remove the system move '{}'\n",
                    driverName, Move::moveNames[index]));
  }
  if (taggedComponent < system.components.size())
  {
    const Component& tagged = system.components[taggedComponent];
    if (tagged.atoms.size() > 1uz && !(taggedReinsertionProbability > 0.0))
    {
      throw std::runtime_error(std::format(
          "dcTST: '{}': the reinsertion probability of the tagged molecule ('ReinsertionInPlaneProbability', "
          "'ReinsertionTaggedProbability') must be positive for the polyatomic tagged component '{}': the tagged "
          "molecule is otherwise only translated, and its orientation and conformation never change\n",
          driverName, tagged.name));
    }
  }
}

void DcTSTMoves::validateSystem(const System& system, std::size_t taggedComponent, std::string_view driverName,
                                bool integratesTrajectories)
{
  if (taggedComponent >= system.components.size())
  {
    throw std::runtime_error(std::format("dcTST: '{}': the tagged component {} does not exist\n", driverName,
                                         taggedComponent));
  }
  using enum InputReader::SimulationType;
  InputReader::validateElectrostatics(system, integratesTrajectories ? DynamicallyCorrectedTST
                                                                     : DynamicallyCorrectedTSTFreeEnergy);
  if (system.framework.has_value() && system.framework->hasMobileAtoms())
  {
    throw std::runtime_error(std::format("dcTST: '{}' supports rigid frameworks only\n", driverName));
  }
  // Tagged moves and the occupancy constraint displace a single molecule.
  if (!system.crossLinks.empty() || !system.polymerLinks.empty())
  {
    throw std::runtime_error(std::format(
        "dcTST: '{}' does not support bonds between molecules (cross-links or polymer bonds)\n", driverName));
  }
  // The transmission coefficient assumes the free bead mass. A constraint changes its effective mass.
  if (!system.components[taggedComponent].distanceConstraints.empty())
  {
    throw std::runtime_error(
        std::format("dcTST: '{}': the tagged component '{}' has FIXED bonds (distance "
                    "constraints), which are not supported; use stiff bond potentials\n",
                    driverName, system.components[taggedComponent].name));
  }
  // Both stages need a reaction bead with a well-defined thermal speed.
  {
    const Component& tagged = system.components[taggedComponent];
    // (a bead that the molecule does not have: the tests below passed over it, and the drivers then read the
    // atom past the end of the molecule. The input reader refuses it; a driver that is built in code does not
    // go through the reader.)
    if (tagged.startingBead >= tagged.atoms.size())
    {
      throw std::runtime_error(std::format("dcTST: '{}': the reaction bead {} of the tagged component '{}' does "
                                           "not exist (the component has {} atoms)\n",
                                           driverName, tagged.startingBead, tagged.name, tagged.atoms.size()));
    }
    if (!tagged.rigid && tagged.startingBead < tagged.atoms.size() &&
        !tagged.rigidFragmentContaining(tagged.startingBead).has_value() &&
        !(tagged.atomMass(tagged.startingBead, tagged.atoms[tagged.startingBead]) > 0.0))
    {
      throw std::runtime_error(std::format("dcTST: '{}': the reaction bead {} of the tagged component '{}' has no "
                                           "mass and is not part of a rigid group\n",
                                           driverName, tagged.startingBead, tagged.name));
    }
    // A bead of a rigid molecule or of a rigid group moves with the mass of that body: the free-energy stage, which
    // returns below before the sites are looked at, divided by it for the speed of the bead (an infinite speed, and
    // a rate that is not a number, for a body of massless sites).
    const std::optional<std::size_t> fragment =
        tagged.startingBead < tagged.atoms.size() ? tagged.rigidFragmentContaining(tagged.startingBead) : std::nullopt;
    if ((tagged.rigid && !(tagged.totalMass > 0.0)) ||
        (!tagged.rigid && fragment.has_value() && !(tagged.fragmentGraph.fragments[*fragment].mass > 0.0)))
    {
      throw std::runtime_error(std::format("dcTST: '{}': the rigid {} that holds the reaction bead of the tagged "
                                           "component '{}' has no mass\n",
                                           driverName, tagged.rigid ? "molecule" : "group", tagged.name));
    }
  }
  if (!integratesTrajectories) return;
  // Only the transmission stage integrates the remaining sites.
  if (const std::optional<std::string> reason = system.masslessFlexibleSiteReason())
  {
    throw std::runtime_error(std::format("dcTST: '{}' can not integrate {}\n", driverName, reason.value()));
  }
  if (system.components[taggedComponent].isSemiFlexible())
  {
    throw std::runtime_error(std::format("dcTST: '{}': the tagged component '{}' is semi-flexible, which is not "
                                         "supported (rigid or fully flexible molecules only)\n",
                                         driverName, system.components[taggedComponent].name));
  }
  if (system.hasExternalField)
  {
    throw std::runtime_error(std::format("dcTST: '{}' does not support an external field (the trajectories are "
                                         "integrated without its forces)\n",
                                         driverName));
  }
}

std::optional<RunningEnergy> DcTSTMoves::translateTagged(RandomNumber& random, System& system, std::size_t component,
                                                         std::size_t local, std::pair<Molecule, std::vector<Atom>>& trial,
                                                         double biasDifference)
{
  auto atoms = system.spanOfMolecule(component, local);
  MC_Moves::PairFieldTrial fields(system, trial.second, atoms);
  const auto change = fields.fullDisplacement(Move::Types::Translation, component, local);
  if (!change || !(random.uniform() < MC_Moves::boundedExp(-system.beta * change->potentialEnergy() - biasDifference)))
    return std::nullopt;

  fields.accept();
  std::ranges::copy(trial.second, atoms.begin());
  system.cellListAtomsMoved(atoms);
  system.moleculeData[system.moleculeIndexOfComponent(component, local)] = trial.first;
  return change;
}

std::optional<RunningEnergy> DcTSTMoves::reinsertTagged(RandomNumber& random, System& system, std::size_t component,
                                                        std::size_t local, const CBMC::GrowResult& grown,
                                                        const CBMC::RetraceResult& retraced, double biasDifference)
{
  auto atoms = system.spanOfMolecule(component, local);
  // Growth already accounts for the ordinary pair energies in the Rosenbluth weights.
  MC_Moves::ElectrostaticTrial electrostatics;
  const auto correction = electrostatics.displace(system, system.components[component], Move::Types::ReinsertionCBMC,
                                                   grown.atoms, atoms);
  const double logAcceptance = -system.beta * correction.potentialEnergy() +
                               grown.logRosenbluthWeight - retraced.logRosenbluthWeight - biasDifference;
  if (!(random.uniform() < MC_Moves::boundedExp(logAcceptance))) return std::nullopt;

  electrostatics.accept(system);
  for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].position = grown.atoms[i].position;
  system.cellListAtomsMoved(atoms);
  auto& molecule = system.moleculeData[system.moleculeIndexOfComponent(component, local)];
  Molecule record = grown.molecule;
  record.atomIndex = molecule.atomIndex;
  record.numberOfAtoms = molecule.numberOfAtoms;
  molecule = record;
  return (grown.energies - retraced.energies) + correction;
}
