module;
#include "../raspa27_profile.hpp"

module mc_moves;

import std;

import archive;
import double3;
import double3x3;
import simd_quatd;
import randomnumbers;

import component;
import atom;
import molecule;
import simulationbox;
import cbmc;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_cputime;
import transition_matrix;
import mc_moves_translation;
import mc_moves_random_translation;
import mc_moves_translation_smart_mc;
import mc_moves_translation_smart_mc_all;
import mc_moves_rotation_smart_mc;
import mc_moves_rotation_smart_mc_all;
import mc_moves_translation_rotation_smart_mc;
import mc_moves_rotation;
import mc_moves_random_rotation;
import mc_moves_reinsertion;
import mc_moves_pivot;
import mc_moves_pivot_cbmc;
import mc_moves_crankshaft;
import mc_moves_reptation;
import mc_moves_concerted_rotation;
import mc_moves_bead_displacement;
import mc_moves_bead_flip;
import mc_moves_double_bridging;
import mc_moves_double_rebridging;
import mc_moves_partial_reinsertion;
import mc_moves_insertion;
import mc_moves_deletion;
import mc_moves_insertion_cbmc;
import mc_moves_deletion_cbmc;
import mc_moves_swap_multi_trial_cbmc;
import mc_moves_reinsertion_multi_trial_cbmc;
import mc_moves_gibbs_swap_multi_trial_cbmc;
import mc_moves_swap_multi_trial_cbmc;
import mc_moves_reinsertion_multi_trial_cbmc;
import mc_moves_gibbs_swap_multi_trial_cbmc;
import mc_moves_pair_insertion_cbmc;
import mc_moves_pair_deletion_cbmc;
import mc_moves_group_swap;
import mc_moves_group_swap_cfcmc;
import mc_moves_tethered_proton_hop;
import mc_moves_pair_swap_cfcmc;
import mc_moves_pair_swap_cfcmc_cbmc;
import mc_moves_swap_cfcmc;
import mc_moves_swap_cfcmc_cbmc;
import mc_moves_gibbs_swap_cbmc;
import mc_moves_volume;
import mc_moves_gibbs_volume;
import mc_moves_identity_change;
import mc_moves_identity_switch;
import mc_moves_swap_cfcmc;
import mc_moves_swap_cfcmc_cbmc;
import mc_moves_gibbs_swap_cbmc;
import mc_moves_gibbs_swap_cfcmc;
import mc_moves_gibbs_swap_cbcfcmc;
import mc_moves_gibbs_conventional_cfcmc;
import mc_moves_gibbs_conventional_cbcfcmc;
import mc_moves_gibbs_identity_change;
import mc_moves_reaction;
import mc_moves_reaction_conventional_cfcmc;
import mc_moves_reaction_conventional_cbcfcmc;
import mc_moves_reaction_cfcmc;
import mc_moves_reaction_cbcfcmc;
import mc_moves_widom;
import mc_moves_parallel_tempering_swap;
import mc_moves_hybridmc;
import mc_moves_cross_link_swap;
import mc_moves_cross_link_exchange;
import mc_moves_cross_link_formation;

namespace
{

// Moves that leave the molecule count unchanged (translation, rotation, reinsertion, volume, Widom, ...)
// do not touch the collection matrix. ln Pi is the detailed-balance ratio of the N -> N+1 and N+1 -> N
// entries normalized by their row totals; a stay recorded on the diagonal only rescales both rows by the
// same factor, which cancels. Leaving it out makes the matrix independent of the move mix and removes the
// need to account for neutral trials that are skipped (e.g. a translation drawn for an empty component).
// Rejected insertions and deletions still record (0, 1 - Pacc, Pacc) / (Pacc, 1 - Pacc, 0): their diagonal
// share is part of the acceptance-probability average. That includes the attempts that could not be
// proposed at all, a deletion from an empty component or a Gibbs transfer out of an empty partner box,
// recorded as the rejected stay (0, 1, 0): half of the swap attempts at the end state are such attempts,
// and the row total has to count them, or P(N -> N +/- 1) at that state comes out twice too large and
// ln Pi there is off by ln 2. Only the window refusal (rejectOutOfBound) is not part of the physics: a
// move it refuses is recorded with the acceptance probability it would have had.

// The bin is that of the tracked component (the chain is of its count and lambda), whichever component
// the step moves; only the moves of the tracked component record into the matrix (System::tmmcTracks).
void captureTMMCLambdaBin(System& system, [[maybe_unused]] std::size_t componentId)
{
  const std::size_t trackedComponent = system.tmmcComponent();
  if (!system.tmmc.lambdaChain() || trackedComponent >= system.components.size())
  {
    system.tmmc.currentLambdaBin = 0uz;
    return;
  }
  system.tmmc.currentLambdaBin = system.components[trackedComponent].lambdaGC.currentBin;
}

}  // namespace

bool MC_Moves::maintainsCellList(Move::Types moveType)
{
  switch (moveType)
  {
    // in-place single-molecule moves: they call 'System::cellListAtomsMoved' on acceptance
    case Move::Types::Translation:
    case Move::Types::RandomTranslation:
    case Move::Types::Rotation:
    case Move::Types::RandomRotation:
    case Move::Types::TranslationSmartMC:
    case Move::Types::RotationSmartMC:
    case Move::Types::TranslationRotationSmartMC:
    case Move::Types::TetheredProtonHop:
    case Move::Types::ReinsertionCBMC:
    case Move::Types::ReinsertionMultiTrialCBMC:
    case Move::Types::FractionalReinsertionCBMC:
    case Move::Types::FractionalIdentityExchange:
    case Move::Types::PartialReinsertionCBMC:
    case Move::Types::Pivot:
    case Move::Types::PivotCBMC:
    case Move::Types::Crankshaft:
    case Move::Types::Reptation:
    case Move::Types::ConcertedRotation:
    case Move::Types::BeadDisplacement:
    case Move::Types::BeadFlip:
    case Move::Types::DoubleBridging:
    case Move::Types::IntramolecularDoubleRebridging:
    // insertions and deletions go through 'System::insertMolecule'/'deleteMolecule', which invalidate
    case Move::Types::Swap:
    case Move::Types::SwapCBMC:
    case Move::Types::SwapMultiTrialCBMC:
    // test-particle insertions change nothing
    case Move::Types::Widom:
      return true;
    default:
      return false;
  }
}

namespace
{
void settleCellLists(Move::Types moveType, System& selectedSystem, System& selectedSecondSystem)
{
  if (MC_Moves::maintainsCellList(moveType)) return;
  selectedSystem.invalidateCellList();
  selectedSecondSystem.invalidateCellList();
}
}  // namespace

MC_Moves::ParticleExchangeResult MC_Moves::performMolecularDynamicsSwap(RandomNumber& random, System& system,
                                                                        std::size_t selectedComponent,
                                                                        std::size_t& exchangedMolecule)
{
  const Move::Types move = Move::Types::SwapCBMC;
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  ParticleExchangeResult result = ParticleExchangeResult::Rejected;

  // The integrator moved every atom since the previous exchange attempt; the cell list is rebuilt on first use.
  system.invalidateCellList();
  // and it filled the trial structure factors only: the stored ones, which the exchange takes its Fourier
  // energy difference against, were those of the last full energy evaluation (unallocated without one, of
  // another size after a change of the cell)
  system.refreshStoredEwaldStructureFactors();

  if (random.uniform() < 0.5)
  {
    const auto [energyDifference, unusedAcceptance] = insertionMoveCBMC(random, system, selectedComponent);
    (void)unusedAcceptance;
    if (energyDifference)
    {
      system.runningEnergies += *energyDifference;
      result = ParticleExchangeResult::Inserted;
      exchangedMolecule = system.numberOfMoleculesPerComponent[selectedComponent] - 1;
    }
    const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    system.components[selectedComponent].mc_moves_cputime[move][Move::Timing::InsertionTotal] += end - begin;
    system.mc_moves_cputime[move][Move::Timing::InsertionTotal] += end - begin;
  }
  else
  {
    const std::size_t selectedMolecule = system.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0
                                             ? 0
                                             : system.randomIntegerMoleculeOfComponent(random, selectedComponent);
    const auto [energyDifference, unusedAcceptance] =
        deletionMoveCBMC(random, system, selectedComponent, selectedMolecule);
    (void)unusedAcceptance;
    if (energyDifference)
    {
      system.runningEnergies -= *energyDifference;
      result = ParticleExchangeResult::Deleted;
      exchangedMolecule = selectedMolecule;
    }
    const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    system.components[selectedComponent].mc_moves_cputime[move][Move::Timing::DeletionTotal] += end - begin;
    system.mc_moves_cputime[move][Move::Timing::DeletionTotal] += end - begin;
  }

  const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
  system.mc_moves_cputime[move][Move::Timing::Total] += end - begin;
  system.components[selectedComponent].mc_moves_cputime[move][Move::Timing::Total] += end - begin;
  system.components[selectedComponent].mc_moves_statistics.addAllCounts(move);
  return result;
}

Move::Types MC_Moves::performRandomMovePreInitialization(RandomNumber& random, System& selectedSystem,
                                                         [[maybe_unused]] System& selectedSecondSystem,
                                                         std::size_t selectedComponent,
                                                         [[maybe_unused]] std::size_t& fractionalMoleculeSystem)
{
  // pick move type from probabilities object
  Move::Types moveType = selectedSystem.components[selectedComponent].mc_moves_probabilities.sample(random);
  // a component without any move: nothing to do
  if (moveType == Move::Types::Count) return moveType;

  // save old number of molecules for reference
  std::size_t oldN = selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent];
  // (the joint transition matrix is not recorded here, as the matrix of one component is not: the moves that
  // change a number of molecules are skipped in this stage, so that every move was entered as a stay in the row of
  // the starting numbers, which held the transitions out of that row down in the statistics written before the
  // production, and counted towards the next update of the bias)
  // a pair swap moves the TMMC macrostate through whichever member of the pair is tracked
  const std::optional<std::size_t> pairTMMCMember = selectedSystem.pairSwapTMMCMember(selectedComponent);
  // and of a group swap: the tracked member of the group of this central component
  [[maybe_unused]] const std::optional<std::size_t> groupTMMCMember =
      selectedSystem.groupSwapTMMCMember(selectedComponent);
  [[maybe_unused]] const std::size_t oldGroupN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[groupTMMCMember.value_or(selectedComponent)];
  [[maybe_unused]] const std::size_t oldPairN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[pairTMMCMember.value_or(selectedComponent)];
  captureTMMCLambdaBin(selectedSystem, selectedComponent);

  // during pre-initialization only translation, rotation, reinsertion and partial-reinsertion moves are performed;
  // any other sampled move type is skipped
  switch (moveType)
  {
    case Move::Types::Translation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Rotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::FractionalIdentityExchange:
    {
      if (auto delta = MC_Moves::fractionalIdentityExchangeMove(random, selectedSystem, selectedComponent))
        selectedSystem.runningEnergies += *delta;
      break;
    }
    case Move::Types::FractionalReinsertionCBMC:
    {
      // N and lambda are unchanged, so the same molecule is chosen with the same probability in the reverse move
      if (selectedSystem.numberOfFractionalMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomFractionalMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule,
                                      Move::Types::FractionalReinsertionCBMC);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ReinsertionMultiTrialCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Pivot:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PivotCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotCBMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Crankshaft:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::crankshaftMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Reptation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reptationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ConcertedRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::concertedRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadDisplacement:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadDisplacementMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadFlip:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadFlipMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::DoubleBridging:
    {
      // Two whole molecules exchange tails: the first is drawn among the integer molecules here, the
      // partner inside the move (from the chains within bridging reach).
      if (selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent] > 1)
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::doubleBridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IntramolecularDoubleRebridging:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::intramolecularDoubleRebridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PartialReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::partialReinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    default:
    {
      // all other move types are skipped during pre-initialization
      break;
    }
  }
  settleCellLists(moveType, selectedSystem, selectedSecondSystem);
  return moveType;
}

Move::Types MC_Moves::performRandomMoveInitialization(RandomNumber& random, System& selectedSystem,
                                                      System& selectedSecondSystem, std::size_t selectedComponent,
                                                      [[maybe_unused]] std::size_t& fractionalMoleculeSystem,
                                                      LambdaTrial* trial)
{
  // pick move type from probabilities object
  Move::Types moveType = selectedSystem.components[selectedComponent].mc_moves_probabilities.sample(random);
  // a component without any move: nothing to do
  if (moveType == Move::Types::Count)
  {
    // (a joint macrostate counts one sample per step: the step stays where it is, a diagonal entry)
    if (selectedSystem.tmmc.joint)
      selectedSystem.tmmc.recordMove(
          double3(0.0, 1.0, 0.0),
          selectedSystem.tmmc.joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent),
          selectedComponent);
    return moveType;
  }

  // save old number of molecules for reference
  std::size_t oldN = selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const auto& joint = selectedSystem.tmmc.joint;
  const std::size_t jointRow = joint ? joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent) : 0;
  double3 jointWeights(0.0, 1.0, 0.0);
  // a pair swap moves the TMMC macrostate through whichever member of the pair is tracked
  const std::optional<std::size_t> pairTMMCMember = selectedSystem.pairSwapTMMCMember(selectedComponent);
  // and of a group swap: the tracked member of the group of this central component
  [[maybe_unused]] const std::optional<std::size_t> groupTMMCMember =
      selectedSystem.groupSwapTMMCMember(selectedComponent);
  [[maybe_unused]] const std::size_t oldGroupN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[groupTMMCMember.value_or(selectedComponent)];
  [[maybe_unused]] const std::size_t oldPairN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[pairTMMCMember.value_or(selectedComponent)];
  captureTMMCLambdaBin(selectedSystem, selectedComponent);

  switch (moveType)
  {
    case Move::Types::Translation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RandomTranslation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomTranslationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::TranslationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::TranslationRotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationRotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::Rotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RandomRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::VolumeChange:
    {
      // perform move
      std::optional<RunningEnergy> energy = MC_Moves::volumeMove(random, selectedSystem);

      // accept if energy difference is not 0
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::AnisotropicVolumeChange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::anisotropicVolumeMove(random, selectedSystem);

      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::FractionalIdentityExchange:
    {
      if (auto delta = MC_Moves::fractionalIdentityExchangeMove(random, selectedSystem, selectedComponent))
        selectedSystem.runningEnergies += *delta;
      break;
    }
    case Move::Types::FractionalReinsertionCBMC:
    {
      // N and lambda are unchanged, so the same molecule is chosen with the same probability in the reverse move
      if (selectedSystem.numberOfFractionalMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomFractionalMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule,
                                      Move::Types::FractionalReinsertionCBMC);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ReinsertionMultiTrialCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Pivot:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PivotCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotCBMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Crankshaft:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::crankshaftMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Reptation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reptationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ConcertedRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::concertedRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadDisplacement:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadDisplacementMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadFlip:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadFlipMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::DoubleBridging:
    {
      // Two whole molecules exchange tails: the first is drawn among the integer molecules here, the
      // partner inside the move (from the chains within bridging reach).
      if (selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent] > 1)
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::doubleBridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IntramolecularDoubleRebridging:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::intramolecularDoubleRebridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PartialReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::partialReinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentityChangeCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identityChanges.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identityChangeMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentitySwitchCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identitySwitches.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identitySwitchMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Swap:
    {
      if (random.uniform() < 0.5)
      {
        // perform move
        const auto [energyDifference, Pacc] = MC_Moves::insertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        // perform move
        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapCBMC:
    {
      // Whole-molecule moves on a fractional chain are a separate kernel on (N,0).
      // At other bins leave the state unchanged, without redrawing the move type.
      const bool direct = !selectedSystem.tmmc.directCBMC.empty() && selectedSystem.tmmcTracks(selectedComponent);
      if (direct && selectedSystem.tmmc.currentLambdaBin != 0uz) break;
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::insertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::insertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent, false, false, trial);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::SwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent, false, false, trial);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::PairSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::pairInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      break;
    }
    case Move::Types::PairSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::pairSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::pairSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::pairInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      break;
    }
    case Move::Types::GroupSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::groupInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      break;
    }
    case Move::Types::GroupSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::groupInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      break;
    }
    case Move::Types::GroupSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::groupSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::GroupSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::groupSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::TetheredProtonHop:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::tetheredProtonHopMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::GibbsVolume:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::GibbsVolumeMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value().first;
        selectedSecondSystem.runningEnergies += energy.value().second;
      }
      break;
    }
    case Move::Types::GibbsSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsSwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsSwapCFCMC:
    case Move::Types::GibbsSwapCBCFCMC:
    {
      if (selectedSystem.containsTheFractionalMolecule(selectedComponent))
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else if (selectedSecondSystem.containsTheFractionalMolecule(selectedComponent))
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsConventionalCFCMC:
    case Move::Types::GibbsConventionalCBCFCMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSystem, selectedSecondSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSecondSystem, selectedSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsIdentityChangeCBMC:
    {
      if (!selectedSystem.components[selectedComponent].gibbsIdentityChanges.empty())
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsIdentityChangeMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::Widom:
    {
      break;
    }
    case Move::Types::WidomCFCMC:
    {
      // Lambda moves only (insertion and deletion disabled), like WidomCBCFCMC below: this is what equilibrates
      // the Wang-Landau lambda bias before production.
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::WidomCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::ParallelTempering:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::ParallelTemperingSwap(random, selectedSystem, selectedSecondSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value().first;
        selectedSecondSystem.runningEnergies = energy.value().second;
      }
      break;
    }
    case Move::Types::TranslationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::translationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::RotationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::rotationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::HybridMC:
    {
      std::optional<RunningEnergy> energy = MC_Moves::hybridMCMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
        // The move returns the kinetic energy of its trajectory with the energy of the new configuration. The
        // momenta are drawn anew for every trajectory and are no part of the state of the chain: kept here, that
        // kinetic energy stayed in the running energies through every other move (insertions and deletions among
        // them) until the next accepted trajectory, was printed and averaged as the kinetic energy of the system,
        // and came out as a drift at the end, where the recomputed energy has none.
        selectedSystem.runningEnergies.translationalKineticEnergy = 0.0;
        selectedSystem.runningEnergies.rotationalKineticEnergy = 0.0;
      }
      break;
    }
    case Move::Types::CrossLinkSwap:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkSwapMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkExchange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkExchangeMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkFormationScission:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkFormationScissionMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReactionCBMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::Count:
    {
      throw std::runtime_error("Move count called, invalid sampling of move probabilities");
      break;
    }
    default:
    {
      throw std::runtime_error("No move called, invalid sampling of move probabilities");
      break;
    }
  }
  if (joint) selectedSystem.tmmc.recordMove(jointWeights, jointRow, selectedComponent);
  settleCellLists(moveType, selectedSystem, selectedSecondSystem);
  return moveType;
}

Move::Types MC_Moves::performRandomMoveEquilibration(RandomNumber& random, System& selectedSystem,
                                                     System& selectedSecondSystem, std::size_t selectedComponent,
                                                     std::size_t& fractionalMoleculeSystem,
                                                     std::optional<Move::Types> selectedMove,
                                                     LambdaTrial* trial)
{
  // pick move type from probabilities object
  const Move::Types moveType = selectedMove ? *selectedMove
                                             : selectedSystem.components[selectedComponent].mc_moves_probabilities.sample(random);
  // a component without any move: nothing to do
  if (moveType == Move::Types::Count)
  {
    // (a joint macrostate counts one sample per step: the step stays where it is, a diagonal entry)
    if (selectedSystem.tmmc.joint)
      selectedSystem.tmmc.recordMove(
          double3(0.0, 1.0, 0.0),
          selectedSystem.tmmc.joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent),
          selectedComponent);
    return moveType;
  }

  // save old number of molecules for reference
  std::size_t oldN = selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const auto& joint = selectedSystem.tmmc.joint;
  const std::size_t jointRow = joint ? joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent) : 0;
  double3 jointWeights(0.0, 1.0, 0.0);
  // a pair swap moves the TMMC macrostate through whichever member of the pair is tracked
  const std::optional<std::size_t> pairTMMCMember = selectedSystem.pairSwapTMMCMember(selectedComponent);
  // and of a group swap: the tracked member of the group of this central component
  [[maybe_unused]] const std::optional<std::size_t> groupTMMCMember =
      selectedSystem.groupSwapTMMCMember(selectedComponent);
  [[maybe_unused]] const std::size_t oldGroupN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[groupTMMCMember.value_or(selectedComponent)];
  [[maybe_unused]] const std::size_t oldPairN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[pairTMMCMember.value_or(selectedComponent)];
  captureTMMCLambdaBin(selectedSystem, selectedComponent);

  switch (moveType)
  {
    case Move::Types::Translation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RandomTranslation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomTranslationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::TranslationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::TranslationRotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationRotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::Rotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RandomRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::VolumeChange:
    {
      // perform move
      std::optional<RunningEnergy> energy = MC_Moves::volumeMove(random, selectedSystem);

      // accept if energy difference is not 0
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::AnisotropicVolumeChange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::anisotropicVolumeMove(random, selectedSystem);

      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::FractionalIdentityExchange:
    {
      if (auto delta = MC_Moves::fractionalIdentityExchangeMove(random, selectedSystem, selectedComponent))
        selectedSystem.runningEnergies += *delta;
      break;
    }
    case Move::Types::FractionalReinsertionCBMC:
    {
      // N and lambda are unchanged, so the same molecule is chosen with the same probability in the reverse move
      if (selectedSystem.numberOfFractionalMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomFractionalMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule,
                                      Move::Types::FractionalReinsertionCBMC);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ReinsertionMultiTrialCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Pivot:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PivotCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotCBMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Crankshaft:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::crankshaftMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Reptation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reptationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ConcertedRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::concertedRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadDisplacement:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadDisplacementMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadFlip:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadFlipMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::DoubleBridging:
    {
      // Two whole molecules exchange tails: the first is drawn among the integer molecules here, the
      // partner inside the move (from the chains within bridging reach).
      if (selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent] > 1)
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::doubleBridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IntramolecularDoubleRebridging:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::intramolecularDoubleRebridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PartialReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::partialReinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentityChangeCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identityChanges.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identityChangeMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentitySwitchCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identitySwitches.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identitySwitchMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Swap:
    {
      if (random.uniform() < 0.5)
      {
        // perform move
        const auto [energyDifference, Pacc] = MC_Moves::insertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        // perform move
        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapCBMC:
    {
      // Whole-molecule moves on a fractional chain are a separate kernel on (N,0).
      // At other bins leave the state unchanged, without redrawing the move type.
      const bool direct = !selectedSystem.tmmc.directCBMC.empty() && selectedSystem.tmmcTracks(selectedComponent);
      if (direct && selectedSystem.tmmc.currentLambdaBin != 0uz) break;
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::insertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::insertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      }
      break;
    }
    case Move::Types::SwapCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent, false, false, trial);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::SwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent, false, false, trial);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::PairSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::pairSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::pairSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::pairInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      break;
    }
    case Move::Types::PairSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::pairInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      }
      break;
    }
    case Move::Types::GroupSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::groupInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      break;
    }
    case Move::Types::GroupSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::groupInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      }
      break;
    }
    case Move::Types::GroupSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::groupSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::GroupSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::groupSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::TetheredProtonHop:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::tetheredProtonHopMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::GibbsVolume:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::GibbsVolumeMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value().first;
        selectedSecondSystem.runningEnergies += energy.value().second;
      }
      break;
    }
    case Move::Types::GibbsSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsSwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsSwapCFCMC:
    case Move::Types::GibbsSwapCBCFCMC:
    {
      if (selectedSystem.containsTheFractionalMolecule(selectedComponent))
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else if (selectedSecondSystem.containsTheFractionalMolecule(selectedComponent))
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsConventionalCFCMC:
    case Move::Types::GibbsConventionalCBCFCMC:
    {
      if (random.uniform() < 0.5)
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSystem, selectedSecondSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      else
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSecondSystem, selectedSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::GibbsIdentityChangeCBMC:
    {
      if (!selectedSystem.components[selectedComponent].gibbsIdentityChanges.empty())
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsIdentityChangeMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      break;
    }
    case Move::Types::Widom:
    {
      break;
    }
    case Move::Types::WidomCFCMC:
    {
      // Lambda moves only (insertion and deletion disabled), like WidomCBCFCMC below: this is what equilibrates
      // the Wang-Landau lambda bias before production.
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::WidomCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::ParallelTempering:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::ParallelTemperingSwap(random, selectedSystem, selectedSecondSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value().first;
        selectedSecondSystem.runningEnergies = energy.value().second;
      }
      break;
    }
    case Move::Types::TranslationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::translationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::RotationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::rotationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::HybridMC:
    {
      std::optional<RunningEnergy> energy = MC_Moves::hybridMCMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
        // (without the kinetic energy of the trajectory: see the first of these)
        selectedSystem.runningEnergies.translationalKineticEnergy = 0.0;
        selectedSystem.runningEnergies.rotationalKineticEnergy = 0.0;
      }
      break;
    }
    case Move::Types::CrossLinkSwap:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkSwapMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkExchange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkExchangeMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkFormationScission:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkFormationScissionMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReactionCBMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::Count:
    {
      throw std::runtime_error("Move count called, invalid sampling of move probabilities");
      break;
    }
    default:
    {
      throw std::runtime_error("No move called, invalid sampling of move probabilities");
      break;
    }
  }
  if (joint) selectedSystem.tmmc.recordMove(jointWeights, jointRow, selectedComponent);
  settleCellLists(moveType, selectedSystem, selectedSecondSystem);
  return moveType;
}

Move::Types MC_Moves::performRandomMoveProduction(RandomNumber& random, System& selectedSystem,
                                                  System& selectedSecondSystem, std::size_t selectedComponent,
                                                  std::size_t& fractionalMoleculeSystem, std::size_t currentBlock, std::optional<Move::Types> selectedMove)
{
  // pick move type from probabilities object
  const Move::Types moveType = selectedMove ? *selectedMove
                                             : selectedSystem.components[selectedComponent].mc_moves_probabilities.sample(random);
  // a component without any move: nothing to do
  if (moveType == Move::Types::Count)
  {
    // (a joint macrostate counts one sample per step: the step stays where it is, a diagonal entry)
    if (selectedSystem.tmmc.joint)
      selectedSystem.tmmc.recordMove(
          double3(0.0, 1.0, 0.0),
          selectedSystem.tmmc.joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent),
          selectedComponent);
    return moveType;
  }
  Raspa27Move p27_attempt(Move::moveNames[std::to_underlying(moveType)].c_str());

  // save old number of molecules for reference
  std::size_t oldN = selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const auto& joint = selectedSystem.tmmc.joint;
  const std::size_t jointRow = joint ? joint->collectionRow(selectedSystem.numberOfIntegerMoleculesPerComponent) : 0;
  double3 jointWeights(0.0, 1.0, 0.0);
  // a pair swap moves the TMMC macrostate through whichever member of the pair is tracked
  const std::optional<std::size_t> pairTMMCMember = selectedSystem.pairSwapTMMCMember(selectedComponent);
  // and of a group swap: the tracked member of the group of this central component
  [[maybe_unused]] const std::optional<std::size_t> groupTMMCMember =
      selectedSystem.groupSwapTMMCMember(selectedComponent);
  [[maybe_unused]] const std::size_t oldGroupN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[groupTMMCMember.value_or(selectedComponent)];
  [[maybe_unused]] const std::size_t oldPairN =
      selectedSystem.numberOfIntegerMoleculesPerComponent[pairTMMCMember.value_or(selectedComponent)];
  captureTMMCLambdaBin(selectedSystem, selectedComponent);

  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  // The insertion / deletion split of the pair and group swaps (their reports list both; never recorded, they
  // showed 0 s for every run).
  const auto addExchangeTime = [&](Move::Timing timing)
  {
    const auto elapsed = std::chrono::steady_clock::now() - t1;
    selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][timing] += elapsed;
    selectedSystem.mc_moves_cputime[moveType][timing] += elapsed;
  };
  switch (moveType)
  {
    case Move::Types::Translation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationMove(random, selectedSystem, selectedComponent, selectedMolecule);
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::RandomTranslation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomTranslationMove(random, selectedSystem, selectedComponent, selectedMolecule);
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::TranslationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::RotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::TranslationRotationSmartMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        // perform move
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::translationRotationSmartMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        // accept if energy difference is not 0
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }

      break;
    }
    case Move::Types::Rotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::rotationMove(random, selectedSystem, selectedComponent, selectedMolecule);
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::RandomRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::randomRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);
        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::VolumeChange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::volumeMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::AnisotropicVolumeChange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::anisotropicVolumeMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::FractionalIdentityExchange:
    {
      if (auto delta = MC_Moves::fractionalIdentityExchangeMove(random, selectedSystem, selectedComponent))
        selectedSystem.runningEnergies += *delta;
      break;
    }
    case Move::Types::FractionalReinsertionCBMC:
    {
      // N and lambda are unchanged, so the same molecule is chosen with the same probability in the reverse move
      if (selectedSystem.numberOfFractionalMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomFractionalMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule,
                                      Move::Types::FractionalReinsertionCBMC);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ReinsertionMultiTrialCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reinsertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Pivot:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PivotCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::pivotCBMCMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Crankshaft:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::crankshaftMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Reptation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::reptationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::ConcertedRotation:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::concertedRotationMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadDisplacement:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadDisplacementMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::BeadFlip:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::beadFlipMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::DoubleBridging:
    {
      // Two whole molecules exchange tails: the first is drawn among the integer molecules here, the
      // partner inside the move (from the chains within bridging reach).
      if (selectedSystem.numberOfIntegerMoleculesPerComponent[selectedComponent] > 1)
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::doubleBridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IntramolecularDoubleRebridging:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::intramolecularDoubleRebridgingMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::PartialReinsertionCBMC:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::partialReinsertionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentityChangeCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identityChanges.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identityChangeMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::IdentitySwitchCBMC:
    {
      if (!selectedSystem.components[selectedComponent].identitySwitches.empty())
      {
        std::optional<RunningEnergy> energyDifference =
            MC_Moves::identitySwitchMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::Swap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::insertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        // extra time keeping for insertion / deletion split
        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::InsertionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::InsertionTotal] += (t3 - t1);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);
        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        // extra time keeping for insertion / deletion split
        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::DeletionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::DeletionTotal] += (t3 - t1);
      }
      break;
    }
    case Move::Types::SwapCBMC:
    {
      // Whole-molecule moves on a fractional chain are a separate kernel on (N,0).
      // At other bins leave the state unchanged, without redrawing the move type.
      const bool direct = !selectedSystem.tmmc.directCBMC.empty() && selectedSystem.tmmcTracks(selectedComponent);
      if (direct && selectedSystem.tmmc.currentLambdaBin != 0uz) break;
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::insertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        // extra time keeping for insertion / deletion split
        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::InsertionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::InsertionTotal] += (t3 - t1);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (direct) selectedSystem.tmmc.recordDirectCBMC(Pacc, oldN);
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        // extra time keeping for insertion / deletion split
        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::DeletionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::DeletionTotal] += (t3 - t1);
      }
      break;
    }
    case Move::Types::SwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::insertionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::InsertionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::InsertionTotal] += (t3 - t1);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::deletionMoveMultiTrialCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (joint) jointWeights = Pacc;
        else if (selectedSystem.tmmcTracksIntegerSwap(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);

        std::chrono::steady_clock::time_point t3 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::DeletionTotal] +=
            (t3 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::DeletionTotal] += (t3 - t1);
      }
      break;
    }
    case Move::Types::SwapCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::SwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (joint) jointWeights = Pacc;
      else if (selectedSystem.tmmcTracks(selectedComponent)) selectedSystem.tmmc.updateMatrix(Pacc, oldN);
      break;
    }
    case Move::Types::PairSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::pairSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::pairSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
      break;
    }
    case Move::Types::PairSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::pairInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
        addExchangeTime(Move::Timing::InsertionTotal);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
        addExchangeTime(Move::Timing::DeletionTotal);
      }
      break;
    }
    case Move::Types::PairSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::pairInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
        addExchangeTime(Move::Timing::InsertionTotal);
      }
      else
      {
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::pairDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (pairTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(pairTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldPairN);
        addExchangeTime(Move::Timing::DeletionTotal);
      }
      break;
    }
    case Move::Types::GroupSwap:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] = MC_Moves::groupInsertionMove(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
        addExchangeTime(Move::Timing::InsertionTotal);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
        addExchangeTime(Move::Timing::DeletionTotal);
      }
      break;
    }
    case Move::Types::GroupSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        const auto [energyDifference, Pacc] =
            MC_Moves::groupInsertionMoveCBMC(random, selectedSystem, selectedComponent);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
        addExchangeTime(Move::Timing::InsertionTotal);
      }
      else
      {
        // Like 'Swap': an empty component is handled inside the move (trial counted, Pacc = 0 recorded in the
        // collection matrix). Skipping the attempt here would leave the N = 0 row without its deletion trials.
        std::size_t selectedMolecule = selectedSystem.randomIntegerMoleculeOfComponent(random, selectedComponent);

        const auto [energyDifference, Pacc] =
            MC_Moves::groupDeletionMoveCBMC(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies -= energyDifference.value();
        }
        if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
          selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
        addExchangeTime(Move::Timing::DeletionTotal);
      }
      break;
    }
    case Move::Types::GroupSwapCFCMC:
    {
      const auto [energyDifference, Pacc] = MC_Moves::groupSwapMove_CFCMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::GroupSwapCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::groupSwapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      if (groupTMMCMember.has_value() && selectedSystem.tmmcTracksIntegerSwap(groupTMMCMember.value()))
        selectedSystem.tmmc.updateMatrix(Pacc, oldGroupN);
      break;
    }
    case Move::Types::TetheredProtonHop:
    {
      if (selectedSystem.numberOfMoleculesPerComponent[selectedComponent] > 0)
      {
        std::size_t selectedMolecule = selectedSystem.randomMoleculeOfComponent(random, selectedComponent);

        std::optional<RunningEnergy> energyDifference =
            MC_Moves::tetheredProtonHopMove(random, selectedSystem, selectedComponent, selectedMolecule);

        if (energyDifference)
        {
          selectedSystem.runningEnergies += energyDifference.value();
        }
      }
      break;
    }
    case Move::Types::GibbsVolume:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::GibbsVolumeMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value().first;
        selectedSecondSystem.runningEnergies += energy.value().second;
      }
      break;
    }
    case Move::Types::GibbsSwapCBMC:
    {
      if (random.uniform() < 0.5)
      {
        selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      else
      {
        selectedSecondSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMove_CBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSecondSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSecondSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      break;
    }
    case Move::Types::GibbsSwapMultiTrialCBMC:
    {
      if (random.uniform() < 0.5)
      {
        selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      else
      {
        selectedSecondSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }
        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSecondSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSecondSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      break;
    }
    case Move::Types::GibbsSwapCFCMC:
    case Move::Types::GibbsSwapCBCFCMC:
    {
      if (selectedSystem.containsTheFractionalMolecule(selectedComponent))
      {
        selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      else if (selectedSecondSystem.containsTheFractionalMolecule(selectedComponent))
      {
        selectedSecondSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsSwapCFCMC
                ? MC_Moves::GibbsSwapMove_CFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                fractionalMoleculeSystem)
                : MC_Moves::GibbsSwapMove_CBCFCMC(random, selectedSecondSystem, selectedSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSecondSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSecondSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      else
      {
        // With three or more boxes the fractional molecule can be in a box that is not one of the two drawn: the
        // move does nothing, but it was drawn. Uncounted, the step was missing from the counts and the timings.
        selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);
        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      break;
    }
    case Move::Types::GibbsConventionalCFCMC:
    case Move::Types::GibbsConventionalCBCFCMC:
    {
      if (random.uniform() < 0.5)
      {
        selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSystem, selectedSecondSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      else
      {
        selectedSecondSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);

        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            moveType == Move::Types::GibbsConventionalCBCFCMC
                ? MC_Moves::GibbsConventionalCBCFCMCMove(random, selectedSecondSystem, selectedSystem,
                                                         selectedComponent)
                : MC_Moves::GibbsConventionalCFCMCMove(random, selectedSecondSystem, selectedSystem, selectedComponent);
        if (energy)
        {
          selectedSecondSystem.runningEnergies += energy.value().first;
          selectedSystem.runningEnergies += energy.value().second;
        }

        std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
        selectedSecondSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
        selectedSecondSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      }
      break;
    }
    case Move::Types::GibbsIdentityChangeCBMC:
    {
      // The call is counted, and timed, whether or not the component has another one to change into: a component
      // that takes the probability of the move from the system without a list of its own was drawn for the move,
      // which then does nothing. Uncounted, such a step was missing from the counts that are summed against the
      // number of production steps, as it was for the Gibbs swap of a fractional molecule that is in neither box
      // (above).
      selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);
      if (!selectedSystem.components[selectedComponent].gibbsIdentityChanges.empty())
      {
        std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
            MC_Moves::GibbsIdentityChangeMove_CBMC(random, selectedSystem, selectedSecondSystem, selectedComponent);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value().first;
          selectedSecondSystem.runningEnergies += energy.value().second;
        }
      }
      // Like the other cross-system moves, the time is attributed to the system the move was drawn for only;
      // adding it to both systems would count it twice in the summed totals. So is the call: it is counted once,
      // for the component and the system it was drawn for, while the trials are kept where the change is tried
      // (this component in the box that is drawn for it, the other component in the other box). The statistics of
      // those are listed by their trials (see 'MCMoveStatistics::writeMCMoveStatistics').
      std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
      selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      break;
    }
    case Move::Types::Widom:
    {
      if (selectedSystem.computeZeroLoadingHeatOfAdsorption && selectedSystem.numberOfMolecules() != 0)
        throw std::runtime_error("ComputeZeroLoadingHeatOfAdsorption requires an empty system during Widom sampling");
      const auto trial = MC_Moves::WidomMove(random, selectedSystem, selectedComponent);
      const double value = trial.weight;
      if (selectedSystem.computeZeroLoadingHeatOfAdsorption)
      {
        auto adsorptionEnergy = trial.insertionEnergy;
        if (adsorptionEnergy && selectedSystem.forceField.usesRealSpaceChargeCorrections())
          *adsorptionEnergy +=
              selectedSystem.logIsolatedChargeWeightOfRigidComponent(selectedComponent) / selectedSystem.beta;
        // (a host that moves, by mobile framework atoms or as a flexible UFF host, adds its own fluctuation)
        const double hostEnergy =
            (selectedSystem.framework && (selectedSystem.framework->hasMobileAtoms() || selectedSystem.uffHost))
                ? selectedSystem.runningEnergies.potentialEnergy()
                : 0.0;
        selectedSystem.components[selectedComponent].averageRosenbluthWeights.addZeroLoadingHeatSample(
            currentBlock, value, adsorptionEnergy, selectedSystem.weight(), hostEnergy);
      }

      // (the molecules of the sampled state: with the fractional molecules of a parallel reaction that are whole
      // at the sampled end of its lambda path)
      std::size_t N = selectedSystem.numberOfSampledMoleculesPerComponent()[selectedComponent];
      double V = selectedSystem.simulationBox.volume;

      selectedSystem.components[selectedComponent].averageRosenbluthWeights.addWidomSample(
          currentBlock, value, N, V, selectedSystem.weight(),
          selectedSystem.numberOfMoleculesIsFixed(selectedComponent));
      selectedSystem.components[selectedComponent].averageGibbsRosenbluthWeights.addWidomSample(
          currentBlock, value, N, V, selectedSystem.weight());
      break;
    }
    case Move::Types::WidomCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::WidomCBCFCMC:
    {
      const auto [energyDifference, Pacc] =
          MC_Moves::swapMove_CFCMC_CBMC(random, selectedSystem, selectedComponent, true, true);
      if (energyDifference)
      {
        selectedSystem.runningEnergies += energyDifference.value();
      }
      break;
    }
    case Move::Types::ParallelTempering:
    {
      std::optional<std::pair<RunningEnergy, RunningEnergy>> energy =
          MC_Moves::ParallelTemperingSwap(random, selectedSystem, selectedSecondSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value().first;
        selectedSecondSystem.runningEnergies = energy.value().second;
      }
      break;
    }
    case Move::Types::TranslationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::translationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::RotationSmartMCAll:
    {
      std::optional<RunningEnergy> energy = MC_Moves::rotationSmartMCMoveAll(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
      }
      break;
    }
    case Move::Types::HybridMC:
    {
      std::optional<RunningEnergy> energy = MC_Moves::hybridMCMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies = energy.value();
        // (without the kinetic energy of the trajectory: see the first of these)
        selectedSystem.runningEnergies.translationalKineticEnergy = 0.0;
        selectedSystem.runningEnergies.rotationalKineticEnergy = 0.0;
      }
      break;
    }
    case Move::Types::CrossLinkSwap:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkSwapMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkExchange:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkExchangeMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::CrossLinkFormationScission:
    {
      std::optional<RunningEnergy> energy = MC_Moves::crossLinkFormationScissionMove(random, selectedSystem);
      if (energy)
      {
        selectedSystem.runningEnergies += energy.value();
      }
      break;
    }
    case Move::Types::ReactionCBMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionConventionalCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_ConventionalCBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::ReactionCBCFCMC:
    {
      if (!selectedSystem.reactions.list.empty())
      {
        std::optional<RunningEnergy> energy = MC_Moves::reactionMove_CBCFCMC(random, selectedSystem);
        if (energy)
        {
          selectedSystem.runningEnergies += energy.value();
        }
      }
      break;
    }
    case Move::Types::Count:
    {
      throw std::runtime_error("Move count called, invalid sampling of move probabilities");
      break;
    }
    default:
    {
      throw std::runtime_error("No move called, invalid sampling of move probabilities");
      break;
    }
  }
  std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();

  // Use lookup to skip adding count to system stats for cross system
  if (moveType != Move::Types::GibbsSwapCBMC && moveType != Move::Types::GibbsSwapMultiTrialCBMC &&
      moveType != Move::Types::GibbsSwapCFCMC && moveType != Move::Types::GibbsSwapCBCFCMC &&
      moveType != Move::Types::GibbsConventionalCFCMC && moveType != Move::Types::GibbsConventionalCBCFCMC &&
      moveType != Move::Types::GibbsIdentityChangeCBMC)
  {
    selectedSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
    if (componentMoves.count(moveType))
    {
      selectedSystem.components[selectedComponent].mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      selectedSystem.components[selectedComponent].mc_moves_statistics.addAllCounts(moveType);
    }
    else if (moveType != Move::Types::ParallelTempering)
    {
      // (the replica-exchange swap counts its own calls, for the drivers that call it outside this routine: counted
      // here as well, every swap of a Monte Carlo run was listed twice)
      selectedSystem.mc_moves_statistics.addAllCounts(moveType);
    }
    // the Gibbs volume move is a move of both boxes (it counts its trials in both): so are its call count and
    // its time
    if (moveType == Move::Types::GibbsVolume && &selectedSecondSystem != &selectedSystem)
    {
      selectedSecondSystem.mc_moves_cputime[moveType][Move::Timing::Total] += (t2 - t1);
      selectedSecondSystem.mc_moves_statistics.addAllCounts(moveType);
    }
  }
  if (joint) selectedSystem.tmmc.recordMove(jointWeights, jointRow, selectedComponent);
  settleCellLists(moveType, selectedSystem, selectedSecondSystem);
  return moveType;
}
