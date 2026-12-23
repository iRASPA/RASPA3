module;

export module mc_moves;

import std;
import mc_moves_acceptance;

import archive;
import component;
import atom;
import double3;
import double3x3;
import simulationbox;
import randomnumbers;
import system;
import energy_status;
import running_energy;
import mc_moves_move_types;
import mc_moves_translation;
export namespace MC_Moves
{
/// Exchange a fractional slot with an integer molecule of its component at fixed N and lambda.
std::optional<RunningEnergy> fractionalIdentityExchangeMove(RandomNumber& random, System& system,
                                                          std::size_t selectedComponent);

enum class ParticleExchangeResult : std::uint8_t
{
  Rejected,
  Inserted,
  Deleted
};

// On return 'exchangedMolecule' holds the molecule index (within the component) of the inserted or
// deleted molecule; it is unspecified when the move was rejected. The caller needs it to keep
// per-molecule bookkeeping such as the rigid-group states (GroupState) of semi-flexible molecules
// aligned with the molecule layout.
ParticleExchangeResult performMolecularDynamicsSwap(RandomNumber& random, System& system,
                                                     std::size_t selectedComponent,
                                                     std::size_t& exchangedMolecule);

/**
 * \brief Performs a random Monte Carlo move on the selected system.
 *
 * This function selects and executes a random Monte Carlo move for the specified component in the selected system,
 * based on the configured move probabilities.
 *
 * The function updates the system's state and running energies as necessary after the move.
 *
 * \param random Reference to the random number generator.
 * \param selectedSystem The system on which to perform the move.
 * \param selectedSecondSystem A secondary system, used in moves involving two systems (e.g., Gibbs ensemble moves).
 * \param selectedComponent The index of the component on which the move is to be performed.
 * \param fractionalMoleculeSystem Reference to the system index holding the fractional molecule (used in CFCMC moves).
 */
/**
 * \brief Performs a restricted random Monte Carlo move during the pre-initialization stage.
 *
 * This function selects and executes a random Monte Carlo move for the specified component in the selected system,
 * but is restricted to only translation, rotation, reinsertion and partial-reinsertion moves. Any other move type
 * that is sampled from the move probabilities is skipped. This is used to relax the initial configuration before the
 * regular initialization stage.
 *
 * \param random Reference to the random number generator.
 * \param selectedSystem The system on which to perform the move.
 * \param selectedSecondSystem A secondary system, used in moves involving two systems (e.g., Gibbs ensemble moves).
 * \param selectedComponent The index of the component on which the move is to be performed.
 * \param fractionalMoleculeSystem Reference to the system index holding the fractional molecule (used in CFCMC moves).
 */
Move::Types performRandomMovePreInitialization(RandomNumber& random, System& selectedSystem,
                                               System& selectedSecondSystem, std::size_t selectedComponent,
                                               std::size_t& fractionalMoleculeSystem);

/**
 * \brief Whether a move type keeps the system's Monte Carlo cell list ('System::cellList') up to date itself.
 *
 * The single-molecule moves (translation, rotation, reinsertion, the chain moves, ...) apply their accepted
 * positions with 'System::cellListAtomsMoved', and insertions/deletions invalidate the list through
 * 'System::updateMoleculeAtomInformation'. After any other move type the dispatcher invalidates the lists
 * of both systems, so a move that changes positions in some other way (volume, Gibbs, CFCMC fractional
 * molecule relocation, hybrid MC, ...) can never leave a stale list behind.
 */
[[nodiscard]] bool maintainsCellList(Move::Types moveType);

Move::Types performRandomMoveInitialization(RandomNumber& random, System& selectedSystem, System& selectedSecondSystem,
                                            std::size_t selectedComponent, std::size_t& fractionalMoleculeSystem,
                                            LambdaTrial* trial = nullptr);

/**
 * \brief Performs a random Monte Carlo move on the selected system.
 *
 * This function selects and executes a random Monte Carlo move for the specified component in the selected system,
 * based on the configured move probabilities.
 *
 * The function updates the system's state and running energies as necessary after the move.
 *
 * \param random Reference to the random number generator.
 * \param selectedSystem The system on which to perform the move.
 * \param selectedSecondSystem A secondary system, used in moves involving two systems (e.g., Gibbs ensemble moves).
 * \param selectedComponent The index of the component on which the move is to be performed.
 * \param fractionalMoleculeSystem Reference to the system index holding the fractional molecule (used in CFCMC moves).
 */
Move::Types performRandomMoveEquilibration(RandomNumber& random, System& selectedSystem, System& selectedSecondSystem,
                                           std::size_t selectedComponent, std::size_t& fractionalMoleculeSystem,
                                           std::optional<Move::Types> selectedMove = std::nullopt,
                                           LambdaTrial* trial = nullptr);

/**
 * \brief Performs a random Monte Carlo move during production runs, with statistics tracking.
 *
 * This function selects and executes a random Monte Carlo move for the specified component in the selected system,
 * similar to performRandomMove. Additionally, it records statistics such as move counts, acceptance rates, and CPU
 * time, which are important for analyzing the simulation's performance during production runs.
 *
 * \param random Reference to the random number generator.
 * \param selectedSystem The system on which to perform the move.
 * \param selectedSecondSystem A secondary system, used in moves involving two systems (e.g., Gibbs ensemble moves).
 * \param selectedComponent The index of the component on which the move is to be performed.
 * \param fractionalMoleculeSystem Reference to the system index holding the fractional molecule (used in CFCMC moves).
 * \param currentBlock The current block number, used for statistics aggregation.
 */
Move::Types performRandomMoveProduction(RandomNumber& random, System& selectedSystem, System& selectedSecondSystem,
                                        std::size_t selectedComponent, std::size_t& fractionalMoleculeSystem,
                                        std::size_t currentBlock, std::optional<Move::Types> selectedMove = std::nullopt);
};  // namespace MC_Moves
