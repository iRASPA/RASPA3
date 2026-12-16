module;

export module mc_moves_reinsertion;

import std;

import randomnumbers;
import running_energy;
import system;
import mc_moves_move_types;

export namespace MC_Moves
{
/**
 * \brief Performs a CBMC reinsertion move for a selected molecule.
 *
 * Attempts to reinsert a molecule using Configurational Bias Monte Carlo (CBMC) method.
 * Updates the system if the move is accepted and returns the energy difference.
 *
 * \param random Random number generator instance.
 * \param system The simulation system.
 * \param selectedComponent Index of the selected component.
 * \param selectedMolecule Index of the selected molecule within the component.
 * \param move The move the attempt is counted and timed as: 'ReinsertionCBMC', or 'FractionalReinsertionCBMC' for
 *             the reinsertion of a fractional molecule at its current lambda.
 *
 * \return An optional RunningEnergy containing the energy difference if the move is accepted; std::nullopt otherwise.
 */
std::optional<RunningEnergy> reinsertionMove(RandomNumber &random, System &system, std::size_t selectedComponent,
                                             std::size_t selectedMolecule,
                                             Move::Types move = Move::Types::ReinsertionCBMC);
}  // namespace MC_Moves
