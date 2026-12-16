module;

export module mbx_trial;

import std;

import atom;
import randomnumbers;
import running_energy;
import system;
import mc_moves_move_types;
import mbx_proposal_performance;

/**
 * \brief The MBX part of a Monte Carlo move of one molecule.
 *
 * With MBX the classical force field proposes, and MBX decides on what it accepts (the delayed acceptance, see
 * 'System::acceptMBX'). Some moves are tested once instead, on the MBX energy ('System::mbxSingleTest'). Of the
 * classical energy between the molecules only the overlap is then used, which keeps a trial out of the short distances
 * the polynomials of MBX were not fitted for. Without MBX the first test of 'accept' is the only one.
 */
export class MBXTrial
{
 public:
  /// The branches of the swap moves that the performance report counts apart.
  enum class SwapBranch : int
  {
    None = -1,
    Insertion = 0,
    Deletion = 1,
    InsertionCBMC = 2,
    DeletionCBMC = 3
  };

  MBXTrial(System& system, Move::Types move, std::size_t component, SwapBranch branch = SwapBranch::None);
  MBXTrial(const MBXTrial&) = delete;
  MBXTrial& operator=(const MBXTrial&) = delete;

  /// Whether the move is tested once, on the sampled energy. Its acceptance probability then needs 'singleDifference'.
  const bool singleTest;

  /// The sampled energy difference of a move that is tested once. 'replacedMolecule' is the moved or deleted molecule,
  /// 'trial' the atoms of the moved or inserted one, and 'shortRange' the classical energy difference with the framework
  /// and the external field, which MBX leaves in place.
  [[nodiscard]] RunningEnergy singleDifference(std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                                               const RunningEnergy& shortRange);

  /// The outcome of the move, where 'passed' is that of the first test and 'classicalEnergyDifference' the energy
  /// difference it was taken with. When the second test accepts, 'energyDifference' becomes the sampled one and
  /// 'acceptanceProbability' is multiplied by the probability of that test.
  [[nodiscard]] bool accept(bool passed, RandomNumber& random, std::optional<std::size_t> replacedMolecule,
                            std::span<const Atom> trial, const RunningEnergy& shortRange,
                            double classicalEnergyDifference, RunningEnergy& energyDifference,
                            double& acceptanceProbability);

  /// The MBX energy terms for the log of the accepted moves, empty without MBX.
  [[nodiscard]] std::span<const double> logTerms() const;

 private:
  System& system;
  Move::Types move;
  std::size_t component;
  MBXStageOneScope stageOne;
  std::array<double, 7> terms{};
};

/**
 * \brief The MBX part of the isotropic volume move, whose delayed acceptance has to be requested.
 */
export class MBXVolumeTrial
{
 public:
  MBXVolumeTrial(System& system, Move::Types move);
  MBXVolumeTrial(const MBXVolumeTrial&) = delete;
  MBXVolumeTrial& operator=(const MBXVolumeTrial&) = delete;

  /// Whether the trial box is first tested on the classical energy.
  const bool delayedAcceptance;

  /// The outcome of the move, where the first test took 'firstDraw' against 'probability', with 'energyDifference' (of
  /// the classical energies with the delayed acceptance, else of the sampled ones). The second test computes the
  /// sampled energy of the trial box, in 'newEnergy', and multiplies 'probability'.
  [[nodiscard]] bool accept(RandomNumber& random, double firstDraw, double energyDifference,
                            const RunningEnergy& oldEnergy, RunningEnergy& newEnergy, double& probability);

  /// Where the energy terms for the log of the accepted moves go, empty when they are not needed.
  [[nodiscard]] std::span<double> logTerms();

 private:
  System& system;
  Move::Types move;
  MBXStageOneScope stageOne;
  std::array<double, 7> terms{};
};
