module;

export module mbx_monte_carlo;

import std;

import json;
import randomnumbers;
import averages;
import system;
import mc_moves_move_types;
import mbx_block_clock;

// The MBX part of the MonteCarlo driver: the induction blocks and traces of a cycle, the checks before a run, and the
// MBX entries of the reports. The driver keeps the MBXGrandBlockClock and the MBXInductionFraction (mbx_block_clock).

/// The number of moves of an induction block, 0 without blocks.
export std::size_t configuredMBXBlockLength(const System& system);

/// Throws when the options of the blocks do not fit the systems of the run, or each other.
export void validateMBXMonteCarloRun(const std::vector<System>& systems, const MBXGrandBlockClock& clock);

/// Calls f with the reuse of stored MBX state energies set to off, then sets the previous value again.
/// A recalculation that is a check must not get the stored energy of the same state.
export template <typename F>
auto withoutMBXStateReuse(System& system, F&& f)
{
  struct Restore
  {
    System& system;
    std::optional<bool> previous;
    ~Restore() { system.mbx.reuseStateEnergy = previous; }
  } restore{system, system.mbx.reuseStateEnergy};
  system.mbx.reuseStateEnergy = false;
  return f();
}

/**
 * \brief The MBX part of one Monte Carlo cycle.
 *
 * The driver calls 'performBlocks', does the remaining moves of the cycle itself (with 'beginMoves' before the first,
 * and 'beforeMove' and 'afterMove' around each), and calls 'finish'. Without MBX, and outside the equilibration and
 * the production, the calls do nothing.
 */
export class MBXCycle
{
 public:
  MBXCycle(std::vector<System>& systems, MBXGrandBlockClock& clock, RandomNumber& random, std::size_t currentCycle,
           bool production, bool equilibration);
  ~MBXCycle();
  MBXCycle(const MBXCycle&) = delete;
  MBXCycle& operator=(const MBXCycle&) = delete;

  /**
   * \brief Performs the induction blocks of the cycle.
   *
   * \param numberOfStepsPerCycle The length of the cycle, which RASPA_MBX_STEPS_PER_CYCLE can replace in production.
   * \param numberOfSteps The steps of the run, increased by those of the blocks.
   * \param finishBeforeBoundary Whether the move sizes or the stage can change after this cycle: the last block is
   *        then completed, even past the end of the cycle.
   * \param sampleProduction Samples the production properties, after every completed block.
   * \return The number of steps of the cycle that the blocks took.
   */
  std::size_t performBlocks(std::size_t& numberOfStepsPerCycle, std::size_t& numberOfSteps,
                            std::size_t& fractionalMoleculeSystem, const BlockErrorEstimation& estimation,
                            bool finishBeforeBoundary, const std::function<void(std::size_t)>& sampleProduction);

  void beginMoves();
  void beforeMove(System& system, std::size_t component)
  {
    if (traceMoves) startTrace(system, component);
  }
  void afterMove(System& system, std::size_t component, Move::Types move, std::size_t step,
                 std::size_t numberOfStepsPerCycle)
  {
    if (traceMoves) writeTrace(system, component, move, step, numberOfStepsPerCycle);
  }
  void finish(std::size_t numberOfStepsPerCycle, std::size_t numberOfSteps,
              const std::function<void(std::size_t)>& sampleProduction) const;

  std::size_t extraSelections{};  ///< The steps of the last block past the end of the cycle.

 private:
  void startTrace(System& system, std::size_t component);
  void writeTrace(System& system, std::size_t component, Move::Types move, std::size_t step,
                  std::size_t numberOfStepsPerCycle);

  std::vector<System>& systems;
  MBXGrandBlockClock& clock;
  RandomNumber& random;
  std::size_t currentCycle;
  bool production;
  bool equilibration;
  std::size_t completedAtStart;
  std::size_t selectedInBlocks{};
  const System* trialWindow{};  ///< The system with an open window of trial moves, closed at the end of the cycle.
  bool traceMoves{};
  std::size_t moleculesBefore{};
  double insertionsBefore{};
};

/// Whether the run reports the share of the induction in the interaction energy of this system.
export bool tracksMBXInductionFraction(const System& system, const MBXInductionFraction& fraction);

/// Adds the current state to the induction fraction, when the run tracks it, and returns the line of the status report.
export std::string sampleMBXInductionFraction(const System& system, const MBXGrandBlockClock& clock,
                                              MBXInductionFraction& fraction, std::size_t currentCycle);

/// The MBX entries of the JSON output about the blocks and their estimators.
export void reportMBXBlocks(nlohmann::json& output, const System& system, const MBXGrandBlockClock& clock,
                            const MBXInductionFraction& fraction, std::size_t numberOfSteps, std::size_t printEvery);

/// The MBX entries of the JSON output about the final configuration, whose energy terms are calculated again.
export void reportMBXFinalState(nlohmann::json& output, System& system);
