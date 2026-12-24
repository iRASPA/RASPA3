module;

export module mc_moves_multi_trial_common;

import std;

import atom;
import running_energy;
import system;
import cbmc_multi_trial;
import mc_moves_electrostatics;

// Shared by the multiple-try moves (swap, reinsertion, Gibbs swap): the grower they run on and the
// corrections they fold into every complete trial weight.
export namespace MC_Moves
{
/// The grower of the system: the device grower when the system has a device environment, the CPU
/// reference grower otherwise.
[[nodiscard]] const CBMC::MultiTrialGrower& multiTrialGrower(const System& system);

/// One set of Ewald and field scratch arrays per box, shared by forward and reverse trials.
/// The grower scores each complete molecule using the callback returned by weights().
/// One batch grows a single component at fixed identity and coupling.
/// Only accept() commits a trial.
class MultiTrialCorrection
{
 public:
  enum class Mode { Insertion, Deletion, Reinsertion };
  MultiTrialCorrection(System& system, Mode mode, std::span<const Atom> removed = {});
  [[nodiscard]] CBMC::LongRangeCorrection weights();
  [[nodiscard]] RunningEnergy accept(std::span<const Atom> selected);
  void insertField(std::size_t component);

 private:
  void evaluate(std::span<const Atom> trial);

  System& system;
  std::span<const Atom> removed;
  std::optional<RunningEnergy> tail;
  double baseline{};
  std::size_t evaluations{};
  RunningEnergy difference{};
  ElectrostaticTrial electrostatics;
};

/// Charge-only polarization is not supported by multiple-try moves.
void checkMultiTrialSupported(const System& system, std::string_view moveName);
}  // namespace MC_Moves
