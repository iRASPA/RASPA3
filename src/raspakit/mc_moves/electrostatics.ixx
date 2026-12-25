module;

export module mc_moves_electrostatics;

import std;
import randomnumbers;
import atom;
import molecule;
import component;
import double3;
import running_energy;
import system;
import interactions_polarization;
import mc_moves_move_types;

export namespace MC_Moves
{
/// A move may charge both boxes' Fourier work to the initiating box (Gibbs),
/// or time the entire growth separately (multiple-try CBMC).
struct EwaldTiming
{
  System& system;
  Component& component;
  Move::Types move;
};

/// A lambda trial must outlive the energy calculation until acceptance. Keep
/// small molecules inline and avoid copying the same atoms twice.
class LambdaTrialAtoms
{
  std::array<Atom, 8> local;
  std::vector<Atom> extended;

 public:
  std::span<Atom> prepare(std::span<const Atom> molecule, double lambda)
  {
    if (molecule.size() > local.size()) extended.resize(molecule.size());
    auto trial = molecule.size() <= local.size() ? std::span(local).first(molecule.size()) : std::span(extended);
    std::ranges::copy(molecule, trial.begin());
    for (auto& atom : trial) atom.setScaling(lambda);
    return trial;
  }
};

/// A fractional swap evaluates two successive changes against one trial spectrum.
/// Commit the spectrum and neighboring fields before changing the molecule layout.
class FractionalElectrostatics
{
 public:
  FractionalElectrostatics(EwaldTiming timing, Move::Timing stage);
  [[nodiscard]] RunningEnergy step(std::span<const Atom> added, std::span<const Atom> removed);
  [[nodiscard]] RunningEnergy insertionPolarization(std::span<Atom> integer, std::span<Atom> previous,
                                                     std::span<Atom> trial, Interactions::TrialField& field);
  [[nodiscard]] RunningEnergy deletionPolarization(std::size_t component, std::size_t fractional, std::size_t selected,
                                                    std::span<Atom> previous, std::span<Atom> oldInteger);
  void accept() const;

 private:
  EwaldTiming timing;
  Move::Timing stage;
  double netCharge;
  bool continuing{};
  std::span<double3> neighborDelta;
};

/// One outstanding trial per box. Evaluation writes trialEik and the scratch
/// fields only. Commit after tag permutations but before changing the layout.
class ElectrostaticTrial
{
 public:
  enum class Test { Single, Delayed };
  ElectrostaticTrial() = default;
  explicit ElectrostaticTrial(Test test) : delayed(test == Test::Delayed) {}
  /// After the direct test passes, apply the mutual correction before any commit.
  [[nodiscard]] bool secondStage(RandomNumber& random, System& system, RunningEnergy& difference,
                                 double* probability = nullptr);
  /// Fixed identities. An explicit empty index set means no atoms moved.
  [[nodiscard]] RunningEnergy displace(System& system, Component& component, Move::Types move,
                                       std::span<const Atom> trial, std::span<const Atom> old,
                                       std::optional<std::span<const std::size_t>> moved = std::nullopt);

  /// Changes of composition or identity need the original net charge and its derivatives.
  /// Supply the stationary background for simultaneous replacements with fresh ids.
  [[nodiscard]] RunningEnergy replace(System& system, std::span<const Atom> added, std::span<const Atom> removed,
                                      std::optional<EwaldTiming> timing = std::nullopt,
                                      std::optional<std::span<const Atom>> background = std::nullopt);

  /// A lambda hop on a copy of the same molecule at fixed coordinates and group.
  [[nodiscard]] RunningEnergy rescale(System& system, std::span<const Atom> trial, std::span<const Atom> current,
                                      std::chrono::duration<double>* polarizationTime = nullptr);
  [[nodiscard]] RunningEnergy timedRescale(EwaldTiming timing, std::span<const Atom> trial,
                                            std::span<const Atom> current);
  void accept(System& system) const;
  /// Called after insertion, in the same order as the molecules in the trial.
  void insertField(System& system, std::size_t component);

 private:
  bool unchanged{}, delayed{};
  Move::Types screenedMove{};
  std::span<const Atom> incoming{}, outgoing{};
  Interactions::PolarizationTrial polarization;
  RunningEnergy finish(System& system, RunningEnergy energy, std::span<const Atom> added,
                       std::span<const Atom> removed, std::optional<std::span<const Atom>> background,
                       std::optional<EwaldTiming> timing, std::chrono::duration<double>* polarizationTime = nullptr,
                       std::uint8_t rescaledGroup = 0);
};

/// Conventional swaps, translations and rotations accumulate charge fields in
/// the framework and guest pair loops. Reuse those fields without a second pass.
class PairFieldTrial
{
 public:
  PairFieldTrial(System& box, std::span<Atom> added, std::span<Atom> removed);
  PairFieldTrial(const PairFieldTrial&) = delete;
  PairFieldTrial& operator=(const PairFieldTrial&) = delete;
  std::span<double3> newField, oldField;

  [[nodiscard]] std::optional<RunningEnergy> pairs(bool checkOverlap = true);
  [[nodiscard]] RunningEnergy correction(Component& component, Move::Types move);
  [[nodiscard]] std::optional<RunningEnergy> displacement(Move::Types move, std::size_t component,
                                                          std::size_t molecule);
  /// Include the external and framework terms for a complete single-molecule displacement.
  [[nodiscard]] std::optional<RunningEnergy> fullDisplacement(Move::Types move, std::size_t component,
                                                              std::size_t molecule);
  [[nodiscard]] bool secondStage(RandomNumber& random, RunningEnergy& difference, double* probability = nullptr);
  /// Update the old layout first. A swap then inserts newField or deletes the old slot.
  void accept() const;

 private:
  System& system;
  std::span<Atom> trial, old;
  Interactions::TrialField fields;
  Move::Types screenedMove{};
  std::span<double3> neighborDelta;
};
/// Reduce the selected gradients before reusing the worker scratch. Pass the
/// proposed molecule and its evaluated fields for the reverse drift.
struct SmartDrift
{
  double3 force{}, torque{};
};
SmartDrift smartMoleculeDrift(System& system, std::span<const Atom> selected, bool linked,
                             const Molecule* rotating = nullptr, const PairFieldTrial* trial = nullptr);
}  // namespace MC_Moves
