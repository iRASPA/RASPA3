module;

export module mc_moves_reaction_common;

import std;

import atom;
import randomnumbers;
import running_energy;
import cbmc_results;
import reaction;
import system;
import interactions_polarization;
import mc_moves_move_types;

export namespace MC_Moves::ReactionCommon
{
[[nodiscard]] RunningEnergy computeChargedGroupEwaldDifference(
    System& system, std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms,
    std::optional<std::array<double, maximumNumberOfDUDlambdaGroups>> externalChargeDerivative = std::nullopt) noexcept;

enum class ReactionMoveKind : std::uint8_t
{
  LambdaChange = 0,
  ForwardInsert = 1,
  BackwardDelete = 2
};

struct MoleculeGroupGrowData
{
  std::vector<CBMC::GrowResult> molecules;
  /// Exact log of the product of the members' Rosenbluth weights; the single stored representation
  /// (the raw product underflows for long chains, see CBMC::GrowResult).
  double logRosenbluthWeight{0.0};
  RunningEnergy energies{};

  /// The product of the members' Rosenbluth weights, exp(logRosenbluthWeight); for reporting only.
  [[nodiscard]] double rosenbluthWeight() const noexcept { return std::exp(logRosenbluthWeight); }
};

struct MoleculeGroupRetraceData
{
  std::vector<CBMC::RetraceResult> molecules;
  /// Exact log of the product of the members' Rosenbluth weights; the single stored representation.
  double logRosenbluthWeight{0.0};
  RunningEnergy energies{};

  /// The product of the members' Rosenbluth weights, exp(logRosenbluthWeight); for reporting only.
  [[nodiscard]] double rosenbluthWeight() const noexcept { return std::exp(logRosenbluthWeight); }
};

[[nodiscard]] std::size_t totalStoichiometry(std::span<const std::size_t> stoichiometry) noexcept;

[[nodiscard]] bool selectRandomIntegerMolecules(RandomNumber& random, System& system,
                                                std::span<const std::size_t> stoichiometry,
                                                std::vector<std::pair<std::size_t, std::size_t>>& selected) noexcept;

[[nodiscard]] std::optional<MoleculeGroupGrowData> growMoleculeGroupInsertion(
    RandomNumber& random, System& system, std::span<const std::size_t> stoichiometry,
    std::span<const std::pair<std::size_t, std::size_t>> excludeMolecules, double scaling = 1.0,
    bool isFractional = false, std::uint8_t dUdlambdaGroupId = 0, bool useCBMC = true);

// Retraces a group of molecules for deletion. To satisfy detailed balance the retrace mirrors the
// nested environments of the reverse move's sequential growth: molecule k is retraced with the group
// members k+1..m-1 excluded from the background (equivalent to retracing in the opposite order of
// growth with progressive removal). 'excludeMolecules' lists additional molecules (e.g. fractional
// molecules) that must be excluded from the background of every retrace, matching the exclusions used
// by the corresponding growMoleculeGroupInsertion call of the reverse move.
[[nodiscard]] std::optional<MoleculeGroupRetraceData> retraceMoleculeGroupDeletion(
    RandomNumber& random, System& system, std::span<const std::pair<std::size_t, std::size_t>> selectedMolecules,
    std::span<const std::pair<std::size_t, std::size_t>> excludeMolecules = {}, bool useCBMC = true);

[[nodiscard]] double logIdealGasRosenbluthWeightProduct(const System& system,
                                                     std::span<const std::size_t> stoichiometry) noexcept;

// Energy change of replacing the molecules 'oldAtoms' by 'newAtoms' (external field, framework, molecule-molecule
// against the background of the molecules not in 'oldAtoms' or 'excludeFromBackground', the pairs inside each
// group, and optionally the Ewald Fourier and the tail terms). Empty on an overlap, with the background or
// inside the new group.
[[nodiscard]] std::optional<RunningEnergy> computeGroupSwapEnergyDifference(
    System& system, std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms, bool includeTailCorrections = true,
    bool includeEwaldCorrections = true, std::span<const Atom> excludeFromBackground = {}) noexcept;

// Tail-correction change (molecule-molecule and framework-molecule) of replacing the molecules 'oldAtoms' by
// 'newAtoms', pairwise over the present molecules with their scalings (and therefore with the dU/dlambda of the
// fractional molecules they interact with).
[[nodiscard]] RunningEnergy computeGroupSwapTailEnergyDifference(System& system, std::span<const Atom> newAtoms,
                                                                 std::span<const Atom> oldAtoms) noexcept;

void setReactionFractionalScaling(System& system, Reaction& reaction, double lambda) noexcept;

[[nodiscard]] double computeReactionEquilibriumLogTerm(const System& system, const Reaction& reaction,
                                                       ReactionMoveKind moveKind) noexcept;

void deleteSelectedMolecules(System& system,
                             std::span<const std::pair<std::size_t, std::size_t>> selectedMolecules) noexcept;

void insertGrownMolecules(System& system, std::span<const CBMC::GrowResult> growData,
                          std::span<const std::size_t> productStoichiometry,
                          Interactions::PolarizationTrial& polarization) noexcept;

[[nodiscard]] std::optional<RunningEnergy> parallelReactionMove(RandomNumber& random, System& system,
                                                                Move::Types move, bool useCBMC);

enum class SerialMoveKind : std::uint8_t
{
  LambdaChange = 0,
  FractionalReaction = 1,
  WholeMoleculeReaction = 2
};

void setSerialReactionFractionalScaling(System& system, Reaction& reaction, double lambda) noexcept;

// Monolithic serial Rx/CFC move: contains the lambda-change, fractional-reaction, and
// whole-molecule-reaction sub-moves. The sub-move is picked randomly using the lambda switch point,
// unless 'forcedKind' selects one deterministically (used by the tests).
[[nodiscard]] std::optional<RunningEnergy> serialReactionMove(
    RandomNumber& random, System& system, Reaction& reaction, Move::Types move, bool useCBMC,
    std::optional<SerialMoveKind> forcedKind = std::nullopt);

}  // namespace MC_Moves::ReactionCommon
