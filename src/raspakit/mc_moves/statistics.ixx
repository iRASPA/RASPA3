module;

export module mc_moves_statistics;

import std;

import archive;
import double3;
import json;
import move_statistics;
import mc_moves_move_types;


/**
 * \brief Trial/constructed/accepted counters resolved to the discrete sub-choices of a move.
 *
 * Several chain moves pick one of a finite set of proposals uniformly (a partial-reinsertion fixed
 * set, a reptation direction, a pivot bond) whose acceptance can differ by orders of magnitude; the
 * pooled statistics of the move hide which of them do the work. The vectors grow on first use to
 * the number of sub-choices and are indexed by the choice. Cleared, serialized and summed together
 * with the move statistics that own them.
 */
export struct SubMoveStatistics
{
  std::vector<std::uint64_t> trials{};
  std::vector<std::uint64_t> constructed{};
  std::vector<std::uint64_t> accepted{};

  bool operator==(SubMoveStatistics const&) const = default;

  void ensureSize(std::size_t count)
  {
    if (trials.size() < count)
    {
      trials.resize(count, 0);
      constructed.resize(count, 0);
      accepted.resize(count, 0);
    }
  }
  void addTrial(std::size_t index, std::size_t count) { ensureSize(count); ++trials[index]; }
  void addConstructed(std::size_t index) { ++constructed[index]; }
  void addAccepted(std::size_t index) { ++accepted[index]; }
  bool empty() const { return trials.empty(); }
  void clear()
  {
    std::ranges::fill(trials, 0);
    std::ranges::fill(constructed, 0);
    std::ranges::fill(accepted, 0);
  }
  SubMoveStatistics& operator+=(const SubMoveStatistics& b)
  {
    ensureSize(b.trials.size());
    for (std::size_t i = 0; i != b.trials.size(); ++i)
    {
      trials[i] += b.trials[i];
      constructed[i] += b.constructed[i];
      accepted[i] += b.accepted[i];
    }
    return *this;
  }

  /// Text table with one row per sub-choice; 'labels[i]' describes choice i.
  std::string write(std::string_view title, std::span<const std::string> labels) const;
  nlohmann::json json(std::span<const std::string> labels) const;
};

export struct MCMoveStatistics
{
  std::uint64_t versionNumber{2};  ///< Version 2 adds fractional reinsertion and identity exchange.

  bool operator==(MCMoveStatistics const&) const = default;

  std::array<std::variant<MoveStatistics<double>, MoveStatistics<double3>>, 
             std::to_underlying(Move::Types::Count)> stats{};

  /// Per-sub-choice counters of the moves that report them (see SubMoveStatistics), indexed by move.
  std::array<SubMoveStatistics, std::to_underlying(Move::Types::Count)> subMoves{};

  const std::variant<MoveStatistics<double>, MoveStatistics<double3>> &operator[](Move::Types i) const
  {
    return stats[std::to_underlying(i)];
  }

  MCMoveStatistics()
  {
    stats[std::to_underlying(Move::Types::Translation)] =
        MoveStatistics<double3>{.maxChange = double3(1.0), .lowerLimit = double3(0.01), .upperLimit = double3(1.5)};
    stats[std::to_underlying(Move::Types::RandomTranslation)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::Rotation)] =
        MoveStatistics<double3>{.maxChange = double3(1.0), .lowerLimit = double3(0.01), .upperLimit = double3(1.5)};
    stats[std::to_underlying(Move::Types::RandomRotation)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::Swap)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::SwapCBMC)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::SwapMultiTrialCBMC)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::PairSwapCBMC)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::PairSwap)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::GroupSwap)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::GroupSwapCBMC)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::TetheredProtonHop)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::GroupSwapCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::GroupSwapCBCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::PairSwapCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::PairSwapCBCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::SwapCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::SwapCBCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::GibbsSwapCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::GibbsSwapCBCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::GibbsConventionalCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};
    stats[std::to_underlying(Move::Types::GibbsConventionalCBCFCMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.0, 0.0, 0.5), .lowerLimit = double3(0.1), .upperLimit = double3(1.0)};

    // Pivot uses two statistics channels: direction 0 is the adaptive small-step channel, direction
    // 1 the full-randomization channel whose angle window is pinned at pi by its limits, so that the
    // randomizations do not bias the adaptive maximum angle of the small-step channel.
    stats[std::to_underlying(Move::Types::Pivot)] =
        MoveStatistics<double3>{.maxChange = double3(0.5, 3.14159265358979323846, 0.0),
                                .lowerLimit = double3(0.01, 3.14159265358979323846, 0.0),
                                .upperLimit = double3(3.14159265358979323846, 3.14159265358979323846, 1.0)};
    // The configurational-bias pivot uses the same two-channel layout as Pivot for its trial-angle
    // window.
    stats[std::to_underlying(Move::Types::PivotCBMC)] =
        MoveStatistics<double3>{.maxChange = double3(0.5, 3.14159265358979323846, 0.0),
                                .lowerLimit = double3(0.01, 3.14159265358979323846, 0.0),
                                .upperLimit = double3(3.14159265358979323846, 3.14159265358979323846, 1.0)};
    // Crankshaft uses the same two-channel layout as Pivot: direction 0 is the adaptive small-step
    // channel, direction 1 the full-randomization channel pinned at pi by its limits.
    stats[std::to_underlying(Move::Types::Crankshaft)] =
        MoveStatistics<double3>{.maxChange = double3(0.5, 3.14159265358979323846, 0.0),
                                .lowerLimit = double3(0.01, 3.14159265358979323846, 0.0),
                                .upperLimit = double3(3.14159265358979323846, 3.14159265358979323846, 1.0)};
    // Concerted rotation: the same two-channel layout for the driver angle.
    stats[std::to_underlying(Move::Types::ConcertedRotation)] =
        MoveStatistics<double3>{.maxChange = double3(0.5, 3.14159265358979323846, 0.0),
                                .lowerLimit = double3(0.01, 3.14159265358979323846, 0.0),
                                .upperLimit = double3(3.14159265358979323846, 3.14159265358979323846, 1.0)};
    // Bead displacement: one adaptive maximum displacement per Cartesian direction (as Translation),
    // starting small since a single bead is held by its bonds.
    stats[std::to_underlying(Move::Types::BeadDisplacement)] =
        MoveStatistics<double3>{.maxChange = double3(0.3), .lowerLimit = double3(0.01), .upperLimit = double3(1.5)};
    // Bead flip: the same two-channel layout as Pivot for the rotation angle.
    stats[std::to_underlying(Move::Types::BeadFlip)] =
        MoveStatistics<double3>{.maxChange = double3(0.5, 3.14159265358979323846, 0.0),
                                .lowerLimit = double3(0.01, 3.14159265358979323846, 0.0),
                                .upperLimit = double3(3.14159265358979323846, 3.14159265358979323846, 1.0)};
    // The connectivity-altering bridging moves have no adaptive step: their proposals are discrete
    // closure solutions.
    stats[std::to_underlying(Move::Types::DoubleBridging)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::IntramolecularDoubleRebridging)] = MoveStatistics<double>{};
    // Cross-link topology moves: discrete proposals, no adaptive step. The formation/scission move
    // records formation in the first and scission in the second direction.
    stats[std::to_underlying(Move::Types::CrossLinkSwap)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::CrossLinkFormationScission)] = MoveStatistics<double3>{};
    stats[std::to_underlying(Move::Types::CrossLinkExchange)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::VolumeChange)] =
        MoveStatistics<double>{.maxChange = 0.1, .lowerLimit = 0.01, .upperLimit = 1.5};
    stats[std::to_underlying(Move::Types::AnisotropicVolumeChange)] =
        MoveStatistics<double3>{.maxChange = double3(0.1), .lowerLimit = double3(0.01), .upperLimit = double3(1.5)};
    stats[std::to_underlying(Move::Types::ReinsertionCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ReinsertionMultiTrialCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::FractionalReinsertionCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::FractionalIdentityExchange)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::PartialReinsertionCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::IdentityChangeCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::IdentitySwitchCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::GibbsVolume)] =
        MoveStatistics<double>{.maxChange = 0.1, .lowerLimit = 0.01, .upperLimit = 1.5};
    stats[std::to_underlying(Move::Types::GibbsSwapCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::GibbsSwapMultiTrialCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::GibbsIdentityChangeCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::Widom)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::WidomCFCMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::WidomCBCFCMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ParallelTempering)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::HybridMC)] =
        MoveStatistics<double>{.maxChange = 0.0005, .lowerLimit = 0.000001, .upperLimit = 0.01};
    // Translation smart MC: 'maxChange' is the standard deviation (in Angstrom) of the
    // Gaussian part of the trial displacement; the drift is derived from this via beta * sigma^2 / 2.
    stats[std::to_underlying(Move::Types::TranslationSmartMC)] =
        MoveStatistics<double>{.maxChange = 0.1, .lowerLimit = 0.001, .upperLimit = 1.5};
    stats[std::to_underlying(Move::Types::TranslationSmartMCAll)] =
        MoveStatistics<double>{.maxChange = 0.05, .lowerLimit = 0.001, .upperLimit = 1.5};
    // Rotation smart MC: 'maxChange' is the angular standard deviation (radians); the torque drift
    // uses the same b = beta * sigma^2 / 2 relation, applied as a quaternion rotation.
    stats[std::to_underlying(Move::Types::RotationSmartMC)] =
        MoveStatistics<double>{.maxChange = 0.1, .lowerLimit = 0.001, .upperLimit = 1.5};
    stats[std::to_underlying(Move::Types::RotationSmartMCAll)] =
        MoveStatistics<double>{.maxChange = 0.05, .lowerLimit = 0.001, .upperLimit = 1.5};
    // Combined translation-rotation smart MC: component 0 is the translational standard deviation
    // (Angstrom), component 1 the angular standard deviation (radians); component 2 is unused.
    // Each drift follows b = beta * sigma^2 / 2 with its own sigma.
    stats[std::to_underlying(Move::Types::TranslationRotationSmartMC)] = MoveStatistics<double3>{
        .maxChange = double3(0.1, 0.1, 0.0), .lowerLimit = double3(0.001, 0.001, 0.0),
        .upperLimit = double3(1.5, 1.5, 0.0)};
    stats[std::to_underlying(Move::Types::ReactionCBMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ReactionConventionalCFCMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ReactionConventionalCBCFCMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ReactionCFCMC)] = MoveStatistics<double>{};
    stats[std::to_underlying(Move::Types::ReactionCBCFCMC)] = MoveStatistics<double>{};
  };

  void clearMoveStatistics();
  void optimizeMCMoves();

  void addAllCounts(const Move::Types& move);

  /// A move of two systems that is booked on both (the Gibbs volume move, the lambda exchange of the parallel
  /// thermodynamic integration) is in a sum over the systems twice: this halves its counts in such a sum, so that
  /// the sum lists every move once.
  void countPairedMovesOnce(std::initializer_list<Move::Types> moves);
  void addTrial(const Move::Types& move);
  void addTrial(const Move::Types& move, std::size_t direction);
  void addConstructed(const Move::Types& move);
  void addConstructed(const Move::Types& move, std::size_t direction);
  void addAccepted(const Move::Types& move);
  void addAccepted(const Move::Types& move, std::size_t direction);

  // Sub-choice bookkeeping (in addition to, not instead of, the calls above).
  void addSubTrial(const Move::Types& move, std::size_t index, std::size_t count)
  {
    subMoves[std::to_underlying(move)].addTrial(index, count);
  }
  void addSubConstructed(const Move::Types& move, std::size_t index)
  {
    subMoves[std::to_underlying(move)].addConstructed(index);
  }
  void addSubAccepted(const Move::Types& move, std::size_t index)
  {
    subMoves[std::to_underlying(move)].addAccepted(index);
  }
  /// Turns an accepted move that was undone afterwards (a constraint applied after the move) into a rejected
  /// one: the accepted counters of 'move' are restored to the snapshot 'before', taken before the move, so that
  /// the step-size optimization does not count it as accepted; the trial counts are kept.
  void revokeAccepted(const Move::Types& move,
                      const std::variant<MoveStatistics<double>, MoveStatistics<double3>>& before,
                      const SubMoveStatistics& subBefore)
  {
    std::visit(
        [&](auto& now)
        {
          using T = std::decay_t<decltype(now)>;
          if (const T* old = std::get_if<T>(&before))
          {
            now.accepted = old->accepted;
            now.totalAccepted = old->totalAccepted;
          }
        },
        stats[std::to_underlying(move)]);
    std::vector<std::uint64_t>& accepted = subMoves[std::to_underlying(move)].accepted;
    for (std::size_t i = 0; i != accepted.size(); ++i)
    {
      accepted[i] = i < subBefore.accepted.size() ? subBefore.accepted[i] : 0;
    }
  }
  const SubMoveStatistics& subMoveStatistics(const Move::Types& move) const
  {
    return subMoves[std::to_underlying(move)];
  }

  double getMaxChange(const Move::Types& move)
  {
    return std::get<MoveStatistics<double>>(stats[std::to_underlying(move)]).maxChange;
  }

  double getMaxChange(const Move::Types& move, std::size_t direction)
  {
    return std::get<MoveStatistics<double3>>(stats[std::to_underlying(move)]).maxChange[direction];
  }

  void setMaxChange(const Move::Types& move, double value)
  {
    std::get<MoveStatistics<double>>(stats[std::to_underlying(move)]).maxChange = value;
  };

  /// The per-axis maximum change of a move with one per direction (translations).
  void setMaxChange(const Move::Types& move, const double3& value)
  {
    std::get<MoveStatistics<double3>>(stats[std::to_underlying(move)]).maxChange = value;
  };

  const std::string writeMCMoveStatistics() const;
  const std::string writeMCMoveStatistics(std::size_t countTotal) const;
  const nlohmann::json jsonMCMoveStatistics() const;

  inline MCMoveStatistics& operator+=(const MCMoveStatistics& b)
  {
    for (std::size_t i=0; i != stats.size(); ++i)
    {
      if(std::holds_alternative<MoveStatistics<double>>(stats[i]))
      {
        std::get<MoveStatistics<double>>(this->stats[i]) += std::get<MoveStatistics<double>>(b.stats[i]);
      }
      if(std::holds_alternative<MoveStatistics<double3>>(stats[i]))
      {
        std::get<MoveStatistics<double3>>(this->stats[i]) += std::get<MoveStatistics<double3>>(b.stats[i]);
      }
      subMoves[i] += b.subMoves[i];
    }
    return *this;
  }


  std::string repr() const;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MCMoveStatistics& p);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MCMoveStatistics& p);
};

export inline MCMoveStatistics operator+(const MCMoveStatistics& a, const MCMoveStatistics& b)
{
  MCMoveStatistics c;
  for (std::size_t i=0; i != a.stats.size(); ++i)
  {
    if(std::holds_alternative<MoveStatistics<double>>(a.stats[i]))
    {
      std::get<MoveStatistics<double>>(c.stats[i]) = std::get<MoveStatistics<double>>(a.stats[i]) + std::get<MoveStatistics<double>>(b.stats[i]);
    }
    if(std::holds_alternative<MoveStatistics<double3>>(a.stats[i]))
    {
      std::get<MoveStatistics<double3>>(c.stats[i]) = std::get<MoveStatistics<double3>>(a.stats[i]) + std::get<MoveStatistics<double3>>(b.stats[i]);
    }
    c.subMoves[i] = a.subMoves[i];
    c.subMoves[i] += b.subMoves[i];
  }
  return c;
}
