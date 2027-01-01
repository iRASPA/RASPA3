module;

export module move_statistics;

import std;

import archive;

export template <typename T>
/**
 * \brief Collects and manages statistical data for move operations.
 *
 * The `MoveStatistics` struct accumulates statistics related to move operations in simulations.
 * It keeps track of counts, acceptance rates, and allows for optimization of move parameters
 * based on these statistics.
 *
 * \tparam T The numeric type used for counting and statistical calculations (e.g., `double`).
 */
struct MoveStatistics
{
  std::uint64_t versionNumber{1};  ///< Version number for serialization purposes.

  bool operator==(MoveStatistics<T> const &) const = default;

  T counts{};               ///< Number of move attempts.
  T constructed{};          ///< Number of moves constructed.
  T accepted{};             ///< Number of moves accepted.
  std::size_t allCounts{};  ///< Total number of counts across all types.
  T totalCounts{};          ///< Total move attempts across all simulations.
  T totalConstructed{};     ///< Total moves constructed across all simulations.
  T totalAccepted{};        ///< Total moves accepted across all simulations.
  T maxChange{};            ///< Maximum allowed change in move parameters.
  T targetAcceptance{0.5};  ///< Target acceptance rate for moves.
  T lowerLimit{};
  T upperLimit{};
  bool optimize{true};

  // Snapshot of the cumulative counters at the previous periodic status report; the difference with
  // the current totals is the acceptance 'since the last report'. Marking a report is bookkeeping about
  // the output, not a change of the statistics, hence mutable so the const report writers can update it.
  mutable T reportedCounts{};       ///< totalCounts at the previous status report.
  mutable T reportedConstructed{};  ///< totalConstructed at the previous status report.
  mutable T reportedAccepted{};     ///< totalAccepted at the previous status report.

  /**
   * \brief Resets the statistical counters.
   *
   * Clears all the counts and statistics to start fresh.
   */
  void clear()
  {
    counts = T{};
    constructed = T{};
    accepted = T{};
    allCounts = std::size_t{};
    totalCounts = T{};
    totalConstructed = T{};
    totalAccepted = T{};
    reportedCounts = T{};
    reportedConstructed = T{};
    reportedAccepted = T{};
  }

  /// Records the current cumulative counters as the reference of the next 'since last report' window.
  void markReported() const
  {
    reportedCounts = totalCounts;
    reportedConstructed = totalConstructed;
    reportedAccepted = totalAccepted;
  }

  /// Move attempts since the previous status report.
  T windowCounts() const { return totalCounts - reportedCounts; }
  /// Constructed moves since the previous status report.
  T windowConstructed() const { return totalConstructed - reportedConstructed; }
  /// Accepted moves since the previous status report.
  T windowAccepted() const { return totalAccepted - reportedAccepted; }

  /// The step 'change' scaled by the ratio of the acceptance to its target, within its limits. Settings that say
  /// nothing leave it as it is: the ratio to a target of zero is no number for a move that is never accepted, and a
  /// range with its limits exchanged holds no step (std::clamp is undefined for it).
  static double optimizedChange(double change, double ratio, double target, double lower, double upper)
  {
    if (!(target > 0.0) || !(lower <= upper)) return change;
    return std::clamp(change * std::clamp(ratio / target, 0.5, 1.5), lower, upper);
  }

  /**
   * \brief Optimizes the acceptance rate of moves.
   *
   * Adjusts the maximum change allowed in move parameters based on the acceptance rate to approach the target
   * acceptance rate.
   */
  void optimizeAcceptance()
  {
    if (!optimize) return;

    if (counts != T{})  // Do not optimize if not counted
    {
      T ratio = accepted / (counts + T(1.0));
      if constexpr (std::is_same_v<double, T>)
      {
        maxChange = optimizedChange(maxChange, ratio, targetAcceptance, lowerLimit, upperLimit);
      }
      else
      {
        // Each channel is optimized on its own trials; a channel without trials in this window keeps its step,
        // otherwise its zero acceptance would halve it at every optimization.
        for (std::size_t d = 0; d != 3; ++d)
        {
          if (counts[d] == 0.0) continue;
          maxChange[d] = optimizedChange(maxChange[d], ratio[d], targetAcceptance[d], lowerLimit[d], upperLimit[d]);
        }
      }
      counts = T{};
      constructed = T{};
      accepted = T{};
    }
  }

  template <class U>
  inline MoveStatistics &operator+=(const MoveStatistics<U> &b)
  {
    counts += b.counts;
    constructed += b.constructed;
    accepted += b.accepted;
    allCounts += b.allCounts;
    totalCounts += b.totalCounts;
    totalConstructed += b.totalConstructed;
    totalAccepted += b.totalAccepted;
    reportedCounts += b.reportedCounts;
    reportedConstructed += b.reportedConstructed;
    reportedAccepted += b.reportedAccepted;
    maxChange = 0.5 * (maxChange + b.maxChange);
    targetAcceptance = 0.5 * (targetAcceptance + b.targetAcceptance);
    lowerLimit = 0.5 * (lowerLimit + b.lowerLimit);
    upperLimit = 0.5 * (upperLimit + b.upperLimit);
    optimize = (optimize && b.optimize);
    return *this;
  }

  template <class U>
  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const MoveStatistics<U> &m);

  template <class U>
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, MoveStatistics<U> &m);
};

export template <class T>
inline MoveStatistics<T> operator+(const MoveStatistics<T> &a, const MoveStatistics<T> &b)
{
  MoveStatistics<T> c;
  c.counts = a.counts + b.counts;
  c.constructed = a.constructed + b.constructed;
  c.accepted = a.accepted + b.accepted;
  c.allCounts = a.allCounts + b.allCounts;
  c.totalCounts = a.totalCounts + b.totalCounts;
  c.totalConstructed = a.totalConstructed + b.totalConstructed;
  c.totalAccepted = a.totalAccepted + b.totalAccepted;
  c.reportedCounts = a.reportedCounts + b.reportedCounts;
  c.reportedConstructed = a.reportedConstructed + b.reportedConstructed;
  c.reportedAccepted = a.reportedAccepted + b.reportedAccepted;
  c.maxChange = 0.5 * (a.maxChange + b.maxChange);
  c.targetAcceptance = 0.5 * (a.targetAcceptance + b.targetAcceptance);
  c.lowerLimit = 0.5 * (a.lowerLimit + b.lowerLimit);
  c.upperLimit = 0.5 * (a.upperLimit + b.upperLimit);
  c.optimize = (a.optimize && b.optimize);
  return c;
}

export template <class T>
Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const MoveStatistics<T> &m)
{
  archive << m.versionNumber;

  archive << m.counts;
  archive << m.constructed;
  archive << m.accepted;
  archive << m.allCounts;
  archive << m.totalCounts;
  archive << m.totalConstructed;
  archive << m.totalAccepted;
  archive << m.maxChange;
  archive << m.targetAcceptance;
  archive << m.lowerLimit;
  archive << m.upperLimit;
  archive << m.optimize;

  archive << m.reportedCounts;
  archive << m.reportedConstructed;
  archive << m.reportedAccepted;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

export template <class T>
Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, MoveStatistics<T> &m)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > m.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'MoveStatistics' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> m.counts;
  archive >> m.constructed;
  archive >> m.accepted;
  archive >> m.allCounts;
  archive >> m.totalCounts;
  archive >> m.totalConstructed;
  archive >> m.totalAccepted;
  archive >> m.maxChange;
  archive >> m.targetAcceptance;
  archive >> m.lowerLimit;
  archive >> m.upperLimit;
  archive >> m.optimize;

  archive >> m.reportedCounts;
  archive >> m.reportedConstructed;
  archive >> m.reportedAccepted;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("SimulationBox: Error in binary restart\n"));
  }
#endif

  return archive;
}
