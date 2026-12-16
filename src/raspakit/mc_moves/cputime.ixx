module;

export module mc_moves_cputime;

import std;

import double3;
import archive;
import json;
import mc_moves_move_types;

/**
 * \brief Stores CPU timing statistics for various Monte Carlo moves.
 *
 * The MCMoveCpuTime struct accumulates the duration of different Monte Carlo moves
 * and their components in a simulation. It provides methods to reset the timings,
 * write the timing statistics to strings, and output them in JSON format.
 */
export struct MCMoveCpuTime
{
  /**
   * \brief Default constructor.
   *
   * Initializes all timing statistics to zero.
   */
  MCMoveCpuTime();

  std::uint64_t versionNumber{3};  ///< (2: the timing slot of MBX, 3: the move 'FractionalReinsertionCBMC')

  /// Timings for a single move, indexed by Move::Timing (value-initialized to zero).
  using TimingRow = std::array<std::chrono::duration<double>, std::to_underlying(Move::Timing::Count)>;

  /// Per-move timings, indexed by Move::Types then Move::Timing.
  std::array<TimingRow, std::to_underlying(Move::Types::Count)> timingMap{};

  /// Lightweight views returned by operator[] so call sites can write cputime[move][Move::Timing::X].
  struct TimingRowRef
  {
    TimingRow& row;
    std::chrono::duration<double>& operator[](Move::Timing t) { return row[std::to_underlying(t)]; }
    const std::chrono::duration<double>& operator[](Move::Timing t) const { return row[std::to_underlying(t)]; }
  };
  struct ConstTimingRowRef
  {
    const TimingRow& row;
    const std::chrono::duration<double>& operator[](Move::Timing t) const { return row[std::to_underlying(t)]; }
  };

  std::chrono::duration<double> propertySampling{0.0};            ///< Time spent on property sampling.
  std::chrono::duration<double> energyPressureComputation{0.0};   ///< Time spent on energy and pressure computations.
  std::chrono::duration<double> pressureFrameworkTime{0.0};       ///< Time spent on energy and pressure computations.
  std::chrono::duration<double> pressureIntermolecularTime{0.0};  ///< Time spent on energy and pressure computations.
  std::chrono::duration<double> pressureEwaldTime{0.0};           ///< Time spent on energy and pressure computations.
  std::chrono::duration<double> pressureTailTime{0.0};            ///< Time spent on energy and pressure computations.
  std::chrono::duration<double> pressureRestTime{0.0};            ///< Time spent on energy and pressure computations.

  /**
   * \brief Calculates the total CPU time spent on all recorded Monte Carlo moves.
   *
   * \return The total duration of all moves.
   */
  inline std::chrono::duration<double> total() const
  {
    std::chrono::duration<double> total{0.0};
    for (const TimingRow& moveTiming : timingMap)
    {
      total += moveTiming[std::to_underlying(Move::Timing::Total)];
    }
    total += propertySampling;
    total += energyPressureComputation;
    return total;
  }

  /**
   * \brief Resets all timing statistics to zero.
   */
  void clearTimingStatistics();

  /**
   * \brief Writes the CPU time statistics to a string.
   *
   * \return A string containing the timing statistics.
   */
  const std::string writeMCMoveCPUTimeStatistics() const;

  /**
   * \brief Writes the CPU time statistics for a specific component.
   *
   * \param componentId The identifier of the component.
   * \param componentName The name of the component.
   * \return A string containing the timing statistics for the component.
   */
  const std::string writeMCMoveCPUTimeStatistics(std::size_t componentId, const std::string& componentName) const;

  /**
   * \brief Writes the overall CPU time statistics.
   *
   * \param total The total simulation time.
   * \return A string containing the overall timing statistics.
   */
  const std::string writeMCMoveCPUTimeStatistics(std::chrono::duration<double> total) const;

  /**
   * \brief Returns the system-level CPU time statistics in JSON format.
   *
   * \return A JSON object containing the system-level timing statistics.
   */
  const nlohmann::json jsonSystemMCMoveCPUTimeStatistics() const;

  /**
   * \brief Returns the component-level CPU time statistics in JSON format.
   *
   * \return A JSON object containing the component-level timing statistics.
   */
  const nlohmann::json jsonComponentMCMoveCPUTimeStatistics() const;

  /**
   * \brief Returns the overall CPU time statistics in JSON format.
   *
   * \param total The total simulation time.
   * \return A JSON object containing the overall timing statistics.
   */
  const nlohmann::json jsonOverallMCMoveCPUTimeStatistics(std::chrono::duration<double> total) const;

  MCMoveCpuTime(const MCMoveCpuTime&) = default;

  TimingRowRef operator[](const Move::Types& move) { return TimingRowRef{timingMap[std::to_underlying(move)]}; }
  ConstTimingRowRef operator[](const Move::Types& move) const
  {
    return ConstTimingRowRef{timingMap[std::to_underlying(move)]};
  }

  MCMoveCpuTime& operator=(const MCMoveCpuTime& b) = default;

  /// A move of two systems whose time is booked on both (the Gibbs volume move, the lambda exchange of the parallel
  /// thermodynamic integration) is in a sum over the systems twice: this halves it in such a sum.
  void countPairedMovesOnce(std::initializer_list<Move::Types> moves)
  {
    for (const Move::Types move : moves)
    {
      for (std::chrono::duration<double>& time : timingMap[std::to_underlying(move)]) time *= 0.5;
    }
  }

  inline MCMoveCpuTime& operator+=(const MCMoveCpuTime& b)
  {
    propertySampling += b.propertySampling;
    energyPressureComputation += b.energyPressureComputation;
    pressureFrameworkTime += b.pressureFrameworkTime;
    pressureIntermolecularTime += b.pressureIntermolecularTime;
    pressureEwaldTime += b.pressureEwaldTime;
    pressureTailTime += b.pressureTailTime;
    pressureRestTime += b.pressureRestTime;

    for (std::size_t i = 0; i != timingMap.size(); ++i)
    {
      for (std::size_t j = 0; j != timingMap[i].size(); ++j)
      {
        timingMap[i][j] += b.timingMap[i][j];
      }
    }
    return *this;
  }

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MCMoveCpuTime& t);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MCMoveCpuTime& t);
};

export namespace MC_Moves
{
/**
 * \brief Runs 'callable' and adds its wall-clock duration to the 'timing' entry of 'move' in the
 * CPU-time tables of 'first' and 'second' (a system and a component, in either order); returns the
 * callable's result. Replaces the begin/end/accumulate boilerplate around every timed stage of a move:
 *
 *   auto growData = timed(system, component, move, Move::Timing::NonEwald,
 *                         [&] { return CBMC::growNewMolecule(random, context, component, identity); });
 */
template <typename First, typename Second, typename Callable>
  requires requires(First& f, Second& s) {
    { f.mc_moves_cputime } -> std::convertible_to<MCMoveCpuTime&>;
    { s.mc_moves_cputime } -> std::convertible_to<MCMoveCpuTime&>;
  }
decltype(auto) timed(First& first, Second& second, Move::Types move, Move::Timing timing, Callable&& callable)
{
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  if constexpr (std::is_void_v<std::invoke_result_t<Callable&>>)
  {
    std::invoke(callable);
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - begin;
    first.mc_moves_cputime[move][timing] += elapsed;
    second.mc_moves_cputime[move][timing] += elapsed;
  }
  else
  {
    decltype(auto) result = std::invoke(callable);
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - begin;
    first.mc_moves_cputime[move][timing] += elapsed;
    second.mc_moves_cputime[move][timing] += elapsed;
    return result;
  }
}

/// The same for a stage charged to one table only (system-level moves).
template <typename Owner, typename Callable>
  requires requires(Owner& o) {
    { o.mc_moves_cputime } -> std::convertible_to<MCMoveCpuTime&>;
  }
decltype(auto) timed(Owner& owner, Move::Types move, Move::Timing timing, Callable&& callable)
{
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  if constexpr (std::is_void_v<std::invoke_result_t<Callable&>>)
  {
    std::invoke(callable);
    owner.mc_moves_cputime[move][timing] += std::chrono::steady_clock::now() - begin;
  }
  else
  {
    decltype(auto) result = std::invoke(callable);
    owner.mc_moves_cputime[move][timing] += std::chrono::steady_clock::now() - begin;
    return result;
  }
}
}  // namespace MC_Moves

export inline MCMoveCpuTime operator+(const MCMoveCpuTime& a, const MCMoveCpuTime& b)
{
  MCMoveCpuTime m(a);
  m += b;
  return m;
}
