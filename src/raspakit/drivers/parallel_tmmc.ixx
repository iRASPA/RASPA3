module;

export module parallel_tmmc;

import std;

import randomnumbers;
import averages;
import system;
import input_reader;
import running_energy;
import double3;
import archive;
import json;
import isotherm_bet;

/**
 * \brief Multithreaded transition-matrix Monte Carlo (TMMC) with windowed macrostate walkers.
 *
 * Refs: J.R. Errington, "Direct calculation of liquid-vapor phase equilibria from transition
 * matrix Monte Carlo", J. Chem. Phys. 118(22), 9915-9925, 2003; V.K. Shen and J.R. Errington,
 * "Determination of fluid-phase behavior using transition-matrix Monte Carlo", J. Chem. Phys.
 * 122, 064508, 2005.
 *
 * The macrostate range [MacroStateMinimumNumberOfMolecules, MacroStateMaximumNumberOfMolecules]
 * of the single adsorbate component is split into 'NumberOfWindows' overlapping windows.
 * The single declared system is replicated into one walker per
 * (temperature, window) pair of the ladder 'ExternalTemperatures' x windows (a single
 * 'ExternalTemperature' gives a one-temperature run); every walker runs grand-canonical Monte
 * Carlo in its own window on a bounded set of worker threads. Its sampling bias is fixed during
 * production. The collection matrix records the unbiased acceptance
 * probabilities of all attempted insertions/deletions - also those rejected at the window bounds -
 * so the collection matrices of the windows of one temperature simply add up, and the macrostate
 * probability distribution ln Pi(N) over the full range follows from detailed balance:
 *
 *     ln Pi(N+1) = ln Pi(N) + ln P(N -> N+1) - ln P(N+1 -> N)
 *
 * Nothing else enters ln Pi: the collection matrix is its only estimator. Where the matrix has no transition
 * in both directions, or where the increments scatter between the blocks, the analysis says so.
 *
 * ln Pi(N) is exact at the reference fugacity f_ref (from 'ExternalPressure' through the
 * Peng-Robinson equation of state) and reweights exactly to any other fugacity,
 * ln Pi(N; f) = ln Pi(N; f_ref) + N ln(f / f_ref), giving continuous adsorption isotherms
 * <N>(f) per temperature. The jackknife error bars come from re-deriving ln Pi from the per-block
 * increments of the collection matrices. With ComputeBET the Rouquerol window is taken from
 * the full-data fit and slope/intercept are refit per block for a CI on the BET area.
 *
 * For bulk boxes (no framework) the analysis additionally locates the vapor-liquid coexistence
 * at every simulated subcritical temperature with the equal-weight criterion (Wilding): the
 * fugacity is bisected until the two peaks of the bimodal Pi(N) carry equal probability weight,
 * yielding the coexistence fugacity, the saturated vapor and liquid densities, and the
 * saturation pressure from beta p V = ln Xi (exactly normalized by the empty-box state N = 0
 * when the macrostate range starts at zero).
 *
 * Every temperature is solved from its own walkers only, so temperature-dependent potentials are
 * allowed; the ladder gives one isotherm and one coexistence point per simulated temperature.
 */
/// Cycle counts and TMMC analysis controls for a programmatic (no input-file) construction.
export struct ParallelTMMCParameters
{
  std::size_t numberOfProductionCycles{10000};
  std::size_t numberOfPreInitializationCycles{0};
  std::size_t numberOfInitializationCycles{5000};
  std::size_t numberOfEquilibrationCycles{5000};
  /// Target for automatic equilibration and warnings. Production always uses a fixed bias.
  double wangLandauTarget{1.0e-4};
  std::size_t printEvery{5000};
  std::size_t optimizeMCMovesEvery{5000};
  std::size_t rescaleWangLandauEvery{5000};
  std::size_t writeBinaryRestartEvery{0};
  std::size_t numberOfBlocks{5};
  std::size_t numberOfWindows{8};
  std::size_t tmmcUpdateEvery{10000};
  std::pair<double, double> reweightingPressureRange{1.0, 101325.0};
  std::size_t reweightingNumberOfPressures{100};
  bool computeBET{false};
  /// Cap on unbiased GCMC occupancy scouts (BET auto N_max).
  std::size_t betScoutMaximumCycles{15000};
  std::optional<std::size_t> randomSeed{};
  /// End the equilibration when the bias has converged; 'numberOfEquilibrationCycles' is then the limit.
  bool automaticEquilibration{false};
  /// Crossings from one end of a window to the other, with its bias held fixed, that an automatic equilibration needs.
  std::size_t requiredWindowCrossings{4};
  /// Cycles the first test of a window may take; every following test may take twice as long.
  std::size_t windowTestCycles{10000};
  bool automaticWindows{false};
  bool automaticProduction{false};
  std::size_t minimumWalkersPerWindow{1};
  std::size_t swapEvery{0};
  /// Automatic production uses 1% loading precision if neither target is supplied.
  std::optional<double> targetRelativeLoadingError;
  std::optional<double> targetRelativeBETAreaError;
  bool optimizeLambda{true};
  bool adaptiveWalkers{true};
  /// Omit both for HybridTM with automatic windows and equilibration, Wang-Landau otherwise.
  /// Explicitly disabling sharing also opts out of the automatic HybridTM default.
  std::optional<bool> sharedBias;
  std::optional<bool> hybridTM;
  bool vaporRoot{false};
  bool combinePathways{false};
  bool localFugacity{false};
  bool localFugacityRefinement{false};
  bool traceFractionalMolecule{false};
  double fractionalIdentityExchangeFraction{0.0};
  std::size_t numberOfThreads{0};  ///< Zero selects one worker per logical walker.
  TMMCRefinementTolerances refinementTolerances{};
};

/// Two independent estimates of ln[Pi(N+1)/Pi(N)] at the highest pressure.
/// The index of the first increment is "lower". Missing links veto adaptation.
export struct TMMCCeilingEstimate
{
  std::size_t proposal;
  double boundaryProbability;
  double tailEstimate;
  double mean;
  /// The relative change of the mean loading that the loadings beyond the range would bring.
  double missingLoading{};
  std::string_view contractionStop{"minimumLinks"};
};

/// Derivatives of log(BET area) with respect to the log Pi increments: of the loading at the monolayer point of
/// \p fit if it has one, and of the line through its window otherwise.
export std::vector<double> tmmcBETLogAreaGradient(const std::vector<double>& logPi, std::size_t lowest,
                                                  std::span<const SimulatedIsothermPoint> points,
                                                  std::span<const double> logFugacityShifts, double saturationPressure,
                                                  const BETSurfaceArea& fit);

/// The range grows when the loadings beyond it would change the mean loading by more than loadingLimit, by at most
/// longest loadings at once.
export std::optional<TMMCCeilingEstimate> tmmcEstimateCeiling(std::size_t lower, std::size_t floor,
    std::size_t limit, std::span<const double> first, std::span<const double> second, double loadingLimit = 1.0e-4,
    std::size_t longest = 4);

/// The pooled transitions of one link of the chain, in both directions.
export struct PooledLink
{
  double up{}, down{}, forwardTotal{}, reverseTotal{}, maxUp{}, maxDown{};
  // Set even for an empty row so a neighbour joining refinement later
  // inherits the same fixed reference on the overlap.
  double fugacityRatio{};
  double upSquares{}, downSquares{};

  // Bound the influence of a single observation in each direction without
  // requiring many expected *unbiased* swaps across a steep free energy step.
  // Missing individual weights fall back to the unit upper bound.
  static double effective(double sum, double maximum, double squares)
  {
    // Kish effective sample size, with a second guard against any single
    // observation exceeding one quarter of a direction's total at mass 16.
    const double conservative = maximum > 0.0 ? sum / maximum : sum;
    if (!(squares > 0.0)) return conservative;
    const double normalized = sum / std::sqrt(squares);
    return std::min(normalized * normalized, 4.0 * conservative);
  }

  double forwardSupport() const { return effective(up, maxUp, upSquares); }
  double reverseSupport() const { return effective(down, maxDown, downSquares); }
  double support() const { return std::min(forwardSupport(), reverseSupport()); }

  bool supported() const
  {
    return std::min(forwardTotal, reverseTotal) >= 64.0 && up > 0.0 && down > 0.0;
  }

  double increment() const
  {
    const double measured = std::log(up) - std::log(forwardTotal) - std::log(down) + std::log(reverseTotal);
    return fugacityRatio > 0.0 ? measured - std::log(fugacityRatio) : measured;
  }

  bool operator==(const PooledLink&) const = default;
};

/// Counts of a link from a window that failed its test without a crossing, or whose bounds have moved. Every link keeps
/// its own totals, at the reference of its measurement: there are no rows shared with other links.
export struct RetainedLink
{
  PooledLink counts{};
  double supportPerTrial{};  ///< Effective support per swap trial of the window that measured them.

  bool operator==(const RetainedLink&) const = default;
};

/**
 * \brief The test of one window in an automatic equilibration: does its walker travel from end to end while the
 *        bias is held fixed, as in production?
 *
 * Reaching the Wang-Landau target does not show that. The histogram is flat because the changing bias pushes the
 * walker out of the states it occupies, and once the bias is fixed the walker can stay in one part of the window.
 * Test a window with its bias held once it meets the target or qualifies from pooled estimates.
 * A failed test reopens adaptation. HybridTM requires fresh pooled refinement before retrying.
 */
export struct WindowTravelTest
{
  enum class End : std::uint8_t
  {
    None = 0,
    Lower = 1,
    Upper = 2
  };

  bool biasHeld{false};       ///< The window is being tested, or has passed: Wang-Landau leaves its bias alone.
  bool passed{false};         ///< The bias that is held now took the walker across often enough.
  End lastEnd{End::None};     ///< The end of the window visited last in this test.
  std::size_t crossings{0};   ///< Crossings in the current (or last) test.
  std::size_t cycles{0};      ///< Cycles since the test, or the Wang-Landau iteration after a failed one, started.
  std::size_t testCycles{0};  ///< Cycles the current test may take; zero before the first test.
  std::size_t failedTests{0};
  bool refining{false};
  bool localReferencesAdjusted{false};
  std::vector<std::uint8_t> recenteredWeakLinks{};  ///< At most one provisional correction per link per refinement.
  std::size_t lastCoverageCorrection{0};
  std::size_t bestCoverage{0}, lastCoverageProgress{0};
  std::size_t explorationAttempts{0};
  std::size_t heldSamples{0};
  // Totals of the failed tests on these bounds. The last test alone can be a short retry.
  std::size_t failedSamples{0}, failedCrossings{0};
  // First barrier at which the pooled bias was ready but the walker had not shown that it can use it (zero if none).
  std::size_t travelWait{0};
  // The share of helpers in the current (or last) test: how many took part, their crossings (included in the total) and
  // how many of them crossed. Their counts are added at the barriers.
  std::size_t testHelpers{0}, helperCrossings{0}, helperWalkers{0};
  // Largest individual directional contributions since the last matrix reset.
  std::vector<double> maxUp{}, maxDown{};
  std::vector<double> localMaxUp{}, localMaxDown{};
  // Directional second moments of the same probabilities as the collection rows.
  std::vector<double3> squares{}, localSquares{};
  std::vector<double> savedBias{}, stabilityTotals{};
  /// Last interval denominators while waiting for complete coverage. That wait is over during a test. The field then
  /// holds the steps of the test walkers up and down each link.
  std::vector<double> coverageTrials{};
  std::size_t stabilityCycle{}, stableIntervals{};
  void resetStability()
  {
    savedBias.clear();
    stabilityTotals.clear();
    coverageTrials.clear();
    stabilityCycle = stableIntervals = 0uz;
  }
  // Direction counts at the last local-only recalibration. Global counts keep accumulating.
  std::vector<double3> localAttemptStart{};
  // Cumulative snapshot and the previous disjoint batch, in chain
  // order. Each link has two weights, two source denominators and two second moments.
  std::vector<double> batchTotals{}, batchCounts{};
  std::size_t batchDuration{0};
  bool batchDisagreed{false};
  std::vector<std::size_t> batchMembers{};
  std::size_t refinementStart{0}, batchCycle{0};
  std::optional<std::size_t> recoveryLink{};
  bool pooledBias{false};  ///< The last test used the complete pooled chain to qualify above the WL target.

  bool operator==(const WindowTravelTest&) const = default;

  /// Counts a crossing when the walker arrives at the other end of its window.
  void visit(std::size_t N, std::size_t lowest, std::size_t highest, std::size_t lambdaBin = 0uz);
  /// Start a fixed-bias test once the recovery interval has elapsed.
  void startTest(std::size_t firstTestCycles);
  void endCycle(bool targetReached, std::size_t requiredCrossings, std::size_t firstTestCycles);
  /// Counts a step along the chain during a test, on every link between the two states.
  void step(std::size_t from, std::size_t to, std::size_t links);
  /// Whether the walkers of this test together took every link at least \p minimum times in both directions. A window
  /// without a crossing is slow then, not blocked.
  bool connected(std::size_t links, std::size_t minimum) const;
  /// Whether the crossings of this test suffice: enough in total, by the walker of the window alone or by at least two
  /// walkers. One helper in a favourable packing does not show that the others can travel.
  bool travelled(std::size_t requiredCrossings) const;
};

/**
 * \brief The window partition that is left when the box can be packed no fuller than \p packed
 *        molecules, which is below the top of the macrostate range.
 *
 * The range then ends at \p packed. A window is kept when its own segment of the partition starts
 * below that, and the last one kept is closed there; a window whose segment starts at or above the
 * packing is dropped even where its overlap with the window below reaches under it, since all it
 * could cover is covered by that window already, and at the packing itself it would be a window of
 * a single macrostate in which no move can be accepted. \p boundaries is the partition of the full
 * range, in increasing order, and \p packed lies above its first entry.
 */
export std::vector<std::size_t> tmmcWindowBoundariesWithinPacking(const std::vector<std::size_t>& boundaries,
                                                                  std::size_t packed);

/**
 * \brief ln Pi over a macrostate grid from a pooled collection matrix.
 *
 * \p collectionMatrix is the chain of (down, stay, up) acceptance-probability sums, one row per state
 * of the 1D chain: the macrostates themselves for 1D TMMC, the flattened (N, λ) walk of \p nLambda
 * bins per macrostate otherwise (the λ = 0 slice is the macrostate distribution). Every link gives
 * the detailed-balance increment ln Pi(i+1) - ln Pi(i) = ln P(i -> i+1) - ln P(i+1 -> i) when both
 * directions were accepted at least once; the increment out of macrostate N is the walk from (N, 0)
 * to (N+1, 0), and exists when every link on it does. ln Pi is the recursion over the longest run of
 * increments that exist, gauged to zero at its lowest macrostate; all other states carry the finite
 * sentinel \p logZero (tested against \p logZeroThreshold).
 */
export std::vector<double> tmmcReconstructLogPi(const std::vector<double3>& collectionMatrix,
                                                std::size_t numberOfMacrostates, std::size_t nLambda,
                                                double logZero, double logZeroThreshold);

/// One state of one window of a joint grid: the window, the state in the whole grid, the logarithm of the weight
/// the window sampled that state with (its bias there, and the shift of its reservoir against the parent one), and
/// how often the window visited it.
export struct JointWhamLink
{
  std::size_t window{};
  std::size_t state{};
  double logWeight{};
  std::size_t visits{};
};

/// The distribution of a joint grid on the states that were visited, and the normalizer of every window.
export struct JointWhamSolution
{
  std::vector<double> logProbability{};  ///< per state, normalized over the visited ones; unset where there are no visits
  std::vector<double> logNormalizers{};  ///< per window
  std::vector<std::size_t> counts{};     ///< the visits of every state, over all windows
  std::size_t iterations{};
  double maxLogChange{};
  bool converged{false};
};

/**
 * \brief Discrete WHAM over windows with a fixed bias each, in logarithms.
 *
 * Window i samples p(s) w_i(s) / Z_i on its own states, and the estimate of p is the fixed point of
 * p(s) = c(s) / sum_i n_i w_i(s) / Z_i, Z_i = sum_s p(s) w_i(s), with c the visits of a state over all windows
 * and n_i the visits of a window. The limit on the span of the weights is one per window; over a grid of them
 * ln p spans what the windows span together, which is beyond the range of a double from a few hundred molecules
 * on. Every sum is therefore a sum of exponentials taken off its largest term, and what comes back are the
 * logarithms.
 *
 * The iteration starts from normalizers that are chained through the states two windows share: there
 * ln Z_j - ln Z_i is the difference of ln(c_i(s) / (n_i w_i(s))) between the two, and the windows are reached one
 * from another along the pairs with the most shared visits. From normalizers of one it moves each of them by
 * less than one per step, and needs as many steps as the distribution spans.
 *
 * A state that no window visited is not part of the estimate, and neither are the links to it.
 */
export JointWhamSolution solveJointWham(std::span<const JointWhamLink> links, std::size_t numberOfWindows,
                                        std::size_t numberOfStates, std::size_t maximumIterations = 20000uz,
                                        double tolerance = 1.0e-10);

/// One point of a TMMC-reweighted isotherm, after the analysis has run.
export struct TMMCIsothermPoint
{
  double pressure{0.0};               ///< Pressure [Pa].
  double fugacity{0.0};               ///< Fugacity [Pa].
  double moleculesPerCell{0.0};       ///< Absolute loading [molecules / simulation cell].
  double moleculesPerCellError{0.0};  ///< Block error on the loading.
  bool valid{true};                   ///< False for disconnected estimates or unavailable errors.
  bool bimodal{false};                ///< True when Pi(N) has two basins at this pressure.
};

/// Largest relative loading errors of an isotherm inside, below and above the pressures of a BET window. A precise BET
/// area says nothing about the loadings outside its window.
export struct TMMCLoadingPrecision
{
  struct Part
  {
    double error{0.0};     ///< Largest relative error.
    double pressure{0.0};  ///< Pressure of the largest error [Pa]. Zero without any point.
  };
  Part inside{}, below{}, above{};
  double limit{0.0};
  std::size_t numberAboveLimit{0};                      ///< Points with a relative error above the limit.
  double lowestAboveLimit{0.0}, highestAboveLimit{0.0};  ///< Their lowest and highest pressure [Pa].
};

export TMMCLoadingPrecision tmmcLoadingPrecision(std::span<const TMMCIsothermPoint> isotherm, double windowLow,
                                                 double windowHigh, double limit);

/// A stretch of consecutive pressures of an isotherm, and where it lies to a BET window. The warning about poorly
/// converged increments named the molecule counts only: whether the loadings that depend on them are those of the BET
/// window, or loadings far below or above it, had to be worked out from the isotherm.
export struct TMMCPressureBand
{
  double low{0.0}, high{0.0};  ///< The first and the last pressure of the stretch [Pa].
  enum class Position { Below, Inside, Above };
  /// Below the window, above it, or inside it, which a stretch that only overlaps the window is as well.
  [[nodiscard]] Position position(double windowLow, double windowHigh) const;
};

/// The stretches of consecutive pressures at which 'values' is above 'limit'.
export std::vector<TMMCPressureBand> tmmcPressureBands(std::span<const double> pressures,
                                                       std::span<const double> values, double limit);

/// The three TMMC isotherm branches at one temperature.
export struct TMMCIsotherm
{
  double temperature{0.0};
  std::vector<TMMCIsothermPoint> equilibrium;
  std::vector<TMMCIsothermPoint> adsorption;
  std::vector<TMMCIsothermPoint> desorption;
};

export struct ParallelTMMC
{
  enum class SimulationStage : std::size_t
  {
    Uninitialized = 0,      ///< Simulation not initialized.
    PreInitialization = 1,  ///< Pre-initialization stage (translation/rotation only).
    Initialization = 2,     ///< Initialization stage.
    Equilibration = 3,      ///< Equilibration stage (transition-matrix bias develops).
    Production = 4          ///< Production stage (collection matrices accumulate per block).
  };

  ParallelTMMC() = delete;
  ParallelTMMC(const ParallelTMMC&) = delete;
  ParallelTMMC& operator=(const ParallelTMMC&) = delete;

  /**
   * \brief Constructs the driver and replicates the single declared system into one walker per
   *        (temperature, window) pair, pinning the temperatures and window bounds and recomputing
   *        the per-temperature fugacity coefficients with the Peng-Robinson equation of state.
   */
  ParallelTMMC(InputReader& reader);
  /// Full-grid joint walkers use independent processes so MBX and CUDA state is private.
  static void runJoint(InputReader& reader);

  /**
   * \brief Constructs the driver from a single template system and a temperature ladder, without
   *        an input file. The system is replicated into one walker per (temperature, window) pair
   *        as in the InputReader constructor. The template system's tmmc min/max macrostates must
   *        already be set (minimum < maximum); TMMC flags and the bias-update interval are applied
   *        from \p parameters.
   */
  ParallelTMMC(System templateSystem, std::vector<double> temperatures,
               ParallelTMMCParameters parameters = {});

  /// The version of the binary restart: 1 is RASPA 3.1.0 (fixed windows and run lengths), 2 everything added since.
  /// One number per release: what is added before the next release belongs to 2 as well.
  std::uint64_t versionNumber{2};
  std::vector<std::vector<double>> previousSharedIncrements;
  std::vector<std::vector<double>> previousSharedMass;
  std::size_t stableCeilingSince{0};
  std::size_t stableCeilingChecks{0};
  bool ceilingFinalized{false};
  double lastCeilingProbability{-1.0};
  double lastCeilingMass{0.0};
  std::size_t unsafeCeilingChecks{0};
  bool productionRangeInsufficient{false};
  std::size_t equilibrationExchangeAttempts{0};
  std::size_t equilibrationExchangeAccepted{0};
  bool adaptiveCeiling{false};
  bool denseScoutDone{false};
  std::size_t ceilingFloor{0};
  std::size_t ceilingLimit{0};
  std::size_t previousCeilingProposal{0};

  RandomNumber random;  ///< Random number generator (seeding).

  // (The defaults are those of 'SimulationSchedule'. The members of the schedule had none: a driver made by the
  // default constructor, as one read back from a binary restart is, held indeterminate counts.)
  std::size_t numberOfProductionCycles{0};         ///< Number of production cycles.
  std::size_t numberOfPreInitializationCycles{0};  ///< Number of pre-initialization cycles.
  std::size_t numberOfInitializationCycles{0};     ///< Number of initialization cycles.
  std::size_t numberOfEquilibrationCycles{0};      ///< Number of equilibration cycles.
  /// The equilibration ends when the bias has converged. 'numberOfEquilibrationCycles' is the limit until then,
  /// and becomes the number of cycles that were done.
  bool automaticEquilibration{false};
  /// 'TMMCWangLandauTarget': the Wang-Landau step at or below which the bias of a window counts as converged.
  double wangLandauTarget{1.0e-4};
  /// The Wang-Landau step of every walker at the end of equilibration (empty before production).
  std::vector<double> equilibrationWangLandauSteps;
  /// Per walker the end-to-end test of an automatic equilibration.
  std::vector<WindowTravelTest> windowTravelTests;
  std::size_t requiredWindowCrossings{4};
  std::size_t windowTestCycles{10000};
  bool automaticWindows{false};
  bool automaticProduction{false};
  std::size_t minimumWalkersPerWindow{1};
  std::size_t swapEvery{0};
  std::optional<double> targetRelativeLoadingError;
  std::optional<double> targetRelativeBETAreaError;
  bool optimizeLambda{true};
  bool adaptiveWalkers{true};
  bool sharedBias{false};
  bool hybridTM{false};
  bool vaporRoot{false};
  bool combinePathways{false};
  bool localFugacity{false};
  bool localFugacityRefinement{false};
  bool traceFractionalMolecule{false};
  double fractionalIdentityExchangeFraction{0.0};
  std::size_t numberOfThreads{0};  ///< Zero selects one worker per logical walker.
  TMMCRefinementTolerances refinementTolerances{};

  // Frozen direct CBMC weight per temperature and integer increment.
  std::vector<std::vector<double>> directWeights;
  std::vector<WindowTravelTest> productionTravel;
  /// Per temperature, the loading at which the results end when production found that the loadings above it add
  /// nothing (see 'updateProductionEnd' in the implementation), and the largest number for a temperature without one.
  /// It is not saved: its record in the output, which a restart reads back, restores it.
  std::vector<std::size_t> productionEnds;
  /// The last loading of the results of a temperature: the end of the range, or the lower one that production found.
  [[nodiscard]] std::size_t productionTop(std::size_t temperature) const;
  void restoreProductionEnds();
  /// Per walker in an automatic production: 0 for one that is paused, 1 for one that the run waits for, and 2 for
  /// one that goes on for the BET area without being waited for.
  std::vector<std::size_t> activeWalkers;
  // A paused slot can run an extra trajectory. The original walker and its
  // production history stay intact, ready to resume in their own window.
  struct ProductionHelper
  {
    std::size_t slot{}, target{};
    WindowTravelTest travel{};
    RandomNumber rng;
    System system;
    std::size_t series{};  ///< One-based index, zero until the first retained snapshot.
    bool tested{false};    ///< Equilibration: takes part in the current crossing test of its target.
    bool crossed{false};   ///< Equilibration: has crossed the window in that test.
  };
  std::vector<ProductionHelper> helpers;
  // Separate trajectories. They refine the bias of their target and then take its crossing test with it.
  std::vector<ProductionHelper> equilibrationHelpers;
  // The last state in which the lower and the upper neighbour of an unqualified window were inside it, per window.
  // Helpers start together at one barrier, at which a neighbour is often elsewhere in its own window.
  std::vector<std::array<std::optional<System>, 2>> overlapStates;
  /// Down-weighted refinement counts per temperature and link (from the lowest macrostate), see retainCounts.
  std::vector<std::vector<RetainedLink>> retainedLinks;
  /// The windows whose local counts since the last barrier are those of an exploration. No part of a restart file:
  /// every barrier has added these counts to the retained ones.
  std::vector<std::uint8_t> exploringLocally;
  void recordOverlapStates(std::size_t cycle);
  std::vector<SimulatedIsothermPoint> seedProbes;
  void scheduleEquilibrationHelpers(std::size_t cycle);
  void collectEquilibrationHelpers();
  /// Raises the limit of an automatic equilibration that was restored from a restart file and has not finished.
  void extendEquilibration(std::size_t limit);
  /// The same with the limits of the input for both stages. Those of a production serve a return to equilibration.
  void raiseLimits(std::size_t equilibration, std::size_t production);
  /// Extends a range that production has found too low, and sets the run back to the equilibration of the longer one.
  /// Returns false, and changes nothing that the results depend on, when that is not possible.
  bool returnToEquilibration();
  bool returnedToEquilibration{false};  ///< The next stage is such an equilibration. No part of a restart file.
  void performEquilibrationHelperCycle(ProductionHelper& helper);
  bool sampleEquilibration(System& system, RandomNumber& rng, std::size_t selected, std::size_t& fractional,
                           std::size_t block, std::optional<std::size_t> primary, WindowTravelTest* test);
  // Chronological raw counts per helper trajectory. Only full batches
  // following a separate fixed-bias crossing test contribute to the estimator.
  std::vector<std::size_t> helperTargets;
  std::vector<std::vector<std::vector<double3>>> helperBlocks;
  std::vector<std::vector<std::size_t>> helperHistograms;
  std::size_t helperSteps{}, helperWarmupSteps{};
  bool productionConverged{false};
  std::size_t exchangeAttempts{0};
  std::size_t exchangeAccepted{0};

  std::size_t printEvery{5000};               ///< Frequency of printing status reports.
  std::size_t optimizeMCMovesEvery{5000};     ///< Frequency of optimizing MC moves.
  std::size_t rescaleWangLandauEvery{5000};   ///< Frequency of adjusting the Wang-Landau biasing factors.
  std::size_t writeBinaryRestartEvery{5000};  ///< Frequency of writing the binary restart file (0 disables).

  std::size_t numberOfBlocks;  ///< Number of blocks for the block-error estimation.
  /// Cap on unbiased GCMC occupancy scouts (BET auto N_max).
  std::size_t betScoutMaximumCycles{15000};

  std::pair<double, double> reweightingPressureRange;  ///< Pressure range of the reweighted isotherms [Pa].
  std::size_t reweightingNumberOfPressures;            ///< Number of log-spaced pressures of the reweighted isotherms.

  /// Extract a nitrogen BET area from each reweighted isotherm (Rouquerol, P0 = 101325 Pa).
  bool computeBET{false};
  /// 'ReweightingPressureRange': 'auto' (or omitted under ComputeBET): Henry-to-P0 isotherm grid.
  bool autoReweightingPressureRange{false};
  /// 'MacroStateMaximumNumberOfMolecules': 'auto' (or omitted under ComputeBET): P0 occupancy scout.
  bool autoMacroStateMaximum{false};
  /// Filled when the pressure span was placed from a Widom Henry coefficient.
  std::optional<NitrogenBETPressurePlan> nitrogenBETPressurePlan;
  /// Filled when N_max was placed from a P0 occupancy scout.
  std::optional<NitrogenBETFillingCeiling> nitrogenBETFillingCeiling;
  /// MC moves per cycle: the global maxMacrostate, not the current occupancy or the window width.
  std::size_t numberOfStepsPerCycle{20};

  SimulationStage simulationStage{SimulationStage::Uninitialized};  ///< Current simulation stage.

  /// Completed cycles of the stage the binary restart file was written in; a restarted run
  /// continues that stage from this cycle.
  std::size_t cyclesCompletedThisStage{0};

  std::vector<double> temperatures;  ///< The temperature ladder [K].
  double referencePressure;          ///< The reference pressure ('ExternalPressure') [Pa].
  std::size_t numberOfTemperatures;  ///< Number of temperatures in the ladder.
  std::size_t numberOfWindows;       ///< Number of macrostate windows per temperature.
  std::size_t numberOfWalkers;       ///< Total logical walkers over temperatures, windows and replicas.

  std::size_t minMacrostate;  ///< Global minimum macrostate (molecule count).
  std::size_t maxMacrostate;  ///< Global maximum macrostate (molecule count).
  /// Partition boundaries before expanding each window to overlap its neighbors.
  std::vector<std::size_t> windowBoundaries;

  std::vector<System> systems;        ///< One system per (temperature, window, replica).
  std::vector<RandomNumber> randoms;  ///< Independent random-number stream per walker.

  /// Cumulative production-only collection-matrix snapshots per walker at the production block
  /// boundaries (the per-block increments give the block errors); each worker thread appends
  /// exclusively to its own vector. Each snapshot holds the chain rows, optional
  /// direct CBMC rows and optional directional trial counts, in that order.
  std::vector<std::vector<std::vector<double3>>> blockCollectionMatrices;

  /// Production baselines for the collection matrix and visit histogram of every walker.
  /// New runs start from zero. Older checkpoints can have nonzero baselines.
  std::vector<std::vector<double3>> productionStartCollectionMatrices;
  std::vector<std::vector<std::size_t>> productionStartHistograms;

  std::vector<std::size_t> stepsPerWalker;  ///< Production MC steps performed per walker.

  /// Reweighted isotherms (equilibrium, adsorption and desorption branches), one per temperature,
  /// filled by performTransitionMatrixAnalysis.
  std::vector<TMMCIsotherm> reweightedIsotherms;

  /// Cycles completed in the previous stages; the time-evolution properties (number of molecules,
  /// volume) are indexed by the absolute cycle number counted over all stages.
  std::size_t absoluteCycleOffset{0};

  std::ofstream stream;            ///< The combined output stream (analysis, timings).
  std::string outputJsonFileName;  ///< Filename for the combined output JSON file.
  nlohmann::json outputJson;       ///< Combined output data in JSON format.

  std::mutex outputMutex;  ///< Guards the combined output stream for in-run progress lines.

  // Per-walker output: each worker thread writes exclusively to its own stream, so no locking is
  // needed for the periodic status reports.
  std::vector<std::ofstream> fractionalTraces;
  void validateFractionalOptions() const;
  void startFractionalTraces();
  void recordFractionalState(std::size_t walkerId, std::uint32_t event);
  /// For tests: replaces every Monte Carlo move by one swap attempt of a model with known transition probabilities. It
  /// records the attempt in the transition matrix as a move does, and returns true. Not part of a restart file.
  std::function<bool(System&, RandomNumber&)> swapModel;
  /// Returns true for a tracked swap attempt during HybridTM exploration.
  bool performSamplingMove(System& system, RandomNumber& rng, std::size_t selectedComponent,
                           std::size_t& fractionalSystem, std::size_t block, bool production,
                           std::optional<std::size_t> primary);
  std::vector<std::ofstream> walkerStreams;      ///< One output stream per walker.
  std::vector<std::string> walkerJsonFileNames;  ///< Filename of the JSON output file per walker.
  std::vector<nlohmann::json> walkerJsons;       ///< JSON output data per walker.

  std::chrono::duration<double> totalPreInitializationSimulationTime{0};  ///< Total time for pre-initialization.
  std::chrono::duration<double> totalInitializationSimulationTime{0};     ///< Total time for initialization stage.
  std::chrono::duration<double> totalEquilibrationSimulationTime{0};      ///< Total time for equilibration stage.
  std::chrono::duration<double> totalProductionSimulationTime{0};         ///< Total time for production stage.
  std::chrono::duration<double> totalAnalysisTime{0};                     ///< Total time for the TMMC analysis.
  std::chrono::duration<double> totalSimulationTime{0};                   ///< Total simulation time.

  /**
   * \brief The walker at grid point (temperature index, window index).
   */
  std::size_t walkersPerTemperature() const { return numberOfWindows * minimumWalkersPerWindow; }
  std::size_t walkerIndex(std::size_t temperatureIndex, std::size_t slot) const
  {
    return temperatureIndex * walkersPerTemperature() + slot;
  }

  std::size_t workerCount() const { return numberOfThreads ? std::min(numberOfThreads, numberOfWalkers) : numberOfWalkers; }
  void scheduleHelpers(std::size_t completedCycles, bool canStart, std::span<const double> priority);
  /// Lets paused walkers go on with the threads that the walkers in need of sampling leave, by their claims and
  /// against the helpers that 'priority' asks for. Returns them, and marks them in 'activeWalkers'.
  std::vector<std::size_t> continueWalkers(std::span<const double> claims, std::span<const double> priority);
  void collectHelpers(std::size_t block);
  void performHelperCycle(ProductionHelper& helper, std::size_t block);
  /// The crossings of a window in production by its own walker and its helpers, which may have stopped.
  WindowTravelTest windowTravelInProduction(std::size_t walkerId) const;
  /// Split failing windows using the configurations already in their parent.
  void refineWindows(std::size_t completedCycles);
  void scaleWalkerCount();
  bool rebalanceWindows(std::size_t slow, std::size_t completedCycles);
  void updateSharedBias(std::size_t completedCycles);
  void setInitialWindowBoundaries();
  void prepareCeiling(const System& system);
  void applyCeilingScouts(const NitrogenBETScoutPoint& middle, const NitrogenBETScoutPoint& high);
  void refineCeiling(std::size_t completedCycles);
  void applyDenseCeilingScout(const NitrogenBETScoutPoint& probe, std::size_t start, std::size_t completedCycles);
  void confirmCeilingProposal(std::size_t proposed, std::size_t completedCycles);
  void resizeCeiling(std::size_t upper, std::size_t completedCycles);
  void refineLambdaGrid(std::size_t completedCycles);
  [[nodiscard]] std::size_t windowExchangeInterval(SimulationStage stage) const;
  void exchangeWindows(std::size_t completedCycles);
  bool checkProduction(std::size_t completedCycles, std::span<double> priority = {});
  std::vector<double3> productionBlock(std::size_t walker, std::size_t block) const;
  std::vector<double> pooledLogPi(std::size_t temperature, std::optional<std::size_t> block, bool leaveOut,
                                  bool report = false, std::vector<std::size_t>* disagreements = nullptr,
                                  std::span<const double> localLogRatios = {},
                                  std::vector<double>* chainIncrements = nullptr,
                                  std::span<const double> directLogRatios = {},
                                  std::vector<double>* fullDirectWeights = nullptr,
                                  std::vector<std::size_t>* unsupportedIncrements = nullptr,
                                  std::vector<double>* macrostateIncrements = nullptr);

  /**
   * \brief Runs the simulation and the transition-matrix analysis.
   */
  void run();

  /// Whether the bias has converged in every window, and in an automatic equilibration has taken every walker from
  /// end to end while it was held fixed: the end of an automatic equilibration.
  bool equilibrationHasConverged() const;
  /// Reports how an automatic equilibration ended.
  void writeAutomaticEquilibration();

  /**
   * \brief Sets up the walkers (grows the initial configurations into their windows in parallel),
   *        the output files and the interpolation grids.
   */
  void setup();

  /// Whether this walker passed with a bias qualified by pooled transition estimates.
  bool passedWithPooledBias(std::size_t walkerId) const;
  /// Walkers above the Wang-Landau target without a successful pooled qualification.
  std::vector<std::size_t> unconvergedWalkers() const;
  /// The walkers that did not pass the end-to-end test of an automatic equilibration.
  std::vector<std::size_t> untravelledWalkers() const;

  /**
   * \brief Runs one stage with a bounded worker pool and deterministic synchronization points.
   */
  void runStage(SimulationStage stage, std::size_t numberOfCycles);

  /**
   * \brief One Monte Carlo cycle of a single walker: random moves plus the TMMC state sampling
   *        (histogram update and periodic bias adjustment).
   */
  void performWalkerCycle(std::size_t walkerId, SimulationStage stage, std::size_t currentBlock,
                          std::size_t completedCycles = 0uz);

  /**
   * \brief The cumulative collection matrix of a walker with the production-start snapshot
   *        subtracted: the statistics collected during the production stage only.
   */
  std::vector<double3> productionCollectionMatrix(std::size_t walkerId) const;

  /**
   * \brief Generates the final combined output: coverage statistics, the transition-matrix
   *        analysis and the timings.
   */
  void output();

  /**
   * \brief Combines the windows per temperature into the macrostate probability distribution
   *        ln Pi(N) over the full range by pooling the collection matrices after checking
   *        the increments in overlapping windows. Writes it together with the reweighted isotherms
   *        (exact in the fugacity): the equilibrium isotherm plus the
   *        adsorption and desorption branches (conditional averages over the low-/high-density
   *        basin of Pi(N) where it is bimodal - the hysteresis loop). For bulk boxes the
   *        vapor-liquid coexistence is additionally located with the equal-weight criterion.
   *        The error bars come from re-deriving ln Pi(N) from the per-block collection-matrix
   *        increments.
   */
  void performTransitionMatrixAnalysis();

  /**
   * \brief Replicates \p templateSystem into one walker per (temperature, window) pair and pins
   *        each walker's temperature, Peng-Robinson fugacity and macrostate window.
   */
  void initializeWalkers(System templateSystem);

  /**
   * \brief Writes the final per-walker reports (energy drift, move statistics and averages) to
   *        the per-walker output files.
   */
  void writeWalkerFinalReports(std::vector<RunningEnergy>& recomputed);

  /**
   * \brief Writes the binary restart file. Called from the barrier completion, where all worker
   *        threads are parked, so the full driver state is consistent.
   */
  void writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ParallelTMMC& ptmmc);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ParallelTMMC& ptmmc);
};
