module;

export module reweighted_histogram;

import std;

import randomnumbers;
import averages;
import system;
import input_reader;
import running_energy;
import archive;
import json;
import isotherm_bet;
import mc_moves_acceptance;

/// One per thermodynamic state. Link k goes from bin k to (k+1) mod M.
/// The final link includes the change in integer loading.
export struct WHAMLambdaMatrix
{
  struct Direction
  {
    std::size_t trials{};
    double sum{}, maximum{};
    double support() const { return maximum > 0.0 ? sum / maximum : 0.0; }
  };
  struct Link
  {
    Direction forward, reverse;
    double support() const { return std::min(forward.support(), reverse.support()); }
  };
  std::vector<Link> links;
  std::size_t attempts{}, stableChecks{};
  std::vector<double> previousBias;
  std::vector<std::size_t> previousVisits;
  double drift{};

  explicit WHAMLambdaMatrix(std::size_t bins) : links(bins) {}
  void record(const MC_Moves::LambdaTrial& trial, std::vector<double>& bias);
  void update(std::vector<double>& bias) const;
  void check(const std::vector<double>& bias);
  /// Whether the link has this support and its two ends were visited about equally often.
  bool measured(std::size_t link, double support) const;
  bool ready() const { return stableChecks >= 2uz; }
};

/**
 * \brief Multithreaded replica-grid driver with multiple-histogram reweighting.
 *
 * Refs: A.M. Ferrenberg and R.H. Swendsen, "Optimized Monte Carlo data analysis",
 * PRL 63(12), 1195-1198, 1989; S. Kumar et al., "The weighted histogram analysis method
 * for free-energy calculations on biomolecules", J. Comput. Chem. 13(8), 1011-1021, 1992.
 *
 * The simulation part is a hyper-parallel-tempering run: the single declared system is
 * replicated into one replica per point of the (temperature, pressure) grid spanned by the
 * ladders 'ExternalTemperatures' x 'ExternalPressures'. Workers share the replicas in strides
 * and configuration swaps between neighboring grid points are attempted with the Yan & de Pablo
 * acceptance rule every 'ParallelTemperingSwapEvery' cycles.
 *
 * On top of that, every 'SampleReweightingEvery' production cycles each replica records a raw
 * (N, U) sample: the molecule count of the single adsorbate component and the potential energy.
 * At the end of the run the samples of all replicas are combined by solving the WHAM
 * self-consistent equations in log space for the grand-canonical density of states Omega(N, U),
 *
 *     ln Omega(N,U) = ln M(N,U) - ln sum_i n_i exp(g_i - beta_i U + N ln(beta_i f_i))
 *     g_i           = -ln sum_{N,U} Omega(N,U) exp(-beta_i U + N ln(beta_i f_i))
 *
 * (M is the total count in a bin, n_i the number of samples of state i, f_i the fugacity).
 * The density of states is then reweighted to arbitrary (temperature, fugacity) points, giving
 * continuous adsorption isotherms in between and beyond the simulated grid points. The error
 * bars are estimated by re-solving the WHAM equations per block. The single-simulation grid
 * points must overlap in (N, U) space for the reweighting to be reliable; the effective sample
 * size written with every reweighted point diagnoses the overlap.
 *
 * For bulk boxes (no framework) the analysis additionally locates the vapor-liquid coexistence
 * at every requested subcritical temperature with the equal-weight criterion (Wilding): the
 * fugacity is bisected until the two peaks of the bimodal reweighted P(N) carry equal
 * probability weight, yielding the coexistence fugacity, the saturated vapor and liquid
 * densities, and the saturation pressure (from beta p V = ln Xi, normalized by the empty-box
 * state).
 *
 * Because a single sampled U(x) is reused at all temperatures, the force field must not depend
 * on the temperature (temperature-dependent potentials such as Feynman-Hibbs are rejected), and
 * a single adsorbate component is required (the histograms are collected over its molecule count).
 */
/// Cycle counts and WHAM analysis controls for a programmatic (no input-file) construction.
export struct ReweightedHistogramParameters
{
  std::size_t numberOfProductionCycles{10000};
  std::size_t numberOfPreInitializationCycles{0};
  std::size_t numberOfInitializationCycles{5000};
  std::size_t numberOfEquilibrationCycles{0};
  std::size_t printEvery{5000};
  std::size_t optimizeMCMovesEvery{5000};
  std::size_t rescaleWangLandauEvery{5000};
  std::size_t writeBinaryRestartEvery{0};
  std::size_t numberOfBlocks{5};
  std::size_t parallelTemperingSwapEvery{10};
  std::size_t sampleReweightingEvery{5};
  std::vector<double> reweightingTemperatures{};
  std::optional<std::pair<double, double>> reweightingPressureRange{};
  std::size_t reweightingNumberOfPressures{100};
  /// Max |Δg_i| for WHAM free-energy self-consistency (default matches common practice).
  double whamTolerance{1.0e-6};
  /// Maximum WHAM free-energy iterations for the pooled and leave-one-block-out solves.
  std::size_t whamMaximumIterations{1000000};
  /// Cap on unbiased GCMC occupancy scouts (BET auto N_max and WHAM ladder probes).
  std::size_t betScoutMaximumCycles{15000};
  bool computeBET{false};
  std::optional<std::size_t> randomSeed{};
  /// End the equilibration when the bias has converged; 'numberOfEquilibrationCycles' is then the limit.
  bool automaticEquilibration{false};
  WHAMSettings wham{};
};

/// One point of a WHAM-reweighted isotherm, after the analysis has run.
export struct ReweightedIsothermPoint
{
  double pressure{0.0};               ///< Pressure [Pa].
  double fugacity{0.0};               ///< Fugacity [Pa].
  double moleculesPerCell{0.0};       ///< Loading [molecules / crystallographic unit cell].
  double moleculesPerCellError{0.0};  ///< Block error on the per-unit-cell loading.
  double effectiveSamples{0.0};       ///< Effective sample size (overlap diagnostic).
  /// Isosteric heat at this point [internal energy units], from the (N, U) fluctuations of the
  /// reweighted distribution. Empty where the loading is pinned and the fluctuations vanish (a NaN
  /// sentinel can not be tested for: the library is compiled with -ffast-math).
  std::optional<double> isostericHeat{};
};

export struct ReweightedIsotherm
{
  double temperature{0.0};  ///< Temperature the isotherm was reweighted to [K].
  std::vector<ReweightedIsothermPoint> points;
};

export struct ReweightedHistogram
{
  enum class SimulationStage : std::size_t
  {
    Uninitialized = 0,      ///< Simulation not initialized.
    PreInitialization = 1,  ///< Pre-initialization stage (translation/rotation only).
    Initialization = 2,     ///< Initialization stage.
    Equilibration = 3,      ///< Equilibration stage (Wang-Landau biasing for CFCMC moves).
    Production = 4          ///< Production stage.
  };

  /// One raw reweighting sample of a replica: the potential energy (internal units) and the
  /// molecule count of the adsorbate component, tagged with the block it was collected in.
  struct Sample
  {
    double energy;                    ///< Potential energy U [internal energy units].
    std::uint32_t numberOfMolecules;  ///< Molecule count N of the single adsorbate component.
    std::uint32_t block;              ///< Block index (for the per-block error estimation).
    double weight{1.0};               ///< Number of production cycles the sample counts for.

    friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const Sample& s);
    friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, Sample& s);
  };

  /**
   * \brief Merges the samples of the last block that have the same molecule count and lie in one energy cell.
   *
   * The merged sample has the summed weight and the mean energy. With a fractional molecule every inner step at
   * lambda = 0 is a sample; the merging bounds the memory, and the size of the restart file, by the number of
   * cells that were visited.
   */
  static void mergeSamplesOfLastBlock(std::vector<Sample>& samples, double energyCellWidth);

  ReweightedHistogram() = delete;
  ReweightedHistogram(const ReweightedHistogram&) = delete;
  ReweightedHistogram& operator=(const ReweightedHistogram&) = delete;

  /**
   * \brief Constructs the driver and replicates the single declared system into one replica per
   *        (temperature, pressure) grid point, recomputing the per-replica fugacity coefficients
   *        with the Peng-Robinson equation of state. Throws when the force field is
   *        temperature-dependent (the reweighting reuses one U(x) at all temperatures).
   */
  ReweightedHistogram(InputReader& reader);

  /**
   * \brief Constructs the driver from a single template system and a (temperature, pressure) grid,
   *        without an input file. The system is replicated into one replica per grid point as in
   *        the InputReader constructor.
   */
  ReweightedHistogram(System templateSystem, std::vector<double> temperatures, std::vector<double> pressures,
                      ReweightedHistogramParameters parameters = {});

  std::uint64_t versionNumber{2};  ///< Version 2 adds stopping criteria, ladder statistics and lambda matrices.

  RandomNumber random;  ///< Random number generator (seeding + swap acceptance).

  // (The defaults are those of 'SimulationSchedule'. The members of the schedule had none: a driver made by the
  // default constructor, as one read back from a binary restart is, held indeterminate counts.)
  std::size_t numberOfProductionCycles{0};         ///< Number of production cycles.
  std::size_t numberOfPreInitializationCycles{0};  ///< Number of pre-initialization cycles.
  std::size_t numberOfInitializationCycles{0};     ///< Number of initialization cycles.
  std::size_t numberOfEquilibrationCycles{0};      ///< Number of equilibration cycles.
  /// Automatic equilibration checks loading stationarity and any lambda bias. 'numberOfEquilibrationCycles' is the
  /// limit until then, and becomes the number of cycles that were done.
  bool automaticEquilibration{false};
  WHAMSettings wham{};
  std::size_t workerCount() const { return wham.threads ? std::min(wham.threads, numberOfReplicas) : numberOfReplicas; }
  // Equilibration statistics at the current, fixed ladder.
  std::vector<std::vector<double>> loadingBatchSums{};
  std::vector<double> previousLoadingMeans{}, previousLoadingVariances{};
  std::size_t stationaryChecks{0};
  std::size_t productionEpochs{0}, successfulChecks{0};
  std::vector<std::vector<std::size_t>> ladderHistograms{};
  std::vector<std::size_t> lastPairAttempts{}, lastPairAccepted{};
  std::vector<WHAMLambdaMatrix> lambdaMatrices{};
  void refinePressureLadder(std::size_t cycle = 0uz);
  /// Gives the interior replicas new pressures, and discards the statistics that belong to the old ones.
  void movePressureLadder(std::vector<double> next, nlohmann::json report, std::size_t cycle);
  /// As soon as the biases are ready: moves the rungs that the overlap does not need to where they lower the error of
  /// the BET area. Once more when the equilibration has converged, if the ladder turns out to be in the wrong place.
  /// True when the ladder moved, and the equilibration has to go on.
  bool placeLadderForBETArea(std::size_t cycle);
  /// Moves a rung from where the ladder placed for the BET area is densest to each gap ('weak' pair) in it.
  bool repairBETPlacement(const nlohmann::json& overlaps, std::size_t cycle);
  void checkLoadingStationarity();
  bool checkProductionPrecision(std::size_t cycles);
  /// For tests: replaces every Monte Carlo move by one swap attempt of a model with a known isotherm. Not part of a
  /// restart file.
  std::function<void(System&, RandomNumber&)> swapModel;

  std::size_t printEvery{5000};               ///< Frequency of printing status reports.
  std::size_t optimizeMCMovesEvery{5000};     ///< Frequency of optimizing MC moves.
  std::size_t rescaleWangLandauEvery{5000};   ///< Frequency of adjusting the Wang-Landau biasing factors.
  std::size_t writeBinaryRestartEvery{5000};  ///< Frequency of writing the binary restart file (0 disables).

  std::size_t numberOfBlocks;              ///< Number of blocks for the block-error estimation.
  std::size_t parallelTemperingSwapEvery;  ///< Attempt a swap sweep every this many cycles (0 disables).

  std::size_t sampleReweightingEvery;  ///< Record an (N, U) sample every this many production cycles.
  std::vector<double> reweightingTemperatures;  ///< Temperatures the reweighted isotherms are written at [K].
  /// ln of the intramolecular configuration integral of a flexible adsorbate at each reweighting temperature, on the
  /// scale of 'Component::logInsertionNormalization' of the replicas (zeros when no such reference is needed).
  std::vector<double> reweightingLogNormalization;
  std::pair<double, double> reweightingPressureRange;  ///< Pressure range of the reweighted isotherms [Pa].
  std::size_t reweightingNumberOfPressures;  ///< Number of log-spaced pressures of the reweighted isotherms.
  /// Max |Δg_i| between successive WHAM free-energy iterates for convergence.
  double whamTolerance{1.0e-6};
  /// Maximum WHAM free-energy iterations for the pooled and leave-one-block-out solves.
  std::size_t whamMaximumIterations{1000000};
  /// Cap on unbiased GCMC occupancy scouts (BET auto N_max and WHAM ladder probes).
  std::size_t betScoutMaximumCycles{15000};

  /// Extract a nitrogen BET area from each reweighted isotherm (Rouquerol, P0 = 101325 Pa).
  bool computeBET{false};
  /// 'ExternalPressures': 'auto' (or omitted under ComputeBET): Henry-to-P0 WHAM ladder.
  bool autoExternalPressures{false};
  /// 'ReweightingPressureRange': 'auto' (or omitted under ComputeBET): Henry-to-P0 isotherm grid.
  bool autoReweightingPressureRange{false};
  /// 'MacroStateMaximumNumberOfMolecules': 'auto' (or omitted under ComputeBET): P0 occupancy scout.
  bool autoMacroStateMaximum{false};
  /// Filled when the pressure span was placed from a Widom Henry coefficient.
  std::optional<NitrogenBETPressurePlan> nitrogenBETPressurePlan;
  /// Filled when N_max was placed from a P0 occupancy scout.
  std::optional<NitrogenBETFillingCeiling> nitrogenBETFillingCeiling;
  /// MC moves per cycle: MacroStateMaximumNumberOfMolecules (the TMMC filling ceiling), not Gurvich of the cell.
  std::size_t numberOfStepsPerCycle{20};

  SimulationStage simulationStage{SimulationStage::Uninitialized};  ///< Current simulation stage.

  /// Completed cycles of the stage the binary restart file was written in; a restarted run
  /// continues that stage from this cycle.
  std::size_t cyclesCompletedThisStage{0};

  /// The end-of-cycle count communicated by the worker threads to the barrier completion
  /// (written by replica 0 before arriving; read while all threads are parked). Not serialized.
  std::atomic<std::size_t> checkpointCycle{0};

  std::vector<double> temperatures;  ///< The temperature ladder [K].
  std::vector<double> pressures;     ///< The pressure ladder [Pa].
  std::size_t numberOfTemperatures;  ///< Number of temperatures in the ladder.
  std::size_t numberOfPressures;     ///< Number of pressures in the ladder.
  std::size_t numberOfReplicas;      ///< numberOfTemperatures x numberOfPressures.
  std::vector<System> systems;       ///< One replica per (temperature, pressure) grid point.
  std::vector<RandomNumber> randoms; ///< Independent random-number stream per replica.

  /// Raw (N, U) samples per replica. Each vector has a single writer.
  std::vector<std::vector<Sample>> reweightingSamples;

  /// WHAM-reweighted isotherms, one per requested temperature, filled by performReweightingAnalysis.
  std::vector<ReweightedIsotherm> reweightedIsotherms;

  /// Full-data WHAM solve status. Non-converged results are still written and marked unreliable.
  bool whamConverged{true};
  double whamResidual{0.0};
  std::size_t whamIterations{0};
  std::size_t whamUnconvergedBlocks{0};   ///< Solves with one block left out that did not converge.
  std::size_t whamDisconnectedBlocks{0};  ///< Blocks whose state points do not overlap within the block.

  /// The WHAM solves with one block left out that failed (the 0-based production block that was left out).
  struct UnconvergedBlock
  {
    std::size_t index{};
    double residual{};
    std::size_t iterations{};
  };
  std::vector<UnconvergedBlock> whamUnconvergedBlockDetails;

  std::vector<std::size_t> stepsPerReplica;  ///< Production MC steps performed per replica.

  /// Per replica: an accepted configuration swap left the replica with the excess-pressure tensor of the

  /// configuration it gave away; the next production cycle recomputes it before it is sampled.

  std::vector<std::uint8_t> excessPressureIsStale;

  /// Cycles completed in the previous stages; the time-evolution properties (number of molecules,
  /// volume) are indexed by the absolute cycle number counted over all stages.
  std::size_t absoluteCycleOffset{0};

  std::ofstream stream;            ///< The combined output stream (swap statistics, WHAM analysis, timings).
  std::string outputJsonFileName;  ///< Filename for the combined output JSON file.
  nlohmann::json outputJson;       ///< Combined output data in JSON format.

  std::mutex outputMutex;  ///< Guards the combined output stream for in-run progress lines.

  // Each replica stream has only one worker writing to it, so no locking is
  // needed for the periodic status reports.
  std::vector<std::ofstream> replicaStreams;      ///< One output stream per replica.
  std::vector<std::string> replicaJsonFileNames;  ///< Filename of the JSON output file per replica.
  std::vector<nlohmann::json> replicaJsons;       ///< JSON output data per replica.

  std::size_t swapSweeps{0};       ///< Number of swap sweeps performed (all stages).
  std::size_t sweepsThisStage{0};  ///< Number of swap sweeps in the current stage.
  std::size_t swapAttempts{0};     ///< Number of pairwise swap attempts (both directions).
  std::size_t swapAccepted{0};     ///< Number of accepted pairwise swaps (both directions).

  /// Attempts/acceptances per neighboring temperature-pair (t, t+1), aggregated over the pressures.
  std::vector<std::size_t> swapAttemptsPerTemperaturePair;
  std::vector<std::size_t> swapAcceptedPerTemperaturePair;
  /// Attempts/acceptances per neighboring pressure-pair (p, p+1), aggregated over the temperatures.
  std::vector<std::size_t> swapAttemptsPerPressurePair;
  std::vector<std::size_t> swapAcceptedPerPressurePair;

  std::chrono::duration<double> totalPreInitializationSimulationTime{0};  ///< Total time for pre-initialization.
  std::chrono::duration<double> totalInitializationSimulationTime{0};    ///< Total time for initialization stage.
  std::chrono::duration<double> totalEquilibrationSimulationTime{0};     ///< Total time for equilibration stage.
  std::chrono::duration<double> totalProductionSimulationTime{0};        ///< Total time for production stage.
  std::chrono::duration<double> totalReweightingAnalysisTime{0};         ///< Total time for the WHAM analysis.
  std::chrono::duration<double> totalSimulationTime{0};                  ///< Total simulation time.

  /**
   * \brief The replica at grid point (temperature index, pressure index).
   */
  std::size_t replicaIndex(std::size_t temperatureIndex, std::size_t pressureIndex) const
  {
    return temperatureIndex * numberOfPressures + pressureIndex;
  }

  /**
   * \brief Runs the simulation and the reweighting analysis.
   */
  void run();

  /// Whether the bias in lambda has converged in every replica.
  bool lambdaBiasesAreReady() const;
  /// Whether the loadings are stationary as well: the end of an automatic equilibration.
  bool equilibrationHasConverged() const;
  /// Reports how an automatic equilibration ended.
  void writeAutomaticEquilibration();

  /**
   * \brief Sets up the replicas, output files and interpolation grids.
   */
  void setup();

  /**
   * \brief Runs one simulation stage: replicas distributed over workers, synchronized on a barrier
   *        every 'parallelTemperingSwapEvery' cycles for the swap sweeps.
   */
  void runStage(SimulationStage stage, std::size_t numberOfCycles);

  /**
   * \brief One Monte Carlo cycle of a single replica.
   */
  void performReplicaCycle(std::size_t replicaId, SimulationStage stage, std::size_t currentBlock,
                           std::optional<std::size_t> sampleBlock = std::nullopt);

  /**
   * \brief Appends the (N, U) pair of the current configuration of a replica, which counts for 'weight' cycles.
   */
  void recordReweightingSample(std::size_t replicaId, std::size_t block, double weight);

  /**
   * \brief One sweep of configuration-swap attempts, alternating between the temperature and the
   *        pressure direction of the grid. Runs single-threaded inside the barrier completion
   *        (all worker threads are blocked).
   */
  void performSwapSweep(SimulationStage stage, std::size_t numberOfCycles) noexcept;

  /**
   * \brief Generates the final combined output: swap statistics, WHAM analysis and timings.
   */
  void output();

  /**
   * \brief Assembles the directly-measured adsorption-isotherm data per temperature and writes
   *        one gnuplot-friendly file per temperature (identical to the hyper-parallel-tempering
   *        isotherm files; the reweighted isotherms are written separately by the analysis).
   */
  void writeIsothermSnapshot() const;

  /**
   * \brief Solves the WHAM self-consistent equations over the pooled (N, U) samples of all
   *        replicas and writes the reweighted isotherms (one file per requested temperature,
   *        evaluated on a fine log-spaced pressure grid), the per-state free energies with a
   *        self-consistency check against the directly-measured loadings, and the convergence
   *        report to the combined output.
   */
  void performReweightingAnalysis(std::size_t checkCycle = 0uz);

  /**
   * \brief Replicates the template system onto the (temperature, pressure) grid and prepares the
   *        per-replica random streams and sample buffers. Called from both constructors.
   */
  void initializeReplicas(System templateSystem);

  /**
   * \brief Writes the final per-replica reports (energy drift, move statistics and averages) to
   *        the per-replica output files.
   */
  void writeReplicaFinalReports(std::vector<RunningEnergy>& recomputed);

  /**
   * \brief Writes the binary restart file. Called from the barrier completion, where all worker
   *        threads are parked, so the full driver state is consistent.
   */
  void writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ReweightedHistogram& rh);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ReweightedHistogram& rh);
};
