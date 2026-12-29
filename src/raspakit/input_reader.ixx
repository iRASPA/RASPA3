module;

#include <string.h>

export module input_reader;

import std;

import stringutils;

import int3;
import uint3;
import double3;
import threadpool;
import json;

import system;
import atom;
import framework;
import component;
import simulationbox;
import forcefield;
import property_loading;
import property_enthalpy;
import energy_status;
import averages;
import minimization_options;
import spatial_decomposition_settings;
import dctst_settings;
import dctst_free_energy_settings;
import polymerization_settings;

/**
 * \struct InputDataSystem
 * \brief Structure to hold system-specific input data for simulations.
 *
 * This structure contains configuration parameters for sampling various statistical
 * properties such as radial distribution functions (RDF) and density grids within
 * a simulation system.
 */
struct InputDataSystem
{
  // Sampling the conventional radial distribution function (RDF)

  bool computeConventionalRadialDistributionFunction{false};  ///< Flag to enable computation of conventional RDF.
  std::size_t sampleConventionalRadialDistributionFunctionEvery{10};   ///< Interval for sampling conventional RDF.
  std::size_t writeConventionalRadialDistributionFunctionEvery{5000};  ///< Interval for writing conventional RDF data.
  std::size_t conventionalRadialDistributionFunctionHistogramSize{
      128};                                                ///< Number of bins in the conventional RDF histogram.
  double conventionalRadialDistributionFunctionRange{12};  ///< Range (in appropriate units) for the conventional RDF.

  // Sampling the radial distribution function (RDF)

  bool computeRadialDistributionFunction{false};             ///< Flag to enable computation of RDF.
  std::size_t sampleRadialDistributionFunctionEvery{10};     ///< Interval for sampling RDF.
  std::size_t writeRadialDistributionFunctionEvery{5000};    ///< Interval for writing RDF data.
  std::size_t radialDistributionFunctionHistogramSize{128};  ///< Number of bins in the RDF histogram.
  double radialDistributionFunctionRange{15.0};              ///< Range (in appropriate units) for the RDF.

  // Sampling the 3D density grid

  bool computeDensityGrid{false};           ///< Flag to enable computation of the density grid.
  std::size_t sampleDensityGridEvery{1};    ///< Interval for sampling the density grid.
  std::size_t writeDensityGridEvery{5000};  ///< Interval for writing density grid data.
  int3 densityGridSize{128, 128, 128};      ///< Dimensions of the density grid (x, y, z).
};

/// WHAM controls shared by file and programmatic construction.
export struct WHAMSettings
{
  std::size_t threads{0};  ///< Zero keeps one worker per replica.
  bool adaptiveLadder{true};
  bool optimizeLambda{true};
  bool transitionMatrixLambda{true};
  bool vaporRoot{false};
  bool automaticProduction{false};
  std::optional<double> targetRelativeLoadingError;
  std::optional<double> targetRelativeBETAreaError;

  void validateTargets(bool computeBET, bool hasFramework, std::span<const double> temperatures,
                       std::span<const double> reweightingTemperatures);
};

/// Resolve an omitted method identically for JSON and programmatic ParallelTMMC runs.
export bool resolveHybridTM(bool automaticWindows, bool automaticEquilibration,
                            std::optional<bool> sharedBias, std::optional<bool> hybridTM);

/// HybridTM qualification limits in natural log units, independent of production errors.
export struct TMMCRefinementTolerances
{
  double linkDrift{1.0};
  double windowDrift{1.0};
  double biasChange{0.5};

  void validate() const;
};

/**
 * \class InputReader
 * \brief Class responsible for reading and parsing simulation input files.
 *
 * The InputReader class handles the parsing of simulation parameters from input files,
 * validation of the input data, and initialization of simulation systems based on the
 * parsed configurations. It supports various simulation types and manages related
 * configurations such as threading, random seeds, and force fields.
 */
export struct InputReader
{
  /**
   * \enum SimulationType
   * \brief Enumeration of supported simulation types.
   */
  enum class SimulationType : int
  {
    MonteCarlo = 0,                  ///< Standard Monte Carlo simulation.
    MonteCarloTransitionMatrix = 1,  ///< Monte Carlo simulation using a transition matrix approach.
    MolecularDynamics = 2,           ///< Molecular Dynamics simulation.
    Minimization = 3,                ///< Energy minimization simulation.
    ParallelTempering = 4,           ///< Parallel Tempering simulation for enhanced sampling.
    ThermodynamicIntegration = 5,    ///< Fixed-lambda thermodynamic integration (single <dU/dlambda> point).
    ParallelThermodynamicIntegration = 6,  ///< Multithreaded TI: one replica per lambda-bin + lambda-exchange.
    HyperParallelTempering = 7,  ///< Multithreaded replica-exchange over a temperature x pressure grid.
    ReweightedHistogram = 8,  ///< Replica grid + multiple-histogram reweighting (continuous isotherm surface).
    ParallelTMMC = 9,  ///< Multithreaded transition-matrix Monte Carlo: windowed macrostate walkers.
    NLDFT = 10,  ///< Classical nonlocal DFT isotherm on the framework energy grid (structurekit solver).
    ParallelTemperingMolecularDynamics = 11,  ///< Multithreaded replica-exchange molecular dynamics (REMD).
    MolecularDynamicsSpatialDecomposition = 12,  ///< MD with the multithreaded spatial-decomposition force engine.
    DynamicallyCorrectedTST = 13,  ///< dcTST: self/collective transmission functions (and D with an external P(q*)).
    DynamicallyCorrectedTSTFreeEnergy = 14,  ///< dcTST: free-energy profile F(q) and P(q*) by umbrella sampling + WHAM.
    Polymerization = 15,  ///< Stochastic chain-growth polymerization with the spatial-decomposition MD engine.
    EnergyEvaluation = 16  ///< One-shot, non-mutating potential-energy evaluation.
  };

  /// Shared by JSON validation and driver setup, including programmatic and restarted systems.
  static void validateElectrostatics(const System& system, SimulationType driver, bool polymerization = false);

  /**
   * \brief Constructs an InputReader object by loading and parsing the specified input file.
   *
   * This constructor reads the simulation configuration from the provided input file,
   * parses the JSON data, validates the input, and initializes simulation systems based
   * on the parsed configurations.
   *
   * \param inputFile The path to the input file containing simulation parameters.
   *
   * \throws std::runtime_error If the input file does not exist, cannot be parsed, or contains invalid data.
   */
  InputReader(const std::string inputFile);

  // Member Variables

  std::string inputString;  ///< Raw input string loaded from the input file.
  /// Directory containing the simulation input; relative MBX settings paths are resolved here.
  std::filesystem::path inputDirectory{};

  SimulationType simulationType{SimulationType::MonteCarlo};  ///< Type of simulation to be executed.

  std::size_t numberOfBlocks{5};  ///< Number of simulation blocks.

  std::size_t numberOfLambdaBins{41};  ///< Number of lambda-bins (grid points on [0,1]).
  /// Parallel thermodynamic integration: attempt a sweep of lambda-exchanges between neighboring
  /// replicas every this many cycles (0 disables the exchanges).
  std::size_t lambdaExchangeEvery{10};

  /// Parallel tempering: the temperature ladder ('ExternalTemperatures' in the system block); the
  /// single declared system is replicated into one replica per temperature.
  std::vector<double> parallelTemperingTemperatures;
  /// Solute tempering (REST2): the name of the component whose interactions are scaled per replica
  /// ('SoluteTemperingComponent' in the system block); empty when solute tempering is not used.
  std::string soluteTemperingComponent;
  /// Solute tempering (REST2): the ladder of effective solute temperatures ('SoluteTemperingTemperatures'
  /// in the system block); replica k scales the solute Hamiltonian by lambda_k = T_k / T_eff,k.
  std::vector<double> soluteTemperingTemperatures;
  /// Hyper-parallel tempering: the pressure ladder ('ExternalPressures' in the system block, in Pa);
  /// combined with the temperature ladder the single declared system is replicated into one replica
  /// per (temperature, pressure) grid point.
  std::vector<double> parallelTemperingPressures;
  /// Parallel tempering: attempt a sweep of configuration swaps between replicas at neighboring
  /// temperatures every this many cycles (0 disables the swaps).
  std::size_t parallelTemperingSwapEvery{10};

  /// Reweighted histogram: record an (N, U) sample of every replica every this many production
  /// cycles (controls the memory use and the sample correlation of the reweighting analysis).
  std::size_t sampleReweightingEvery{5};
  /// Reweighted histogram: the temperatures the reweighted isotherms are evaluated at
  /// (defaults to the temperature ladder).
  std::vector<double> reweightingTemperatures;
  /// Reweighted histogram: the pressure range [min, max] of the reweighted isotherms in Pa
  /// (defaults to the span of the pressure ladder, or the Henry-to-P0 span when 'ComputeBET' is set).
  std::optional<std::pair<double, double>> reweightingPressureRange;
  /// Reweighted histogram: the number of log-spaced pressures of the reweighted isotherms.
  std::size_t reweightingNumberOfPressures{100};
  /// True when the input file set 'ReweightingNumberOfPressures' explicitly.
  bool reweightingNumberOfPressuresSpecified{false};
  WHAMSettings wham{};
  std::optional<std::size_t> whamNumberOfPressures;  ///< Unset uses legacy sizing, zero requests scout-based sizing.
  /// Reweighted histogram: WHAM free-energy iteration tolerance (max |Δg_i|).
  double whamTolerance{1.0e-6};
  /// Reweighted histogram: maximum WHAM free-energy iterations (pooled and per-block).
  std::size_t whamMaximumIterations{1000000};
  /// Cap on unbiased GCMC occupancy scouts used for BET auto N_max / WHAM ladder probes (cycles).
  std::size_t betScoutMaximumCycles{15000};
  /// True when 'ExternalPressures' is `"auto"` (or omitted under 'ComputeBET' for WHAM).
  bool autoExternalPressures{false};
  /// True when 'ReweightingPressureRange' is `"auto"` (or omitted under 'ComputeBET').
  bool autoReweightingPressureRange{false};
  /// True when 'MacroStateMaximumNumberOfMolecules' is `"auto"` (or omitted under 'ComputeBET').
  bool autoMacroStateMaximum{false};

  /// Extract a nitrogen BET area (Rouquerol) from the reweighted isotherm after a WHAM or TMMC run.
  /// The JSON key is 'ComputeBET'; 'ComputeBTE' is accepted as an alias.
  /// With this flag, `'ExternalPressures': 'auto'` and `'ReweightingPressureRange': 'auto'` (or omitting
  /// those keys) place the span from a Widom Henry coefficient up to nitrogen P0.
  /// `'MacroStateMaximumNumberOfMolecules': 'auto'` (or omitting it) scouts occupancy at P0 for N_max.
  bool computeBET{false};

  /// Parallel TMMC: the macrostate range [MacroStateMinimumNumberOfMolecules,
  /// MacroStateMaximumNumberOfMolecules] is split into this many windows sharing their endpoints;
  /// automatic windows use the logical walker budget, defaulting to the thread count.
  std::size_t tmmcNumberOfWindows{1};
  bool tmmcAutomaticWindows{false};
  bool tmmcAutomaticProduction{false};
  std::size_t tmmcMinimumWalkersPerWindow{1};
  std::optional<std::size_t> tmmcNumberOfWalkers;
  bool tmmcAutomaticWalkers{false};
  bool tmmcExplicitThreadCount{false};
  bool tmmcAdaptiveWalkers{true};
  bool tmmcTraceFractionalMolecule{false};
  double tmmcFractionalIdentityExchangeFraction{0.0};
  std::size_t tmmcSwapEvery{0};
  std::optional<double> tmmcTargetRelativeLoadingError{0.01};
  std::optional<double> tmmcTargetRelativeBETAreaError;
  bool tmmcOptimizeLambda{true};
  bool tmmcAdaptiveCeiling{true};
  bool tmmcSharedBias{false};
  bool tmmcHybridTM{false};
  TMMCRefinementTolerances tmmcRefinementTolerances{};
  bool tmmcVaporRoot{false};
  bool tmmcCombinePathways{false};
  bool tmmcLocalFugacity{false};
  bool tmmcLocalFugacityRefinement{false};
  /// Parallel TMMC: number of Monte Carlo steps between updates of the transition-matrix bias.
  std::size_t tmmcUpdateEvery{100000};
  /// Parallel TMMC: the Wang-Landau step ln f at or below which the bias of a window is fixed in production.
  double tmmcWangLandauTarget{1.0e-4};
  bool tmmcUpdateEveryGiven{false};  ///< 'TMMCUpdateEvery' was given (MonteCarloTransitionMatrix keeps its own default)

  /// NLDFT: energy-grid size (0 means use ForceField NumberOfVDWGridPoints, else 128³).
  uint3 nldftGridSize{0, 0, 0};
  /// NLDFT: orientations for ρ(r, ω); 0 means auto (128 for a multi-site probe, 1 for a sphere).
  std::size_t nldftNumberOfOrientations{0};
  /// NLDFT: prefer the OpenCL energy backend when available.
  bool nldftUseGPU{false};
  /// NLDFT: override whether framework electrostatics enter V_ext / U(r, ω).
  std::optional<bool> nldftUseElectrostatics{};
  /// NLDFT: override the relative Ewald precision for the framework potential grid.
  std::optional<double> nldftRelativePrecision{};

  std::size_t numberOfProductionCycles{0};                   ///< Total number of simulation cycles.
  std::size_t numberOfPreInitializationCycles{0};  ///< Number of pre-initialization cycles.
  std::size_t numberOfInitializationCycles{0};     ///< Number of initialization cycles.
  std::size_t numberOfEquilibrationCycles{0};   ///< Number of equilibration cycles.
  /// 'NumberOfEquilibrationCycles' : 'auto': the equilibration ends when the bias has converged, and
  /// 'numberOfEquilibrationCycles' is its limit.
  bool automaticEquilibration{false};
  std::optional<bool> trackMBXInductionFraction;
  std::optional<bool> mbxBlockWasteRecycling;  ///< Explicit setting overrides a restored Monte Carlo estimator.
  std::size_t printEvery{5000};                 ///< Interval for printing simulation progress.
  /// Interval for writing coordinate restart JSON files (0 disables periodic writes).
  std::size_t writeRestartEvery{5000};
  bool printMoveStatistics{true};               ///< Include the compact move-statistics table in the status reports.
  std::size_t writeBinaryRestartEvery{5000};    ///< Interval for writing binary restart files.
  std::size_t rescaleWangLandauEvery{5000};     ///< Interval for rescaling in Wang-Landau sampling.
  std::size_t optimizeMCMovesEvery{5000};       ///< Interval for optimizing Monte Carlo moves.
  std::size_t writeEvery{100};                  ///< Interval for writing simulation data.

  std::size_t jointTMMCWalkers{0};        ///< Independent walkers per rectangular window.
  std::size_t jointTMMCStepsPerCycle{0};  ///< Optional fixed attempt budget for fresh joint runs.
  std::size_t sampleTMMCEvery{1000};
  std::size_t writeTMMCEvery{1000};
  std::size_t subsampleTMMC{1};
  bool useTMMCBias{true};

  bool restartFromBinary{false};  ///< Flag to indicate if the simulation should restart from a binary file.
  std::string restartFromBinaryFileName{"restart_data.bin"};  ///< Filename of the binary restart-file

  std::optional<unsigned long long> randomSeed{std::nullopt};  ///< Optional random seed for reproducibility.

  std::size_t numberOfThreads{1};  ///< Number of threads to be used in the simulation.
  ThreadPool::ThreadingType threadingType{ThreadPool::ThreadingType::Serial};  ///< Type of threading to be used.
  MinimizationOptions minimizationOptions{};
  SpatialDecompositionSettings spatialDecompositionSettings{};  ///< Settings of the spatial-decomposition MD engine.
  PairDevice cbmcDevice{PairDevice::CPU};  ///< Device of the multiple-try CBMC grower ('CBMCDevice').
  /// Per-system explicit 'PHASTGPU' override from simulation.json, applied across binary restarts.
  std::vector<std::optional<bool>> phastGPUOverrides{};
  DcTSTSettings dctstSettings{};  ///< Settings of the dcTST transmission driver ('dcTST' object of the system block).
  DcTSTFreeEnergySettings dctstFreeEnergySettings{};  ///< Settings of the dcTST free-energy driver (same object).
  PolymerizationSettings polymerizationSettings{};  ///< Settings of the 'Polymerization' driver ('Polymerization' object).
  /// The system whose 'Polymerization' block gave 'polymerizationSettings' (the first one that has a block).
  std::optional<std::size_t> polymerizationSettingsSystem{};

  ForceField forceField;          ///< Force field used for defining interactions in the simulation.
  std::vector<System> systems{};  ///< Vector of simulation systems configured for the simulation.

  std::string displayName{"Column"};  ///< Name used for display purposes.
  double temperature{-1.0};           ///< Simulation temperature.

  // Member Functions

  /**
   * \brief Parses molecular simulation configurations from the provided JSON data.
   *
   * This function extracts and initializes parameters specific to molecular simulations,
   * such as system configurations, components, and simulation-specific settings.
   *
   * \param parsed_data The JSON object containing the parsed input data.
   */
  void parseMolecularSimulations(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Parses fitting simulation configurations from the provided JSON data.
   *
   * This function extracts and initializes parameters specific to fitting simulations,
   * allowing for the adjustment of simulation parameters to fit experimental data.
   *
   * \param parsed_data The JSON object containing the parsed input data.
   */
  void parseFitting(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Parses mixture prediction simulation configurations from the provided JSON data.
   *
   * This function extracts and initializes parameters specific to mixture prediction
   * simulations, enabling the study of mixtures within the simulation environment.
   *
   * \param parsed_data The JSON object containing the parsed input data.
   */
  void parseMixturePrediction(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Parses breakthrough simulation configurations from the provided JSON data.
   *
   * This function extracts and initializes parameters specific to breakthrough simulations,
   * which are used to study adsorption phenomena in porous materials.
   *
   * \param parsed_data The JSON object containing the parsed input data.
   */
  void parseBreakthrough(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Validates the parsed input data to ensure correctness and completeness.
   *
   * This function checks for the presence of required keys and the validity of their
   * corresponding values within the provided JSON data. It throws exceptions if any
   * discrepancies or missing information are detected.
   *
   * \param parsed_data The JSON object containing the parsed input data.
   *
   * \throws std::runtime_error If unknown input keys are found or required keys are missing.
   */
  void validateInput(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  void parseUnits(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \struct InsensitiveCompare
   * \brief Comparator for case-insensitive string comparison.
   *
   * This structure provides a functor to compare two strings without considering their case.
   * It is used to enable case-insensitive lookups within sets of strings.
   */
  struct InsensitiveCompare
  {
    /**
     * \brief Compares two strings in a case-insensitive manner.
     *
     * This operator overload allows for the comparison of two strings without regard to
     * their case, facilitating case-insensitive sorting and lookup.
     *
     * \param a The first string to compare.
     * \param b The second string to compare.
     * \return `true` if `a` is lexicographically less than `b` (case-insensitive), `false` otherwise.
     */
    bool operator()(const std::string &a, const std::string &b) const
    {
#if defined(WIN32) || defined(_WIN32) || defined(__WIN32__) || defined(__NT__)
      return _stricmp(a.c_str(), b.c_str()) < 0;
#else
      return strcasecmp(a.c_str(), b.c_str()) < 0;
#endif
    }
  };

  // Static Member Variables

  /**
   * \brief Set of general option keys accepted in the input data.
   *
   * This set contains all the general configuration keys that are recognized
   * at the top level of the input JSON. It is used to validate the presence
   * of only known keys.
   */
  static const std::set<std::string, InsensitiveCompare> generalOptions;

  /**
   * \brief Set of system-specific option keys accepted in the input data.
   *
   * This set contains all the configuration keys that are recognized within
   * each system's configuration in the input JSON. It is used to validate
   * the presence of only known system-specific keys.
   */
  static const std::set<std::string, InsensitiveCompare> systemOptions;

  /**
   * \brief Set of component-specific option keys accepted in the input data.
   *
   * This set contains all the configuration keys that are recognized within
   * each component's configuration in the input JSON. It is used to validate
   * the presence of only known component-specific keys.
   */
  static const std::set<std::string, InsensitiveCompare> componentOptions;

  /**
   * \brief Set of reaction-specific option keys accepted within each Reactions entry.
   */
  static const std::set<std::string, InsensitiveCompare> reactionOptions;
};
