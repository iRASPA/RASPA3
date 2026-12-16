module;

export module system;

import std;

import ewald_structure_factor;

import archive;
import double3;
import double3x3;
import randomnumbers;
import threadpool;

import atom;
import atom_dynamics;
import molecule;
import framework;
import component;
import simulationbox;
import forcefield;
import averages;
import running_energy;
import energy_status;
import property_loading;
import sample_movies;
import property_enthalpy;
import property_partial_molar_properties;
import property_lambda_probability_histogram;
import property_simulationbox;
import property_energy;
import property_pressure;
import property_elastic_constants_fluctuation;
import property_conventional_rdf;
import property_rdf;
import property_density_grid;
import property_temperature;
import property_energy_histogram;
import property_number_of_molecules_histogram;
import property_molecule_properties;
import property_molecule_shape;
import property_molecule_backbone;
import property_msd;
import property_vacf;
import property_end_to_end_acf;
import property_number_of_molecules_evolution;
import property_volume_evolution;
import property_conserved_energy_evolution;
import units;
import bond_potential;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_cputime;
import reaction;
import reactions;
import cross_links;
import polymer_links;
import property_radical_waiting_times;
import property_polymer_chains;
import transition_matrix;
import equation_of_states;
import thermostat;
import thermobarostat;
import json;
import interpolation_energy_grid;
import mc_cell_list;
import spatial_decomposition_settings;
import cbmc_grow_context;
import write_lammps_data;
import minimization_cell_layout;
import mbx_engine;

/**
 * \brief Represents the central system for simulations.
 *
 * The System struct holds all objects required for simulations, such as atom lists,
 * frameworks, and simulation boxes. It is passed to various simulation methods,
 * like MonteCarlo, to conduct simulations. The system can contain frameworks (zeolite/MOF)
 * or a simulation box, and it manages various simulation parameters and states.
 */
export struct System
{
  /**
   * \brief Default constructor for the System class.
   *
   * Initializes a System object with default values.
   */
  System() {};

  /**
   * \brief MBX PME settings of one system in simulation.json.
   *
   * A value that is set replaces the value of the MBX settings file. The members have no default member
   * initializers, because the constructor of System uses this type in a default argument.
   */
  struct MBXSettingOverrides
  {
    std::optional<double> ewaldAlphaElectrostatics;        // "alpha_ewald_elec", 1/angstrom
    std::optional<double> gridDensityElectrostatics;       // "grid_density_elec", grid points per angstrom
    std::optional<std::size_t> splineOrderElectrostatics;  // "spline_order_elec"
    std::optional<double> ewaldAlphaDispersion;            // "alpha_ewald_disp", 1/angstrom
    std::optional<double> gridDensityDispersion;           // "grid_density_disp", grid points per angstrom
    std::optional<std::size_t> splineOrderDispersion;      // "spline_order_disp"

    /// True when at least one value is set.
    bool any() const noexcept
    {
      return ewaldAlphaElectrostatics.has_value() || gridDensityElectrostatics.has_value() ||
             splineOrderElectrostatics.has_value() || ewaldAlphaDispersion.has_value() ||
             gridDensityDispersion.has_value() || splineOrderDispersion.has_value();
    }
  };

  /**
   * \brief Constructs a System object programmatically.
   *
   * Initializes a System with the provided parameters, including system ID,
   * simulation box, temperature, pressure, force field, framework components,
   * and other simulation-related configurations.
   *
   * \param id The identifier for the system.
   * \param box The optional simulation box for the system.
   * \param T The temperature of the system.
   * \param P The optional pressure of the system.
   * \param forcefield The force field used in the simulation.
   * \param frameworkComponent The list of framework components in the system.
   * \param components The list of components in the system.
   * \param initialNumberOfMolecules The initial number of molecules per component.
   * \param numberOfBlocks The number of blocks in the simulation.
   * \param systemProbabilities The move probabilities for the Monte Carlo simulation.
   * \param sampleMoviesEvery Interval in which movies are written to PDB.
   */
  System(ForceField forcefield, std::optional<SimulationBox> box, bool hasExternalField, double T,
         std::optional<double> P, double heliumVoidFraction, std::optional<Framework> framework,
         std::vector<Component> components, std::vector<std::vector<double3>> initialPositions,
         std::vector<std::size_t> initialNumberOfMolecules, std::size_t numberOfBlocks,
         const MCMoveProbabilities& systemProbabilities = MCMoveProbabilities(), bool useMBXCalculator = false,
         std::optional<std::string> mbxFilePath = std::nullopt, bool writeEnergyLog = false,
         bool computeZeroLoadingHeatOfAdsorption = false, std::optional<bool> mbxCacheFrameworkField = {},
         std::optional<bool> mbxReuseStateEnergy = {}, std::optional<std::size_t> mbxCBMCBlockLength = {},
         std::optional<bool> mbxReuseFrameworkSiteFields = {}, std::optional<bool> mbxBlockDuringEquilibration = {},
         bool useGPUPME = false, MBXSettingOverrides mbxSettingOverrides = {}, bool flexibleWater = false,
         bool gpuFlexibleWaterElectrostatics = false, bool forMBXMinimization = false);

  std::uint64_t versionNumber{35};

  // Settings are captured when the input is read and carried in binary checkpoints.
  std::string mbxSettings{};
  double mbxFrameworkPermanentEnergy{};  // kcal/mol
  std::string mbxSettingsFilePath{};
  std::optional<bool> mbxCacheFrameworkField;
  std::optional<bool> mbxReuseStateEnergy;
  std::optional<std::size_t> mbxCBMCBlockLength;
  std::optional<bool> mbxReuseFrameworkSiteFields;
  std::optional<bool> mbxBlockDuringEquilibration;
  struct MBXMCAcceleration
  {
    // Runtime I/O policy comes from the current input, including after a binary restart.
    bool keepCacheOnCheckpointWrite{};
    bool bufferedEnergyLog{};
    bool localWaterClusters{};
    bool gpuWaterTwoBody{};
    bool gpuWaterTwoBodyRebuilds{};
    bool hasArchivedWaterDimerOptions{};  ///< Direct water 2B switches are present from System archive v23.
    bool waterTrimerCache{};
    bool localCO2Clusters{};
    bool genericLocalClusters{};
    bool genericElectrostatics{};
    bool generatedPIPGradients{};
    bool generatedPIPs{};
    bool mixedMolecularPCG{};
    bool gpuMixedDipoleField{};
    std::string accelerationPlan{};
    std::vector<std::string> automaticOptions{};
    std::vector<std::string> planNotes{};
    bool autoTune{}, autoTunePressure{}, tuneWater{}, tuneCO2{}, tunePairs{}, tuneGeneric{};
    std::size_t tuneSteps{128}, tuneRepeats{2};
    double tuneMinGain{0.02};
    double tuneElapsedSeconds{};
    std::shared_ptr<const nlohmann::json> tuneReport{};
    bool probing{};
    std::optional<double> probeDelta{};
    std::optional<double> probeDraw{};
    std::optional<double> probeAcceptance{};
    std::string tuneSnapshot{};  // System v31 and later. No timings, random numbers or device allocations.

    using TunedValue = std::variant<bool, int>;
    using TunedMap = std::map<std::string, TunedValue>;
    using TunedSlot = std::variant<bool*, int*>;

    bool locked(const std::string& key) const
    {
      return (requested.contains(key) || requestedInts.contains(key)) &&
             std::ranges::find(automaticOptions, key) == automaticOptions.end();
    }

    // Narrow whitelist shared by the pilot and binary continuation. Never include Hamiltonian,
    // tolerances, proposal probabilities, precision, solver or pressure estimator here.
    std::map<std::string, TunedSlot> schedulingOptions()
    {
      return {{"MBXGPUInductionStreamOverlap", &gpuInductionStreamOverlap},
              {"MBXGPUPrelayoutInfluence", &gpuPrelayoutInfluence},
              {"MBXGPUInductionGraphReuse", &gpuInductionGraphReuse},
              {"MBXGPUWaterPMEFirst", &gpuWaterPMEFirst},
              {"MBXGPUWaterPCGFusion", &gpuWaterPCGFusion},
              {"MBXGPUWaterPolarizableSitesOnly", &gpuWaterPolarizableSitesOnly},
              {"MBXGPUWaterIncrementalField", &gpuWaterIncrementalField},
              {"MBXGPUWaterPermanentPairReuse", &gpuWaterPermanentPairReuse},
              {"MBXGPUWaterConcurrentPIP", &gpuWaterConcurrentPIP},
              {"MBXGPUCO2SplineReuse", &gpuCO2SplineReuse},
              {"MBXGPUCO2PairTensorReuse", &gpuCO2PairTensorReuse},
              {"MBXGPUCO2PermanentPairReuse", &gpuCO2PermanentPairReuse},
              {"MBXGPUPackedTermResults", &gpuPackedTermResults},
              {"MBXGPUCBMCReusePacking", &gpuCBMCReusePacking},
              {"MBXMixtureClusterCache", &genericLocalClusters},
              {"MBXGPUInductionWarmStart", &gpuInductionWarmStart},
              {"MBXGPUInductionDeviceConvergence", &gpuInductionDeviceConvergence},
              {"MBXGPUInductionPollInterval", &gpuInductionPollInterval},
              {"MBXGPUInductionBatchedChecks", &gpuInductionBatchedChecks},
              {"MBXGPURigidWaterDispersionRebuilds", &gpuRigidWaterDispersionRebuilds},
              {"MBXGPUInductionConditionalGraph", &gpuInductionConditionalGraph},
              {"MBXGPUResidentWaterState", &gpuResidentWaterState},
              {"MBXGPUWaterEvaluationGraph", &gpuWaterEvaluationGraph},
              {"MBXGPUWaterTrialRollback", &gpuWaterTrialRollback},
              {"MBXGPUWaterPermanentFieldOverlap", &gpuWaterPermanentFieldOverlap}};
    }

    static std::optional<TunedValue> parseTunedJsonValue(const TunedSlot& slot, const nlohmann::json& value)
    {
      if (std::holds_alternative<bool*>(slot))
      {
        if (!value.is_boolean()) return std::nullopt;
        return TunedValue{value.get<bool>()};
      }
      if (!value.is_number_integer() || value.is_boolean()) return std::nullopt;
      const int n = value.get<int>();
      if (n < 0 || n > 2) return std::nullopt;
      return TunedValue{n};
    }

    static nlohmann::json tunedToJson(const TunedValue& v)
    {
      return std::visit([](auto x) { return nlohmann::json(x); }, v);
    }

    static TunedValue readTunedSlot(const TunedSlot& slot)
    {
      return std::visit([](auto* ptr) -> TunedValue { return *ptr; }, slot);
    }

    bool applyTunedOverrides(const TunedMap& overrides, bool useGPUPME, bool flexibleWater, bool flexibleBulkPCG,
                             bool dedicatedGPU, bool rigidBulkPCG, bool rigidDispersionBaseSupported,
                             std::string* failureReason = nullptr, bool* lockedConflict = nullptr)
    {
      if (lockedConflict) *lockedConflict = false;
      auto fail = [&](std::string msg, bool wasLocked = false)
      {
        if (lockedConflict) *lockedConflict = wasLocked;
        if (failureReason) *failureReason = std::move(msg);
        return false;
      };
      MBXMCAcceleration tmp = *this;
      const auto flags = tmp.schedulingOptions();
      for (const auto& [key, val] : overrides)
      {
        const auto it = flags.find(key);
        if (it == flags.end()) return fail("Unknown scheduling option " + key);
        if (std::holds_alternative<bool>(val) != std::holds_alternative<bool*>(it->second))
          return fail("Type mismatch for scheduling option " + key);
        if (std::holds_alternative<int>(val))
        {
          const int n = std::get<int>(val);
          if (n < 0 || n > 2) return fail("Out-of-range integer value for " + key);
        }
        if (tmp.locked(key) && readTunedSlot(it->second) != val) return fail("Explicitly locked option " + key, true);
        const bool truthy = std::holds_alternative<bool>(val) ? std::get<bool>(val) : (std::get<int>(val) != 0);
        if (!useGPUPME && key.starts_with("MBXGPU") && truthy) return fail(key + " requires MBXUseGPUPME");
        if (key == "MBXMixtureClusterCache" && truthy && !tmp.tuneGeneric)
          return fail("MBXMixtureClusterCache is ineligible for this route");
        if ((key == "MBXGPUCO2PairTensorReuse" || key == "MBXGPUCO2PermanentPairReuse") && truthy && !tmp.tunePairs)
          return fail(key + " requires native CG framework co2cm590");
        if (key == "MBXGPURigidWaterDispersionRebuilds" && truthy &&
            (flexibleWater || !rigidDispersionBaseSupported || !tmp.gpuLocalRealDispersion))
          return fail("MBXGPURigidWaterDispersionRebuilds is unsupported for this configuration");
        if (key == "MBXGPUWaterPermanentFieldOverlap" && truthy && (!flexibleWater || !flexibleBulkPCG))
          return fail("MBXGPUWaterPermanentFieldOverlap automatic tuning is restricted to flexible bulk water PCG");
        std::visit(
            [&](auto* ptr)
            {
              using T = std::remove_pointer_t<decltype(ptr)>;
              *ptr = std::get<T>(val);
            },
            it->second);
      }
      if (tmp.gpuInductionPollInterval < 0 || tmp.gpuInductionPollInterval > 2)
        return fail("MBXGPUInductionPollInterval must be 0, 1 or 2");
      if (tmp.gpuInductionDeviceConvergence && tmp.gpuInductionPollInterval != 0)
        return fail("MBXGPUInductionDeviceConvergence requires MBXGPUInductionPollInterval = 0");
      if (tmp.gpuInductionDeviceConvergence && tmp.gpuInductionBatchedChecks)
        return fail("MBXGPUInductionDeviceConvergence conflicts with MBXGPUInductionBatchedChecks");
      if (tmp.gpuInductionPollInterval != 0 && tmp.gpuInductionBatchedChecks)
        return fail("Positive MBXGPUInductionPollInterval conflicts with MBXGPUInductionBatchedChecks");
      const char* profileStreams = std::getenv("MBX_PROFILE_INDUCTION_STREAMS");
      const bool detailedStreamProfiling = profileStreams && std::string_view(profileStreams) == "1";
      if (tmp.gpuInductionConditionalGraph &&
          (!tmp.gpuInductionGraph || tmp.gpuInductionPollInterval != 0 || tmp.gpuInductionBatchedChecks ||
           tmp.gpuFP32DefectCorrection || detailedStreamProfiling || !MBXEngine::supportsConditionalWaterGraph()))
        return fail("MBXGPUInductionConditionalGraph dependencies are unsatisfied");
      if (tmp.gpuWaterPMEFirst && !tmp.gpuInductionStreamOverlap)
        return fail("MBXGPUWaterPMEFirst requires MBXGPUInductionStreamOverlap");
      if (tmp.gpuWaterPermanentPairReuse && !tmp.gpuWaterPairTensorReuse)
        return fail("MBXGPUWaterPermanentPairReuse requires MBXGPUWaterPairTensorReuse");
      if (tmp.gpuWaterIncrementalField && !tmp.gpuWaterPermanentPairReuse)
        return fail("MBXGPUWaterIncrementalField requires MBXGPUWaterPermanentPairReuse");
      if (tmp.gpuWaterConcurrentPIP && (!tmp.gpuPackedTermResults || !tmp.gpuWaterTrimers || !tmp.gpuFusedDimerRows))
        return fail("MBXGPUWaterConcurrentPIP requires packed results, fused dimer rows and GPU water trimers");
      if (tmp.gpuCO2PermanentPairReuse && !tmp.gpuCO2PairTensorReuse)
        return fail("MBXGPUCO2PermanentPairReuse requires MBXGPUCO2PairTensorReuse");
      if (tmp.gpuPackedTermResults &&
          (!tmp.gpuFusedDimerRows || !tmp.gpuLocalRealDispersion || !tmp.gpuReciprocalDispersion ||
           (!tmp.gpuWaterTrimers && !tmp.localMonomerEnergy)))
        return fail("MBXGPUPackedTermResults dependencies are unsatisfied");
      try
      {
        tmp.validateExperimentalSchedules(flexibleBulkPCG, dedicatedGPU, rigidBulkPCG);
      }
      catch (const std::exception& e)
      {
        return fail(e.what());
      }
      *this = std::move(tmp);
      return true;
    }

    bool acceptedDimerCache{};
    bool gpuAcceptedDimerCache{};
    bool localRealDispersion{};
    bool gpuLocalRealDispersion{};
    bool gpuRigidWaterDispersionRebuilds{};
    bool profileRealDispersion{};
    bool verifyLocalRealDispersion{};
    bool gpuReciprocalDispersion{};
    bool gpuCO2Trimers{};
    bool dimerModelCutoff{};
    bool dimerLinearSearch{};
    bool gpuDimerList{};
    bool gpuIncrementalDimerSum{};
    bool profileCBMC{};
    bool dimerSkipHostPairRecords{};
    bool gpuCompactDimerList{};
    void validateDimerSearch(bool gpuPME) const { MBXEngine::validateDimerSearch(*this, gpuPME); }
    bool gpuInductionMolecularPCG{};
    bool gpuFP32DefectCorrection{};
    bool gpuHylleraasEnergy{};
    std::size_t espValidationEvery{};
    std::size_t pcgLogEvery{};           // output cadence only, read from each continuation input
    double espWarningThreshold{1.0e-4};  ///< Validation warning threshold in kcal/mol of the simulation box.
    bool gpuInductionStreamOverlap{};
    bool gpuInductionGeometryGuess{};
    bool gpuInductionGraph{};
    int gpuInductionPollInterval{};
    bool gpuWaterTrimers{};
    bool gpuCO2ESP{};
    bool gpuCO2PairTensorReuse{};
    bool gpuCO2PermanentPairReuse{};
    bool gpuCO2PCGFusion{};
    bool gpuCO2DampingTable{};
    bool gpuBulkCO2Electrostatics{};
    bool gpuWaterDampingTable{};
    bool gpuPrelayoutInfluence{};
    bool gpuInductionGraphReuse{};
    bool waterTrimerIncidentList{};
    bool gpuWaterTrimerParallelPIP{};
    bool gpuPackedTermResults{};
    bool gpuFusedDimerRows{};
    bool localMonomerEnergy{};
    bool gpuFrameworkPairDifference{};
    bool gpuCBMCReusePacking{};
    bool mbxGPUCBMCTrialGeometry{};
    bool gpuWaterPairTensorReuse{};
    bool gpuWaterPermanentPairReuse{};
    bool waterOneBodyDA{};
    bool waterCBMCSharedNeighbors{};
    bool gpuInductionWarmStart{};
    bool gpuInductionDeviceConvergence{};
    bool gpuInductionBlockCache{};
    bool gpuWaterElectrostaticNeighborList{};
    bool gpuOptimizedPMEInterpolation{};
    bool gpuWaterPMEFirst{};
    bool gpuWaterPolarizableSitesOnly{};
    bool gpuWaterConcurrentPIP{};
    bool gpuWaterPCGFusion{};
    bool gpuWaterDimerWarps{};
    bool gpuResidentWaterState{};
    bool gpuWaterEvaluationGraph{};
    bool gpuWaterTrialRollback{};
    bool gpuWaterIncrementalField{};
    bool gpuWaterESP{};
    bool gpuInductionConditionalGraph{};
    bool gpuWaterPermanentFieldOverlap{};
    bool gpuInductionNeighborPreconditioner{};
    bool gpuWaterCuFFTDx{};
    bool gpuWaterMixedGuess{};
    bool gpuWaterESPGuess{};
    bool gpuRealSpaceCellList{};
    bool gpuOverlapNonElectrostatics{};
    bool overlapPolicySpecified{};

    bool waterSolverExtension() const
    {
      return gpuInductionConditionalGraph || gpuWaterPermanentFieldOverlap || gpuInductionNeighborPreconditioner ||
             gpuWaterCuFFTDx || gpuWaterMixedGuess || gpuWaterESPGuess;
    }

    void validateExperimentalSchedules(bool flexibleBulkPCG, bool dedicatedGPU, bool rigidBulkPCG = false) const
    {
      const bool flexibleOnly =
          gpuInductionNeighborPreconditioner || gpuWaterCuFFTDx || gpuWaterMixedGuess || gpuWaterESPGuess;
      if (flexibleOnly && (!flexibleBulkPCG || !gpuInductionMolecularPCG))
        throw std::invalid_argument("Water solver extensions require flexible bulk MB-pol MC with CUDA molecular PCG");
      // MBXGPUInductionWarmStart also covers framework water and dedicated CUDA CO2, including insertions
      // and deletions. The input reader and the restart driver check its scope.
      // MBXGPUWaterPermanentFieldOverlap permits manual opt-in on rigid bulk PCG while Auto/AutoTune keep it OFF.
      if ((gpuWaterPermanentFieldOverlap || gpuInductionConditionalGraph || gpuResidentWaterState ||
           gpuWaterEvaluationGraph || gpuWaterTrialRollback) &&
          (!(flexibleBulkPCG || rigidBulkPCG) || !gpuInductionMolecularPCG))
        throw std::invalid_argument(
            "Water trial acceleration requires fixed-population bulk MB-pol MC with CUDA molecular PCG");
      if (gpuWaterEvaluationGraph &&
          (!gpuPackedTermResults || !gpuWaterTrimers || !gpuFusedDimerRows || !gpuAcceptedDimerCache || !gpuDimerList ||
           gpuIncrementalDimerSum || gpuCompactDimerList || !gpuLocalRealDispersion || verifyLocalRealDispersion ||
           !gpuReciprocalDispersion))
        throw std::invalid_argument(
            "MBXGPUWaterEvaluationGraph requires MBXGPUPackedTermResults, fused device dimer rows, GPU trimers, "
            "GPU local real and reciprocal dispersion, and no incremental, compact or verification mode.");
      if ((gpuResidentWaterState || gpuWaterTrialRollback) && (!gpuAcceptedDimerCache || !gpuWaterTrimers))
        throw std::invalid_argument("Resident and rollback water trials require GPU dimers and water trimers");
      if (gpuInductionConditionalGraph && (!gpuInductionGraph || gpuInductionPollInterval))
        throw std::invalid_argument(
            "MBXGPUInductionConditionalGraph requires the induction graph and automatic polling");
      if (gpuFP32DefectCorrection && (gpuInductionConditionalGraph || gpuInductionNeighborPreconditioner))
        throw std::invalid_argument(
            "FP32 defect correction cannot use the conditional graph or neighbor preconditioner");
      if (gpuWaterMixedGuess && gpuWaterESPGuess) throw std::invalid_argument("Select a single water dipole predictor");
      if (gpuWaterESP && (gpuWaterMixedGuess || gpuWaterESPGuess || gpuWaterCuFFTDx))
        throw std::invalid_argument("Full ESP cannot use PME predictors or cuFFTDx");
      if (gpuRealSpaceCellList && !dedicatedGPU)
        throw std::invalid_argument("MBXGPURealSpaceCellList requires dedicated water or CO2 CUDA electrostatics");
      if (gpuOverlapNonElectrostatics && (!dedicatedGPU || !gpuReciprocalDispersion))
        throw std::invalid_argument(
            "MBXGPUOverlapNonElectrostatics requires dedicated GPU electrostatics and MBXGPUReciprocalDispersion");
    }
    bool gpuInductionBatchedChecks{};
    bool gpuCO2SplineReuse{};
    std::map<std::string, bool> requested;
    std::map<std::string, int> requestedInts;
  };
  MBXMCAcceleration mbxMCAcceleration{};
  struct MBXPressureDiagnostics
  {
    std::size_t samples{};
    std::size_t gpuIsotropic{};
    std::size_t nativeAnalytic{};
    std::size_t stencilFallbacks{};
    std::size_t nonOrthorhombicFallbacks{};
    std::size_t emptyBox{};
    [[nodiscard]] MBXPressureDiagnostics since(const MBXPressureDiagnostics& baseline) const noexcept
    {
      constexpr auto sub = [](std::size_t cur, std::size_t base) noexcept { return cur >= base ? cur - base : 0uz; };
      return {sub(samples, baseline.samples),
              sub(gpuIsotropic, baseline.gpuIsotropic),
              sub(nativeAnalytic, baseline.nativeAnalytic),
              sub(stencilFallbacks, baseline.stencilFallbacks),
              sub(nonOrthorhombicFallbacks, baseline.nonOrthorhombicFallbacks),
              sub(emptyBox, baseline.emptyBox)};
    }
  };
  MBXPressureDiagnostics mbxPressureTotals{};
  MBXPressureDiagnostics mbxPressureProductionBaseline{};
  bool mbxUseGPUPME{false};
  bool mbxGPUFlexibleWaterElectrostatics{false};  ///< Use the full water CUDA kernel for scalar energies only.
  bool mbxGPUFlexibleWaterPressureVirial{false};
  bool mbxGPURigidWaterPressureVirial{false};
  std::string_view lastFlexiblePressureBackend{};  ///< Diagnostic for the last sample in the current process.
  std::optional<double>
      currentMBXIsotropicExcessPressure;  ///< Last sampled isotropic excess pressure when the scalar estimator is used.
  bool mbxFlexibleWater{false};        ///< Sample the MB-pol one-body deformation energy of unconstrained bulk water.
  bool mbxMinimizationLBFGS{false};    ///< Runtime optimizer selection, including on binary continuation.
  bool mbxNumericalShear{false};       ///< Runtime fallback for native libraries without the symmetric dipole virial.
  unsigned
      mbxMinimizationWaterTerms{};  ///< Periodic derivatives: 1 dimer, 2 dispersion, 4 electrostatics, 8 molecular PCG.
  std::array<double, 8>
      mbxWaterDerivativeStats{};        ///< Per-run counts and last polarization diagnostics, not checkpoint data.
  bool mbxMinimizationGPUWater{false};  ///< Periodic water trimer energy, Cartesian gradients and virial on CUDA.
  bool mbxMinimizationCluster{false};  ///< Use the isolated native MBX Hamiltonian during fixed-cell minimization.
  // Trial and Hessian-displacement copies share the count of successful CUDA evaluations for this system.
  std::shared_ptr<std::atomic_size_t> mbxMinimizationGPUWaterTrimerCalls{};
  bool mbxMinimizationBoundarySpecified{false};  ///< Input alone; an omitted key inherits the boundary on restart.
  bool mbxLegacyExecutionModes{false};  // Read a pre-v4 System without a stored device or dipole solver.
  // The MBX PME settings of the input. The binary archive does not store them, because mbxSettings contains
  // their values.
  MBXSettingOverrides mbxSettingOverrides;
  std::optional<bool> mbxBlockClassicalReference{};
  bool mbxBlockClassicalActive{false};
  [[nodiscard]] bool mbxBlockUsesHostField() const;
  std::optional<bool> mbxBlockGuestEwald{};  ///< Use the incremental permanent reference only when requested.
  bool mbxBlockGuestEwaldActive{false};      ///< True only in the reversible inner proposal.
  /// Electrostatic terms at the current configuration for the guest Ewald block reference, in kcal/mol.
  struct MBXGuestEwaldGap
  {
    double gap{};           // U_target - U_reference = permanent + induction - hostGuestReference - guestGuestDirect
    double induction{};     // MBX induced electrostatics
    double permanent{};     // MBX permanent electrostatics as included in U_target
    double hostGuestMBX{};  // MBX host-guest permanent energy, 2 * Eperm_ext
    double hostGuestReference{};  // C * sum_i q_i phi_host(r_i), recalculated from the framework field cache
    double guestGuestPME{};       // MBX guest-guest permanent energy, Eperm - Eperm_ext
    double guestGuestDirect{};    // Guest-guest direct Ewald sum, recalculated from the coordinates
  };
  /// Returns an empty text when the guest Ewald block reference is available for this system, else the reason.
  std::string mbxGuestEwaldIneligibility() const;
  /// Evaluates the full MBX energy (from the state-energy memo when possible) and recalculates the reference
  /// electrostatics from the coordinates, without the incremental state.
  MBXGuestEwaldGap mbxGuestEwaldGap() const;
  bool mbxBlockSurrogate{false};  // Only active inside an unobservable trial block.
  /// Whether the induced dipoles of MBX polarize each other (the dipole equations, solved iteratively: the
  /// expensive part of MBX). Without it the sampled energy has the direct polarization only, -1/2 sum a E^2 for
  /// the field E of the permanent charges, as the polarization of the classical force field: a cheaper model for
  /// screening, and not the MBX potential.
  bool mbxMutualInduction{true};
  /// What the input asks for, if it does: a binary restart holds the stored model to it. Not archived.
  std::optional<bool> mbxMutualInductionInput{};
  /// Delayed acceptance: a move is first tested on the classical force field, and the MBX energy is evaluated only
  /// for the moves that pass (the second test makes the product exact for the sampled energy). Without it every
  /// trial is tested once, on the sampled energy.
  bool mbxDelayedAcceptance{true};
  /// What the input asks for, if it does: a binary restart keeps the stored choice otherwise. Not archived.
  std::optional<bool> mbxDelayedAcceptanceInput{};
  std::optional<bool> mbxVolumeDelayedAcceptance{};
  /// The moves the second test of the delayed acceptance saw (0) and accepted (1).
  std::array<std::array<std::size_t, 2>, std::to_underlying(Move::Types::Count)> mbxAcceptance{};
  /// The MBX systems, energies and host field of the last configurations. A cache, hence mutable and not archived:
  /// every evaluation passes the settings, the host and the molecules, and gets the same energy from an empty one.
  mutable MBXEngine mbx{};
  /// One persistent engine per strained endpoint of the isotropic GPU virial. Each keeps its settings, MBX slots and
  /// local cluster caches between pressure samples. A copy or assignment never shares an engine: it starts empty.
  struct MBXPressureProbes
  {
    std::array<std::unique_ptr<MBXEngine>, 2> side{};
    MBXPressureProbes() = default;
    MBXPressureProbes(const MBXPressureProbes&) noexcept {}
    MBXPressureProbes& operator=(const MBXPressureProbes&) noexcept
    {
      side = {};
      return *this;
    }
    MBXPressureProbes(MBXPressureProbes&&) noexcept = default;
    MBXPressureProbes& operator=(MBXPressureProbes&&) noexcept = default;
  };
  mutable MBXPressureProbes mbxPressureProbes{};
  void setMBXPerformanceTracking(bool enabled) const { mbx.performanceTracking = enabled; }
  bool writeEnergyLog{false};
  bool computeZeroLoadingHeatOfAdsorption{false};
  void refreshMBXFrameworkEnergy();
  void validateMBXMonteCarloConfiguration(bool transitionMatrixDriver = false) const;
  static bool mbxAvailable() { return MBXEngine::available(); }
  bool usesMBX() const { return !mbxSettings.empty(); }
  [[nodiscard]] bool mbxPolarizationEnabled() const;
  double waterDeformationDifference(std::span<const Atom> trial, std::span<const Atom> current) const;
  /// Throws when one of 'systems' uses MBX: for the drivers whose exchanges and estimators take the classical
  /// energy (the input reader refuses them; a system handed over through the library did not pass it).
  static void requireWithoutMBX(std::span<const System> systems, std::string_view driver);
  void configureMBX(const std::string& path);
  /// Returns the text of the MBX settings with the values of mbxSettingOverrides. Without such a value the
  /// text stays unchanged.
  std::string mbxSettingsWithOverrides(std::string settings) const;
  /// Throws when a requested value differs from the value in mbxSettings. A binary restart uses this check.
  void requireMBXSettingOverrides(const MBXSettingOverrides& requested) const;
  void validateMBX() const;
  void validateMBXComponentDefinitions(bool allowFlexible = false) const;
  void validateMBXMinimization() const;
  void prepareMBXMinimizationMeshes();
  std::string mbxMinimizationMeshesJSON() const;
  /// Full MBX energy, atomic gradients and optional affine strain derivative in RASPA units.
  /// Overwrites the guest atom gradients. Unlike the rigid-MC target, includes monomer deformation.
  double mbxMinimizationEnergyGradient(double3x3* strainDerivative = nullptr);
  /// The cell and the charges of the fixed framework, as MBX takes them.
  MBXEngine::Host mbxHost() const;
  /// The molecules of 'atoms' (those of the system, in its order) as MBX takes them. With 'replacedMolecule' that
  /// molecule of 'component' is left out and 'trial' takes its place; a trial alone stands behind the last molecule
  /// of 'component', where an insertion puts it.
  MBXEngine::Configuration mbxConfiguration(std::span<const Atom> atoms, std::size_t component = 0,
                                            std::optional<std::size_t> replacedMolecule = {},
                                            std::span<const Atom> trial = {}) const;
  /// (with 'directPolarizationOnly' the energy without mutual induction, whatever the system samples)
  double mbxEnergy(std::size_t component = 0, std::optional<std::size_t> replacedMolecule = {},
                   std::span<const Atom> trial = {}, std::array<double, 7>* terms = nullptr,
                   bool directPolarizationOnly = false) const;
  // This exact reference is confined to a single synchronous MC move loop.
  bool beginMBXTrialWindow() const;
  bool endMBXTrialWindow() const;
  /// Accepted-state warm-start key of one exact evaluation: content keys of the parent MC state and of the
  /// evaluated configuration, the parent molecule count, and the removed (parent index) and added molecule.
  struct MBXWarmKey
  {
    std::uint64_t parent{}, token{};
    int parentMolecules{-1}, removed{-1}, added{-1};
  };
  double mbxEnergyPrepared(std::size_t component, std::optional<std::size_t> replacedMolecule,
                           std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly,
                           const MBXEngine::Host* host, const MBXEngine::Configuration* next,
                           const MBXWarmKey* warm = nullptr) const;

  /// The direct polarization of the configuration in kcal/mol: the induced energy of dipoles that follow the field
  /// of the permanent charges alone. The induced energy of MBX minus this is the mutual induction.
  [[nodiscard]] double mbxDirectPolarization() const;
  /// Water ESP has no analytic tensor. Its scalar pressure is automatic, including for rigid water.
  [[nodiscard]] bool usesIsotropicMBXPressure() const noexcept
  {
    return mbxGPUFlexibleWaterPressureVirial || mbxGPURigidWaterPressureVirial || mbxMCAcceleration.gpuWaterESP;
  }
  [[nodiscard]] bool hasMolecularPressure() const
  {
    return !usesMBX() ||
           (!(framework && framework->rigid) && (mbxMutualInduction || MBXEngine::gradientsWithoutMutualInduction()));
  }
  [[nodiscard]] std::string mbxPressureEstimator() const;
  [[nodiscard]] std::string mbxEffectiveTwoBodyRoute() const;
  [[nodiscard]] nlohmann::json jsonMBXW512Diagnostics(const MBXEngine::Statistics& stats,
                                                      const MBXPressureDiagnostics& pressureStats) const;
  [[nodiscard]] std::string formatMBXW512Diagnostics(std::string_view label, const MBXEngine::Statistics& stats,
                                                     const MBXPressureDiagnostics& pressureStats) const;
  /// The MBX energy of the molecules at 'moleculeAtoms'; its gradients are added to 'moleculeDynamics' and its
  /// strain derivative to '*strainDerivative'.
  RunningEnergy mbxGradients(std::span<const Atom> moleculeAtoms, std::span<AtomDynamics> moleculeDynamics,
                             double3x3* strainDerivative = nullptr) const;
  /// The classical force field of the terms MBX leaves in place: the van der Waals energy of the molecules with the
  /// framework. The charges and the interactions between the molecules are those of MBX.
  ForceField mbxRetainedForceField() const;
  RunningEnergy mbxTrialDifference(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                   std::span<const Atom> trial, const RunningEnergy& shortRange,
                                   std::array<double, 7>* terms = nullptr, std::string* deferredRow = nullptr) const;
  /// Whether the transition matrix records the acceptance of this swap move: it is then tested once, with the MBX
  /// difference folded into its acceptance probability, so that the recorded probability is that of the sampled
  /// energy.
  [[nodiscard]] bool mbxFoldsSwap(Move::Types move, std::size_t component) const
  {
    return usesMBX() && (move == Move::Types::Swap || move == Move::Types::SwapCBMC) && tmmc.doTMMC &&
           (tmmc.joint || tmmcTracks(component));
  }
  /// Whether 'move' of 'component' is tested once, on the sampled energy, instead of first on the classical one.
  /// The moves inside a polarization block are: the block is the delayed acceptance there, with MBX without
  /// induction as its first test.
  [[nodiscard]] bool mbxSingleTest(Move::Types move, std::size_t component) const
  {
    return usesMBX() && !mbxBlockClassicalActive &&
           (!mbxDelayedAcceptance || mbxBlockSurrogate || mbxFoldsSwap(move, component));
  }
  /// The second test of a move of 'component' that the classical force field accepted on
  /// exp(-beta 'classicalEnergyDifference'): it accepts with min(1, exp(-beta (dU_sampled - dU_classical))), which
  /// makes the product exact for the sampled energy. On acceptance 'energyDifference' becomes the sampled
  /// difference (the running energies are those of the sampled energy) and '*acceptanceProbability' is multiplied
  /// by the probability of this test. True without MBX and for a move that was tested once ('mbxSingleTest').
  bool acceptMBX(RandomNumber& random, Move::Types move, std::size_t component,
                 std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                 const RunningEnergy& shortRange, double classicalEnergyDifference, RunningEnergy& energyDifference,
                 std::array<double, 7>* terms = nullptr, double* acceptanceProbability = nullptr);
  /// The classical energy of the configuration, in full: the state the moves are proposed with.
  RunningEnergy computeClassicalEnergies(bool* overlap = nullptr);
  /// The sampled energy of the configuration, the classical overlap test of the framework included.
  RunningEnergy computeMBXEnergies(bool* overlap = nullptr, std::span<double> mbxEnergyTerms = {});
  std::string writeMBXStatistics() const;

  double temperature{300.0};
  double pressure{1e4};
  double input_pressure{1e4};
  double3 pressureTensorDiagonal{1e4, 1e4, 1e4};
  double3 input_pressureTensorDiagonal{1e4, 1e4, 1e4};
  double beta{1.0 / (Units::KB * 300.0)};
  CellMinimizationType cellMinimizationType{CellMinimizationType::Fixed};
  MonoclinicAngleType monoclinicAngleType{MonoclinicAngleType::Beta};

  double heliumVoidFraction{0.29};

  std::size_t numberOfFrameworks{0};
  std::size_t numberOfFrameworkAtoms{0};
  std::size_t numberOfRigidFrameworkAtoms{0};

  std::optional<Framework> framework;
  std::vector<Component> components;

  EquationOfState equationOfState;
  MolecularDynamicsEnsemble molecularDynamicsEnsemble{MolecularDynamicsEnsemble::NVE};
  std::optional<Thermostat> thermostat;
  std::optional<Thermobarostat> thermobarostat;

  LoadingData loadings;

  std::vector<std::size_t> swappableComponents{};
  std::vector<std::size_t> initialNumberOfMolecules{};

  // total # of molecules per component (include fractional molecules)
  std::vector<std::size_t> numberOfMoleculesPerComponent{};

  // # integer molecules
  std::vector<std::size_t> numberOfIntegerMoleculesPerComponent{};

  // # fractional molecules
  std::vector<std::size_t> numberOfFractionalMoleculesPerComponent{};

  // # fractional molecules for CFCMC grand-canonical or CFCMC Widom
  std::vector<std::size_t> numberOfGCFractionalMoleculesPerComponent_CFCMC{};

  // no longer allocated (the CB/CFCMC swap shares the molecule of the CFCMC swap); kept for the restart files
  std::vector<std::size_t> numberOfPairGCFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for ion-pair insertion/deletion CFCMC (PairSwapCFCMC)
  std::vector<std::size_t> numberOfPairSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for ion-pair insertion/deletion CB/CFCMC (PairSwapCBCFCMC)
  std::vector<std::size_t> numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for group insertion/deletion CFCMC (GroupSwapCFCMC); a component may hold
  // more than one slot when it occurs multiple times in a group (e.g. two Cl of CaCl2)
  std::vector<std::size_t> numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for group insertion/deletion CB/CFCMC (GroupSwapCBCFCMC)
  std::vector<std::size_t> numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for GibbsSwapCFCMC / GibbsSwapCBCFCMC
  std::vector<std::size_t> numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for GibbsConventionalCFCMC
  std::vector<std::size_t> numberOfGibbsFractionalMoleculesPerComponent_CFCMC{};

  // # parallel-reaction fractional molecules (ReactionConventionalCFCMC)
  std::vector<std::size_t> numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC{};

  // # serial-reaction fractional molecules (ReactionCFCMC)
  std::vector<std::size_t> numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC{};

  // # reactant fractional molecules for all reactions using CFCMC
  std::vector<std::vector<std::size_t>> numberOfReactionFractionalMoleculesPerComponent_CFCMC{};

  std::vector<double> idealGasEnergiesPerComponent{};

  ForceField forceField;
  bool hasExternalField{true};

  /// Non-serialized energy-output state. Copying a System deliberately
  /// leaves the copy unbound so scratch/replica copies never share an open file;
  /// moving a System transfers ownership of the stream.
  struct EnergyTermsLogSink
  {
    std::unique_ptr<std::ofstream> numerical{};
    std::string numericalPath{};
    std::string_view phase{"other"};
    std::size_t cycle{}, step{}, pcgTrials{}, rows{}, compared{}, flips{};
    std::unique_ptr<std::ofstream> stream{};
    std::string filePath{};
    bool headerWritten{false};
    std::unique_ptr<std::ofstream> widomStream{};
    std::string widomFilePath{};
    bool widomHeaderWritten{false};

    EnergyTermsLogSink() = default;
    EnergyTermsLogSink(const EnergyTermsLogSink&) noexcept {}
    EnergyTermsLogSink& operator=(const EnergyTermsLogSink&) noexcept
    {
      numerical.reset();
      numericalPath.clear();
      phase = "other";
      cycle = step = pcgTrials = rows = compared = flips = 0;
      stream.reset();
      filePath.clear();
      headerWritten = false;
      widomStream.reset();
      widomFilePath.clear();
      widomHeaderWritten = false;
      return *this;
    }
    EnergyTermsLogSink(EnergyTermsLogSink&&) noexcept = default;
    EnergyTermsLogSink& operator=(EnergyTermsLogSink&&) noexcept = default;
  };
  mutable EnergyTermsLogSink energyTermsLogSink{};
  mutable std::size_t retainedCacheCheckpointWrites{};
  std::size_t acceptedLogSnapshotFlushes{};

  std::vector<std::vector<std::size_t>> numberOfPseudoAtoms;
  std::vector<std::size_t> totalNumberOfPseudoAtoms;

  // Brick-CFCMC-style aggregated van der Waals tail-correction accounting.
  // effectiveNumberOfPseudoAtomsVDW[type] = sum over all molecule atoms of that type of scalingVDW
  // (integer atoms contribute 1, fractional atoms contribute their lambda-scaled scalingVDW).
  std::vector<double> effectiveNumberOfPseudoAtomsVDW;
  // Per dU/dlambda group (0-based index = groupId - 1), the number of molecule atoms of each type
  // that belong to that group; used to reconstruct the tail dU/dlambda contribution.
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> fractionalPseudoAtomCountsPerGroup;

  std::size_t translationalCenterOfMassConstraint{};
  std::size_t translationalDegreesOfFreedom{};
  std::size_t rotationalDegreesOfFreedom{};

  std::optional<double> frameworkMass() const;

  double timeStep{0.0005};

  SimulationBox simulationBox;
  // Reference cell h_0 of the constant-stress enthalpy sampled by the anisotropic volume move: the box the
  // system was constructed with. Only the deviatoric part of the imposed pressure tensor refers to it
  // (see 'MC_Moves::anisotropicPressureWork'); a hydrostatic pressure tensor does not depend on it.
  SimulationBox referenceSimulationBox;
  /// Per component: whether this box holds the fractional molecule of the serial Gibbs CFCMC swaps of that
  /// component (the other box of the pair then holds a switched-off placeholder, 'lambda = 0'). Each component has
  /// its own entry: a transfer of the fractional molecule of one component leaves those of the others where they
  /// are. (One flag for the whole box made the fractional molecules of the other components follow, switched on
  /// in place at the position of a placeholder; that position is no coordinate of the state -- it is a copy of
  /// the other box's -- and the volume moves and the transfer then aimed at different distributions.) One for
  /// every component of a box that does not take part in a serial Gibbs CFCMC swap.
  std::vector<std::uint8_t> containsTheFractionalMoleculeOfComponent;
  /// Sets the entry of every component (see 'containsTheFractionalMoleculeOfComponent').
  void setContainsTheFractionalMolecules(bool value)
  {
    containsTheFractionalMoleculeOfComponent.assign(components.size(), value ? std::uint8_t{1} : std::uint8_t{0});
  }
  /// Whether this box holds the serial Gibbs CFCMC fractional molecule of 'componentId' (true without an entry).
  bool containsTheFractionalMolecule(std::size_t componentId) const
  {
    return componentId >= containsTheFractionalMoleculeOfComponent.size() ||
           containsTheFractionalMoleculeOfComponent[componentId] != 0;
  }

  // A contiguous list of adsorbate atoms per component for easy and fast looping
  // The atoms-order is defined as increasing per component and molecule.
  // Because the number of atoms is fixed per component it is easy to access the n-th molecule
  std::vector<Atom> atomData;
  // Cold per-atom molecular-dynamics fields (velocity, gradient), stored parallel to atomData with
  // identical length and indexing. Split out of Atom to keep Atom a single 64-byte cache line so the
  // energy inner loops touch only the bytes they need.
  std::vector<AtomDynamics> atomDynamics;
  // A persistent name for every atom of 'atomData', parallel to it, for clients that address atoms across the
  // insertions and deletions of a run. A tag never changes for the life of its atom: an insertion takes the lowest
  // free tags, or new ones above the highest in use; a deletion frees the tags; an exchange within the system and
  // a replica exchange move the tags with their atoms; an exchange with another system leaves them with the slot;
  // a new framework or a restart file without tags numbers the atoms afresh in storage order. The framework
  // atoms, never deleted, keep their tags for the whole run. Without deletions the tags are the storage indices.
  std::vector<std::uint32_t> atomTags;
  // The storage index of the atom holding each tag, 'noAtom' for a free tag; exactly as long as the highest tag
  // in use plus one, so it is bounded by the largest atom count the system has held.
  std::vector<std::uint32_t> atomIndexOfTag;
  /// A lower bound of the lowest free tag of 'atomIndexOfTag' (every slot below it is in use): the search of an
  /// insertion starts here instead of at zero. Not persisted; zero is always a valid bound.
  std::size_t lowestFreeTagBound{0};
  static constexpr std::uint32_t noAtom = std::numeric_limits<std::uint32_t>::max();
  std::vector<Molecule> moleculeData;
  // Rigid-body state of every rigid group of every semi-flexible molecule, in molecule order
  // (each molecule contributes 'component.numberOfRigidGroups()' consecutive entries). Empty when
  // no semi-flexible molecules are present. Maintained during molecular dynamics; derived from the
  // atom positions at the molecular-dynamics/hybrid-Monte-Carlo boundary via 'initializeGroupData'.
  std::vector<GroupState> groupData;
  // Rigid-body state of every Rigid framework group (separate from molecule groupData).
  std::vector<GroupState> frameworkGroupData;
  std::vector<double> electricPotential;
  std::vector<double3> electricField;
  std::vector<double3> electricFieldNew;

  /// The conserved (extended-system) energy after the last MD step.
  double conservedEnergy{};
  /// The reference of the drift report: the conserved energy at the start of the stage, shifted by the work
  /// of the polymer force ramps (see 'accountConservedEnergy'), so that the drift is the integration error only.
  double referenceEnergy{};
  /// Sum over the steps of the stage of the relative drift |E - E_ref| / E_ref ("Average drift" per step).
  double accumulatedDrift{};
  /// The work of the polymer force ramps in the stage: the change of the conserved energy over the steps in
  /// which a ramp is active, plus the jump of the potential at each topology change (the model's heat of
  /// reaction, removed by the thermostat). Excluded from the drift.
  double polymerRampWork{};
  /// The part of 'polymerRampWork' that is the jump of the potential at the topology changes themselves (the
  /// terms a reaction changes without a ramp: the non-bonded parameters of the retyped atoms).
  double polymerReactionJumps{};
  /// Whether a polymer ramp was active in the previous step (the step that ends a ramp still changes lambda).
  bool polymerRampWasActive{false};
  RunningEnergy rigidEnergies;
  RunningEnergy runningEnergies;

  double3x3 currentExcessPressureTensor;
  EnergyStatus currentEnergyStatus;

  std::size_t numberOfHybridMCSteps{10};
  /// The hybrid MC move integrates its trajectory with the spatial-decomposition force engine (the MD engine:
  /// cell lists, particle-mesh Ewald, threads) when the engine covers the system ('HybridMCUseForceEngine'); the
  /// acceptance uses the exact energies either way. The settings are those of the MD engine ('NumberOfThreads',
  /// 'VerletSkin', 'PPPMMeshSpacing', ...).
  bool hybridMCUseForceEngine{true};
  SpatialDecompositionSettings forceEngineSettings{};
  /// The engine kept between hybrid MC moves (type-erased: the engine module depends on this one). Not archived;
  /// shared between copies of a system, which the move detects and rebuilds.
  std::shared_ptr<void> hybridMCForceEngine{};

  /// The device the multiple-try CBMC moves (SwapMultiTrialCBMC, ReinsertionMultiTrialCBMC,
  /// GibbsSwapMultiTrialCBMC) grow their trial molecules on ('CBMCDevice' in the input; CPU: the host grower). A
  /// device grows rigid molecules in single precision as a proposal and the host re-evaluates the selected one in
  /// double (see cbmc_multi_trial_device); components it does not cover are grown on the host. Not archived.
  PairDevice cbmcDevice{PairDevice::CPU};

  std::vector<std::complex<double>> eik_xy{};
  std::vector<std::complex<double>> eik_x{};
  std::vector<std::complex<double>> eik_y{};
  std::vector<std::complex<double>> eik_z{};
  EwaldStructureFactor storedEik{};
  EwaldStructureFactor fixedFrameworkStoredEik{};
  EwaldStructureFactor trialEik{};
  double CoulombicFourierEnergySingleIon{0.0};
  /// Net charge of the system as the Ewald net-charge correction sees it: the framework charge plus the
  /// Coulomb-scaled charge sum(scalingCoulomb * charge) of the molecule atoms (a fractional molecule counts with
  /// its scaled charge). Maintained incrementally by the molecule insertions and deletions and rebuilt from the
  /// atoms by 'computeTailCorrectionCounts' (every accepted scaling change calls it).
  double netCharge{0.0};
  double netChargeFramework{0.0};
  double netChargeAdsorbates{0.0};
  std::vector<double> netChargePerComponent;

  MCMoveProbabilities mc_moves_probabilities;
  MCMoveStatistics mc_moves_statistics;
  MCMoveCpuTime mc_moves_cputime;

  Reactions reactions;
  TransitionMatrix tmmc;

  /// Cross-links: inter-molecular bonds between the reactive sites of the components, with their
  /// bond types. Owned and mutated by the system (topology moves, renumbering on molecule deletion).
  CrossLinkTable crossLinks;

  /// Polymer bonds formed by the chain-growth polymerization of the 'Polymerization' driver (irreversible
  /// inter-molecular bonds with the full bonded topology of the product; see PolymerLinkTable).
  PolymerLinkTable polymerLinks;

  // property measurements
  PropertyEnergy averageEnergies;
  PropertyLoading averageLoadings;
  PropertyEnthalpy averageEnthalpiesOfAdsorption;
  PropertyPartialMolarProperties averagePartialMolarProperties;
  PropertyTemperature averageTemperature;
  PropertyTemperature averageTranslationalTemperature;
  PropertyTemperature averageRotationalTemperature;
  PropertyPressure averagePressure;
  PropertySimulationBox averageSimulationBox;
  std::optional<PropertyElasticConstantsFluctuation> propertyElasticConstantsFluctuation;
  std::size_t elasticConstantsSampleEvery{100};

  std::optional<SampleMovie> samplePDBMovie;

  std::optional<PropertyConventionalRadialDistributionFunction> propertyConventionalRadialDistributionFunction;
  std::optional<PropertyRadialDistributionFunction> propertyRadialDistributionFunction;
  std::optional<PropertyDensityGrid> propertyDensityGrid;
  std::optional<PropertyEnergyHistogram> averageEnergyHistogram;
  std::optional<PropertyNumberOfMoleculesHistogram> averageNumberOfMoleculesHistogram;
  std::optional<PropertyMoleculeProperties> propertyMoleculeProperties;
  std::optional<PropertyMoleculeShape> propertyMoleculeShape;
  std::optional<PropertyMoleculeBackbone> propertyMoleculeBackbone;
  std::optional<PropertyMeanSquaredDisplacement> propertyMSD;
  std::optional<PropertyVelocityAutoCorrelationFunction> propertyVACF;
  std::optional<PropertyEndToEndAutoCorrelationFunction> propertyEndToEndACF;
  /// Waiting times of the living radicals of a polymerization ('ComputeRadicalWaitingTimes'); the samples are
  /// added by the Polymerization driver at the reactions.
  std::optional<PropertyRadicalWaitingTimes> propertyRadicalWaitingTimes;
  /// Size and shape of the chains of a polymerization per chain length ('ComputePolymerChains'); sampled by the
  /// Polymerization driver.
  std::optional<PropertyPolymerChains> propertyPolymerChains;
  std::optional<WriteLammpsData> writeLammpsData;

  std::optional<PropertyNumberOfMoleculesEvolution> propertyNumberOfMoleculesEvolution;
  std::optional<PropertyVolumeEvolution> propertyVolumeEvolution;
  std::optional<PropertyConservedEnergyEvolution> propertyConservedEnergyEvolution;

  // Breakthrough settings
  std::size_t columnNumberOfGridPoints{100};
  double columnTotalPressure{1e5};
  double columnPressureGradient{0.0};
  double columnVoidFraction{0.4};
  double columnParticleDensity{1000};
  double columnEntranceVelocity{0.1};
  double columnLength{0.3};
  double columnTimeStep{0.0005};
  std::size_t columnNumberOfTimeSteps{0};
  bool columnAutoNumberOfTimeSteps{true};

  std::vector<std::optional<InterpolationEnergyGrid>> interpolationGrids;
  std::optional<InterpolationEnergyGrid> externalFieldInterpolationGrid;

  // Fractional molecules per component are stored in Move::Types enum order, then integer molecules.
  // Regions: SwapCFCMC (GC) -> SwapCBCFCMC (pair) -> PairSwapCFCMC -> PairSwapCBCFCMC -> GroupSwapCFCMC ->
  //          GroupSwapCBCFCMC -> GibbsSwapCFCMC -> ReactionConventionalCFCMC -> ReactionCFCMC ->
  //          GibbsConventionalCFCMC
  [[nodiscard]] std::size_t indexOfGCFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairGCFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfParallelReactionFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfSerialReactionFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  /// The serial-reaction fractional molecules of a component that are present (the active side of each
  /// serial reaction); the Gibbs-conventional region starts after them.
  [[nodiscard]] std::size_t numberOfPresentSerialReactionFractionalMolecules(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept
  {
    return indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(selectedComponent);
  }
  [[nodiscard]] std::size_t indexOfFractionalMoleculeForMove(Move::Types move, std::size_t selectedComponent,
                                                             std::size_t subIndex = 0) const noexcept;
  [[nodiscard]] std::size_t parallelReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                                    bool isProduct,
                                                                    std::size_t localIndex) const noexcept;
  [[nodiscard]] std::size_t serialReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                                  std::size_t localIndex) const noexcept;

  void addComponent(const Component&& component) noexcept(false);

  void createFrameworks();
  /// Marks the pseudo atoms of the framework atoms as framework types (and no others), which selects the cut-off of
  /// their pairs in ForceField::cutOffVDW: the shifts, switching constants and tail corrections then follow the
  /// cut-off at which the pairs with the framework are truncated. Refuses a type that is both in the framework and
  /// in a component when the framework and molecule cut-offs differ: one set of pair constants can not hold both.
  void assignFrameworkPseudoAtoms();
  void createInitialMolecules(const std::vector<std::vector<double3>>& initialPositions);

  /**
   * \brief Retargets this system in place to a different framework and simulation box.
   *
   * Reinitializes all framework-dependent state (framework atoms and per-atom dynamics/field buffers,
   * framework atom counts, net charges, flexible-framework degrees of freedom, pseudo-atom counts, Ewald
   * parameters, and the rigid reciprocal-space precompute) so an existing System can be reused for a new
   * framework and cell without going through the full constructor. This is the single-object equivalent of
   * the constructor's framework setup. Any guest-molecule atoms (the storage after the framework prefix) are
   * preserved; because their positions are expressed in the previous cell, callers that also change the box
   * (e.g. reduction to a primitive cell for phonon dispersion) should apply this to a framework-only system
   * or a copy so the retained conventional-cell system is not disturbed.
   *
   * \param newFramework New framework whose atoms and intramolecular potentials replace the current ones.
   * \param newSimulationBox Simulation box associated with \p newFramework.
   */
  void rebuildForFramework(const Framework& newFramework, const SimulationBox& newSimulationBox);

  void checkCartesianPositions();

  /**
   * \brief Starts the conserved-energy bookkeeping of an MD stage from 'runningEnergies'.
   *
   * Sets the drift reference and the current conserved energy, and clears the ramp-work sum.
   */
  void resetConservedEnergyBookkeeping();

  /**
   * \brief Conserved-energy bookkeeping after an MD step ('runningEnergies' holds the energies of the step).
   *
   * The change of the conserved energy over a step in which a polymer force ramp is active (or that ends one)
   * is the work of the time-dependent Hamiltonian, not integration error: it is added to 'polymerRampWork' and
   * to the drift reference, so that 'conservedEnergy - referenceEnergy' stays the integration drift across
   * the reactions. The integration error of the ramp steps themselves is attributed to the ramp work (a few
   * K per ramp against the 1e4-1e5 K a ramp injects). The relative drift of the step is accumulated for the
   * "Average drift".
   */
  void accountConservedEnergy();

  /**
   * \brief Accounts a jump of the conserved energy at a topology change (a reaction) as polymer ramp work.
   *
   * 'runningEnergies' holds the energies of the new topology; the jump against the previous value of
   * 'conservedEnergy' shifts the drift reference.
   */
  void accountTopologyChange();

  void precomputeTotalRigidEnergy() noexcept;
  /// Rebuilds the stored Ewald structure factors (and, with polarization, the stored electric field) from the
  /// current positions and box. Needed before an incremental Monte Carlo move that follows a phase that moved
  /// the atoms without maintaining them: the integrators fill 'trialEik' only.
  void refreshStoredEwaldStructureFactors() noexcept;
  /// Whether a sphere of the given radius (the maximum pair or group distance) fits the box under the minimum
  /// image: 2 R <= the smallest perpendicular width. The pair and group moves place a partner in the sphere and
  /// count partners by minimum image; in a smaller box the two no longer describe the same set, in either
  /// direction, so the moves are not performed there (refused at the start, see 'checkPairAndGroupDistances').
  [[nodiscard]] bool pairSphereFitsBox(double radius) const noexcept
  {
    const double3 widths = simulationBox.perpendicularWidths();
    return 2.0 * radius <= std::min({widths.x, widths.y, widths.z});
  }
  /// The largest maximum pair or group distance among the components with a pair or group move (zero without).
  [[nodiscard]] double largestPairOrGroupDistance() const noexcept;
  /// Throws when a maximum pair or group distance of a component with such a move does not fit the box.
  void checkPairAndGroupDistances() const;
  /// Throws when the cell is narrower than twice a cut-off that the energies of the molecules take by minimum image:
  /// the molecule-molecule and framework-molecule van der Waals cut-offs and the Coulomb cut-off, unless automatic.
  /// The interactions of a framework with itself are not checked, they are listed over the periodic images in a
  /// narrow cell (a flexible framework minimized in a single unit cell); a system without components has no others.
  void checkMinimumImageCutOffs() const;

  /// Whether molecular dynamics conserves a total momentum that can be removed from the velocities (with its three
  /// degrees of freedom): more than one mobile entity, no lab-fixed framework atoms and no external field.
  [[nodiscard]] bool conservesCenterOfMassMomentum() const noexcept;

  /// Sets the degrees of freedom to those of the mobile framework atoms and of the molecules present, as the
  /// constructor and the insertions and deletions keep them, and passes them on to the thermostat when they
  /// changed. For a system read from a restart file: its components are rebuilt on reading and may count
  /// differently from the file (the distance constraints of FIXED bonds take degrees of freedom off that a file
  /// of before them still has in its totals).
  void reconcileDegreesOfFreedom();

  /// The atomic velocities read next to the positions of a restart file ('"Velocities"' of 'RestartFileName'), per
  /// component for the molecules read from that file, molecule after molecule [Angstrom/ps]. Molecular dynamics
  /// starts from them (see 'applyInitialVelocities'); empty for a component without them.
  std::vector<std::vector<double3>> initialVelocities{};

  /// Gives the molecules read from the restart file the velocities read with them, after the velocities of all
  /// molecules were drawn: molecules created next to them keep the drawn ones. The velocities are used once.
  /// Returns whether any velocity was set. The group data and the Cartesian positions must be current.
  bool applyInitialVelocities();

  /// Throws when molecular dynamics cannot hold the FIXED terms of a component as constraints (see
  /// 'Component::distanceConstraints'), or when constrained molecules meet something that needs the atomic virial,
  /// which leaves the constraint forces out: atomic barostat coupling, the stress-fluctuation elastic constants.
  void requireSupportedDynamicsConstraints() const;
  /// The framework part of 'requireSupportedDynamicsConstraints' (also the limits of a hybrid MC trajectory).
  void requireSupportedFrameworkDynamicsConstraints() const;
  /// Sets the translational centre-of-mass constraint of the system and its thermostat accordingly.
  void updateCenterOfMassConstraint() noexcept;
  void precomputeTotalGradients() noexcept;
  /// Framework-molecule and molecule-molecule VDW tail corrections (energy and dU/dlambda) of the current
  /// configuration, evaluated from aggregated per-type counts (O(N)). The gradient routines do not include them.
  RunningEnergy computeTailCorrectionEnergies() const noexcept;
  /// The total energy of the configuration. With 'overlap' the pairs are tested as the moves of a single molecule
  /// test them (a molecule-molecule or framework-molecule van der Waals pair above the overlap criterion, an atom
  /// outside the confining geometry of an external field) and '*overlap' is set when one is found; the energy
  /// returned is then not a total (the kernels stop at the pair). '*overlap' is never cleared.
  RunningEnergy computeTotalEnergies(bool* overlap = nullptr, std::span<double> mbxEnergyTerms = {});
  RunningEnergy computeTotalEnergies(std::span<double> mbxEnergyTerms) { return computeTotalEnergies(nullptr, mbxEnergyTerms); }
  RunningEnergy computePolarizationEnergy() noexcept;
  RunningEnergy computeTotalGradients() noexcept;
  void computeTotalElectrostaticPotential() noexcept;

  /**
   * \brief Change of the cross-link energy when molecule 'selectedMolecule' of 'selectedComponent'
   *        takes the positions 'newAtoms' instead of its current positions 'oldAtoms'.
   *
   * Returns zero when the system has no cross-links or the molecule carries none, so coordinate
   * moves can add it unconditionally to their energy difference before the acceptance test.
   */
  RunningEnergy crossLinkEnergyDifference(std::size_t selectedComponent, std::size_t selectedMolecule,
                                          std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms) const;

  /// Whether the trial conformation 'trialAtoms' (the whole molecule, local atom order) of a cross-linked molecule
  /// stands above the overlap criterion with an atom of another molecule, the pairs its links exclude passed by.
  /// False for an unlinked molecule, whose moves test the wall in their pair sums.
  bool crossLinkedMoleculeOverlaps(std::size_t selectedComponent, std::size_t selectedMolecule,
                                   std::span<const Atom> trialAtoms) const;

  /// Cross-link energy of the current configuration (all links), in the given box.
  RunningEnergy computeCrossLinkEnergy(const SimulationBox& box, std::span<const Atom> moleculeAtoms) const;

  /// The atoms of the molecule that currently carry a cross-link (sorted, unique); empty when unlinked.
  std::vector<std::size_t> crossLinkedSiteAtoms(std::size_t selectedComponent, std::size_t selectedMolecule) const;

  /// The cross-links of the molecule as tethers for a CBMC regrowth (see CrossLinkTether); empty when
  /// unlinked. The tethers freeze the partner positions, so they are valid for one move only.
  std::vector<CrossLinkTether> crossLinkTethers(std::size_t selectedComponent, std::size_t selectedMolecule) const;

  /**
   * \brief The placed set of a CBMC regrowth of a cross-linked molecule: its linked sites plus the
   *        given fixed atoms (sorted, unique). The linked sites stay in place, so the links are kept
   *        and only the rest of the molecule is regrown ('CBMC::FirstBeadScheme::AlreadyPlaced').
   *
   * std::nullopt when nothing would be regrown (every atom is a linked site or fixed).
   */
  std::optional<std::vector<std::size_t>> crossLinkRegrowthPlacedSet(std::size_t selectedComponent,
                                                                     std::size_t selectedMolecule,
                                                                     std::span<const std::size_t> fixedAtoms = {}) const;
  void computeTotalElectricField() noexcept;

  std::size_t randomFramework(RandomNumber& random)
  {
    return std::size_t(random.uniform() * static_cast<double>(numberOfFrameworks));
  }
  /// A component for the next Monte Carlo step, uniform over the components that have at least one move (a step
  /// spent on an immobile species, one without any move, would be a no-op). Uniform over all when none has a move.
  std::size_t randomComponent(RandomNumber& random)
  {
    const auto hasMoves = [](const Component& component)
    { return std::ranges::any_of(component.mc_moves_probabilities.probabilities, [](double p) { return p > 0.0; }); };
    const std::size_t numberOfMovable = static_cast<std::size_t>(std::ranges::count_if(components, hasMoves));
    if (numberOfMovable == 0) return std::size_t(random.uniform() * static_cast<double>(components.size()));
    std::size_t draw = std::size_t(random.uniform() * static_cast<double>(numberOfMovable));
    for (std::size_t i = 0; i != components.size(); ++i)
    {
      if (hasMoves(components[i]) && draw-- == 0) return i;
    }
    return components.size() - 1;
  }
  std::size_t numerOfAdsorbateComponents() { return components.size(); }
  /// The number of components of type Adsorbate (the cations are not counted).
  [[nodiscard]] std::size_t adsorbateComponentCount() const
  {
    std::size_t count = 0uz;
    for (const Component& component : components)
    {
      if (component.type == Component::Type::Adsorbate) ++count;
    }
    return count;
  }

  /// The change of the intramolecular Coulomb energy when molecules are rescaled in place (same positions, new
  /// Coulomb scaling: a CFCMC lambda change, a fractional molecule made whole or a whole one made fractional).
  /// For a flexible molecule the non-excluded intramolecular pairs carry the scaled exclusion kernel
  /// lambda_A lambda_B C q_A q_B K(r) (Potentials::intraMolecularCoulomb), which compensates the scaled pair the
  /// Ewald Fourier sum counts; the Fourier difference of such a move changes by the opposite amount, so a move
  /// that adds only that difference drifts in both terms. 'newAtoms' and 'oldAtoms' hold the same slots in the
  /// same order (several molecules are split by their molecule id); only a molecule whose positions are unchanged
  /// is rescaled in place and counted (a slot that receives another conformation, as in the Gibbs transfers, has
  /// its internal energies accounted by the move itself); zero for rigid molecules.
  /// The intramolecular Coulomb energy of 'atoms' at their own Coulomb scaling minus the intramolecular Coulomb
  /// energy the ideal-gas conformations of the conventional (non-CBMC) moves are Boltzmann samples of (see
  /// 'equilibratedIdealGasConformation'). A conformation drawn from exp(-beta U_ideal) and placed in the box with
  /// the kernel energy U_kernel(s) has this difference in the acceptance (and its inverse in the reverse deletion);
  /// the rest of its intramolecular energy cancels against the generation probability.
  ///
  /// With Ewald the kernel of a non-excluded pair is f C q_A q_B / r - s^2 C q_A q_B erf(alpha r)/r: the second term
  /// cancels the pair's share of the Fourier sum, which an isolated molecule does not have. The ideal-gas energy is
  /// therefore the bare f C q_A q_B / r, the kernel at zero scaling, and the difference is the compensation term
  /// itself, also for a whole molecule (s = 1). Referenced to the kernel at full coupling, the conformations were
  /// those of a molecule with alpha-dependent charges-in-a-background interactions: the acceptance was that of an
  /// ideal-gas partition function Z(alpha) instead of the molecule's own, a shift of the chemical potential that
  /// differs between two Gibbs boxes with different alpha.
  ///
  /// With the finite-cutoff methods (Wolf, damped shifted force, ...) the kernel at full coupling is the model's
  /// own energy of the isolated molecule (there is no Fourier sum that adds to it), and with the methods without
  /// corrections the kernel does not depend on the scaling: the reference is the kernel at full coupling.
  /// Zero without charges and for rigid molecules.
  ///
  /// The finite-cutoff methods give a molecule a second energy of its own, the self term of its charges and the
  /// completion of its excluded pairs ('isolatedChargeCorrectionEnergy'), which is there for a rigid molecule as
  /// for a flexible one. The box adds it with the Fourier difference of the move, at the scaling of the atoms; the
  /// isolated molecule has it at full coupling, and the conformations are drawn with it. So it is taken off here
  /// at full coupling: left in the acceptance, every insertion against a fugacity was favoured by its Boltzmann
  /// factor, and a rigid dipolar molecule in an empty box came to more than its ideal-gas density (water under
  /// the Wolf method by 4 per cent at 500 K with the default damping, and by the cube of the damping beyond).
  [[nodiscard]] double intraCoulombScalingEnergy(std::span<const Atom> atoms) const
  {
    if (!forceField.useCharge) return 0.0;
    const double referenceScaling = forceField.usesEwaldFourier() ? 0.0 : 1.0;
    std::vector<Atom> reference(atoms.begin(), atoms.end());
    for (Atom& atom : reference) atom.scalingCoulomb = referenceScaling;
    return intraCoulombRescaleDifference(atoms, reference).potentialEnergy() - isolatedChargeCorrectionEnergy(atoms);
  }

  /// The energy a finite-cutoff charge method gives the molecules in 'atoms' in isolation, at full coupling: the
  /// self term of their charges and the completion of their excluded pairs
  /// ('Interactions::isolatedRealSpaceChargeCorrectionEnergy'). It belongs to the ideal-gas molecule the fugacity
  /// of an open ensemble refers to: the growth of the isolated molecule weighs it, the conformations of the
  /// conventional moves are drawn with it, and a rigid molecule has its Boltzmann factor for an ideal-gas
  /// Rosenbluth weight. Zero with the Ewald summation and without charges.
  [[nodiscard]] double isolatedChargeCorrectionEnergy(std::span<const Atom> atoms) const;

  /// The logarithm of the ideal-gas weight a finite-cutoff charge method gives a molecule of one conformation (a
  /// rigid or single-site component) in this box, -beta 'isolatedChargeCorrectionEnergy': what an insertion into
  /// the box divides by and a deletion multiplies by. Within one box it is the computed ideal-gas Rosenbluth
  /// weight of such a component; the Gibbs transfers leave the ideal-gas weights out because they cancel between
  /// the boxes, and this part does not cancel when the boxes have different Coulomb cut-offs (the default, an
  /// automatic cut-off, follows each box). Zero for a flexible molecule, with the Ewald summation and without
  /// charges.
  [[nodiscard]] double logIsolatedChargeWeightOfRigidComponent(std::size_t componentId) const;

  /// The intramolecular Coulomb kernel energy of a conformation of component 'componentId' at full coupling minus
  /// its ideal-gas (bare) intramolecular Coulomb energy: the Ewald compensation -C q_A q_B erf(alpha r)/r summed over
  /// the non-excluded pairs inside the cutoff. Zero unless the Fourier part of the Ewald sum is used.
  [[nodiscard]] double ewaldIntraCoulombCompensationEnergy(std::size_t componentId, std::span<const Atom> atoms) const
  {
    if (!forceField.useCharge || !forceField.usesEwaldFourier()) return 0.0;
    std::vector<Atom> fullCoupling(atoms.begin(), atoms.end());
    std::vector<Atom> bare(atoms.begin(), atoms.end());
    for (Atom& atom : fullCoupling) atom.scalingCoulomb = 1.0;
    for (Atom& atom : bare) atom.scalingCoulomb = 0.0;
    const auto& potentials = components[componentId].intraMolecularPotentials;
    return potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox, fullCoupling).potentialEnergy() -
           potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox, bare).potentialEnergy();
  }

  [[nodiscard]] RunningEnergy intraCoulombRescaleDifference(std::span<const Atom> newAtoms,
                                                            std::span<const Atom> oldAtoms) const
  {
    RunningEnergy difference{};
    if (!forceField.useCharge || newAtoms.size() != oldAtoms.size()) return difference;
    std::size_t begin = 0;
    while (begin < newAtoms.size())
    {
      std::size_t end = begin + 1;
      while (end < newAtoms.size() && newAtoms[end].moleculeId == newAtoms[begin].moleculeId) ++end;
      const std::size_t componentId = static_cast<std::size_t>(newAtoms[begin].componentId);
      bool inPlace = true;
      for (std::size_t a = begin; a < end && inPlace; ++a)
      {
        const double3 d = newAtoms[a].position - oldAtoms[a].position;
        inPlace = d.x == 0.0 && d.y == 0.0 && d.z == 0.0;
      }
      if (inPlace && componentId < components.size())
      {
        const auto& potentials = components[componentId].intraMolecularPotentials;
        difference = difference +
                     potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox,
                                                                    newAtoms.subspan(begin, end - begin)) -
                     potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox,
                                                                    oldAtoms.subspan(begin, end - begin));
      }
      begin = end;
    }
    return difference;
  }

  /// The net charge the Monte Carlo moves hand to the Ewald energy difference for its net-charge correction:
  /// the whole system's, or under 'omitInterInteractions' the framework's alone (the correction is then the
  /// cross term of the moved charge with the framework, as in the full evaluations).
  [[nodiscard]] double ewaldMoveNetCharge() const
  {
    return forceField.omitInterInteractions ? netChargeFramework : netCharge;
  }

  /// The per-group charge of the dU/dlambda-tagged molecule atoms other than 'replaced', the atoms a move replaces
  /// (they are still in place): the 'netChargeDerivativeExternal' of the Ewald energy difference. A move that changes
  /// the net charge Q changes dU_Ion/dlambda_g = 2 u_Ion Q dQ/dlambda_g through the fractional molecules it leaves in
  /// the box as well; without them the running dU/dlambda drifted whenever an ion moved beside a fractional molecule.
  [[nodiscard]] std::array<double, maximumNumberOfDUDlambdaGroups> ewaldMoveChargeDerivative(
      std::span<const Atom> replaced) const
  {
    std::array<double, maximumNumberOfDUDlambdaGroups> derivative{};
    for (const Atom& atom : spanOfMoleculeAtoms())
    {
      if (atom.groupId != 0) derivative[atom.groupId - 1] += atom.charge;
    }
    for (const Atom& atom : replaced)
    {
      if (atom.groupId != 0) derivative[atom.groupId - 1] -= atom.charge;
    }
    return derivative;
  }

  /// The same for a sub-step of a chained move ('netChargeDerivativeExternal' of 'energyDifferenceEwaldFourier'):
  /// the dU/dlambda-group charges of the molecule atoms other than the molecules 'replaced' (system atoms, as they are
  /// now: the sub-step's own molecule, and those earlier sub-steps took out), plus those of the trial molecules
  /// 'added' by earlier sub-steps and not yet in the system. Every dU/dlambda-tagged charge outside the sub-step
  /// counts, the fractional molecules of other moves included: passing only the move's own partners (or nothing)
  /// drifted the running dU/dlambda of the net-charge correction whenever a sub-step changed the net charge.
  [[nodiscard]] std::array<double, maximumNumberOfDUDlambdaGroups> ewaldMoveChargeDerivative(
      std::span<const std::span<const Atom>> replaced, std::span<const std::span<const Atom>> added) const
  {
    std::array<double, maximumNumberOfDUDlambdaGroups> derivative = ewaldMoveChargeDerivative({});
    for (const std::span<const Atom>& atoms : replaced)
    {
      for (const Atom& atom : atoms)
      {
        if (atom.groupId != 0) derivative[atom.groupId - 1] -= atom.charge;
      }
    }
    for (const std::span<const Atom>& atoms : added)
    {
      for (const Atom& atom : atoms)
      {
        if (atom.groupId != 0) derivative[atom.groupId - 1] += atom.charge;
      }
    }
    return derivative;
  }

  // --- transition-matrix Monte Carlo (TMMC) ------------------------------------------------------
  // The macrostate is the molecule count of one component, the adsorbate. A cation beside it is a
  // component too, picked for its own moves, but the matrix is not of its count: its moves must neither
  // see the bias (a cation count outside the adsorbate's window would be refused as out of bound, and
  // biased by the adsorbate's ln Pi otherwise) nor write into the collection matrix.

  /// The component whose molecule count is the TMMC macrostate: the first adsorbate whose count changes
  /// (a swappable one), the first adsorbate when none does, and component 0 when there is no adsorbate. An
  /// adsorbate of a fixed number listed before the exchanged species (a co-adsorbed solvent, a template) is
  /// part of the environment like a cation: taken as the tracked component, the macrostate never moved and the
  /// samples carried the fugacity of a component that has none.
  [[nodiscard]] std::size_t tmmcComponent() const
  {
    std::optional<std::size_t> firstAdsorbate;
    for (std::size_t componentId = 0uz; componentId < components.size(); ++componentId)
    {
      if (components[componentId].type != Component::Type::Adsorbate) continue;
      if (components[componentId].swappable) return componentId;
      if (!firstAdsorbate.has_value()) firstAdsorbate = componentId;
    }
    return firstAdsorbate.value_or(0uz);
  }
  /// Whether the transition matrix biases and records the moves of 'componentId': TMMC is on and the
  /// component is the one whose count is the macrostate.
  [[nodiscard]] bool tmmcTracks(std::size_t componentId) const { return tmmc.doTMMC && componentId == tmmcComponent(); }
  /// The transition-matrix bias of a move of 'componentId' from 'oldN' to 'newN' molecules; 1 when the
  /// matrix does not track that component.
  [[nodiscard]] double tmmcBiasFactor(std::size_t componentId, std::size_t newN, std::size_t oldN)
  {
    return tmmcTracks(componentId) ? tmmc.biasFactor(newN, oldN) : 1.0;
  }
  /// Whether the transition matrix owns the GC lambda of 'componentId': on an (N, lambda) chain the lambda hops and
  /// the endpoint crossings of the tracked component are biased by the matrix and leave the bias factors of the
  /// histogram 'lambdaGC' out. A bias that is not applied is not one to reweight by (a 'LambdaBiasFileName' read
  /// in multiplied every sampled average by exp(-bias) all the same), and the histogram, flattened by the matrix
  /// with its own bias at zero, holds no excess chemical potential: ln Pi of the chain does.
  [[nodiscard]] bool tmmcOwnsGCLambda(std::size_t componentId) const
  {
    return tmmcTracks(componentId) && tmmc.lambdaChain();
  }
  /// Whether the integer swaps of 'componentId' (Swap, SwapCBMC, SwapMultiTrialCBMC, the pair and group
  /// swaps, and every Gibbs transfer: N -> N +/- 1 with the lambda of the chain unchanged) are steps of the
  /// transition matrix. On a plain N chain they are. On the (N, lambda) chain of SwapCFCMC/SwapCBCFCMC the
  /// only steps are the lambda hops (N, k) -> (N, k +/- 1) and the endpoint crossings (N, last) <-> (N+1, 0);
  /// an integer swap jumps (N, k) -> (N +/- 1, k), which the tridiagonal matrix cannot hold, so such a move
  /// is refused and not recorded (the input reader refuses the mix up front). The Gibbs CFCMC transfers are
  /// such jumps too: the direct ones turn the fractional molecule whole at its bin and make a molecule of the
  /// other box fractional at that same bin, and the conventional ones drive the Gibbs lambda, not the chain's.
  [[nodiscard]] bool tmmcTracksIntegerSwap(std::size_t componentId) const
  {
    return tmmcTracks(componentId) && !tmmc.lambdaChain();
  }
  /// The transition-matrix bias of an integer swap of 'componentId' from 'oldN' to 'newN' molecules: 1 when
  /// the matrix does not track that component, 0 (refused) on an (N, lambda) chain.
  [[nodiscard]] double tmmcIntegerSwapBiasFactor(std::size_t componentId, std::size_t newN, std::size_t oldN)
  {
    if (!tmmcTracks(componentId)) return 1.0;
    if (tmmc.lambdaChain()) return 0.0;
    return tmmc.biasFactor(newN, oldN);
  }
  /// The transition-matrix bias of a Gibbs transfer of one molecule of 'componentId' from 'losing' (which holds
  /// 'oldNLosing') into 'gaining' (which holds 'oldNGaining').
  ///
  /// In a two-box Gibbs ensemble N_A + N_B is conserved, so (N_A, N_B) is one macrostate coordinate. Both boxes
  /// record the same transfers in their own collection matrices, so each reconstructs the same distribution,
  /// Pi_A(N_A) = Pi_B(N_tot - N_A), and each bias is -ln of it. Multiplying the two biases squared the
  /// flattening factor and drove the walk to 1 / Pi (stable basins turned into barriers, and the product of two
  /// clamped exponentials overflowed). One box carries the bias: the tracking box, or of two tracking boxes the
  /// first in the driver's list of systems (the lower address; the systems live in one vector), so that a move
  /// and its reverse, called with the roles of the boxes exchanged, see the same bias function of the state. The
  /// other box contributes only its window bound. On an (N, lambda) chain a Gibbs transfer is refused (0).
  /// This is a rule for two boxes: among three, the pairs (0, 1) and (0, 2) take the bias of box 0 and the pair
  /// (1, 2) that of box 1, which is not the change of one function of the state (around the cycle 1 -> 0, 2 -> 1,
  /// 0 -> 2 the factors do not multiply to one). The input reader and the driver refuse TMMC with Gibbs transfers
  /// among more than two boxes (tmmcTracksGibbsTransfers).
  [[nodiscard]] static double gibbsTransferTMMCBiasFactor(System& gaining, System& losing, std::size_t componentId,
                                                          std::size_t oldNGaining, std::size_t oldNLosing)
  {
    const bool gainingTracks = gaining.tmmcTracks(componentId);
    const bool losingTracks = losing.tmmcTracks(componentId);
    if ((gainingTracks && gaining.tmmc.lambdaChain()) || (losingTracks && losing.tmmc.lambdaChain())) return 0.0;
    if (losingTracks && oldNLosing == 0uz) return 0.0;

    // The window bound of the box that does not carry the bias, with the rule of TransitionMatrix::biasFactor: a
    // step out of the window is refused, and a box that starts outside its window (a restart file) is let back in
    // by the steps toward it. Held to the new count alone, a box above its window refused the transfer that
    // brought it one molecule closer, while the window of the other box refused the reverse: neither box moved.
    auto windowFactor = [](const System& system, std::size_t newN, std::size_t oldN) -> double
    {
      if (!system.tmmc.rejectOutOfBound) return 1.0;
      const std::size_t lowest = system.tmmc.minMacrostate;
      const std::size_t highest = system.tmmc.maxMacrostate;
      if (oldN > highest) return newN < oldN ? 1.0 : 0.0;
      if (oldN < lowest) return newN > oldN ? 1.0 : 0.0;
      return (newN < lowest || newN > highest) ? 0.0 : 1.0;
    };
    const bool gainingIsReference = gainingTracks && (!losingTracks || &gaining < &losing);
    if (gainingIsReference)
    {
      return gaining.tmmc.biasFactor(oldNGaining + 1uz, oldNGaining) *
             (losingTracks ? windowFactor(losing, oldNLosing - 1uz, oldNLosing) : 1.0);
    }
    if (losingTracks)
    {
      return losing.tmmc.biasFactor(oldNLosing - 1uz, oldNLosing) *
             (gainingTracks ? windowFactor(gaining, oldNGaining + 1uz, oldNGaining) : 1.0);
    }
    return 1.0;
  }
  /// Whether this system makes Gibbs transfers of the component its transition matrix tracks (the transfers
  /// gibbsTransferTMMCBiasFactor biases), which only two boxes can share.
  [[nodiscard]] bool tmmcTracksGibbsTransfers() const
  {
    if (!tmmc.doTMMC || components.empty()) return false;
    const Component& tracked = components[tmmcComponent()];
    return std::ranges::any_of(std::array{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC},
                               [&](Move::Types move)
                               { return tracked.mc_moves_probabilities.getProbability(move) != 0.0; });
  }
  /// The change of the molecule count of 'componentId' by one group insertion of the group of
  /// 'centralComponent' (the central molecule and its satellites; a group deletion removes the same).
  [[nodiscard]] std::size_t groupMoleculeCountChange(std::size_t centralComponent, std::size_t componentId) const
  {
    std::size_t change = (centralComponent == componentId) ? 1uz : 0uz;
    for (std::size_t satelliteComponent : components[centralComponent].groupComponentIds)
    {
      if (satelliteComponent == componentId) ++change;
    }
    return change;
  }
  /// Whether a group swap of 'centralComponent' fits the one-dimensional nearest-neighbour transition
  /// matrix of the tracked component 'trackedComponent': the group changes the tracked count by one (its
  /// central molecule, or a single satellite: the move is then the N -> N +/- 1 step of the matrix, recorded
  /// on the tracked member, see groupSwapTMMCMember), or not at all. A group with more tracked molecules moves
  /// the macrostate by more than one. A single tracked satellite of an untracked central molecule was refused
  /// too (a cation driving a 1:1 group with the adsorbate, where the pair swap of the same two is accepted),
  /// with an error that called a change of one incompatible with N -> N +/- 1.
  [[nodiscard]] bool groupSwapFitsTMMC(std::size_t centralComponent, std::size_t trackedComponent) const
  {
    return groupMoleculeCountChange(centralComponent, trackedComponent) <= 1uz;
  }
  /// The component whose count is the macrostate a group swap of 'centralComponent' steps: the tracked
  /// component when the group holds exactly one molecule of it; empty when TMMC is off or the group holds none.
  [[nodiscard]] std::optional<std::size_t> groupSwapTMMCMember(std::size_t centralComponent) const
  {
    if (!tmmc.doTMMC || centralComponent >= components.size()) return std::nullopt;
    const std::size_t tracked = tmmcComponent();
    if (groupMoleculeCountChange(centralComponent, tracked) == 1uz) return tracked;
    return std::nullopt;
  }
  /// The same for the tracked component of this system; true when TMMC is off.
  [[nodiscard]] bool groupSwapFitsTMMC(std::size_t centralComponent) const
  {
    return !tmmc.doTMMC || groupSwapFitsTMMC(centralComponent, tmmcComponent());
  }
  /// The member of the pair driven by 'drivingComponent' whose count is the TMMC macrostate: the driving component
  /// itself or its partner; empty when TMMC is off, when the component does not drive a pair (the lower index of
  /// the two does), or when neither member is the tracked component. A pair swap changes the count of both
  /// members by one, so it is the ordinary N -> N +/- 1 step of the matrix whichever member is tracked. Only the
  /// driving component was looked at: an adsorbate paired with a cation listed before it (the cation then drives)
  /// could not be swapped under TMMC at all, the pair swap being refused on the cation and inert on the adsorbate.
  [[nodiscard]] std::optional<std::size_t> pairSwapTMMCMember(std::size_t drivingComponent) const
  {
    if (!tmmc.doTMMC || drivingComponent >= components.size()) return std::nullopt;
    const std::optional<std::size_t>& partner = components[drivingComponent].pairComponentId;
    if (!partner.has_value() || partner.value() >= components.size() || drivingComponent >= partner.value())
    {
      return std::nullopt;
    }
    const std::size_t tracked = tmmcComponent();
    if (drivingComponent == tracked || partner.value() == tracked) return tracked;
    return std::nullopt;
  }
  /// Whether a CFCMC pair or group swap of 'componentId' walking the histogram 'lambda' is a step of the
  /// matrix: only on a plain N chain with a single bin, where the swap is a direct crossing. With more bins the
  /// walk moves inside one macrostate of the N chain, biased by the histogram's own Wang-Landau factors, which
  /// the matrix cannot see, and the acceptance of the endpoint crossing would stand in for the whole
  /// N -> N +/- 1 transition: refused and not recorded (the input reader refuses the mix up front). True when
  /// the matrix does not track the component.
  /// On an (N, lambda) chain such a swap is an integer jump (N, k) -> (N +/- 1, k), which that matrix cannot hold.
  /// (A histogram without bins, as a default-constructed one, is no single bin: it has no bias to read.)
  [[nodiscard]] bool cfcmcSwapFitsTMMC(std::size_t componentId, const PropertyLambdaProbabilityHistogram& lambda) const
  {
    return !tmmcTracks(componentId) || (lambda.numberOfSamplePoints == 1uz && !tmmc.lambdaChain());
  }
  /// Whether the serial Gibbs CFCMC swaps (GibbsSwapCFCMC, GibbsSwapCBCFCMC) of 'componentId' fit the matrix: only
  /// when it does not track the component. One fractional molecule is shared by the two boxes, and the box that
  /// holds it, chi, is a coordinate of the walk: a molecule enters a box only while that box holds the fractional
  /// molecule and leaves it only while the other does. A row of the collection matrix therefore estimates
  /// p(chi | N) times the acceptance, and the walk over chi is flattened by the Wang-Landau factors of the two
  /// lambda histograms, at a single bin as well (there they are the two weights of chi). The physical p(chi | N)
  /// carries the ratio of the box volumes, which the flattened one loses: ln Pi(N) came out without it.
  [[nodiscard]] bool serialGibbsCFCMCFitsTMMC(std::size_t componentId) const { return !tmmcTracks(componentId); }
  std::size_t randomMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);
  std::size_t randomIntegerMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);
  /// A random fractional molecule of the component (they come before the integer molecules); there must be one.
  std::size_t randomFractionalMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);

  std::size_t globalIndexOfComponentAndMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);

  std::size_t indexOfFirstMolecule(std::size_t selectedComponent);
  std::vector<Atom>::iterator iteratorForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::vector<double3>::iterator iteratorForElectricField(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::vector<Molecule>::iterator indexForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::size_t moleculeIndexOfComponent(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::span<Atom> spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const Atom> spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule) const;
  const std::span<const Atom> spanOfIntegerAtomsOfComponent(std::size_t selectedComponent) const;
  std::span<const Atom> spanOfFrameworkAtoms() const;
  std::span<Atom> spanOfFrameworkAtoms();
  std::span<const Atom> spanOfRigidFrameworkAtoms() const;
  std::span<const Atom> spanOfFlexibleAtoms() const;
  std::span<const Atom> spanOfMoleculeAtoms() const;
  std::span<Atom> spanOfMoleculeAtoms();

  /**
   * \brief The CBMC growth context of this system: its environment (force field, box, framework,
   * grids, all molecule atoms as background, beta) with the cut-offs of 'mode'.
   *
   * The default 'Growth' mode makes the dual cut-off decision (inner cut-off when the force field
   * enables the scheme, full cut-offs otherwise); the CBMC entry points correct their results to the
   * full cut-offs themselves whenever the context grew at the inner cut-off. The inter-molecular
   * background is queried through 'cellList()' (built on demand) and the framework through
   * 'frameworkCellList()'.
   */
  CBMC::GrowContext makeGrowContext(CBMC::CutOffMode mode = CBMC::CutOffMode::Growth) const;
  CBMC::GrowContext makeAcceptedGuestGrowContext() const;

  /**
   * \brief The CBMC growth context of this system grown against 'background' instead of its own
   * molecule atoms (e.g. the molecule atoms with a pair removed, or with already grown group
   * members appended).
   *
   * Equivalent to 'makeGrowContext(mode).withMoleculeAtoms(background)' but does not touch
   * 'cellList()': the molecule cell list describes 'spanOfMoleculeAtoms()' only, so a context over
   * another background falls back to the brute-force loop anyway and building (or rebuilding) the
   * list for it would be wasted work. The framework cell list is kept since the framework is the same.
   */
  CBMC::GrowContext makeGrowContext(std::span<const Atom> background,
                                    CBMC::CutOffMode mode = CBMC::CutOffMode::Growth) const;

  /**
   * \brief Persistent cell list over 'spanOfMoleculeAtoms()' for the Monte Carlo energy differences.
   *
   * A cache, hence mutable and not archived: 'cellList()' returns it current (rebuilt when the atom
   * array, box or cut-off changed, or after 'invalidateCellList'). Accepted single-molecule moves apply
   * their new positions with 'cellListAtomsMoved'; moves that change positions in any other way are
   * followed by 'invalidateCellList' (see 'MC_Moves::maintainsCellList'), as are molecule insertions
   * and deletions ('updateMoleculeAtomInformation'). The list is disabled (and the queries use their
   * brute-force loops) when the box holds fewer than four cells of the cut-off in every direction.
   */
  mutable MCCellList moleculeCellList;
  [[nodiscard]] const MCCellList &cellList() const;
  /// The cell list rebuilt from the current positions (for full recomputations that must not trust the
  /// incremental maintenance); O(N).
  [[nodiscard]] const MCCellList &rebuiltCellList() const;
  [[nodiscard]] double cellListCutOff() const;
  void invalidateCellList() const { moleculeCellList.invalidate(); }
  /// 'movedAtoms' must be a sub-span of 'spanOfMoleculeAtoms()' whose positions were just updated.
  void cellListAtomsMoved(std::span<const Atom> movedAtoms) const;
  /// Rebuilds a reference list and compares it with the maintained one (consistency check).
  [[nodiscard]] bool verifyCellList() const;

  /**
   * \brief Cell list over 'spanOfFrameworkAtoms()' for the framework-molecule energies of trial positions
   * (the Monte Carlo moves and the CBMC grows without interpolation grids).
   *
   * A cache like 'moleculeCellList': 'frameworkCellList()' returns it current for the framework atoms, the
   * box and the framework cut-off ('frameworkCellListCutOff'). The framework atoms never move in a Monte Carlo
   * simulation with a rigid framework, so the list is built once (and again after a box change); for a
   * framework with mobile atoms it is kept disabled (the queries then gather by a pass over the framework
   * atoms, which reads the current positions).
   */
  mutable MCCellList frameworkMCCellList;
  [[nodiscard]] const MCCellList& frameworkCellList() const;
  [[nodiscard]] double frameworkCellListCutOff() const;
  void invalidateFrameworkCellList() const { frameworkMCCellList.invalidate(); }

  /**
   * \brief Solute tempering (replica exchange with solute scaling, REST2).
   *
   * The Hamiltonian of one component (the 'solute') is scaled: its intramolecular energy and the
   * pair interactions among its atoms by lambda, its interactions with everything else by
   * sqrt(lambda), realized through the pair parameters of its pseudo-atom types, which therefore
   * must not be shared with any other component or the framework, and its partial charges (scaled
   * by sqrt(lambda)). lambda = T / T_effective: the solute samples as if at a higher temperature
   * while the solvent stays at the system temperature, and the exchange acceptance between replicas
   * depends on the solute-involving energies only (see MC_Moves::ParallelTemperingLogAcceptance).
   */
  std::optional<std::size_t> soluteTemperingComponent{};
  double soluteTemperingLambda{1.0};

  /// The pseudo-atom types used by 'componentId' (one flag per pseudo-atom of the force field).
  [[nodiscard]] std::vector<bool> pseudoAtomTypesOfComponent(std::size_t componentId) const;

  /**
   * \brief Scales the Hamiltonian of 'componentId' by 'lambda' (see 'soluteTemperingComponent').
   *
   * Applies the scaling to the force field, the component definition and the charges of the present
   * molecules, and recomputes the derived state (Ewald structure factors, running energies). Throws
   * when the component shares a pseudo-atom type with another component or the framework. Cumulative:
   * the stored lambda is multiplied, so this is normally called once on a freshly constructed system.
   */
  void scaleSoluteHamiltonian(std::size_t componentId, double lambda);

  /// Multiplies the partial charges of the solute molecules present in the system by 'factor' and
  /// updates the per-component net charges (used after a configuration exchange between replicas
  /// with different lambda: the atoms travel, the Hamiltonian stays).
  void rescaleSoluteCharges(double factor);

  /**
   * \brief Takes over the interpolation grids of 'reference' (a replica of the same system), scaled to the
   * Hamiltonian of this system.
   *
   * The replicas of a parallel-tempering run share the framework and external-field grids, which are computed
   * once. The framework Van der Waals grid of a pseudo-atom type tabulates the framework interaction with the
   * force field it was built with; under solute tempering the solute's framework interaction is scaled by
   * sqrt(lambda), so the solute-type grids of a replica with a different lambda are the reference grids times
   * sqrt(lambda / lambda_reference). The Coulomb grid is per unit charge and the solute charges carry their own
   * scaling, so it is shared as is. The running energies are not recomputed.
   */
  void copyInterpolationGridsFrom(const System& reference);
  // Whether the grids of 'reference' tabulate the framework interaction of this system as well. They do not when
  // a Van der Waals potential depends on the temperature (Feynman-Hibbs) and the two are at different
  // temperatures: such a replica builds its own grids (createFrameworkInterpolationGrids).
  bool canShareInterpolationGridsWith(const System& reference) const;
  // The grids of a replica: copied from the reference when they can be shared, and its own otherwise.
  void shareOrCreateInterpolationGrids(const System& reference, std::ostream& stream);

  /**
   * \brief Recomputes everything derived from the configuration after the atoms/molecules were
   * replaced wholesale (configuration exchange between replicas, restart): Ewald parameters and
   * structure factors, running energies, loadings, per-molecule bookkeeping, pseudo-atom and
   * tail-correction counts, net charge.
   */
  void rebuildConfigurationDerivedState();

  /**
   * \brief The growth context of an isolated molecule: no framework, no interpolation grids, no
   * external field, and no background molecules, evaluated at the full cut-offs and always grown with
   * configurational bias.
   *
   * For the ideal-gas grows (the conformation reservoirs and the recoil-growth reference
   * conformations): the external energies are identically zero, only the intramolecular terms act.
   * Configurational bias is forced because these conformations seed recoil growth's own reference
   * and Widom sampling, which must not depend on the production chain scheme.
   */
  CBMC::GrowContext makeIdealGasGrowContext() const;

  std::span<const AtomDynamics> spanOfFrameworkDynamics() const;
  std::span<AtomDynamics> spanOfFrameworkDynamics();
  std::span<const AtomDynamics> spanOfMoleculeDynamics() const;
  std::span<AtomDynamics> spanOfMoleculeDynamics();

  /// Rebuilds 'groupData' from the current molecule atom positions: one rigid-body state per rigid
  /// fragment of every semi-flexible molecule, recovered exactly via 'Component::deriveFragmentState'.
  void initializeGroupData();
  void initializeFrameworkGroupData();
  std::span<GroupState> spanOfGroupData();
  std::span<const GroupState> spanOfGroupData() const;
  /// The index in 'groupData' of the first rigid-fragment state of molecule 'moleculeId' of component 'componentId'.
  std::size_t groupDataOffsetOfMolecule(std::size_t componentId, std::size_t moleculeId) const;
  /// Keeps 'groupData' (when in use) aligned with the molecules as they are inserted, deleted, moved and exchanged:
  /// the rigid-fragment states of an inserted molecule are derived from its atoms (as 'initializeGroupData' derives
  /// a fresh state), those of a deleted one are removed. A misaligned 'groupData' was read past its end by the kinetic
  /// energies, and grafted the momenta of one molecule onto another.
  void groupDataMoleculeInserted(std::size_t selectedComponent, std::size_t moleculeIndex);
  void groupDataMoleculeDeleted(std::size_t selectedComponent, std::size_t moleculeIndex);
  std::span<GroupState> spanOfFrameworkGroupData();
  std::span<const GroupState> spanOfFrameworkGroupData() const;
  std::span<double> spanOfMoleculeElectrostaticPotential();
  std::span<double3> spanOfMoleculeElectricField();
  std::span<const double3> spanOfMoleculeElectricField() const;
  std::span<double3> spanOfMoleculeElectricFieldNew();
  std::span<double3> spanElectricFieldNew(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const double3> spanElectricFieldNew(std::size_t selectedComponent,
                                                      std::size_t selectedMolecule) const;
  std::span<double3> spanElectricFieldOld(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const double3> spanElectricFieldOld(std::size_t selectedComponent,
                                                      std::size_t selectedMolecule) const;

  /// Makes the framework and external-field interpolation grids carry gradients (tricubic instead of the default
  /// polynomial scheme, whose gradient is zero) when a move that integrates or drifts along the forces is on: the
  /// hybrid MC/MD move and the smart Monte Carlo moves. Called by every Monte Carlo driver before it builds the
  /// grids: the drivers that did not left those moves without the forces of the framework.
  void upgradeInterpolationSchemeForGradientMoves()
  {
    bool usesGradientMove = mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0 ||
                            mc_moves_probabilities.getProbability(Move::Types::TranslationSmartMCAll) > 0.0 ||
                            mc_moves_probabilities.getProbability(Move::Types::RotationSmartMCAll) > 0.0;
    for (const Component& component : components)
    {
      usesGradientMove |= component.mc_moves_probabilities.getProbability(Move::Types::TranslationSmartMC) > 0.0 ||
                          component.mc_moves_probabilities.getProbability(Move::Types::RotationSmartMC) > 0.0 ||
                          component.mc_moves_probabilities.getProbability(Move::Types::TranslationRotationSmartMC) > 0.0;
    }
    // the force-based RDF takes the framework forces from the grids as well (precomputeTotalGradients): with the
    // polynomial scheme they were zero for every gridded pseudo-atom
    usesGradientMove |= propertyRadialDistributionFunction.has_value();
    if (usesGradientMove &&
        forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Polynomial)
    {
      forceField.settings.interpolationScheme = ForceFieldSettings::InterpolationScheme::Tricubic;
    }
  }

  /// Why the molecular dynamics of this system can not integrate its molecules (nullopt when it can): an atom
  /// without mass outside a rigid group. Inside a rigid group the force on such a site (the charge site of a
  /// four-site water) goes to the centre of mass and the torque of the group. On its own it takes no kick, and
  /// with an inverse mass of zero the distance constraints leave it where it is: it stays fixed in space while the
  /// atoms bound to it are held at their distance from that point, its force is dropped, and its three degrees of
  /// freedom still count for the temperature.
  ///
  /// The same holds for a body without any mass: a rigid molecule or a rigid group of massless sites only (its
  /// velocity is drawn with, and kicked by, a division by its mass, and the infinite velocity spreads to every
  /// pressure and energy of the system), and a mobile framework site without mass (never kicked, while counted with
  /// three degrees of freedom).
  std::optional<std::string> masslessFlexibleSiteReason() const
  {
    for (std::size_t componentId = 0; componentId != components.size(); ++componentId)
    {
      const Component& component = components[componentId];
      if (component.rigid)
      {
        // (a massless probe that is defined but never present, as for Widom insertions, is not integrated)
        const bool present = (componentId < numberOfMoleculesPerComponent.size() &&
                              numberOfMoleculesPerComponent[componentId] > 0) ||
                             component.swappable;
        if (present && !(component.totalMass > 0.0))
        {
          return std::format("the rigid molecules of component '{}', which have no mass", component.name);
        }
        continue;
      }
      for (const auto& fragment : component.fragmentGraph.fragments)
      {
        if (fragment.isRigidBody() && !(fragment.mass > 0.0))
        {
          return std::format("a rigid group of component '{}', the atoms of which have no mass (put them in a "
                             "rigid group with the atoms that carry them)",
                             component.name);
        }
      }
      for (std::size_t i = 0; i < component.atoms.size(); ++i)
      {
        if (component.rigidFragmentContaining(i).has_value()) continue;
        if (!(component.atomMass(i, component.atoms[i]) > 0.0))
        {
          return std::format(
              "atom {} of component '{}', which has no mass and is not part of a rigid group (put it in a rigid "
              "group with the atoms that carry it, 'RigidBodies', or make the molecule rigid)",
              i, component.name);
        }
      }
    }
    if (framework.has_value() && framework->hasMobileAtoms())
    {
      for (const FrameworkGroup& group : framework->groups)
      {
        if (group.isRigidBody() && !(group.mass > 0.0))
        {
          return std::format("a rigid group of framework '{}', the atoms of which have no mass", framework->name);
        }
      }
      const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
      for (std::size_t i = 0; i < frameworkAtoms.size(); ++i)
      {
        if (!framework->isFlexibleAtom(i)) continue;
        if (!(forceField.pseudoAtoms[static_cast<std::size_t>(frameworkAtoms[i].type)].mass > 0.0))
        {
          return std::format("atom {} of framework '{}', which is mobile and has no mass (fix it, or put it in a "
                             "rigid group with the atoms that carry it)",
                             i, framework->name);
        }
      }
    }
    return std::nullopt;
  }

  /// Why the time-correlation properties of this system (MSD, VACF, end-to-end ACF) can not be sampled with its
  /// Monte Carlo moves (nullopt when they can). They follow each molecule of a continuous trajectory by its index
  /// within its component: an identity change or a reaction moves a molecule from one component to another, an
  /// insertion or deletion renumbers the molecules, a CFCMC swap exchanges the fractional molecule with an integer
  /// one, and a double bridging exchanges the chain ends of two molecules. With 'movesDuringSampling' (the Monte
  /// Carlo drivers, whose moves are the trajectory) the MSD also refuses the moves that place a molecule at a random
  /// position (a random translation, a reinsertion): its unwrapped trajectory jumps.
  std::optional<std::string> timeCorrelationUnsupportedReason(bool movesDuringSampling) const
  {
    const bool timeCorrelation =
        propertyMSD.has_value() || propertyVACF.has_value() || propertyEndToEndACF.has_value();
    if (!timeCorrelation) return std::nullopt;
    static constexpr std::array componentMoves{
        Move::Types::IdentityChangeCBMC, Move::Types::IdentitySwitchCBMC, Move::Types::GibbsIdentityChangeCBMC,
        Move::Types::Swap, Move::Types::SwapCBMC, Move::Types::SwapMultiTrialCBMC, Move::Types::SwapCFCMC,
        Move::Types::SwapCBCFCMC, Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC,
        Move::Types::GibbsSwapCFCMC, Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
        Move::Types::GibbsConventionalCBCFCMC, Move::Types::PairSwap, Move::Types::PairSwapCBMC,
        Move::Types::PairSwapCFCMC, Move::Types::PairSwapCBCFCMC, Move::Types::GroupSwap, Move::Types::GroupSwapCBMC,
        Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC, Move::Types::DoubleBridging};
    static constexpr std::array teleportingMoves{Move::Types::RandomTranslation, Move::Types::ReinsertionCBMC,
                                                 Move::Types::ReinsertionMultiTrialCBMC,
                                                 Move::Types::FractionalReinsertionCBMC};
    for (const Component& component : components)
    {
      if (std::ranges::any_of(componentMoves, [&](Move::Types move)
                              { return component.mc_moves_probabilities.getProbability(move) > 0.0; }))
      {
        return std::format(
            "MSD, VACF and end-to-end ACF are not supported with insertion, deletion, swap, identity-change or "
            "double-bridging moves (component '{}'): they track molecules by their index within a component",
            component.name);
      }
      if (movesDuringSampling && propertyMSD.has_value() &&
          std::ranges::any_of(teleportingMoves, [&](Move::Types move)
                              { return component.mc_moves_probabilities.getProbability(move) > 0.0; }))
      {
        return std::format(
            "the Monte Carlo MSD is not supported with random-translation or reinsertion moves (component '{}'): "
            "they place a molecule at a random position, a jump of the trajectory it samples",
            component.name);
      }
    }
    // A fractional molecule is counted in its component and so followed as one of its molecules, which it is
    // not: uncoupled it moves through the others (ballistically in molecular dynamics), and the trajectory around
    // it is that of a biased, partially coupled system (a pinned lambda, the Widom CFCMC moves).
    for (std::size_t i = 0; i < components.size(); ++i)
    {
      if (i < numberOfFractionalMoleculesPerComponent.size() && numberOfFractionalMoleculesPerComponent[i] > 0)
      {
        return std::format(
            "MSD, VACF and end-to-end ACF are not supported with fractional molecules (component '{}'): the "
            "fractional molecule would be followed as a molecule of the ensemble",
            components[i].name);
      }
    }
    static constexpr std::array reactionMoves{Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC,
                                              Move::Types::ReactionConventionalCBCFCMC, Move::Types::ReactionCFCMC,
                                              Move::Types::ReactionCBCFCMC};
    if (std::ranges::any_of(reactionMoves,
                            [&](Move::Types move) { return mc_moves_probabilities.getProbability(move) > 0.0; }))
    {
      return "MSD, VACF and end-to-end ACF are not supported with reaction moves: they track molecules by their "
             "index within a component";
    }
    if (const std::optional<std::string> reason = timeCorrelationReplicaExchangeReason(
            mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0))
    {
      return reason;
    }
    return std::nullopt;
  }

  /// Why the time-correlation properties can not be sampled when the configurations of the systems are exchanged
  /// (nullopt when they can): the properties stay with the system, a state point, while the trajectory they follow
  /// leaves for another one. An exchange is a jump of every position (and, in molecular dynamics, a rescaling of
  /// every velocity) in the middle of the open correlation windows, and what is written as the MSD or VACF of one
  /// temperature is a mixture over the trajectories of the whole ladder.
  std::optional<std::string> timeCorrelationReplicaExchangeReason(bool exchanges) const
  {
    if (!exchanges || !(propertyMSD.has_value() || propertyVACF.has_value() || propertyEndToEndACF.has_value()))
    {
      return std::nullopt;
    }
    return "MSD, VACF and end-to-end ACF are not supported with replica exchange: the exchange of two configurations "
           "is a jump of the trajectory these properties follow";
  }

  /// Why a thermobarostat cannot deform the cell of this system (nullopt when it can): a lab-frozen framework keeps
  /// its atoms in place while its periodic images move with the cell, and the framework interpolation grids tabulate
  /// the framework of the initial cell. An automatic cut-off follows the cell, and so makes the energy a function of
  /// the volume through the cut-off, a derivative that the virial leaves out (the barostat then samples another
  /// density, and the conserved energy drifts): only the automatic Coulomb cut-off of an Ewald summation with
  /// automatic parameters, whose energy does not depend on the cut-off within its precision, follows the cell.
  std::optional<std::string> thermobarostatUnsupportedReason() const
  {
    if (!thermobarostat.has_value()) return std::nullopt;
    if (forceField.cutOffFrameworkVDWAutomatic || forceField.cutOffMoleculeVDWAutomatic)
      return "a barostat with an automatic van der Waals cut-off (it would follow the cell); give 'CutOffVDW' a "
             "value";
    if (forceField.useCharge && forceField.cutOffCoulombAutomatic &&
        !(forceField.chargeMethod == ForceField::ChargeMethod::Ewald && forceField.automaticEwald))
      return "a barostat with an automatic Coulomb cut-off for a method other than Ewald with automatic parameters "
             "(it would follow the cell); give 'CutOffCoulomb' a value";
    if (!framework.has_value()) return std::nullopt;
    if (framework->rigid && !framework->isMixed())
      return "a barostat with a rigid framework (its atoms do not follow the cell); make the framework flexible";
    // Fixed atoms of a mixed framework are lab-frozen: the cell would carry them along (an affine scaling of atoms
    // whose mutual interactions are left out of the energy and the virial, and whose Fourier term is taken off
    // without its real-space counterpart), as the variable-cell minimization refuses them
    if (framework->numberOfFixedAtoms() > 0)
      return "a barostat with a framework that has Fixed atoms (they do not follow the cell, and their mutual "
             "interactions are not in the virial); make them flexible or a rigid group";
    if (!forceField.settings.gridPseudoAtomIndices.empty())
      return "a barostat with framework interpolation grids (tabulated for the initial cell); switch off "
             "'UseInterpolationGrids'";
    return std::nullopt;
  }

  /// Why the thermostat and the barostat of this system do not make the ensemble it names (nullopt when they do).
  /// The input reader builds them from the 'Ensemble', but the ensemble, the thermostat and the barostat can be set
  /// apart from Python: an 'NVT' run without a thermostat integrates at constant energy, and one with a barostat
  /// deforms the cell, while the canonical (or isobaric) averages and fluctuation formulas are applied.
  std::optional<std::string> molecularDynamicsEnsembleMismatchReason() const
  {
    const std::string name = molecularDynamicsEnsembleName(molecularDynamicsEnsemble);
    if (molecularDynamicsUsesThermostat(molecularDynamicsEnsemble) && !thermostat.has_value())
      return std::format("the ensemble {} without a thermostat (it would run at constant energy); set one with "
                         "'set_thermostat'",
                         name);
    const bool isotropic = molecularDynamicsUsesIsotropicBarostat(molecularDynamicsEnsemble);
    const bool flexible = molecularDynamicsUsesFlexibleBarostat(molecularDynamicsEnsemble);
    if ((isotropic || flexible) && !thermobarostat.has_value())
      return std::format("the ensemble {} without a barostat (the volume would stay fixed); set one with "
                         "'set_thermobarostat'",
                         name);
    if (!isotropic && !flexible && thermobarostat.has_value())
      return std::format("the fixed-cell ensemble {} with a barostat (it would deform the cell)", name);
    if (thermobarostat.has_value() && (isotropic != molecularDynamicsUsesIsotropicBarostat(thermobarostat->ensemble) ||
                                       flexible != molecularDynamicsUsesFlexibleBarostat(thermobarostat->ensemble)))
      return std::format("the ensemble {} with the barostat of the ensemble {}", name,
                         molecularDynamicsEnsembleName(thermobarostat->ensemble));
    return std::nullopt;
  }

  /// The linear momentum, the velocity of the centre of mass and the centre of mass of everything that moves: the
  /// molecules, and the flexible atoms and rigid groups of a mobile framework (the status output).
  std::tuple<double3, double3, double3> totalMomentumAndCenterOfMass() const;

  /// The points the ideal-gas pressure counts: the integer molecules and the mobile framework points (each flexible
  /// framework atom, and each rigid framework group as one), whose virial the excess pressure tensor holds as well.
  std::size_t numberOfIdealGasPressurePoints() const
  {
    std::size_t points =
        std::accumulate(numberOfIntegerMoleculesPerComponent.begin(), numberOfIntegerMoleculesPerComponent.end(), 0uz);
    if (framework.has_value() && framework->hasMobileAtoms())
    {
      for (std::size_t i = 0; i < numberOfFrameworkAtoms; ++i)
      {
        if (framework->isFlexibleAtom(i)) ++points;
      }
      points += framework->numberOfRigidGroups();
    }
    return points;
  }

  std::size_t numberOfMolecules() const
  {
    return std::accumulate(numberOfMoleculesPerComponent.begin(), numberOfMoleculesPerComponent.end(), std::size_t(0),
                           [](const std::size_t& acc, const std::size_t& b) { return acc + b; });
  }

  std::size_t numberOfIntegerMolecules() const
  {
    return std::accumulate(numberOfIntegerMoleculesPerComponent.begin(), numberOfIntegerMoleculesPerComponent.end(),
                           std::size_t(0), [](const std::size_t& acc, const std::size_t& b) { return acc + b; });
  }

  // The weight of a configuration in the averages of the system: one where every fractional molecule is decoupled
  // (lambda = 0), zero elsewhere, times 1 / V for every fractional slot the volume moves scale.
  //
  // The averages were taken over all lambda, with the bias removed (exp(-sum_i W_i), the product of the weights of
  // the lambda histograms). That gives the unbiased expanded ensemble, whose integer molecules feel the fractional
  // one: P(N, lambda) ~ (beta f)^N / N! Z(N) <exp(-beta dU_frac(lambda))>_N. It is the distribution asked for at
  // lambda = 0 only, where the fractional molecule does not interact. Where the excess chemical potential is far
  // below zero nearly all of the unbiased weight lies at lambda near one: the fractional molecule then sat on the
  // best site with its full energy and virial in the averages, and was not counted as a molecule (a pore of one
  // site reported an empty pore). At lambda = 0 the bias is a constant, and the samples there count alike.
  //
  // A volume move weighs every scaled centre of mass with a factor V, the fractional slots included
  // ('numberOfScaledMolecules'): that is what the lambda path needs (the ratio of the ends is then <V W> / <V>, the
  // identity of the isobaric ensemble). The configurations at lambda = 0 then carry one V too many per slot for the
  // system of the integer molecules, which the factor 1 / V takes off where the volume changes.
  //
  // A lambda that is pinned (thermodynamic integration at one lambda) is the state point asked for and has no
  // decoupled state to wait for: it counts with one. So does the lambda of an (N, lambda) transition-matrix chain,
  // which keeps its own statistics. The parallel reaction move has fractional molecules of both sides, of which
  // one side is always coupled: there the bias is removed as before.
  // The ion-pair and group CFCMC lambda coordinates live on the driving component of the pair/group
  // (see componentDrivesPairSwapLambda / componentDrivesGroupSwapLambda) and are included under the
  // same gating as in sampleProperties().
  // Improving the accuracy of computing chemical potentials in CFCMC simulations
  // A. Rahbari, R. Hens, D. Dubbeldam, and T.J.H Vlugt
  // Mol. Phys.  117(23-24), 3493-3508, 2019
  double weight() const { return decoupledWeight(nullptr) * fractionalSlotVolumeWeight(); }

  /// The first factor of 'weight': whether every fractional molecule is decoupled, that of the lambda histogram
  /// 'excluded' left aside (the lambda histogram of a fractional molecule and its dU/dlambda are sampled at every
  /// lambda of their own, in the configurations where the others are decoupled).
  double decoupledWeight(const PropertyLambdaProbabilityHistogram* excluded) const
  {
    double w = 1.0;
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      const Component& component = components[componentId];
      if (!component.hasFractionalMolecule)
      {
        continue;
      }
      const auto factor = [&](const PropertyLambdaProbabilityHistogram& histogram)
      {
        if (&histogram == excluded) return 1.0;
        if (component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &histogram) return 1.0;
        return histogram.currentBin == 0uz ? 1.0 : 0.0;
      };

      // the GC lambda is the active box's: the inactive box of a serial Gibbs swap holds a switched-off
      // placeholder
      // (and only of a component that has a GC lambda coordinate at all, see usesGCLambda)
      // (nor on an (N, lambda) chain, see tmmcOwnsGCLambda)
      if (gcFractionalMoleculeIsActive(componentId) && usesGCLambda(componentId) && !tmmcOwnsGCLambda(componentId))
      {
        w *= factor(component.lambdaGC);
      }
      // (of a component that has the conventional Gibbs CFCMC move only: the histogram of another holds no
      // molecule)
      if (component.usesGibbsConventionalCFCMC())
      {
        w *= factor(component.lambdaGibbs);
      }
      if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
      {
        w *= factor(component.lambdaPairSwap);
      }
      if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
      {
        w *= factor(component.lambdaPairSwapCB);
      }
      if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
      {
        w *= factor(component.lambdaGroupSwap);
      }
      if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
      {
        w *= factor(component.lambdaGroupSwapCB);
      }
    }

    if (usesReactionConventionalCFCMC())
    {
      for (const Reaction& reaction : reactions.list)
      {
        // (a reaction of the ReactionCBMC move among them has no fractional molecules and no lambda)
        if (!reaction.isSerialRxCFC() && !reaction.isParallelRxCFC()) continue;
        const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
        if (&histogram == excluded) continue;
        w *= reaction.isParallelRxCFC() ? histogram.weight() : (histogram.currentBin == 0uz ? 1.0 : 0.0);
      }
    }

    return w;
  }

  /// Whether the volume of the box changes during the run (a barostat or a volume move).
  bool volumeFluctuates() const
  {
    return thermobarostat.has_value() || mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
           mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0 ||
           mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0;
  }

  /// The second factor of 'weight': V^-k for the k fractional slots the volume moves scale with the box (every
  /// record of 'moleculeData' that is no integer molecule, less the switched-off placeholders of the serial Gibbs
  /// swap, as 'numberOfScaledMolecules' counts them). One at a fixed volume.
  double fractionalSlotVolumeWeight() const
  {
    if (!volumeFluctuates()) return 1.0;
    const std::size_t integerMolecules = std::accumulate(numberOfIntegerMoleculesPerComponent.begin(),
                                                         numberOfIntegerMoleculesPerComponent.end(), std::size_t{0});
    std::size_t slots = moleculeData.size() - std::min(moleculeData.size(), integerMolecules);
    for (std::size_t componentId = 0; componentId < numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size();
         ++componentId)
    {
      if (!containsTheFractionalMolecule(componentId))
      {
        slots -= std::min(slots, numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId]);
      }
    }
    return std::pow(simulationBox.volume, -static_cast<double>(slots));
  }

  /// Whether the number of molecules of a component is fixed: no move exchanges it with a reservoir, another box
  /// or another species. Its fugacity then follows from the density of one molecule more (the Widom insertions and
  /// the Widom CFCMC lambda path add a molecule to N of them; see sampleProperties and PropertyWidom).
  bool numberOfMoleculesIsFixed(std::size_t componentId) const
  {
    if (tmmc.doTMMC && tmmc.joint)
    {
      const auto& joint = *tmmc.joint;
      const auto found = std::ranges::find(joint.componentIds, componentId);
      if (found != joint.componentIds.end())
      {
        const auto dimension = static_cast<std::size_t>(found - joint.componentIds.begin());
        if (joint.minMacrostate[dimension] == joint.maxMacrostate[dimension]) return true;
      }
    }
    const MCMoveProbabilities& p = components[componentId].mc_moves_probabilities;
    for (const Move::Types move :
         {Move::Types::Swap, Move::Types::SwapCBMC, Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC,
          Move::Types::SwapMultiTrialCBMC, Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapCFCMC,
          Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsSwapMultiTrialCBMC, Move::Types::GibbsConventionalCFCMC,
          Move::Types::GibbsConventionalCBCFCMC, Move::Types::PairSwap, Move::Types::PairSwapCBMC,
          Move::Types::PairSwapCFCMC, Move::Types::PairSwapCBCFCMC, Move::Types::GroupSwap,
          Move::Types::GroupSwapCBMC, Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC,
          Move::Types::IdentityChangeCBMC, Move::Types::GibbsIdentityChangeCBMC})
    {
      if (p.getProbability(move) > 0.0) return false;
    }
    return reactions.list.empty();
  }

  /// Wang-Landau updates the GC lambda bias only while this box holds a real fractional molecule.
  /// `containsTheFractionalMolecule` alone is not enough: it is true for every component of a box outside a
  /// serial Gibbs swap, including conventional GCMC that has no lambda coordinate.
  /// 'hasFractionalMolecule' is not enough either: it is also set for a component whose only fractional molecule
  /// is that of a conventional Gibbs, a pair or a group CFCMC move (the partner and the satellites included).
  /// Such a component never leaves bin 0 of its GC histogram, which was lowered there on every step, some twenty
  /// times deeper than the histogram the move really walks.
  bool lambdaWangLandauIsActive(std::size_t componentId) const
  {
    return gcFractionalMoleculeIsActive(componentId) && usesGCLambda(componentId);
  }
  /// Whether the fractional molecule of 'componentId' on the GC lambda coordinate is active in this box.
  /// 'containsTheFractionalMolecule' belongs to the serial Gibbs CFCMC swaps: the fractional molecule of a
  /// component that uses them is active in one box at a time and switched off in the other, each component on
  /// its own. The fractional molecule of a box-local move (SwapCFCMC, SwapCBCFCMC, their Widom moves, a pinned GC
  /// lambda) of another component in the same boxes never leaves its box and is never switched off: read through
  /// the flag of the box, its Wang-Landau bias, lambda histogram, dU/dlambda and its factor in System::weight()
  /// were dropped whenever the Gibbs fractional molecule of the other component was in the other box.
  bool gcFractionalMoleculeIsActive(std::size_t componentId) const
  {
    if (componentId < numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size() &&
        numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz)
    {
      return containsTheFractionalMolecule(componentId);
    }
    return true;
  }
  /// Whether 'componentId' has a fractional molecule on the GC lambda coordinate (the histogram 'lambdaGC'):
  /// that of SwapCFCMC, SwapCBCFCMC, their Widom moves, a pinned GC lambda, or the serial Gibbs CFCMC swaps.
  bool usesGCLambda(std::size_t componentId) const
  {
    return componentId < components.size() &&
           (numberOfGCFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz ||
            numberOfPairGCFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz ||
            numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz);
  }

  /// Refuses polarization with a framework that has mobile (flexible or rigid-group) atoms. The input reader refuses
  /// this combination; a system put together in code reaches a driver without that check. The polarization field of
  /// the framework is taken from the structure factor of its lab-fixed atoms: the charges of mobile framework atoms
  /// are missing from the Monte Carlo field differences, and the energies drift.
  void refusePolarizationWithMobileFramework(std::string_view driver) const
  {
    if (forceField.computePolarization && framework.has_value() && framework->hasMobileAtoms())
    {
      throw std::runtime_error(std::format(
          "{} with 'ComputePolarization' is not supported with a flexible or mixed framework (its mobile atoms are "
          "not part of the framework field)\n",
          driver));
    }
  }

  void removeRedundantMoves();
  void rescaleMoveProbabilities();
  void determineSwappableComponents();
  void determineFractionalComponents();
  /// A reason when a component enables a fractional-molecule move for which the system holds no fractional
  /// molecule (the moves were switched on after the system was built), std::nullopt otherwise.
  std::optional<std::string> missingFractionalMoleculeReason() const;
  /// The components a move of the tables inserts or deletes (their own swaps, and the partners, satellites and
  /// targets of the swaps of others).
  std::vector<bool> swappableFromMoves() const;
  /// Why the move tables no longer match the state derived from them at construction; empty when they do.
  std::optional<std::string> staleMoveSetupReason() const;
  void createReactionFractionalMolecules();
  void createParallelReactionFractionalMolecules();
  void createSerialReactionFractionalMolecules();
  void precomputeReactionFractionalLayout() noexcept;
  void syncReactionFractionalMoleculeIndices() noexcept;
  void incrementReactionFractionalMoleculeIds(std::size_t componentId) noexcept;
  void initializeReactionLambdaHistograms(std::size_t numberOfBlocks, std::size_t numberOfLambdaBins);
  [[nodiscard]] double reactionDUdlambda(const Reaction& reaction) const noexcept;

  /// Instantaneous dU/dlambda of the lambda coordinate driving dUdlambda-group 'groupId'. The
  /// VDW/charge/Ewald parts are maintained incrementally in 'runningEnergies'; the polarization part is
  /// evaluated on demand from the incrementally-maintained stored electric field.
  [[nodiscard]] double currentDUdlambda(double lambda, std::size_t groupId) const noexcept;
  void syncReactionLambdaBin(Reaction& reaction) noexcept;
  void syncReactionLambdaBins() noexcept;
  [[nodiscard]] bool usesReactionConventionalCFCMC() const noexcept;
  [[nodiscard]] bool usesSerialReactionCFCMC() const noexcept;
  [[nodiscard]] bool usesParallelReactionCFCMC() const noexcept;
  [[nodiscard]] bool usesGibbsConventionalCFCMC() const noexcept;
  /// Whether a component moves by the serial Gibbs swap (GibbsSwapCFCMC or GibbsSwapCBCFCMC): one active
  /// fractional molecule travels between the boxes, the other box holds a switched-off placeholder.
  [[nodiscard]] bool usesGibbsSwapCFCMC() const noexcept;
  void initializeGibbsConventionalFractionalMolecules(bool complementaryBox = false) noexcept;
  void initializeFixedLambdaFractionalMolecules();
  void initializeGibbsSwapFractionalMoleculeGroupIds() noexcept;
  [[nodiscard]] bool hasReactionFractionalMolecules() const noexcept;
  [[nodiscard]] PropertyLambdaProbabilityHistogram& activeReactionLambdaHistogram(Reaction& reaction) noexcept;
  [[nodiscard]] const PropertyLambdaProbabilityHistogram& activeReactionLambdaHistogram(
      const Reaction& reaction) const noexcept;
  void reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept;
  void reactionLambdaSampleOccupancy() noexcept;
  void reactionLambdaClearBookkeeping() noexcept;
  void reactionLambdaFinalize() noexcept;
  [[nodiscard]] bool componentDrivesPairSwapLambda(std::size_t componentId, Move::Types move) const noexcept;
  [[nodiscard]] bool componentDrivesGroupSwapLambda(std::size_t componentId, Move::Types move) const noexcept;
  /// The component whose group-swap lambda histogram drives the first group fractional sub-slot of
  /// 'componentId' for the given group CFCMC move (the driver itself or the first component listing
  /// 'componentId' among its GroupComponents). Returns std::nullopt when there is none. A component may
  /// belong to several groups (a counter-ion shared by two salts): its group sub-slots are laid out
  /// driver by driver in component order, each driver's central slot first and then one per occurrence
  /// among that driver's satellites; see groupSwapFractionalSubSlotRange and groupSwapLambdaDriverOfSubSlot.
  [[nodiscard]] std::optional<std::size_t> groupSwapLambdaDriver(std::size_t componentId,
                                                                 Move::Types move) const noexcept;
  /// The group fractional sub-slots of 'componentId' that belong to the group of 'driverComponentId' for
  /// the given group CFCMC move: {first sub-slot, count} (count 0 when the component is not in that group).
  [[nodiscard]] std::pair<std::size_t, std::size_t> groupSwapFractionalSubSlotRange(std::size_t componentId,
                                                                                    std::size_t driverComponentId,
                                                                                    Move::Types move) const noexcept;
  /// The driver whose group owns the group fractional sub-slot 'subIndex' of 'componentId'.
  [[nodiscard]] std::optional<std::size_t> groupSwapLambdaDriverOfSubSlot(std::size_t componentId, std::size_t subIndex,
                                                                          Move::Types move) const noexcept;
  void assignDUdlambdaGroups();
  [[nodiscard]] std::uint8_t fractionalSlotDUdlambdaGroupId(std::size_t componentId,
                                                            std::size_t slotIndex) const noexcept;
  /// The largest Wang-Landau scaling factor of the lambda biases that are walked in this system (a pinned lambda
  /// has none); empty without such a bias. A lambda on the chain of a transition matrix is not among them.
  [[nodiscard]] std::optional<double> largestLambdaWangLandauFactor() const;
  void pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept;
  void pairSwapLambdaSampleOccupancy() noexcept;
  void pairSwapLambdaClearBookkeeping() noexcept;
  [[nodiscard]] double pairSwapLambdaMinBias() const noexcept;
  void pairSwapLambdaNormalize(double minBias) noexcept;
  void pairSwapLambdaWriteBiasingFiles(std::size_t systemId);
  [[nodiscard]] double reactionLambdaMinBias() const noexcept;
  void reactionLambdaNormalize(double minBias) noexcept;
  /// Shifts every lambda bias of this system (GC, pair and group swaps, reactions) so that its smallest value
  /// is zero, each histogram by its own minimum: a shift common to all of them would underflow the weight of
  /// a shallow histogram next to a deep one. The histograms of one serial Rx/CFC reaction share a shift, the
  /// side-switch acceptance comparing the two. For the drivers whose systems do not exchange lambda biases.
  void normalizeLambdaBiasFactors() noexcept;
  /// The same for the systems of one simulation. The GC histograms of a component that the serial Gibbs CFCMC
  /// swaps move between the boxes share one shift: the box switch compares the bias of the two boxes at the same
  /// bin. One shift for every histogram of every system, as was applied, left a shallow histogram hundreds
  /// above a deep one (a conventional Gibbs or pair histogram next to a GC one, a co-adsorbate with its own
  /// lambda), and its weight exp(-bias) at zero for the whole production run.
  static void normalizeLambdaBiasFactors(std::span<System> systems) noexcept;
  void reactionLambdaWriteBiasingFiles(std::size_t systemId);
  void reactionLambdaSampleProductionHistograms(std::size_t blockIndex) noexcept;
  void rescaleMolarFractions();
  /// For each component the driver of the pair swap it is the partner ion of, if any.
  static std::vector<std::optional<std::size_t>> pairSwapDriverOf(std::span<const Component> components);
  /// ln(beta f) of each component with a 'ChemicalPotential'; both ions of a pair-swap salt carry the mean of theirs.
  static std::vector<std::optional<double>> imposedLogFugacities(std::span<const Component> components, double beta);
  /// Sets the mole fractions (and unit fugacity coefficients) of the components with a 'ChemicalPotential' at the
  /// given temperature and returns the reservoir fugacity P = sum_i f_i in internal units (zero without one).
  static double imposeChemicalPotentials(std::vector<Component>& components, double temperature);
  void computeComponentFluidProperties();
  void computeNumberOfPseudoAtoms();
  /// Rebuilds the scaling-dependent aggregates from the current molecule atoms: effectiveNumberOfPseudoAtomsVDW and
  /// fractionalPseudoAtomCountsPerGroup (tail corrections) and the Coulomb-scaled net charges (Ewald net-charge
  /// correction, see 'computeNetCharge'). Called after every accepted change of the atom scaling.
  void computeTailCorrectionCounts();
  /// Rebuilds netChargeAdsorbates, netChargePerComponent and netCharge as the Coulomb-scaled charge of the current
  /// molecule atoms plus the framework charge.
  void computeNetCharge();
  /// Coulomb-scaled charge sum(scalingCoulomb * charge) of a set of atoms.
  [[nodiscard]] static double scaledNetCharge(std::span<const Atom> atoms);
  /// Incrementally adds a single atom's contribution to the aggregated tail-correction counts.
  void addAtomToTailCorrectionCounts(const Atom& atom);
  /// Incrementally removes a single atom's contribution from the aggregated tail-correction counts.
  void removeAtomFromTailCorrectionCounts(const Atom& atom);
  void optimizeMCMoves();

  std::string writeOutputHeader() const;
  std::string writeNumberOfPseudoAtoms() const;
  std::string writePreInitializationStatusReport(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  std::string writeInitializationStatusReport(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  std::string writeEquilibrationStatusReportMC(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// One line describing the Monte Carlo cell list (grid, neighbourhood size, rebuild count), or that it is disabled.
  std::string writeCellListStatus() const;
  std::string writeEquilibrationStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// Production status report; 'progress' = (current cycle, number of cycles) enables the rate/ETA line.
  std::string writeProductionStatusReportMC(
      const std::string& statusLine, std::optional<std::pair<std::size_t, std::size_t>> progress = std::nullopt) const;
  std::string writeProductionStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// Writes the files of the properties sampled by the Monte Carlo drivers (radial distribution functions, density
  /// grid, energy and number-of-molecules histograms, molecule properties, end-to-end ACF, shape and backbone).
  void writeSampledPropertiesMC(std::size_t systemId, std::size_t currentCycle);
  /// Writes the time-evolution properties (number of molecules, volume, conserved energy) at 'absoluteCurrentCycle';
  /// 'lastWrite' (with the number of cycles completed) writes every collected sample.
  void writePropertiesEvolution(std::size_t systemId, std::size_t absoluteCurrentCycle, bool lastWrite = false);
  std::string writeMBXStatus() const;
  void configureEnergyTermsLog(std::string filePath, bool append);
  void flushEnergyTermsLog() const;
  void writeAcceptedEnergyLog(std::string_view moveType, std::size_t componentId, const RunningEnergy& totalEnergy,
                              std::span<const double> mbxTerms, double energyDifference,
                              double acceptanceProbability) const;

  /**
   * Write one completed, non-mutating Widom trial to the dedicated Widom CSV.
   * The live loading remains N; trialTotalEnergy describes only the hypothetical N+1 state.
   */
  void writeWidomEnergyLog(std::size_t componentId, const RunningEnergy& trialTotalEnergy,
                           std::span<const double> mbxTerms, double insertionEnergy, double widomWeight) const;

  std::string writeSystemStatus() const;
  std::string writeComponentStatus() const;
  std::string writeMCMoveStatistics() const;

  /// Whether the periodic status reports include the compact move-statistics table ('PrintMoveStatistics').
  bool printMoveStatistics{true};

  /// Cycle and wall-clock time of the previous periodic status report (for the rate/ETA line).
  mutable std::optional<std::pair<std::size_t, std::chrono::steady_clock::time_point>> previousStatusReport;

  /**
   * \brief Compact move-statistics table for the periodic status reports.
   *
   * One line per Monte Carlo move (per component and for the system moves) with the attempts and
   * acceptance since the previous report and cumulative, the current maximum change, and the share of
   * the move CPU time. Moves with at least 1000 attempts and no acceptance are flagged. Marks the
   * statistics as reported (start of the next window). Empty when there are no moves.
   */
  std::string writeMoveStatisticsSummary() const;

  /// Elapsed time since the previous report, cycle rate, and estimated time to the end of the stage.
  std::string writeProgressLine(std::size_t currentCycle, std::size_t numberOfCycles) const;

  nlohmann::json jsonSystemStatus() const;
  nlohmann::json jsonMBXMCExecution() const;
  nlohmann::json jsonComponentStatus() const;
  nlohmann::json jsonMCMoveStatistics() const;

  void insertMolecule(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms);
  void insertMoleculePolarization(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms,
                                  std::span<double3> electricField);
  void insertFractionalMolecule(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms,
                                std::size_t moleculeIndex);
  void insertFractionalMoleculeAtIndex(std::size_t selectedComponent, std::size_t moleculeIndex,
                                       const Molecule& molecule, std::vector<Atom> atoms);
  void insertReactionFractionalMolecule(std::size_t selectedComponent, std::size_t moleculeIndex,
                                        const Molecule& molecule, std::vector<Atom> atoms, bool isReactant,
                                        double lambda, std::uint8_t dUdlambdaGroupId);
  void insertSerialReactionFractionalMolecule(std::size_t selectedComponent, std::size_t moleculeIndex,
                                              const Molecule& molecule, std::vector<Atom> atoms, double lambda,
                                              std::uint8_t dUdlambdaGroupId);
  void deleteMolecule(std::size_t selectedComponent, std::size_t selectedMolecule, const std::span<Atom> atoms);
  void deleteFractionalMolecule(std::size_t selectedComponent, std::size_t selectedMolecule,
                                const std::span<Atom> atoms);

  /**
   * \brief Exchanges two molecules of one component, slot for slot.
   *
   * The atoms with their dynamics and stored electric field, and the molecule record, change places; what
   * names a slot stays behind: the molecule id of the atoms and the atom index of the record. The cross-link
   * sites follow their molecules. The counts, the charges and the tail-correction bookkeeping are unchanged by
   * construction. The cell list is kept current.
   */
  void swapMolecules(std::size_t selectedComponent, std::size_t moleculeA, std::size_t moleculeB);

  /**
   * \brief Makes fractional molecule 'moleculeIndex' of the component a whole molecule in place: it moves to the
   * end of the component with its atoms, dynamics, field, tags and record (the molecules after it shift down by
   * one), and leaves the fractional count for the integer count.
   *
   * The scaling of its atoms is the caller's, and so are the net charge and the tail-correction counts that depend
   * on it ('computeTailCorrectionCounts'). The cell list is invalidated.
   */
  void makeFractionalMoleculeWhole(std::size_t selectedComponent, std::size_t moleculeIndex);

  /**
   * \brief Makes whole molecule 'moleculeIndex' of the component the fractional molecule of slot 'slotIndex' in
   * place: it moves to the slot with its atoms, dynamics, field, tags and record (the molecules from the slot up
   * to its old position shift up by one), and leaves the integer count for the fractional count. The molecule must
   * not carry cross-links. The scaling and the counts are the caller's, as in 'makeFractionalMoleculeWhole'.
   */
  void makeWholeMoleculeFractional(std::size_t selectedComponent, std::size_t moleculeIndex, std::size_t slotIndex);

  /// Moves molecule 'moleculeIndex' of the component to 'newIndex' of the component, the molecules in between
  /// shifting by one; the atoms with their dynamics, field and tags, the record and the cross-link sites follow.
  void moveMolecule(std::size_t selectedComponent, std::size_t moleculeIndex, std::size_t newIndex);

  /**
   * \brief The exchange of 'swapMolecules' between a molecule of this system and one of 'other', of the same
   * component index in both (the boxes of a Gibbs ensemble).
   *
   * The cell list of each system is refreshed for its slot; a caller that goes on editing the exchanged atoms (a
   * slot records the group id and scaling of its atom) applies the span again with 'cellListAtomsMoved'. Calling
   * it a second time with the same arguments undoes the exchange. A molecule carrying a cross-link can not change
   * system (the moves guarantee that): the call throws.
   */
  void exchangeMolecule(System& other, std::size_t selectedComponent, std::size_t molecule, std::size_t otherMolecule);

  /**
   * \brief Exchanges the configuration with 'other' (replica exchange).
   *
   * Everything that belongs to the positions changes systems: the adsorbate atoms with their dynamics, electric
   * fields and potentials, the molecule and rigid-group records, the molecule counts, the adsorbate charges and
   * degrees of freedom, the cross-link topology, the fractional-molecule state with its lambda bins, and the box
   * when there is no framework. The thermodynamic state, the force field, the learned biases, the move controls
   * and the statistics stay. The cell lists are invalidated; both systems need 'rebuildConfigurationDerivedState'
   * afterwards.
   */
  void exchangeConfiguration(System& other);

  /**
   * \brief Swaps the ensemble averages of two systems.
   *
   * For an exchange that moves the thermodynamic state between two systems and leaves the configurations where
   * they are (the lambda exchange of the parallel thermodynamic integration): the averages are those of a state,
   * so they move with it. Swapped are the block averages (energies, loadings, enthalpies, partial molar
   * properties, temperatures, pressure, box), the elastic-constant fluctuations, the radial distribution
   * functions, the density grid, the histograms and the molecule properties. The time series and correlation
   * functions (mean-squared displacement, autocorrelations, evolutions, movies) describe the trajectory of the
   * configuration and stay, as do the lambda histograms, which are binned by lambda already. The Widom averages
   * and the move statistics of every component, and the move statistics of the system, go with the state too.
   */
  void swapEnsembleAverages(System& other) noexcept;

  /**
   * \brief Exchanges what names and accompanies the atoms at two storage indices, leaving the atoms themselves
   * as they are: the tags (with their inverse entries), the dynamics and the stored electric field.
   *
   * For a move that has written exchanged coordinates into two slots, so that the physical atoms changed slots
   * while the slots kept their chemistry (double bridging: two chains exchange their tails).
   */
  void exchangeAtomTags(std::size_t atomA, std::size_t atomB);

  /// Throws when the polymer link table is activated: its group bookkeeping is laid out over the molecules at
  /// activation, so no molecule may be inserted, deleted, moved or exchanged afterwards ('operation' names the
  /// attempt). Called by every primitive above that changes the molecule layout.
  void checkPolymerLayoutIsFixed(std::string_view operation) const;

  /// Hands the lowest free tags, or new ones, to 'count' atoms just inserted at 'offset' of 'atomData'.
  void insertAtomTags(std::size_t offset, std::size_t count);
  /// Frees the tags of the 'count' atoms at 'offset' of 'atomData' (before their erase) and erases them.
  void eraseAtomTags(std::size_t offset, std::size_t count);
  /// Numbers the atoms afresh in storage order.
  void resetAtomTags();
  /// Rebuilds 'atomIndexOfTag' from 'atomTags' (a restart); throws when a tag is the free-tag marker.
  void rebuildAtomIndexOfTag();
  /// Throws when the tags are not distinct with 'atomIndexOfTag' their exact inverse.
  void checkAtomTags() const;

  /// Rewrites the molecule records and the per-atom molecule and component ids after the atom array changed size
  /// or order. The layout of the components before 'firstComponent' is unchanged by an insertion into or a
  /// deletion from a later one and is left alone.
  void updateMoleculeAtomInformation(std::size_t firstComponent = 0);
  void checkMoleculeIds();

  std::vector<Atom> randomConfiguration(RandomNumber& random, std::size_t selectedComponent,
                                        const std::span<const Atom> atoms);

  /**
   * \brief Generates an equilibrated ideal-gas molecule placed randomly in the simulation box.
   *
   * Produces a trial molecule at a uniformly random center-of-mass position in the box with a uniformly
   * random overall orientation. Rigid components use their fixed reference geometry. Flexible components
   * draw an internal conformation from the ideal-gas (intra-molecular) Boltzmann distribution
   * exp(-beta * U_intra) via equilibratedIdealGasConformation, so that the conventional (non-CBMC)
   * swap/CFCMC/Gibbs acceptance rules, which do not include the intra-molecular energy, sample the correct
   * distribution.
   *
   * \param random A random number generator instance.
   * \param selectedComponent The component to generate a molecule for.
   * \return A pair containing the equilibrated molecule and its corresponding atoms.
   */
  std::pair<Molecule, std::vector<Atom>> equilibratedIdealGasMoleculeRandomInBox(RandomNumber& random,
                                                                                 std::size_t selectedComponent);

  /**
   * \brief Samples an ideal-gas (isolated) internal conformation of a flexible molecule.
   *
   * Runs a short Markov chain of CBMC reinsertion moves on an isolated scratch molecule (no framework, no
   * other molecules, no external field), so the growth samples only the intra-molecular potential. The
   * accepted conformation is therefore an unbiased draw from the ideal-gas Boltzmann distribution
   * exp(-beta * U_intra). The result is returned centered on its mass center. Rigid components (or those
   * with fewer than two atoms) return the reference geometry unchanged.
   *
   * \param random A random number generator instance.
   * \param selectedComponent The component to sample an internal conformation for.
   * \param singleTrialDirection Grow with one trial direction per step (the same distribution, see
   *        buildConformationReservoirs).
   * \return The sampled, mass-centered internal conformation.
   */
  std::vector<Atom> equilibratedIdealGasConformation(RandomNumber& random, std::size_t selectedComponent,
                                                     bool singleTrialDirection = false);

  /**
   * \brief Fills each flexible/semi-flexible component's ideal-gas conformation reservoir.
   *
   * For every component with more than one atom that is not fully rigid, draws a fixed number of
   * independent conformations from the ideal-gas Boltzmann distribution exp(-beta * U_intra) (via
   * equilibratedIdealGasConformation) and stores them in Component::conformationReservoir. The CBMC
   * internal Monte-Carlo seeds each grow from a random member, which decorrelates successive grows and
   * (together with the ring conformer-hopping move) samples every ring conformer. The reservoir seeds
   * the internal MC only; it does not enter any Rosenbluth weight. Built once at the system temperature
   * with a fixed local RNG so it does not perturb the simulation's random stream; a temperature change
   * (e.g. parallel tempering) would require rebuilding it. Because drivers that change the temperature
   * call this to rebuild, it first re-prepares the growth plans for the current 'beta'
   * (prepareGrowthPlans).
   */
  void buildConformationReservoirs();

  /**
   * \brief Prepares every component's cached CBMC growth plans for the system's current 'beta'
   * (Component::prepareGrowthPlans): fills the frozen base-coupling constants of the flexible attach
   * steps. Must run before the first grow, and again after any change of the temperature.
   */
  void prepareGrowthPlans();

  /**
   * \brief Fills each flexible component's recoil-growth openness reference conformations.
   *
   * When recoil growth is enabled, draws a few independent ideal-gas conformations per flexible
   * multi-atom component (via equilibratedIdealGasConformation, forced through the CBMC path) and
   * stores them in Component::recoilReferenceConformations. The recoil-growth open/closed test measures
   * every trial direction against the same growth step evaluated in these conformations (per-step
   * maximum energy), so molecules whose correctly grown chains carry unavoidable intramolecular strain
   * (crowded united-atom beads) are not rejected as 'closed'. Built once with a fixed local RNG so the
   * reference is a fixed constant of the run (grow and retrace share it; detailed balance holds).
   */
  void buildRecoilReferenceConformations();

  /**
   * \brief Works out the blocking pockets of the components that asked for them.
   *
   * A component with 'BlockingPockets' : 'auto' has its spheres measured from the framework here, for a probe
   * standing for the molecule, and the request is cleared once they are. This has to happen after the
   * framework is in place and before a single molecule is put anywhere, which is the whole of the reason it
   * is done by the system rather than by the reader: the spheres are a property of the framework, and the
   * framework does not exist while the components are being read.
   *
   * \throws std::runtime_error If a component asking for them has no framework or no atoms.
   */
  void computeAutomaticBlockingPockets();

  bool insideBlockedPockets(const Component& component, std::span<const Atom> molecule_atoms) const;

  /**
   * \brief Samples the block averages of the thermodynamic properties of the current state.
   *
   * \param kineticEnergiesFromRunningEnergies When true the temperatures are formed from the kinetic energies
   *        stored in 'runningEnergies' (set by the molecular-dynamics step) instead of being recomputed from the
   *        velocities in 'moleculeData' / the atom dynamics. The GPU-resident integrator keeps the velocities on
   *        the device and only downloads them when the host needs them (every 'PrintEvery' cycles or for a
   *        per-step property), so the host velocities are stale in between; the kinetic energies of the step are
   *        reduced on the device and are current every cycle.
   */
  void sampleProperties(std::size_t systemId, std::size_t currentBlock, std::size_t currentCycle,
                        bool kineticEnergiesFromRunningEnergies = false, bool excessPressureIsCurrent = true);
  void samplePropertiesEvolution(std::size_t absoluteCurrentCycle);

  void writeCPUTimeStatistics(std::ostream& stream) const;

  /**
   * Molecular (center-of-mass) excess pressure: evaluates framework + intermolecular + Ewald site
   * forces (no intramolecular) into a scratch gradient buffer, then applies the atomic-to-molecular
   * virial correction. Does not mutate live AtomDynamics gradients used by MD.
   */
  // 'symmetrize' averages the off-diagonal pairs of the tensor (the reported pressure and the symmetric cell
  // modes). Without it the tensor is the derivative of the energy to the cell rate itself, element (row i, column
  // j) for the rate that moves coordinate i along the arm j: its antisymmetric part holds the torques on the
  // molecules, which the upper-triangular cell modes of the barostat have to see.
  [[nodiscard]] std::pair<EnergyStatus, double3x3> computeMolecularPressure(bool symmetrize = true);
  /// Refresh the MC pressure sample, with a scalar virial when selected. Full tensor callers keep
  /// computeMolecularPressure().
  void updateMolecularPressureForMC(double logVolumeStep = 1.e-5);
  [[nodiscard]] MBXEngine::Options::LocalEnergyModes mbxEffectiveLocalEnergyModes() const
  {
    const bool localWater =
        mbxMCAcceleration.localWaterClusters && !components.empty() && components.front().name == "h2o";
    return mbxScalarOptions(false).localEnergyModes(localWater);
  }

 private:
  [[nodiscard]] MBXEngine::Options mbxScalarOptions(bool directPolarizationOnly) const;
  [[nodiscard]] std::optional<double> waterIsotropicMBXVirial(double logVolumeStep, std::string_view& backend) const;
  std::pair<EnergyStatus, double3x3> computeMolecularPressureImpl(bool symmetrize, bool separateMBXVirial);

 public:
  /// True when the force-based RDF is enabled and should sample on this cycle.
  [[nodiscard]] bool forceBasedRDFSampleDue(std::size_t currentCycle) const;

  /**
   * Accumulate the Borgis force-based RDF from site gradients already stored in atomDynamics
   * (e.g. after an MD integrator force evaluation). Does not recompute forces.
   */
  void sampleForceBasedRDFFromCurrentGradients(std::size_t currentCycle, std::size_t currentBlock);

  /**
   * Evaluate full site gradients (framework + inter + Ewald + intramolecular) and sample the
   * force-based RDF. Use this on the MC path so flexible molecules get bonded forces in Borgis.
   */
  void sampleForceBasedRDFWithFullGradients(std::size_t currentCycle, std::size_t currentBlock);

  /**
   * Rigidly translate every molecule so its center of mass scales with the box, keeping internal geometry
   * fixed. Returns the scaled molecules and the scaled *molecule* atoms only (framework atoms excluded),
   * matching the molecule-atom spans expected by the inter-molecular and Ewald energy routines.
   */
  std::pair<std::vector<Molecule>, std::vector<Atom>> scaledCenterOfMassPositions(double scale) const;

  std::pair<std::vector<Molecule>, std::vector<Atom>> scaledCenterOfMassPositions(const SimulationBox& oldBox,
                                                                                  const SimulationBox& newBox) const;

  void writeComponentFittingStatus(std::ostream& stream, const std::vector<std::pair<double, double>>& rawData) const;

  void createExternalFieldInterpolationGrid(std::ostream& stream, std::size_t systemId);
  void createFrameworkInterpolationGrids(std::ostream& stream);

  /// The number of blocks the averages of the system are kept in.
  std::size_t numberOfBlocks() const { return averageEnergies.numberOfBlocks; }

  /// Whether the system, its components and its reactions all keep their statistics in this number of blocks.
  bool hasNumberOfBlocks(std::size_t numberOfBlocks) const;

  /// Sizes the averages and the sampled properties of the system, of its components and of its reactions for
  /// another number of blocks. What is not sized for it yet is made anew, without the samples taken so far; the
  /// settings are kept. A driver has one number of blocks, and a sample of a later block written to statistics
  /// of fewer blocks went past their end.
  void setNumberOfBlocks(std::size_t numberOfBlocks);

  void setThermostat(const std::optional<Thermostat>& thermo);
  void setThermobarostat(const std::optional<Thermobarostat>& barostat);

  void setSamplePDBMovie(const std::optional<SampleMovie>& movie);
  void updateSamplePDBMovie(std::size_t systemId, std::size_t currentCycle);

  void setNumberOfMoleculesHistogram(const std::optional<PropertyNumberOfMoleculesHistogram>& hist);
  void setAverageEnergyHistogram(const std::optional<PropertyEnergyHistogram>& hist);
  void setPropertyDensityGrid(const std::optional<PropertyDensityGrid>& grid);

  void setPropertyNumberOfMoleculesEvolution(std::optional<PropertyNumberOfMoleculesEvolution> property);
  void setPropertyVolumeEvolution(std::optional<PropertyVolumeEvolution> property);
  void setPropertyConservedEnergyEvolution(std::optional<PropertyConservedEnergyEvolution> property);

  void setPropertyConventionalRDF(const std::optional<PropertyConventionalRadialDistributionFunction>& rdf);
  void setPropertyRDF(const std::optional<PropertyRadialDistributionFunction>& rdf);
  /// Sets the MD time step, also of the thermostat, the thermobarostat and the correlation functions that were set
  /// up with the time step before (each keeps a copy of it).
  void setTimeStep(double dt);
  void setPropertyMSD(const std::optional<PropertyMeanSquaredDisplacement>& msd);
  void setPropertyVACF(const std::optional<PropertyVelocityAutoCorrelationFunction>& vacf);
  void setPropertyRadicalWaitingTimes(const std::optional<PropertyRadicalWaitingTimes>& property);
  void setPropertyPolymerChains(const std::optional<PropertyPolymerChains>& property);

  /// Creates the intra-molecular analyses requested by the components (their 'moleculePropertiesSettings',
  /// 'moleculeShapeSettings', 'moleculeBackboneSettings' and 'endToEndACFSettings'): the molecule-properties
  /// histograms, the shape descriptors, the backbone statistics and the end-to-end autocorrelation function.
  /// Call once the components, the molecules and the time step are known; throws when a component asks for an
  /// analysis it cannot support (e.g. the autocorrelation function without end-to-end atoms).
  /// 'timeAxisInPicoseconds' selects the lag axis of the autocorrelation function: the MD time step for the
  /// molecular-dynamics drivers, cycles for the Monte Carlo drivers (where 'timeStep' is meaningless).
  void initializeMoleculeProperties(std::size_t numberOfBlocks, bool timeAxisInPicoseconds);

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const System& s);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, System& s);
  static Archive<std::ifstream>& readArchive(Archive<std::ifstream>& archive, System& s, bool forMinimization);

  nlohmann::json moleculeCoordinatesJSON() const;
  void writeProductionFrame(std::size_t systemId, std::size_t completedCycle) const;
  void writeRestartFile(std::size_t systemId);

  std::string repr() const;
};
