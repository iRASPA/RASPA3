module;
#include <cstdlib>

export module mbx_state;

import std;

import json;
import mc_moves_move_types;
import mbx_engine;

export /**
        * \brief MBX PME settings of one system in simulation.json.
        *
        * A value that is set replaces the value of the MBX settings file.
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

/// The MBX options a system is constructed with.
export struct MBXSystemOptions
{
  bool enabled{false};
  std::optional<std::string> settingsPath{};
  std::optional<bool> cacheFrameworkField{};
  std::optional<bool> reuseStateEnergy{};
  std::optional<std::size_t> cbmcBlockLength{};
  std::optional<bool> reuseFrameworkSiteFields{};
  std::optional<bool> blockDuringEquilibration{};
  bool constructWithGPUPME{false};
  MBXSettingOverrides settingOverrides{};
  bool flexibleWater{false};
  bool gpuFlexibleWater{false};
  bool forMinimization{false};
};

/// How the MBX energies of a Monte Carlo run are evaluated: the options of simulation.json and the automatic choices.
export struct MBXMCAcceleration
{
  // Runtime I/O policy comes from the current input, including after a binary restart.
  bool keepCacheOnCheckpointWrite{};
  bool bufferedEnergyLog{};
  bool localWaterClusters{};
  bool gpuWaterTwoBody{};
  bool gpuWaterTwoBodyRebuilds{};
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
  std::string tuneSnapshot{};  // No timings, random numbers or device allocations.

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
    if (tmp.gpuPackedTermResults && (!tmp.gpuFusedDimerRows || !tmp.gpuLocalRealDispersion ||
                                     !tmp.gpuReciprocalDispersion || (!tmp.gpuWaterTrimers && !tmp.localMonomerEnergy)))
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
      throw std::invalid_argument("MBXGPUInductionConditionalGraph requires the induction graph and automatic polling");
    if (gpuFP32DefectCorrection && (gpuInductionConditionalGraph || gpuInductionNeighborPreconditioner))
      throw std::invalid_argument("FP32 defect correction cannot use the conditional graph or neighbor preconditioner");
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

/// Counts of the pressure samples by the way they were computed.
export struct MBXPressureDiagnostics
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

/// Electrostatic terms at the current configuration for the guest Ewald block reference, in kcal/mol.
export struct MBXGuestEwaldGap
{
  double gap{};           // U_target - U_reference = permanent + induction - hostGuestReference - guestGuestDirect
  double induction{};     // MBX induced electrostatics
  double permanent{};     // MBX permanent electrostatics as included in U_target
  double hostGuestMBX{};  // MBX host-guest permanent energy, 2 * Eperm_ext
  double hostGuestReference{};  // C * sum_i q_i phi_host(r_i), recalculated from the framework field cache
  double guestGuestPME{};       // MBX guest-guest permanent energy, Eperm - Eperm_ext
  double guestGuestDirect{};    // Guest-guest direct Ewald sum, recalculated from the coordinates
};

/// One persistent engine per strained endpoint of the isotropic GPU virial. Each keeps its settings, MBX slots and
/// local cluster caches between pressure samples. A copy or assignment never shares an engine: it starts empty.
export struct MBXPressureProbes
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

/**
 * \brief The MBX part of a System: the settings and options of the model, the state of the moves, and the caches.
 */
export struct MBXState
{
  MBXState() = default;
  explicit MBXState(const MBXSystemOptions& options)
      : cacheFrameworkField(options.cacheFrameworkField),
        reuseStateEnergy(options.reuseStateEnergy),
        cbmcBlockLength(options.cbmcBlockLength),
        reuseFrameworkSiteFields(options.reuseFrameworkSiteFields),
        blockDuringEquilibration(options.blockDuringEquilibration),
        useGPUPME(options.constructWithGPUPME),
        gpuFlexibleWaterElectrostatics(options.gpuFlexibleWater),
        flexibleWater(options.flexibleWater),
        settingOverrides(options.settingOverrides)
  {
  }

  // Settings are captured when the input is read and carried in binary checkpoints.
  std::string settings{};
  mutable double frameworkPermanentEnergy{};  // kcal/mol
  mutable bool frameworkPermanentEnergyValid{false};
  // The number above is not the energy of the bare host but a zero in its place: the joint HMC of a UFF host has put
  // the evaluation off while the host is taken from its field, which needs none. Set and cleared within one call of
  // System::sampleUFFHost; like the flag above it is not in a restart file.
  mutable bool frameworkPermanentEnergyDeferred{false};
  mutable std::array<double, 9> frameworkEnergyHostCell{};
  mutable std::vector<double> frameworkEnergyHostXYZ{};
  std::string settingsFilePath{};
  std::optional<bool> cacheFrameworkField;
  std::optional<bool> reuseStateEnergy;
  std::optional<std::size_t> cbmcBlockLength;
  std::optional<bool> reuseFrameworkSiteFields;
  std::optional<bool> blockDuringEquilibration;
  MBXMCAcceleration acceleration{};
  MBXPressureDiagnostics pressureTotals{};
  MBXPressureDiagnostics pressureProductionBaseline{};
  bool useGPUPME{false};
  bool gpuFlexibleWaterElectrostatics{false};  ///< Use the full water CUDA kernel for scalar energies only.
  bool gpuFlexibleWaterPressureVirial{false};
  bool gpuRigidWaterPressureVirial{false};
  std::string_view lastFlexiblePressureBackend{};  ///< Diagnostic for the last sample in the current process.
  std::optional<double>
      currentIsotropicExcessPressure;  ///< Last sampled isotropic excess pressure when the scalar estimator is used.
  bool flexibleWater{false};           ///< Sample the MB-pol one-body deformation energy of unconstrained bulk water.
  bool minimizationLBFGS{false};       ///< Runtime optimizer selection, including on binary continuation.
  bool numericalShear{false};          ///< Runtime fallback for native libraries without the symmetric dipole virial.
  unsigned
      minimizationWaterTerms{};  ///< Periodic derivatives: 1 dimer, 2 dispersion, 4 electrostatics, 8 molecular PCG.
  std::array<double, 8>
      waterDerivativeStats{};        ///< Per-run counts and last polarization diagnostics, not checkpoint data.
  bool minimizationGPUWater{false};  ///< Periodic water trimer energy, Cartesian gradients and virial on CUDA.
  bool minimizationCluster{false};   ///< Use the isolated native MBX Hamiltonian during fixed-cell minimization.
  // Trial and Hessian-displacement copies share the count of successful CUDA evaluations for this system.
  std::shared_ptr<std::atomic_size_t> minimizationGPUWaterTrimerCalls{};
  bool minimizationBoundarySpecified{false};  ///< Input alone; an omitted key inherits the boundary on restart.
  // The MBX PME settings of the input. The binary archive does not store them, because settings contains
  // their values.
  MBXSettingOverrides settingOverrides;
  std::optional<bool> blockClassicalReference{};
  bool blockClassicalActive{false};
  std::optional<bool> blockGuestEwald{};  ///< Use the incremental permanent reference only when requested.
  bool blockGuestEwaldActive{false};      ///< True only in the reversible inner proposal.
  bool blockSurrogate{false};             // Only active inside an unobservable trial block.
  /// Whether the induced dipoles of MBX polarize each other (the dipole equations, solved iteratively: the
  /// expensive part of MBX). Without it the sampled energy has the direct polarization only, -1/2 sum a E^2 for
  /// the field E of the permanent charges, as the polarization of the classical force field: a cheaper model for
  /// screening, and not the MBX potential.
  bool mutualInduction{true};
  /// What the input asks for, if it does: a binary restart holds the stored model to it. Not archived.
  std::optional<bool> mutualInductionInput{};
  /// Delayed acceptance: a move is first tested on the classical force field, and the MBX energy is evaluated only
  /// for the moves that pass (the second test makes the product exact for the sampled energy). Without it every
  /// trial is tested once, on the sampled energy.
  bool delayedAcceptance{true};
  /// What the input asks for, if it does: a binary restart keeps the stored choice otherwise. Not archived.
  std::optional<bool> delayedAcceptanceInput{};
  std::optional<bool> volumeDelayedAcceptance{};
  /// The moves the second test of the delayed acceptance saw (0) and accepted (1).
  std::array<std::array<std::size_t, 2>, std::to_underlying(Move::Types::Count)> acceptance{};
  /// The MBX systems, energies and host field of the last configurations. A cache, hence mutable and not archived:
  /// every evaluation passes the settings, the host and the molecules, and gets the same energy from an empty one.
  mutable MBXEngine engine{};
  mutable MBXPressureProbes pressureProbes{};

  /// Starts the statistics of the production.
  void startProduction()
  {
    acceptance = {};
    pressureProductionBaseline = pressureTotals;
  }
};
