module;
#include "mbx/gpu-pme/electrostatics_dispatch.h"

module mbx_input;

import std;

import finite_value;
import stringutils;
import json;
import atom;
import framework;
import component;
import simulationbox;
import forcefield;
import cif_reader;
import interpolation_energy_grid;
import cbmc_external_energy;
import mc_moves_move_types;
import mbx_engine;
import system;

#include "mbx/acceleration_plan.inc"

using namespace std::string_view_literals;

namespace
{
// The options of 'Systems[]' that belong to MBX. One name per line: tools/mbx/audit_acceleration.py reads this list.
constexpr std::string_view systemOptionNames[] = {
    "UseMBX",
    "MBXSettingsFile",
    "MBXFrameworkTopology",
    "MBXFrameworkAttempts",
    "MBXFrameworkEquilibrationAttempts",
    "MBXFrameworkTrace",
    "MBXFrameworkWriteEvery",
    "MBXGPUHMCHostGuest",
    "MBXHMCReuseEngineSlots",
    "MBXGPUJointIntegration",
    "MBXHMCReuseUFFEnergy",
    "MBXHMCRollback",
    "MBXHMCDeferEwald",
    "MBXHMCDeferBareHost",
    "MBXFrameworkMDSteps",
    "MBXFrameworkMDTimeStepFs",
    "MBXFrameworkMaxDisplacement",
    "MBXGPUFrameworkInternal",
    "MBXFrameworkVerify",
    "MBXMinimizationBoundary",
    "MinimizationAlgorithm",
    "MBXMinimizationGPUWater",
    "MBXMinimizationGPUWaterDimer",
    "MBXMinimizationGPUWaterDispersion",
    "MBXMinimizationGPUWaterElectrostatics",
    "MBXMinimizationMolecularPCG",
    "MBXMinimizationGPUWaterTrimer",
    "MBXAcceleration",
    "MBXAutoTuneSteps",
    "MBXAutoTuneRepeats",
    "MBXAutoTuneMinGain",
    "MBXAutoTunePressure",
    "MBXDevice",
    "MBXElectrostatics",
    "MBXPolarizationSolver",
    "MBXCache",
    "MBXLocalUpdates",
    "MBXMixtureClusterCache",
    "MBXGPUGeneratedPIPs",
    "MBXGPUGeneratedPIPGradients",
    "MBXMolecularPCG",
    "MBXGPUMixedDipoleField",
    "MBXUseGPUPME",
    "MBXEwaldAlphaElectrostatics",
    "MBXGridDensityElectrostatics",
    "MBXSplineOrderElectrostatics",
    "MBXEwaldAlphaDispersion",
    "MBXGridDensityDispersion",
    "MBXSplineOrderDispersion",
    "MBXCacheFrameworkField",
    "MBXReuseStateEnergy",
    "MBXReuseFrameworkSiteFields",
    "MBXCBMCBlockLength",
    "TrackMBXInductionFraction",
    "MBXBlockWasteRecycling",
    "MBXBlockGuestEwald",
    "MBXBlockClassicalReference",
    "MBXGPUCBMCTrialEnergies",
    "MBXGPUCBMCResidentGuests",
    "MBXGPUCBMCBufferedTransfers",
    "MBXParallelCO2CBMC",
    "MBXLocalWaterClusters",
    "MBXGPUWaterTwoBody",
    "MBXGPUWaterTwoBodyRebuilds",
    "MBXWaterTrimerCache",
    "MBXLocalCO2Clusters",
    "MBXAcceptedDimerCache",
    "MBXGPUAcceptedDimerCache",
    "MBXLocalRealSpaceDispersion",
    "MBXGPULocalRealSpaceDispersion",
    "MBXGPURigidWaterDispersionRebuilds",
    "MBXProfileRealSpaceDispersion",
    "MBXVerifyLocalRealSpaceDispersion",
    "MBXGPUReciprocalDispersion",
    "MBXGPUCO2Trimers",
    "MBXDimerModelCutoff",
    "MBXDimerLinearSearch",
    "MBXGPUDimerList",
    "MBXGPUIncrementalDimerSum",
    "MBXProfileCBMC",
    "MBXDimerSkipHostPairRecords",
    "MBXGPUCompactDimerList",
    "MBXGPUInductionMolecularPCG",
    "MBXGPUFP32DefectCorrection",
    "MBXGPUHylleraasEnergy",
    "MBXPCGLogEvery",
    "MBXESPValidationEvery",
    "MBXESPWarningThreshold",
    "MBXGPUInductionStreamOverlap",
    "MBXGPUInductionWarmStart",
    "MBXGPUInductionDeviceConvergence",
    "MBXGPUInductionBlockCache",
    "MBXGPUWaterElectrostaticNeighborList",
    "MBXGPUOptimizedPMEInterpolation",
    "MBXGPUWaterPMEFirst",
    "MBXGPUWaterPolarizableSitesOnly",
    "MBXGPUWaterConcurrentPIP",
    "MBXGPUWaterPCGFusion",
    "MBXGPUWaterDimerWarps",
    "MBXGPUResidentWaterState",
    "MBXGPUWaterEvaluationGraph",
    "MBXGPUWaterTrialRollback",
    "MBXGPURigidWaterPressureVirial",
    "MBXGPUWaterIncrementalField",
    "MBXGPUInductionConditionalGraph",
    "MBXGPUWaterPermanentFieldOverlap",
    "MBXGPUInductionNeighborPreconditioner",
    "MBXGPUWaterCuFFTDx",
    "MBXGPUWaterMixedGuess",
    "MBXGPUWaterESPGuess",
    "MBXGPURealSpaceCellList",
    "MBXGPUOverlapNonElectrostatics",
    "MBXGPUWaterESP",
    "MBXGPUInductionGeometryGuess",
    "MBXGPUInductionGraph",
    "MBXGPUCO2ESP",
    "MBXGPUCO2PairTensorReuse",
    "MBXGPUCO2PermanentPairReuse",
    "MBXGPUCO2PCGFusion",
    "MBXGPUCO2DampingTable",
    "MBXGPUBulkCO2Electrostatics",
    "MBXGPUInductionPollInterval",
    "MBXGPUWaterTrimers",
    "MBXGPUWaterDampingTable",
    "MBXGPUPrelayoutInfluence",
    "MBXGPUInductionGraphReuse",
    "MBXWaterTrimerIncidentList",
    "MBXGPUWaterTrimerParallelPIP",
    "MBXGPUPackedTermResults",
    "MBXGPUFusedDimerRows",
    "MBXPerformanceSummary",
    "MBXWriteProductionFrames",
    "MBXKeepCacheOnCheckpointWrite",
    "MBXBufferedEnergyLog",
    "MBXLocalMonomerEnergy",
    "MBXGPUFrameworkPairDifference",
    "MBXGPUCBMCReusePacking",
    "MBXGPUCBMCTrialGeometry",
    "MBXGPUCBMCInlineRotations",
    "MBXGPUWaterPairTensorReuse",
    "MBXGPUWaterPermanentPairReuse",
    "MBXWaterOneBodyDA",
    "MBXWaterCBMCSharedNeighbors",
    "MBXGPUCO2SplineReuse",
    "MBXGPUInductionBatchedChecks",
    "MBXBlockDuringEquilibration",
    "MBXDelayedAcceptance",
    "MBXVolumeDelayedAcceptance",
    "MBXFlexibleWater",
    "MBXGPUFlexibleWaterElectrostatics",
    "MBXGPUFlexibleWaterPressureVirial",
    "MBXPolarization",
    "MBXMutualInduction",
    "PrintHostGuestTerms",
};

// These kernels take actual O,H,H coordinates and can run independently of the PME device.
constexpr std::array flexibleTermGPUOptions{"MBXGPUWaterTwoBody"sv,
                                            "MBXGPUWaterTwoBodyRebuilds"sv,
                                            "MBXGPUWaterTrimers"sv,
                                            "MBXGPUAcceptedDimerCache"sv,
                                            "MBXGPUDimerList"sv,
                                            "MBXGPUIncrementalDimerSum"sv,
                                            "MBXDimerSkipHostPairRecords"sv,
                                            "MBXGPUCompactDimerList"sv,
                                            "MBXGPUFusedDimerRows"sv,
                                            "MBXWaterTrimerIncidentList"sv,
                                            "MBXGPUWaterTrimerParallelPIP"sv,
                                            "MBXGPUPackedTermResults"sv,
                                            "MBXGPULocalRealSpaceDispersion"sv,
                                            "MBXGPUReciprocalDispersion"sv,
                                            "MBXGPUGeneratedPIPs"sv,
                                            "MBXGPUGeneratedPIPGradients"sv,
                                            "MBXGPUFlexibleWaterPressureVirial"sv};

// The other GPU options that flexible water supports.
constexpr std::array flexibleSolverGPUOptions{"MBXGPUFlexibleWaterElectrostatics"sv,
                                              "MBXGPUInductionMolecularPCG"sv,
                                              "MBXGPUFP32DefectCorrection"sv,
                                              "MBXGPUHylleraasEnergy"sv,
                                              "MBXGPUInductionWarmStart"sv,
                                              "MBXGPUInductionDeviceConvergence"sv,
                                              "MBXGPUInductionBlockCache"sv,
                                              "MBXGPUWaterElectrostaticNeighborList"sv,
                                              "MBXGPUOptimizedPMEInterpolation"sv,
                                              "MBXGPUWaterPMEFirst"sv,
                                              "MBXGPUWaterPolarizableSitesOnly"sv,
                                              "MBXGPUWaterConcurrentPIP"sv,
                                              "MBXGPUWaterPCGFusion"sv,
                                              "MBXGPUWaterDimerWarps"sv,
                                              "MBXGPUResidentWaterState"sv,
                                              "MBXGPUWaterEvaluationGraph"sv,
                                              "MBXGPUWaterTrialRollback"sv,
                                              "MBXGPURigidWaterPressureVirial"sv,
                                              "MBXGPUWaterIncrementalField"sv,
                                              "MBXGPUInductionConditionalGraph"sv,
                                              "MBXGPUWaterPermanentFieldOverlap"sv,
                                              "MBXGPUInductionNeighborPreconditioner"sv,
                                              "MBXGPUWaterCuFFTDx"sv,
                                              "MBXGPUWaterMixedGuess"sv,
                                              "MBXGPUWaterESPGuess"sv,
                                              "MBXGPURealSpaceCellList"sv,
                                              "MBXGPUOverlapNonElectrostatics"sv,
                                              "MBXGPUWaterESP"sv,
                                              "MBXGPUInductionGeometryGuess"sv,
                                              "MBXGPUWaterPairTensorReuse"sv,
                                              "MBXGPUWaterPermanentPairReuse"sv,
                                              "MBXGPUInductionGraph"sv,
                                              "MBXGPUInductionStreamOverlap"sv,
                                              "MBXGPUInductionBatchedChecks"sv,
                                              "MBXGPUInductionPollInterval"sv,
                                              "MBXGPUWaterDampingTable"sv,
                                              "MBXGPUPrelayoutInfluence"sv};

bool containsOption(std::span<const std::string_view> options, std::string_view key)
{
  return std::ranges::any_of(options, [key](std::string_view option)
                             { return caseInSensStringCompare(std::string(option), std::string(key)); });
}

std::optional<bool> booleanOption(const MBXInputJSON& value, const char* key)
{
  if (!value.contains(key)) return std::nullopt;
  if (!value.at(key).is_boolean())
    throw std::invalid_argument(std::format("[Input reader]: '{}' must be a boolean", key));
  return value.at(key).get<bool>();
}

std::optional<double> positiveNumber(const MBXInputJSON& value, const char* name)
{
  if (!value.contains(name)) return std::nullopt;
  if (!value.at(name).is_number())
    throw std::invalid_argument(std::format("[Input reader]: '{}' must be a positive finite number", name));
  const double number = value.at(name).get<double>();
  if (!isFiniteValue(number) || !(number > 0.0))
    throw std::invalid_argument(std::format("[Input reader]: '{}' must be a positive finite number", name));
  return number;
}

std::optional<std::size_t> integer(const MBXInputJSON& value, const char* name, std::size_t minimum)
{
  if (!value.contains(name)) return std::nullopt;
  // A negative integer and a floating-point number are not unsigned JSON integers.
  if (!value.at(name).is_number_unsigned() || value.at(name).get<std::size_t>() < minimum)
    throw std::invalid_argument(
        std::format("[Input reader]: '{}' must be an integer that is not less than {}", name, minimum));
  return value.at(name).get<std::size_t>();
}
}  // namespace

std::span<const std::string_view> mbxSystemOptions() { return systemOptionNames; }

void MBXSystemInput::parse(MBXInputJSON& value, const MBXRunDescription& run, const std::filesystem::path& directory)
{
  inputDirectory = directory;
  const auto cacheOption = [&value](const char* key) { return booleanOption(value, key); };
  const auto positiveNumberOption = [&value](const char* key) { return positiveNumber(value, key); };
  const auto integerOption = [&value](const char* key, std::size_t minimum) { return integer(value, key, minimum); };

  if (value.contains("UseMBX"))
  {
    if (!value["UseMBX"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: 'UseMBX' must be a boolean");
    }
    enabled = value["UseMBX"].get<bool>();
  }
  if (value.contains("MBXMinimizationBoundary"))
  {
    if (!enabled || !run.minimization)
      throw std::invalid_argument("MBXMinimizationBoundary requires Minimization with UseMBX");
    const auto& boundary = value.at("MBXMinimizationBoundary");
    if (!boundary.is_string() || (boundary != "Periodic" && boundary != "Cluster"))
      throw std::invalid_argument("MBXMinimizationBoundary must be 'Periodic' or 'Cluster'");
    isolatedMBXCluster = boundary == "Cluster";
  }
  ordinaryMC = enabled && run.monteCarlo;
  mbxTMMC = enabled && run.numberOfSystems == 1 && run.transitionMatrix;
  plan = std::make_shared<MBXPlan>();
  plan->prepare(value, ordinaryMC || mbxTMMC, caseInSensStringCompare(value["Type"].get<std::string>(), "Framework"));
  flexibleWater = cacheOption("MBXFlexibleWater").value_or(false);
  if (flexibleWater && mbxTMMC) throw std::invalid_argument("MBX MonteCarloTransitionMatrix requires rigid guests");
  if (flexibleWater && !enabled) throw std::invalid_argument("MBXFlexibleWater requires UseMBX");
  flexibleElectrostatics = cacheOption("MBXGPUFlexibleWaterElectrostatics");
  gpuFlexibleWater = flexibleElectrostatics.value_or(false);
  requestedGPUPME = cacheOption("MBXUseGPUPME");
  useGPUPME = requestedGPUPME.value_or(gpuFlexibleWater);
  // A binary checkpoint supplies the flexible electrostatics mode. Construct the temporary input system
  // on CPU if this key is absent. Check an explicit PME choice against the restored mode in MBXRestart.
  inheritFlexibleDevice = run.restartFromBinary && flexibleWater && !flexibleElectrostatics.has_value();
  constructWithGPUPME = useGPUPME && !inheritFlexibleDevice;
  forMinimization = run.minimization;
  if (gpuFlexibleWater && (!flexibleWater || !useGPUPME))
    throw std::invalid_argument("MBXGPUFlexibleWaterElectrostatics requires MBXFlexibleWater and GPU PME.");
  if (flexibleWater)
  {
    for (const auto& [key, option] : value.items())
    {
      if (!caseInSensStringCompare(key.substr(0, 6), "MBXGPU") || containsOption(flexibleTermGPUOptions, key) ||
          containsOption(flexibleSolverGPUOptions, key))
        continue;
      if (option.is_boolean() && option.get<bool>())
        throw std::invalid_argument(key + " is unsupported with MBXFlexibleWater.");
    }
  }
  useLBFGS = false;
  if (value.contains("MinimizationAlgorithm"))
  {
    const auto& algorithm = value.at("MinimizationAlgorithm");
    if (!enabled || !run.minimization || !algorithm.is_string() || (algorithm != "LBFGS" && algorithm != "Baker"))
      throw std::invalid_argument("MinimizationAlgorithm requires MBX Minimization and 'LBFGS' or 'Baker'");
    useLBFGS = algorithm == "LBFGS";
  }
  gpuPeriodicWater = cacheOption("MBXMinimizationGPUWater").value_or(false);
  const bool gpuWaterElectro = cacheOption("MBXMinimizationGPUWaterElectrostatics").value_or(false);
  const auto molecular = cacheOption("MBXMinimizationMolecularPCG");
  if (molecular.value_or(false) && !gpuWaterElectro)
    throw std::invalid_argument("MBXMinimizationMolecularPCG requires MBXMinimizationGPUWaterElectrostatics");
  gpuWaterTerms = (cacheOption("MBXMinimizationGPUWaterDimer").value_or(false) ? 1u : 0u) |
                  (cacheOption("MBXMinimizationGPUWaterDispersion").value_or(false) ? 2u : 0u) |
                  (gpuWaterElectro ? (molecular.value_or(false) ? 12u : 4u) : 0u);
  if ((gpuPeriodicWater || gpuWaterTerms) && (!enabled || !run.minimization || isolatedMBXCluster.value_or(false)))
    throw std::invalid_argument("MBXMinimizationGPUWater requires periodic MBX Minimization");
  gpuMinimizationWaterTrimer = cacheOption("MBXMinimizationGPUWaterTrimer").value_or(false);
  if (gpuMinimizationWaterTrimer &&
      (!enabled || !run.minimization || !isolatedMBXCluster.value_or(run.restartFromBinary)))
    throw std::invalid_argument(
        "MBXMinimizationGPUWaterTrimer requires Minimization, UseMBX, and the Cluster boundary");
  if (gpuMinimizationWaterTrimer && (gpuPeriodicWater || gpuWaterTerms))
    throw std::invalid_argument(
        "MBXMinimizationGPUWaterTrimer cannot be combined with periodic GPU water minimization options");
  if (useGPUPME && !enabled) throw std::invalid_argument("MBXUseGPUPME requires UseMBX");
  // An MBX PME setting of this system replaces the value of the MBX settings file.
  settingOverrides.ewaldAlphaElectrostatics = positiveNumberOption("MBXEwaldAlphaElectrostatics");
  settingOverrides.gridDensityElectrostatics = positiveNumberOption("MBXGridDensityElectrostatics");
  // The PME library of MBX needs a spline order of the derivative level plus 2, or more.
  // The gradients of the MBX electrostatics use second derivatives of the potential. A minimum spline order
  // of 4 is thus sufficient for each electrostatics calculation of MBX.
  settingOverrides.splineOrderElectrostatics = integerOption("MBXSplineOrderElectrostatics", 4uz);
  settingOverrides.ewaldAlphaDispersion = positiveNumberOption("MBXEwaldAlphaDispersion");
  settingOverrides.gridDensityDispersion = positiveNumberOption("MBXGridDensityDispersion");
  // MBX computes the dispersion energy together with the forces, which are first derivatives.
  // The minimum spline order is thus 3.
  settingOverrides.splineOrderDispersion = integerOption("MBXSplineOrderDispersion", 3uz);
  if (settingOverrides.any() && !enabled)
    throw std::invalid_argument("[Input reader]: the MBX PME settings of a system require UseMBX");
  cacheFrameworkField = cacheOption("MBXCacheFrameworkField");
  reuseStateEnergy = cacheOption("MBXReuseStateEnergy");
  reuseFrameworkSiteFields = cacheOption("MBXReuseFrameworkSiteFields");
  blockDuringEquilibration = cacheOption("MBXBlockDuringEquilibration");
  blockGuestEwald = cacheOption("MBXBlockGuestEwald");
  blockClassical = cacheOption("MBXBlockClassicalReference");
  if (blockGuestEwald.value_or(false) && !enabled) throw std::invalid_argument("MBXBlockGuestEwald requires UseMBX");
  delayedAcceptance = cacheOption("MBXDelayedAcceptance");
  if (delayedAcceptance.has_value() && !enabled)
    throw std::invalid_argument("[Input reader]: 'MBXDelayedAcceptance' requires UseMBX");
  volumeDelayedAcceptance = cacheOption("MBXVolumeDelayedAcceptance");
  if (volumeDelayedAcceptance.has_value() && !enabled)
    throw std::invalid_argument("[Input reader]: 'MBXVolumeDelayedAcceptance' requires UseMBX");
  polarization = cacheOption("MBXPolarization");
  if (polarization.has_value() && !enabled)
    throw std::invalid_argument("[Input reader]: 'MBXPolarization' requires UseMBX");
  mutualInduction = cacheOption("MBXMutualInduction");
  if (mutualInduction.has_value() && !enabled)
    throw std::invalid_argument("[Input reader]: 'MBXMutualInduction' requires UseMBX");
  if (value.contains("MBXCBMCBlockLength"))
  {
    if (!value.at("MBXCBMCBlockLength").is_number_unsigned())
      throw std::invalid_argument("[Input reader]: 'MBXCBMCBlockLength' must be a nonnegative integer");
    cbmcBlockLength = value.at("MBXCBMCBlockLength").get<std::size_t>();
  }
  if (!enabled && (cacheFrameworkField.value_or(false) || reuseStateEnergy.value_or(false) ||
                   reuseFrameworkSiteFields.value_or(false) || cbmcBlockLength.value_or(0)))
    throw std::invalid_argument("[Input reader]: enabled MBX cache and block options require UseMBX");
  effectiveBlockLength = cbmcBlockLength.value_or(0);
  if (!cbmcBlockLength)
  {
    if (const char* env = std::getenv("RASPA_MBX_CBMC_BLOCK"))
    {
      std::string_view text(env);
      const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), effectiveBlockLength);
      if (error != std::errc{} || end != text.data() + text.size())
        throw std::invalid_argument("RASPA_MBX_CBMC_BLOCK requires a nonnegative integer");
    }
  }
  if (effectiveBlockLength && (!enabled || run.numberOfSystems != 1 || !run.monteCarlo))
    throw std::invalid_argument("[Input reader]: MBX CBMC blocks require ordinary MonteCarlo and one MBX system");

  if (blockClassical.value_or(false) &&
      (!enabled || run.numberOfSystems != 1 || !run.monteCarlo || blockGuestEwald.value_or(false) ||
       (!effectiveBlockLength && (!run.restartFromBinary || cbmcBlockLength.has_value()))))
    throw std::invalid_argument(
        "MBXBlockClassicalReference requires one MBX MonteCarlo system, a positive "
        "MBXCBMCBlockLength and no MBXBlockGuestEwald");

  if (blockDuringEquilibration.value_or(false) &&
      (!enabled || run.numberOfSystems != 1 || !run.monteCarlo ||
       (!effectiveBlockLength && (!run.restartFromBinary || cbmcBlockLength.has_value()))))
    throw std::invalid_argument(
        "MBXBlockDuringEquilibration requires a positive MBXCBMCBlockLength in one MonteCarlo MBX system");

  if (const auto requested = cacheOption("TrackMBXInductionFraction"); requested.has_value())
  {
    if (*requested && (!enabled || run.numberOfSystems != 1 || !run.monteCarlo))
      throw std::invalid_argument("TrackMBXInductionFraction requires one MBX MonteCarlo system");
    if (run.numberOfSystems == 1) trackInductionFraction = *requested;
  }

  if (const auto requested = cacheOption("MBXBlockWasteRecycling"); requested.has_value())
  {
    if (*requested &&
        (!enabled || run.numberOfSystems != 1 || !run.monteCarlo || (!effectiveBlockLength && !run.restartFromBinary)))
      throw std::invalid_argument("MBXBlockWasteRecycling requires a fixed MBX CBMC block in one MonteCarlo system");
    blockWasteRecycling = *requested;
  }

  if (value.contains("MBXSettingsFile") && !value["MBXSettingsFile"].is_string())
  {
    throw std::runtime_error("[Input reader]: 'MBXSettingsFile' must be a string path");
  }
  hasFrameworkTopology = enabled && value.contains("MBXFrameworkTopology");
  if (enabled)
  {
#ifndef BUILD_MBX
    throw std::runtime_error(
        "[Input reader]: 'UseMBX' is true, but this RASPA binary was built without BUILD_MBX support; "
        "reconfigure with -DBUILD_MBX=ON (MBX is then fetched and built with RASPA; "
        "-DRASPA_USE_SYSTEM_MBX=ON or MBX_ROOT select an installed MBX instead)");
#else
    if (!value.contains("MBXSettingsFile") || !value["MBXSettingsFile"].is_string())
    {
      throw std::runtime_error("[Input reader]: 'UseMBX: true' requires 'MBXSettingsFile' with a string path");
    }

    std::filesystem::path file(value["MBXSettingsFile"].get<std::string>());
    if (file.empty())
    {
      throw std::runtime_error("[Input reader]: 'MBXSettingsFile' must not be empty");
    }
    if (file.is_relative()) file = inputDirectory / file;

    std::error_code settingsError;
    if (!std::filesystem::is_regular_file(file, settingsError))
    {
      throw std::runtime_error(
          std::format("[Input reader]: MBX settings file '{}' is not a readable regular file{}", file.string(),
                      settingsError ? std::format(" ({})", settingsError.message()) : std::string{}));
    }
    std::ifstream settings(file, std::ios::binary);
    if (!settings || settings.peek() == std::ifstream::traits_type::eof())
    {
      throw std::runtime_error(
          std::format("[Input reader]: MBX settings file '{}' is unreadable or empty", file.string()));
    }

    const std::filesystem::path canonicalSettings = std::filesystem::canonical(file, settingsError);
    settingsPath =
        settingsError ? std::filesystem::absolute(file).lexically_normal().string() : canonicalSettings.string();
#endif
  }
}

void MBXSystemInput::configure(MBXInputJSON& value, System& current, const MBXRunDescription& run,
                               bool hasExternalField, CIFReader::UseChargesFrom useChargesFrom)
{
  const auto cacheOption = [&value](const char* key) { return booleanOption(value, key); };
  const auto positiveNumberOption = [&value](const char* key) { return positiveNumber(value, key); };
  const auto integerOption = [&value](const char* key, std::size_t minimum) { return integer(value, key, minimum); };

  current.mbx.minimizationLBFGS = useLBFGS;
  current.mbx.minimizationGPUWater = gpuPeriodicWater;
  current.mbx.minimizationWaterTerms = gpuWaterTerms;
  current.mbx.minimizationCluster = isolatedMBXCluster.value_or(false);
  current.mbx.minimizationBoundarySpecified = isolatedMBXCluster.has_value();
  if (gpuMinimizationWaterTrimer || gpuPeriodicWater)
    current.mbx.minimizationGPUWaterTrimerCalls = std::make_shared<std::atomic_size_t>(0);
  auto& execution = current.mbx.acceleration;
  if (value.contains("PrintHostGuestTerms"))
  {
    if (!value.at("PrintHostGuestTerms").is_boolean())
      throw std::invalid_argument("PrintHostGuestTerms must be a boolean");
    const bool requested = value.at("PrintHostGuestTerms").get<bool>();
    if (requested && (!ordinaryMC || !enabled) &&
        std::ranges::any_of(current.forceField.orientationRows, [](const auto& row) { return row.angular; }))
      throw std::invalid_argument("PrintHostGuestTerms requires an oriented MBX Monte Carlo framework");
    execution.requested.emplace("PrintHostGuestTerms", requested);
  }
  if (enabled)
  {
    // Derive the Hamiltonian marker only from Systems[]. Never allow a settings file
    // to silently change the model independently of the input and restart checks.
    auto settings = nlohmann::json::parse(current.mbx.settings);
    if (settings.contains("MBX") && settings.at("MBX").contains("raspa_permanent_only"))
      throw std::invalid_argument("raspa_permanent_only is reserved. Use MBXPolarization in Systems[].");
    if (!polarization.value_or(true))
    {
      if (!ordinaryMC || run.numberOfSystems != 1 || !current.framework || !current.framework->rigid ||
          hasExternalField || current.components.size() != 1 || !current.components.front().rigid ||
          current.components.front().name != "co2" || effectiveBlockLength || flexibleWater)
        throw std::invalid_argument(
            "MBXPolarization=false requires single-box Monte Carlo with rigid co2 in a rigid framework, "
            "no external field and MBXCBMCBlockLength=0.");
      if (current.mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0 ||
          current.components.front().mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0)
        throw std::invalid_argument("MBXPolarization=false does not support HybridMC.");
      if (!mutualInduction.value_or(true))
        throw std::invalid_argument(
            "MBXPolarization=false conflicts with MBXMutualInduction=false (direct polarization).");
      if (!plan->enabled || !plan->gpu || plan->tune || plan->esp || plan->solver == "MolecularPCG")
        throw std::invalid_argument(
            "MBXPolarization=false requires Auto or Strict with CUDA PME and no molecular PCG.");
      auto& mbx = settings.at("MBX");
      for (const auto key : {"monomers_file", "nonbonded_file", "connectivity_file"})
        if (mbx.contains(key) && mbx.at(key) != "")
          throw std::invalid_argument("MBXPolarization=false requires the built-in co2 model.");
      for (const auto key : {"ignore_1b_poly", "ignore_2b_poly", "ignore_3b_poly", "ignore_4b_poly"})
        if (mbx.contains(key) && !mbx.at(key).empty())
          throw std::invalid_argument("MBXPolarization=false requires the full co2 polynomial model.");
      for (const auto key :
           {"MBXMolecularPCG", "MBXGPUMixedDipoleField", "MBXGPUInductionMolecularPCG", "MBXGPUInductionBatchedChecks",
            "MBXGPUInductionStreamOverlap", "MBXGPUInductionWarmStart", "MBXGPUInductionDeviceConvergence",
            "MBXGPUInductionBlockCache", "MBXGPUInductionConditionalGraph", "MBXGPUInductionNeighborPreconditioner",
            "MBXGPUInductionGeometryGuess", "MBXGPUInductionGraph", "MBXGPUInductionGraphReuse", "MBXGPUCO2PCGFusion",
            "MBXGPUFP32DefectCorrection", "MBXGPUHylleraasEnergy"})
        if (cacheOption(key).value_or(false))
          throw std::invalid_argument(std::format("MBXPolarization=false conflicts with {}.", key));
      if (value.contains("MBXGPUInductionPollInterval") || value.contains("MBXPCGLogEvery") ||
          value.contains("MBXESPValidationEvery") || value.contains("MBXESPWarningThreshold"))
        throw std::invalid_argument("MBXPolarization=false does not use induction or ESP controls.");
      mbx["raspa_permanent_only"] = true;
      current.mbx.settings = settings.dump();
    }
  }
  if (value.contains("MBXFrameworkTopology"))
  {
    if (!ordinaryMC || run.numberOfSystems != 1 || !current.framework || !current.framework->rigid ||
        current.components.size() != 1 || !current.components.front().rigid || effectiveBlockLength ||
        hasExternalField || run.restartFromBinary || run.writeBinaryRestartEvery || plan->tune ||
        !value.at("MBXFrameworkTopology").is_string() || !polarization.value_or(true) ||
        !mutualInduction.value_or(true))
      throw std::invalid_argument(
          "MBXFrameworkTopology needs one fresh fixed-cell MC system, CIF, one rigid "
          "species, mutual induction and WriteBinaryRestartEvery=0. No blocks or AutoTune.");
    for (std::size_t m = 0; m < std::to_underlying(Move::Types::Count); ++m)
    {
      const auto mv = static_cast<Move::Types>(m);
      if (mv == Move::Types::Translation || mv == Move::Types::Rotation || mv == Move::Types::Swap ||
          mv == Move::Types::SwapCBMC || mv == Move::Types::ReinsertionCBMC)
        continue;
      if (current.mc_moves_probabilities.getProbability(mv) > 0.0 ||
          current.components.front().mc_moves_probabilities.getProbability(mv) > 0.0)
        throw std::invalid_argument("Unsupported move with MBXFrameworkTopology");
    }
    for (const char* key : {"MBXGPUCBMCReusePacking", "MBXGPUCBMCResidentGuests", "MBXGPUCBMCBufferedTransfers",
                            "MBXGPUInductionWarmStart", "MBXGPUInductionGraphReuse", "MBXGPUFrameworkPairDifference",
                            "MBXGPUCBMCTrialEnergies"})
    {
      if (cacheOption(key).value_or(false)) throw std::invalid_argument(std::string("Disable with host MC: ") + key);
      value[key] = false;
    }
    std::filesystem::path file = value.at("MBXFrameworkTopology").get<std::string>();
    if (file.is_relative()) file = inputDirectory / file;
    if ((value.contains("MBXFrameworkAttempts") && !value.at("MBXFrameworkAttempts").is_number_unsigned()) ||
        (value.contains("MBXFrameworkMaxDisplacement") && !value.at("MBXFrameworkMaxDisplacement").is_number()))
      throw std::invalid_argument("Invalid MBX framework move parameters");
    const auto eqAttemptsOpt = integerOption("MBXFrameworkEquilibrationAttempts", 0uz);
    const auto writeEveryOpt = integerOption("MBXFrameworkWriteEvery", 0uz);
    const bool traceHost = cacheOption("MBXFrameworkTrace").value_or(true);
    const bool doMD = value.contains("MBXFrameworkMDSteps");
    plan->selectFramework(value, current, doMD);
    current.uffGPUIntegrate = cacheOption("MBXGPUJointIntegration").value_or(false);
    current.uffReuseEnergy = cacheOption("MBXHMCReuseUFFEnergy").value_or(false);
    current.uffRollback = cacheOption("MBXHMCRollback").value_or(false);
    current.uffDeferEwald = cacheOption("MBXHMCDeferEwald").value_or(false);
    current.uffDeferBare = cacheOption("MBXHMCDeferBareHost").value_or(false);
    current.uffGPUHostGuest = cacheOption("MBXGPUHMCHostGuest").value_or(false);
    current.uffKeepSlots = cacheOption("MBXHMCReuseEngineSlots").value_or(false);
    if (!doMD && (current.uffGPUHostGuest || current.uffKeepSlots || current.uffGPUIntegrate ||
                  current.uffReuseEnergy || current.uffRollback || current.uffDeferEwald || current.uffDeferBare))
      throw std::invalid_argument("Joint HMC optimizations require MBXFrameworkMDSteps");
    if (doMD != value.contains("MBXFrameworkMDTimeStepFs") ||
        (doMD &&
         (!value.at("MBXFrameworkMDSteps").is_number_unsigned() ||
          value.at("MBXFrameworkMDSteps").get<std::size_t>() == 0 ||
          !value.at("MBXFrameworkMDTimeStepFs").is_number() ||
          !cacheOption("MBXGPUFrameworkInternal").value_or(false) || value.contains("MBXFrameworkMaxDisplacement"))))
      throw std::invalid_argument("Use positive MD steps and timestep with GPU UFF, without local MC displacement");
    const std::size_t prodAttempts =
        value.contains("MBXFrameworkAttempts") ? value.at("MBXFrameworkAttempts").get<std::size_t>() : 1uz;
    const std::size_t eqAttempts = eqAttemptsOpt.value_or(doMD ? 1uz : prodAttempts);
    const double maxDisp =
        value.contains("MBXFrameworkMaxDisplacement") ? value.at("MBXFrameworkMaxDisplacement").get<double>() : 0.03;
    current.configureUFFHost(file.string(), cacheOption("MBXGPUFrameworkInternal").value_or(false), prodAttempts,
                             eqAttempts, maxDisp, cacheOption("MBXFrameworkVerify").value_or(false),
                             doMD ? value.at("MBXFrameworkMDSteps").get<std::size_t>() : 0uz,
                             doMD ? value.at("MBXFrameworkMDTimeStepFs").get<double>() : 0.0, traceHost,
                             writeEveryOpt.value_or(10uz));
  }
  else if (value.contains("MBXFrameworkMDSteps") || value.contains("MBXFrameworkEquilibrationAttempts") ||
           value.contains("MBXFrameworkTrace") || value.contains("MBXFrameworkWriteEvery") ||
           value.contains("MBXGPUHMCHostGuest") || value.contains("MBXHMCReuseEngineSlots") ||
           value.contains("MBXGPUJointIntegration") || value.contains("MBXHMCReuseUFFEnergy") ||
           value.contains("MBXHMCRollback") || value.contains("MBXHMCDeferEwald") ||
           value.contains("MBXHMCDeferBareHost") || value.contains("MBXFrameworkMDTimeStepFs") ||
           value.contains("MBXGPUFrameworkInternal") || value.contains("MBXFrameworkAttempts") ||
           value.contains("MBXFrameworkMaxDisplacement") || value.contains("MBXFrameworkVerify"))
    throw std::invalid_argument("MBX framework options require MBXFrameworkTopology");
  plan->resolve(value, current, mbxTMMC, useChargesFrom, run.restartFromBinary, effectiveBlockLength);
  // The plan can move automatic flexible water back to the CPU after the input system was built.
  // Reread the resolved device choice, so that later checks, defaults and the restart record
  // describe the system that runs.
  flexibleElectrostatics = cacheOption("MBXGPUFlexibleWaterElectrostatics");
  gpuFlexibleWater = flexibleElectrostatics.value_or(false);
  requestedGPUPME = cacheOption("MBXUseGPUPME");
  useGPUPME = requestedGPUPME.value_or(gpuFlexibleWater);
  execution.accelerationPlan = plan->route;
  execution.automaticOptions = plan->automatic;
  execution.planNotes = plan->notes;
  execution.autoTune = plan->tune;
  execution.tuneSteps = plan->steps;
  execution.tuneRepeats = plan->repeats;
  execution.tuneMinGain = plan->minGain;
  if (plan->tune && (mbxTMMC || run.restartFromBinary))
    execution.tuneReport = std::make_shared<nlohmann::json>(nlohmann::json{
        {"status", "skipped"},
        {"selected", "Auto"},
        {"reason", mbxTMMC ? "transition-matrix collection" : "binary continuation without a tuned profile"}});
  execution.genericElectrostatics = plan->generic;
  if (const auto mode = cacheOption("MBXGPUFlexibleWaterPressureVirial"))
  {
    // Rigid bulk water may opt in on the CUDA trial backend. Its default stays the native analytic virial.
    const bool rigidBulkWater = !flexibleWater && enabled && run.monteCarlo && !current.framework &&
                                !hasExternalField && current.components.size() == 1 &&
                                current.components.front().rigid && current.components.front().name == "h2o" &&
                                (useGPUPME || run.restartFromBinary);
    if (*mode && ((!flexibleWater && !rigidBulkWater) || !enabled || (!run.monteCarlo && !run.energyEvaluation)))
      throw std::invalid_argument(
          "MBXGPUFlexibleWaterPressureVirial requires bulk flexible MB-pol MonteCarlo or EnergyEvaluation, "
          "or rigid bulk MB-pol MonteCarlo with MBXUseGPUPME.");
    // The isotropic GPU virial differentiates the full mutual-induction energy (System::waterIsotropicMBXVirial).
    // Refuse here instead of at the first pressure sample.
    if (*mode && !mutualInduction.value_or(true))
      throw std::invalid_argument("MBXGPUFlexibleWaterPressureVirial requires MBXMutualInduction.");
    if (*mode) MBXEngine::requireGPUPME();
    current.mbx.gpuFlexibleWaterPressureVirial = *mode;
    execution.requested.emplace("MBXGPUFlexibleWaterPressureVirial", *mode);
  }
  if (flexibleElectrostatics) execution.requested.emplace("MBXGPUFlexibleWaterElectrostatics", *flexibleElectrostatics);
  if (requestedGPUPME) execution.requested.emplace("MBXUseGPUPME", *requestedGPUPME);
  const bool mbxScalarEval = enabled && run.energyEvaluation;
  const bool rigidGuest = (ordinaryMC || mbxTMMC) && current.components.size() == 1 && current.components.front().rigid;
  const bool rigidSingleSpecies =
      (ordinaryMC || mbxTMMC || mbxScalarEval) && current.components.size() == 1 && current.components.front().rigid;
  const auto model = current.components.size() == 1 ? raspa_mbx::modelTraits(current.components.front().name)
                                                    : raspa_mbx::ModelTraits{};
  const bool bulkCO2Candidate = rigidSingleSpecies && !current.framework && !hasExternalField && model.carbonDioxide();
  const bool bulkWater = ordinaryMC && rigidGuest && !current.framework && model.water;
  const bool flexibleBulkWater =
      flexibleWater && enabled && !current.framework && model.water && !current.components.front().rigid;
  const bool waterTermModel = bulkWater || flexibleBulkWater;
  const bool flexibleSolver = ordinaryMC && flexibleBulkWater && (gpuFlexibleWater || inheritFlexibleDevice);
  const bool inductionModel = bulkWater || flexibleSolver;
  const bool rigidFrameworkGuest = rigidGuest && current.framework && current.framework->rigid;
  const bool frameworkWater = rigidFrameworkGuest && model.water;
  const bool waterClusters = waterTermModel || frameworkWater;
  const bool frameworkCO2 = rigidFrameworkGuest && model.co2;
  const bool frameworkCM590 = rigidFrameworkGuest && model.cm590;
  const bool frameworkCO2Model = frameworkCO2 || frameworkCM590;
  const auto executionOption = [&](const char* key, const char* environment, bool defaultValue, bool needsGPU)
  {
    if (const auto selected = cacheOption(key))
    {
      execution.requested.emplace(key, *selected);
      // A binary continuation can inherit the CUDA device of its saved PCG state.
      const bool inheritPCGDevice = run.restartFromBinary && std::string_view(key) == "MBXGPUInductionMolecularPCG" &&
                                    !value.contains("MBXUseGPUPME");
      if (*selected && (!enabled || (needsGPU && !useGPUPME && !inheritPCGDevice &&
                                     !(flexibleBulkWater && containsOption(flexibleTermGPUOptions, key)))))
        throw std::invalid_argument(std::format("{} requires {}", key, needsGPU ? "MBXUseGPUPME" : "UseMBX"));
      return *selected;
    }
    if (enabled && (!needsGPU || useGPUPME) && environment)
      if (const char* setting = std::getenv(environment)) return std::string_view(setting) == "1";
    return defaultValue;
  };
  // Whether an option of the device needs the device named in this input. A binary continuation that leaves out
  // MBXUseGPUPME continues on the device of its checkpoint, which is known only once the checkpoint is read: such
  // an option is then accepted here and checked in 'MBXRestart::merge', which refuses it on a CPU checkpoint.
  // Nineteen of the options asked for the device in this input whatever the run ('true' in place of this value),
  // so that a continuation which inherited the device could not set or switch off one of them without naming the
  // device again, and the checks below that allow for a binary restart were never reached for them.
  const bool requireExplicitDevice = !run.restartFromBinary || value.contains("MBXUseGPUPME");
  execution.genericLocalClusters = executionOption("MBXMixtureClusterCache", nullptr, plan->nativeClusters, false);
  execution.generatedPIPs = executionOption("MBXGPUGeneratedPIPs", nullptr, false, requireExplicitDevice);
  execution.generatedPIPGradients =
      executionOption("MBXGPUGeneratedPIPGradients", nullptr, false, requireExplicitDevice);
  execution.mixedMolecularPCG = executionOption("MBXMolecularPCG", nullptr, false, false);
  execution.gpuMixedDipoleField =
      executionOption("MBXGPUMixedDipoleField", nullptr, execution.mixedMolecularPCG && useGPUPME,
                      requireExplicitDevice);
  if (execution.gpuMixedDipoleField && !execution.mixedMolecularPCG)
    throw std::invalid_argument("MBXGPUMixedDipoleField requires MBXMolecularPCG.");
  if (execution.mixedMolecularPCG && !mutualInduction.value_or(true))
    throw std::invalid_argument("MBXMolecularPCG requires mutual induction");
  if (execution.mixedMolecularPCG)
  {
    execution.genericElectrostatics = true;
    const auto settings = nlohmann::json::parse(current.mbx.settings);
    if (settings.at("MBX").value("dipole_method", std::string("cg")) != "cg")
      throw std::invalid_argument("MBXMolecularPCG requires dipole_method cg in the MBX settings.");
  }
  if (execution.generatedPIPGradients)
  {
    auto settings = nlohmann::json::parse(current.mbx.settings);
    for (const auto key : {"monomers_file", "nonbonded_file", "connectivity_file"})
      if (settings.at("MBX").contains(key) && settings.at("MBX").at(key) != "")
        throw std::invalid_argument("Generated gradients require built-in MBX models.");
    settings.at("MBX")["gpu_generated_pip_gradients"] = true;
    current.mbx.settings = settings.dump();
  }
  execution.keepCacheOnCheckpointWrite = executionOption("MBXKeepCacheOnCheckpointWrite", nullptr, false, false);
  execution.bufferedEnergyLog = executionOption("MBXBufferedEnergyLog", nullptr, false, false);
  execution.autoTunePressure = executionOption("MBXAutoTunePressure", nullptr, plan->tunePressure, false);
  if (execution.autoTunePressure && !execution.autoTune)
    throw std::invalid_argument("MBXAutoTunePressure requires MBXAcceleration AutoTune");
  (void)executionOption("MBXPerformanceSummary", nullptr, enabled, false);
  if (executionOption("MBXWriteProductionFrames", nullptr, false, false) && (!ordinaryMC || effectiveBlockLength != 0))
    throw std::invalid_argument("MBXWriteProductionFrames requires ordinary MBX Monte Carlo without a pending block.");
  execution.gpuBulkCO2Electrostatics =
      executionOption("MBXGPUBulkCO2Electrostatics", nullptr, false, requireExplicitDevice);
  if (execution.gpuBulkCO2Electrostatics &&
      (!bulkCO2Candidate || !mutualInduction.value_or(true) || (!run.restartFromBinary && !useGPUPME)))
    throw std::invalid_argument(
        "MBXGPUBulkCO2Electrostatics requires single-component rigid bulk CO2 or co2cm590 "
        "with CUDA electrostatics and mutual induction.");
  const bool bulkCO2GPU =
      bulkCO2Candidate &&
      (execution.gpuBulkCO2Electrostatics || (run.restartFromBinary && !value.contains("MBXGPUBulkCO2Electrostatics")));
  const bool dedicatedCO2MC = frameworkCO2 || (bulkCO2GPU && (ordinaryMC || mbxTMMC) && model.co2);
  const bool dedicatedCM590 = frameworkCM590 || (bulkCO2GPU && model.cm590);
  const bool dedicatedCO2Model = frameworkCO2Model || bulkCO2GPU;
  const bool dedicatedCO2ModelMC = frameworkCO2Model || (bulkCO2GPU && (ordinaryMC || mbxTMMC));
  current.forceField.mbxCBMC.gpuTrialEnergies =
      executionOption("MBXGPUCBMCTrialEnergies", nullptr, false, requireExplicitDevice);
  current.forceField.mbxCBMC.gpuResidentGuests =
      executionOption("MBXGPUCBMCResidentGuests", nullptr, false, requireExplicitDevice);
  current.forceField.mbxCBMC.gpuBufferedTransfers =
      executionOption("MBXGPUCBMCBufferedTransfers", nullptr, false, requireExplicitDevice);
  if (current.forceField.mbxCBMC.gpuBufferedTransfers && !current.forceField.mbxCBMC.gpuTrialEnergies &&
      (!run.restartFromBinary || value.contains("MBXGPUCBMCTrialEnergies")))
    throw std::invalid_argument("MBXGPUCBMCBufferedTransfers requires MBXGPUCBMCTrialEnergies");
  // (as for the buffered transfers: a continuation that does not name the trial energies takes them from its
  // checkpoint, and 'MBXRestart::merge' checks the two together)
  if (current.forceField.mbxCBMC.gpuResidentGuests && !current.forceField.mbxCBMC.gpuTrialEnergies &&
      (!run.restartFromBinary || value.contains("MBXGPUCBMCTrialEnergies")))
    throw std::invalid_argument("MBXGPUCBMCResidentGuests requires MBXGPUCBMCTrialEnergies");
  current.forceField.mbxCBMC.parallelCO2 =
      executionOption("MBXParallelCO2CBMC", "RASPA_MBX_CBMC_TRIAL_BATCH", ordinaryMC && frameworkCO2, false);
  execution.localWaterClusters =
      executionOption("MBXLocalWaterClusters", "MBX_LOCAL_WATER_CLUSTERS",
                      bulkWater || (flexibleBulkWater && (cacheOption("MBXGPUWaterTwoBody").value_or(false) ||
                                                          cacheOption("MBXGPUWaterTwoBodyRebuilds").value_or(false))),
                      false);
  execution.gpuInductionBatchedChecks =
      executionOption("MBXGPUInductionBatchedChecks", nullptr, false, requireExplicitDevice);
  if (execution.gpuInductionBatchedChecks &&
      (!(dedicatedCO2Model || inductionModel) || !mutualInduction.value_or(true)))
    throw std::invalid_argument(
        "MBXGPUInductionBatchedChecks requires full mutual induction in bulk water or dedicated CUDA CO2");
  execution.gpuWaterPairTensorReuse =
      executionOption("MBXGPUWaterPairTensorReuse", nullptr, false, requireExplicitDevice);
  if (execution.gpuWaterPairTensorReuse && !(ordinaryMC && waterTermModel))
    throw std::invalid_argument("MBXGPUWaterPairTensorReuse requires single-component bulk water MC");
  execution.gpuWaterPermanentPairReuse =
      executionOption("MBXGPUWaterPermanentPairReuse", nullptr, false, requireExplicitDevice);
  if (execution.gpuWaterPermanentPairReuse && (!inductionModel || (!execution.gpuWaterPairTensorReuse &&
       (!run.restartFromBinary || value.contains("MBXGPUWaterPairTensorReuse")))))
    throw std::invalid_argument(
        "MBXGPUWaterPermanentPairReuse requires water GPU electrostatics and MBXGPUWaterPairTensorReuse");
  execution.waterOneBodyDA = executionOption("MBXWaterOneBodyDA", nullptr, false, false);
  execution.waterCBMCSharedNeighbors = executionOption("MBXWaterCBMCSharedNeighbors", nullptr, false, false);
  if ((execution.waterOneBodyDA || execution.waterCBMCSharedNeighbors) && !(ordinaryMC && flexibleBulkWater))
    throw std::invalid_argument("Water deformation screening and shared CBMC neighbors require flexible bulk water MC");
  if (execution.waterOneBodyDA && (!delayedAcceptance.value_or(true) || effectiveBlockLength != 0))
    throw std::invalid_argument("MBXWaterOneBodyDA requires delayed acceptance without induction blocks");
  execution.gpuWaterTwoBody = executionOption("MBXGPUWaterTwoBody", nullptr, false, requireExplicitDevice);
  execution.gpuWaterTwoBodyRebuilds =
      executionOption("MBXGPUWaterTwoBodyRebuilds", nullptr, flexibleBulkWater && execution.gpuWaterTwoBody,
                      requireExplicitDevice);
  if ((execution.gpuWaterTwoBody || execution.gpuWaterTwoBodyRebuilds) &&
      !(waterClusters && execution.localWaterClusters))
    throw std::invalid_argument("GPU water dimers require MBXLocalWaterClusters and single-component water");
  // The component's final move table already includes volume and other system-level moves.
  const auto exactlyTheseMoves = [&](std::initializer_list<Move::Types> moves)
  {
    const auto& weights = current.components.front().mc_moves_probabilities;
    return std::ranges::count_if(weights.probabilities, [](double weight) { return weight > 0.0; }) ==
               static_cast<std::ptrdiff_t>(moves.size()) &&
           std::ranges::all_of(moves, [&](Move::Types move) { return weights.getProbability(move) > 0.0; });
  };
  const bool testedMC = ordinaryMC && rigidGuest && run.numberOfSystems == 1 && useGPUPME && !run.restartFromBinary &&
                        !hasExternalField && mutualInduction.value_or(true) && delayedAcceptance.value_or(true) &&
                        !blockGuestEwald.value_or(false);
  const bool waterProtocol = testedMC && bulkWater && effectiveBlockLength == 0 && execution.localWaterClusters &&
                             exactlyTheseMoves({Move::Types::Translation, Move::Types::Rotation});
  const bool co2Protocol = testedMC && frameworkCO2 && (effectiveBlockLength == 0 || effectiveBlockLength == 20) &&
                           exactlyTheseMoves({Move::Types::Translation, Move::Types::Rotation, Move::Types::SwapCBMC,
                                              Move::Types::ReinsertionCBMC});
  const char* hostCache = std::getenv("RASPA_MBX_HOST_CACHE");
  const bool useHostField = cacheFrameworkField.value_or(hostCache && std::string_view(hostCache) == "1");
  const bool needsWaterDefault = waterProtocol && !value.contains("MBXWaterTrimerCache");
  const bool needsCO2Default = co2Protocol && useHostField && !value.contains("MBXLocalCO2Clusters");
  const bool useClusterDefault =
      (needsWaterDefault || needsCO2Default) &&
      MBXEngine::supportsClusterDefault(current.mbx.settings, current.mbxHost(), frameworkCO2);
  execution.waterTrimerCache = executionOption(
      "MBXWaterTrimerCache", nullptr,
      (waterProtocol && useClusterDefault) || (flexibleBulkWater && cacheOption("MBXGPUWaterTrimers").value_or(false)),
      false);
  execution.localCO2Clusters = executionOption("MBXLocalCO2Clusters", nullptr, co2Protocol && useClusterDefault, false);
  execution.gpuInductionMolecularPCG =
      executionOption("MBXGPUInductionMolecularPCG", nullptr, false, requireExplicitDevice);
  execution.acceptedDimerCache = executionOption("MBXAcceptedDimerCache", nullptr, false, false);
  execution.gpuAcceptedDimerCache = executionOption("MBXGPUAcceptedDimerCache", nullptr, false, requireExplicitDevice);
  execution.localRealDispersion = executionOption("MBXLocalRealSpaceDispersion", nullptr, false, false);
  execution.gpuLocalRealDispersion =
      executionOption("MBXGPULocalRealSpaceDispersion", nullptr, false, requireExplicitDevice);
  execution.gpuRigidWaterDispersionRebuilds =
      executionOption("MBXGPURigidWaterDispersionRebuilds", nullptr, false, requireExplicitDevice);
  execution.profileRealDispersion = executionOption("MBXProfileRealSpaceDispersion", nullptr, false, false);
  execution.verifyLocalRealDispersion = executionOption("MBXVerifyLocalRealSpaceDispersion", nullptr, false, false);
  execution.gpuReciprocalDispersion =
      executionOption("MBXGPUReciprocalDispersion", nullptr, false, requireExplicitDevice);
  execution.gpuCO2Trimers = executionOption("MBXGPUCO2Trimers", nullptr, false, requireExplicitDevice);
  execution.gpuInductionStreamOverlap =
      executionOption("MBXGPUInductionStreamOverlap", nullptr, false, requireExplicitDevice);
  execution.gpuInductionWarmStart = executionOption("MBXGPUInductionWarmStart", nullptr, false, requireExplicitDevice);
  execution.gpuInductionDeviceConvergence =
      executionOption("MBXGPUInductionDeviceConvergence", nullptr, false, requireExplicitDevice);
  execution.gpuInductionBlockCache =
      executionOption("MBXGPUInductionBlockCache", nullptr, false, requireExplicitDevice);
  execution.gpuWaterElectrostaticNeighborList =
      executionOption("MBXGPUWaterElectrostaticNeighborList", nullptr, false, requireExplicitDevice);
  execution.gpuOptimizedPMEInterpolation =
      executionOption("MBXGPUOptimizedPMEInterpolation", nullptr, false, requireExplicitDevice);
  execution.gpuWaterPMEFirst = executionOption("MBXGPUWaterPMEFirst", nullptr, false, requireExplicitDevice);
  execution.gpuWaterPolarizableSitesOnly =
      executionOption("MBXGPUWaterPolarizableSitesOnly", nullptr, false, requireExplicitDevice);
  execution.gpuWaterConcurrentPIP = executionOption("MBXGPUWaterConcurrentPIP", nullptr, false, requireExplicitDevice);
  execution.gpuWaterPCGFusion = executionOption("MBXGPUWaterPCGFusion", nullptr, false, requireExplicitDevice);
  execution.gpuWaterDimerWarps = executionOption("MBXGPUWaterDimerWarps", nullptr, false, requireExplicitDevice);
  execution.gpuResidentWaterState = executionOption("MBXGPUResidentWaterState", nullptr, false, requireExplicitDevice);
  execution.gpuWaterEvaluationGraph =
      executionOption("MBXGPUWaterEvaluationGraph", nullptr, false, requireExplicitDevice);
  execution.gpuWaterTrialRollback = executionOption("MBXGPUWaterTrialRollback", nullptr, false, requireExplicitDevice);
  current.mbx.gpuRigidWaterPressureVirial =
      executionOption("MBXGPURigidWaterPressureVirial", nullptr, false, requireExplicitDevice);
  if (current.mbx.gpuRigidWaterPressureVirial &&
      (!bulkWater || hasExternalField || current.components.front().swappable || !mutualInduction.value_or(true) ||
       execution.genericElectrostatics || execution.mixedMolecularPCG))
    throw std::invalid_argument(
        "MBXGPURigidWaterPressureVirial requires fixed-N rigid bulk water MC with full CUDA induction.");
  execution.gpuWaterIncrementalField =
      executionOption("MBXGPUWaterIncrementalField", nullptr, false, requireExplicitDevice);
  execution.gpuWaterESP = executionOption("MBXGPUWaterESP", nullptr, false, requireExplicitDevice);
  execution.gpuInductionConditionalGraph =
      executionOption("MBXGPUInductionConditionalGraph", nullptr, false, requireExplicitDevice);
  execution.gpuWaterPermanentFieldOverlap =
      executionOption("MBXGPUWaterPermanentFieldOverlap", nullptr, false, requireExplicitDevice);
  execution.gpuInductionNeighborPreconditioner =
      executionOption("MBXGPUInductionNeighborPreconditioner", nullptr, false, requireExplicitDevice);
  execution.gpuWaterCuFFTDx = executionOption("MBXGPUWaterCuFFTDx", nullptr, false, requireExplicitDevice);
  execution.gpuWaterMixedGuess = executionOption("MBXGPUWaterMixedGuess", nullptr, false, requireExplicitDevice);
  execution.gpuWaterESPGuess = executionOption("MBXGPUWaterESPGuess", nullptr, false, requireExplicitDevice);
  execution.gpuRealSpaceCellList = executionOption("MBXGPURealSpaceCellList", nullptr, false, requireExplicitDevice);
  execution.gpuOverlapNonElectrostatics =
      executionOption("MBXGPUOverlapNonElectrostatics", nullptr, false, requireExplicitDevice);
  execution.overlapPolicySpecified = execution.requested.contains("MBXGPUOverlapNonElectrostatics");
  execution.gpuInductionGeometryGuess =
      executionOption("MBXGPUInductionGeometryGuess", nullptr, false, requireExplicitDevice);
  execution.gpuWaterDampingTable = executionOption("MBXGPUWaterDampingTable", nullptr, false, requireExplicitDevice);
  execution.gpuPrelayoutInfluence = executionOption("MBXGPUPrelayoutInfluence", nullptr, false, requireExplicitDevice);
  execution.gpuInductionGraph = executionOption("MBXGPUInductionGraph", nullptr, false, requireExplicitDevice);
  execution.gpuWaterTrimers = executionOption("MBXGPUWaterTrimers", nullptr, false, requireExplicitDevice);
  execution.gpuInductionGraphReuse =
      executionOption("MBXGPUInductionGraphReuse", nullptr, false, requireExplicitDevice);
  execution.waterTrimerIncidentList =
      executionOption("MBXWaterTrimerIncidentList", nullptr, false, requireExplicitDevice);
  execution.gpuWaterTrimerParallelPIP =
      executionOption("MBXGPUWaterTrimerParallelPIP", nullptr, false, requireExplicitDevice);
  execution.gpuPackedTermResults = executionOption("MBXGPUPackedTermResults", nullptr, false, requireExplicitDevice);
  execution.gpuFusedDimerRows = executionOption("MBXGPUFusedDimerRows", nullptr, false, requireExplicitDevice);
  execution.localMonomerEnergy = executionOption("MBXLocalMonomerEnergy", nullptr, false, false);
  execution.gpuFrameworkPairDifference =
      executionOption("MBXGPUFrameworkPairDifference", nullptr, false, requireExplicitDevice);
  execution.gpuCBMCReusePacking = executionOption("MBXGPUCBMCReusePacking", nullptr, false, requireExplicitDevice);
  execution.mbxGPUCBMCTrialGeometry = executionOption("MBXGPUCBMCTrialGeometry", nullptr, false, requireExplicitDevice);
  current.forceField.mbxCBMC.gpuFrameworkPairDifference = execution.gpuFrameworkPairDifference;
  current.forceField.mbxCBMC.gpuReusePacking = execution.gpuCBMCReusePacking;
  current.forceField.mbxCBMC.gpuTrialGeometry = execution.mbxGPUCBMCTrialGeometry;
  current.forceField.mbxCBMC.gpuInlineRotations =
      executionOption("MBXGPUCBMCInlineRotations", nullptr, false, requireExplicitDevice);
  if (current.forceField.mbxCBMC.gpuInlineRotations && !run.restartFromBinary &&
      !(current.forceField.mbxCBMC.gpuTrialGeometry && current.forceField.mbxCBMC.gpuTrialEnergies))
    throw std::invalid_argument("MBXGPUCBMCInlineRotations requires GPU CBMC trial geometry and trial energies");
  if (execution.gpuWaterTrimers &&
      (!waterClusters ||
       (!execution.waterTrimerCache && (!run.restartFromBinary || value.contains("MBXWaterTrimerCache")))))
    throw std::invalid_argument("MBXGPUWaterTrimers requires MBXWaterTrimerCache and single-component water");
  const bool nativeCM590CG = dedicatedCM590 && !execution.gpuInductionMolecularPCG;
  const bool frameworkNativeCM590CG = frameworkCM590 && !execution.gpuInductionMolecularPCG;
  execution.gpuCO2PairTensorReuse = executionOption("MBXGPUCO2PairTensorReuse", nullptr, false, requireExplicitDevice);
  execution.gpuCO2PermanentPairReuse =
      executionOption("MBXGPUCO2PermanentPairReuse", nullptr, false, requireExplicitDevice);
  if (!run.restartFromBinary && execution.gpuCO2PairTensorReuse &&
      !(frameworkNativeCM590CG && useGPUPME && useHostField && mutualInduction.value_or(true)))
    throw std::invalid_argument(
        "MBXGPUCO2PairTensorReuse requires rigid framework co2cm590 with native CG, GPU electrostatics, "
        "a framework field and mutual induction.");
  if (!run.restartFromBinary && execution.gpuCO2PermanentPairReuse && !execution.gpuCO2PairTensorReuse)
    throw std::invalid_argument("MBXGPUCO2PermanentPairReuse requires MBXGPUCO2PairTensorReuse.");
  execution.gpuCO2PCGFusion = executionOption("MBXGPUCO2PCGFusion", nullptr, false, requireExplicitDevice);
  execution.gpuCO2DampingTable = executionOption("MBXGPUCO2DampingTable", nullptr, false, requireExplicitDevice);
  if (execution.gpuCO2DampingTable && (!dedicatedCO2Model || (!run.restartFromBinary && !useGPUPME)))
    throw std::invalid_argument("MBXGPUCO2DampingTable requires dedicated CUDA CO2 electrostatics.");
  if (execution.gpuCO2PCGFusion && (!dedicatedCO2Model || !mutualInduction.value_or(true) ||
                                    (!run.restartFromBinary && (!useGPUPME || !execution.gpuInductionMolecularPCG))))
    throw std::invalid_argument("MBXGPUCO2PCGFusion requires dedicated CUDA CO2 molecular PCG.");
  execution.gpuCO2ESP = executionOption("MBXGPUCO2ESP", nullptr, false, requireExplicitDevice);
  if (execution.gpuCO2ESP && !run.restartFromBinary &&
      ((!(frameworkCO2 && execution.gpuInductionMolecularPCG) && !frameworkNativeCM590CG) || !useHostField ||
       !mutualInduction.value_or(true)))
    throw std::invalid_argument(
        "MBXGPUCO2ESP requires single-component rigid CO2 Monte Carlo in a rigid framework, "
        "the framework field and mutual induction, using molecular PCG for co2 or native CG for co2cm590.");
  execution.gpuFP32DefectCorrection =
      executionOption("MBXGPUFP32DefectCorrection", nullptr, false, !run.restartFromBinary);
  execution.gpuHylleraasEnergy = executionOption("MBXGPUHylleraasEnergy", nullptr, false, !run.restartFromBinary);
  if ((execution.gpuFP32DefectCorrection || execution.gpuHylleraasEnergy) && !run.restartFromBinary &&
      !(execution.gpuInductionMolecularPCG && mutualInduction.value_or(true) && useGPUPME))
    throw std::invalid_argument(
        "MBXGPUFP32DefectCorrection and MBXGPUHylleraasEnergy require molecular PCG with full CUDA induction.");
  if (const auto every = integerOption("MBXPCGLogEvery", 0uz))
  {
    execution.pcgLogEvery = *every;
    if (*every && (!ordinaryMC ||
                   (!run.restartFromBinary && !(execution.gpuHylleraasEnergy || execution.gpuFP32DefectCorrection))))
      throw std::invalid_argument("MBXPCGLogEvery requires Monte Carlo with Hylleraas or FP32 defect correction.");
  }
  if (const auto every = integerOption("MBXESPValidationEvery", 0uz))
  {
    execution.espValidationEvery = *every;
    execution.requested.emplace("MBXESPValidationEvery", true);
    if (*every && (!enabled || (!run.restartFromBinary && !(execution.gpuWaterESP || execution.gpuCO2ESP))))
      throw std::invalid_argument("MBXESPValidationEvery requires ESP electrostatics.");
  }
  if (const auto threshold = positiveNumberOption("MBXESPWarningThreshold"))
  {
    execution.espWarningThreshold = *threshold;
    execution.requested.emplace("MBXESPWarningThreshold", true);
  }
  if (value.contains("MBXGPUInductionPollInterval"))
  {
    const auto& interval = value["MBXGPUInductionPollInterval"];
    if (!interval.is_number_integer() || interval.is_boolean() || interval < 0 || interval > 2)
      throw std::invalid_argument("MBXGPUInductionPollInterval must be 0, 1 or 2");
    execution.gpuInductionPollInterval = interval.get<int>();
    execution.requested.emplace("MBXGPUInductionPollInterval", execution.gpuInductionPollInterval != 0);
    execution.requestedInts.emplace("MBXGPUInductionPollInterval", execution.gpuInductionPollInterval);
  }
  if (flexibleWater &&
      (execution.gpuWaterDampingTable || execution.gpuPrelayoutInfluence || execution.gpuInductionBatchedChecks ||
       execution.gpuInductionGraph || execution.gpuInductionPollInterval || execution.gpuInductionStreamOverlap) &&
      (!flexibleSolver || !mutualInduction.value_or(true) ||
       (!run.restartFromBinary && !execution.gpuInductionMolecularPCG)))
    throw std::invalid_argument(
        "Flexible water GPU solver options require bulk MC, GPU electrostatics and molecular PCG");
  if (flexibleWater && execution.gpuInductionPollInterval && execution.gpuInductionBatchedChecks)
    throw std::invalid_argument("Select either a fixed PCG polling interval or batched checks");
  if ((execution.gpuInductionGraph || execution.gpuInductionPollInterval) && !run.restartFromBinary &&
      (!(inductionModel || dedicatedCO2Model) || !useGPUPME || !mutualInduction.value_or(true) ||
       !(execution.gpuInductionMolecularPCG || (nativeCM590CG && execution.gpuInductionPollInterval == 0))))
    throw std::invalid_argument(
        "GPU induction graphs require molecular PCG or native co2cm590 CG. "
        "Native CG tests convergence every iteration (poll interval zero).");
  if (execution.gpuInductionStreamOverlap &&
      (!(inductionModel || frameworkWater || dedicatedCO2Model) || !mutualInduction.value_or(true)))
    throw std::invalid_argument(
        "MBXGPUInductionStreamOverlap requires mutual induction in water or dedicated CUDA CO2");
  if (execution.gpuInductionDeviceConvergence &&
      (!(inductionModel || dedicatedCO2Model) || !mutualInduction.value_or(true) ||
       (!run.restartFromBinary && (!useGPUPME || !execution.gpuInductionMolecularPCG))))
    throw std::invalid_argument(
        "MBXGPUInductionDeviceConvergence requires bulk water or dedicated CUDA CO2 with full GPU molecular PCG");
  const bool waterPCGSchedules = execution.gpuInductionBlockCache || execution.gpuWaterElectrostaticNeighborList ||
                                 execution.gpuOptimizedPMEInterpolation || execution.gpuWaterConcurrentPIP ||
                                 execution.gpuWaterDimerWarps;
  if (waterPCGSchedules && (!inductionModel || !mutualInduction.value_or(true) ||
                            (!run.restartFromBinary && (!useGPUPME || !execution.gpuInductionMolecularPCG))))
    throw std::invalid_argument("Water PCG optimizations require bulk water MC with full GPU molecular PCG");
  // The accepted-state warm start changes the PCG initial iterate only (results agree to the dipole tolerance).
  if (execution.gpuInductionWarmStart &&
      (!(inductionModel || frameworkWater || dedicatedCO2Model) || !mutualInduction.value_or(true) ||
       (!run.restartFromBinary && (!useGPUPME || !execution.gpuInductionMolecularPCG))))
    throw std::invalid_argument(
        "MBXGPUInductionWarmStart requires mutual induction and full CUDA molecular PCG for bulk water, "
        "water in a rigid framework or dedicated CUDA CO2");
  // Auto and AutoTune select the warm start only for a tight solve. An explicit request is honored, but at a looser
  // residual the trial energy depends on the accepted state at the level of the solver tolerance.
  if (execution.gpuInductionWarmStart && value.contains("MBXGPUInductionWarmStart") && !execution.gpuHylleraasEnergy &&
      !MBXPlan::allowWarmStart(current))
    execution.planNotes.emplace_back(
        "MBXGPUInductionWarmStart with MBX.dipole_tolerance above 1e-22: trial energies depend on the accepted "
        "state at the solver tolerance. Tighten dipole_tolerance or enable MBXGPUHylleraasEnergy for detailed "
        "balance at that level.");
  if (execution.gpuWaterIncrementalField && !execution.gpuWaterPermanentPairReuse &&
      (!run.restartFromBinary || value.contains("MBXGPUWaterPermanentPairReuse")))
    throw std::invalid_argument("MBXGPUWaterIncrementalField requires MBXGPUWaterPermanentPairReuse");
  if (execution.gpuWaterPMEFirst && !execution.gpuInductionStreamOverlap &&
      (!run.restartFromBinary || value.contains("MBXGPUInductionStreamOverlap")))
    throw std::invalid_argument("Water PME first requires MBXGPUInductionStreamOverlap");
  if (execution.gpuWaterConcurrentPIP &&
      ((!execution.gpuPackedTermResults && (!run.restartFromBinary || value.contains("MBXGPUPackedTermResults"))) ||
       (!execution.gpuWaterTrimers && (!run.restartFromBinary || value.contains("MBXGPUWaterTrimers")))))
    throw std::invalid_argument("Concurrent PIPs require packed results and GPU water trimers");
  if ((execution.gpuWaterDimerWarps || execution.gpuWaterConcurrentPIP) && !execution.gpuFusedDimerRows &&
      (!run.restartFromBinary || value.contains("MBXGPUFusedDimerRows")))
    throw std::invalid_argument("Water pair scheduling requires MBXGPUFusedDimerRows");
  // (water ESP has only the isotropic pressure from strained energies, which is not there with an external field:
  // refused here and not at the first pressure sample of the production, see System::validateMBX)
  if (execution.gpuWaterESP && hasExternalField)
    throw std::invalid_argument("MBXGPUWaterESP requires bulk water without an external field.");
  if ((execution.gpuWaterESP || execution.gpuWaterIncrementalField || execution.gpuWaterPMEFirst ||
       execution.gpuWaterPolarizableSitesOnly || execution.gpuWaterPCGFusion) &&
      !run.restartFromBinary)
  {
    if (!inductionModel || current.components.front().swappable || !useGPUPME || !mutualInduction.value_or(true) ||
        !execution.gpuInductionMolecularPCG)
      throw std::invalid_argument(
          "Water electrostatic acceleration requires fixed-population bulk water MC with full GPU molecular PCG");
    if (execution.gpuWaterESP && flexibleWater && !current.mbx.gpuFlexibleWaterPressureVirial)
      throw std::invalid_argument("Flexible water ESP requires MBXGPUFlexibleWaterPressureVirial");
  }
  if (execution.gpuInductionDeviceConvergence && execution.gpuInductionPollInterval)
    throw std::invalid_argument("Device convergence requires MBXGPUInductionPollInterval = 0");
  if (execution.gpuInductionBatchedChecks &&
      (execution.gpuInductionPollInterval || execution.gpuInductionDeviceConvergence))
    throw std::invalid_argument(
        "MBXGPUInductionBatchedChecks conflicts with a positive poll interval and device convergence");
  if (execution.gpuInductionGeometryGuess && (!(ordinaryMC && waterTermModel) || !mutualInduction.value_or(true) ||
                                              (!run.restartFromBinary && !execution.gpuInductionMolecularPCG)))
    throw std::invalid_argument(
        "MBXGPUInductionGeometryGuess requires bulk water with molecular PCG and mutual induction");
  execution.dimerModelCutoff = executionOption("MBXDimerModelCutoff", nullptr, false, false);
  execution.dimerLinearSearch = executionOption("MBXDimerLinearSearch", nullptr, false, false);
  execution.gpuDimerList = executionOption("MBXGPUDimerList", nullptr, false, requireExplicitDevice);
  execution.gpuIncrementalDimerSum =
      executionOption("MBXGPUIncrementalDimerSum", nullptr, false, requireExplicitDevice);
  execution.profileCBMC = executionOption("MBXProfileCBMC", nullptr, false, false);
  execution.dimerSkipHostPairRecords =
      executionOption("MBXDimerSkipHostPairRecords", nullptr, false, requireExplicitDevice);
  execution.gpuCompactDimerList = executionOption("MBXGPUCompactDimerList", nullptr, false, requireExplicitDevice);
  // Graph scheduling checks depend on the finalized dimer list and summation modes.
  if (!run.restartFromBinary)
  {
    const bool fullSolver =
        useGPUPME && mutualInduction.value_or(true) && !execution.genericElectrostatics && !execution.mixedMolecularPCG;
    execution.validateExperimentalSchedules(
        fullSolver && flexibleSolver && !current.components.front().swappable,
        fullSolver && (inductionModel || frameworkWater || dedicatedCO2Model),
        fullSolver && bulkWater && !hasExternalField && !current.components.front().swappable);
  }
  if (!run.restartFromBinary) execution.validateDimerSearch(useGPUPME || flexibleBulkWater);
  current.forceField.mbxCBMC.profile = execution.profileCBMC;
  if (execution.gpuCO2Trimers && !dedicatedCO2MC)
    throw std::invalid_argument(
        "MBXGPUCO2Trimers requires CO2 in a rigid framework or with MBXGPUBulkCO2Electrostatics");
  if (execution.gpuReciprocalDispersion && !MBXEngine::supportsReciprocalDispersion())
    throw std::invalid_argument("MBXGPUReciprocalDispersion requires the energy-only dispersion CUDA companion");
  if ((execution.acceptedDimerCache || execution.gpuAcceptedDimerCache) && !waterClusters && !dedicatedCO2ModelMC)
    throw std::invalid_argument("MBX dimer updates require single-component water or dedicated CUDA CO2");
  if ((execution.localRealDispersion || execution.gpuLocalRealDispersion) && !waterTermModel && !dedicatedCO2ModelMC)
    throw std::invalid_argument("Local dispersion requires bulk water or dedicated CUDA CO2");
  if (execution.gpuRigidWaterDispersionRebuilds)
  {
    if (!bulkWater || hasExternalField || current.components.front().swappable ||
        (!execution.gpuLocalRealDispersion &&
         (!run.restartFromBinary || value.contains("MBXGPULocalRealSpaceDispersion"))))
      throw std::invalid_argument(
          "MBXGPURigidWaterDispersionRebuilds requires fixed-N rigid bulk MB-pol water MC with "
          "MBXGPULocalRealSpaceDispersion");
    if (!run.restartFromBinary && !MBXEngine::supportsWaterDispersionBase(current.mbx.settings, current.mbxHost()))
      throw std::invalid_argument(
          "MBXGPURigidWaterDispersionRebuilds requires MBX and CUDA companions with full-state dispersion support "
          "and a supported periodic cell");
  }
  if (frameworkWater && execution.gpuPackedTermResults)
    throw std::invalid_argument("MBXGPUPackedTermResults is unavailable for water in a framework");
  if (execution.waterTrimerCache && !waterClusters)
    throw std::invalid_argument("MBXWaterTrimerCache requires single-component water");
  if (execution.localCO2Clusters && !dedicatedCO2ModelMC)
    throw std::invalid_argument(
        "MBXLocalCO2Clusters requires single-component rigid CO2 in a rigid framework or with "
        "MBXGPUBulkCO2Electrostatics");
  // (the full CUDA solve of flexible water is one of them, and has no option of its own besides the electrostatics:
  // the generic solver takes its place, and the engine, which asks for it, stopped the run at the first energy with
  // a message about the cell and the memory of the device)
  if (execution.mixedMolecularPCG &&
      (execution.gpuInductionMolecularPCG || execution.gpuCO2ESP || execution.gpuWaterESP ||
       execution.gpuCO2PairTensorReuse || execution.gpuBulkCO2Electrostatics || gpuFlexibleWater))
    throw std::invalid_argument("Native molecular PCG conflicts with the dedicated CUDA solver options");
  if (frameworkWater &&
      (execution.gpuInductionGraph || execution.gpuInductionGraphReuse || execution.gpuInductionPollInterval))
    throw std::invalid_argument("GPU induction graphs and polling are unavailable for water in a framework");
  if (frameworkWater && (execution.gpuInductionMolecularPCG || execution.gpuInductionStreamOverlap) && !useHostField &&
      (!run.restartFromBinary || cacheFrameworkField.has_value()))
    throw std::invalid_argument("GPU induction for water in a framework requires MBXCacheFrameworkField");
  if (execution.gpuInductionMolecularPCG && (!(dedicatedCO2Model || frameworkWater || bulkWater ||
                                               (flexibleBulkWater && (gpuFlexibleWater || inheritFlexibleDevice))) ||
                                             !mutualInduction.value_or(true)))
    throw std::invalid_argument(
        "MBXGPUInductionMolecularPCG requires mutual induction in water or "
        "dedicated CUDA CO2. Flexible water also requires MBXGPUFlexibleWaterElectrostatics.");
  execution.gpuCO2SplineReuse =
      executionOption("MBXGPUCO2SplineReuse", "MBX_GPU_CO2_SPLINE_REUSE", false, requireExplicitDevice);
  if (plan->tune)
  {
    execution.tuneWater = !plan->generic && waterTermModel && execution.gpuInductionMolecularPCG;
    execution.tuneCO2 = !plan->generic && dedicatedCO2ModelMC && (nativeCM590CG || execution.gpuInductionMolecularPCG);
    execution.tunePairs = execution.tuneCO2 && frameworkNativeCM590CG && plan->cache && useHostField;
    execution.tuneGeneric = plan->generic && plan->local && plan->cache && !execution.generatedPIPs &&
                            !execution.generatedPIPGradients && !execution.mixedMolecularPCG;
  }
  current.mbx.blockGuestEwald = blockGuestEwald;
  current.mbx.blockClassicalReference = blockClassical;
  current.mbx.delayedAcceptance = delayedAcceptance.value_or(true);
  current.mbx.delayedAcceptanceInput = delayedAcceptance;
  current.mbx.volumeDelayedAcceptance = volumeDelayedAcceptance;
  current.mbx.mutualInduction = mutualInduction.value_or(true);
  current.mbx.mutualInductionInput = mutualInduction;
  // (the combinations that need the mutual induction are refused with the option known)
  if (run.minimization)
    current.validateMBXMinimization();
  else
    current.validateMBX();

  if (enabled && !run.monteCarlo && !run.energyEvaluation && !run.minimization &&
      (!run.transitionMatrix || run.numberOfSystems != 1))
    throw std::runtime_error(
        "UseMBX requires MonteCarlo, EnergyEvaluation, Minimization or single-box "
        "MonteCarloTransitionMatrix");
}

double MBXSystemInput::minimumImageCutOff() const
{
  if (!enabled) return 0.0;
#ifdef BUILD_MBX
  if (!settingsPath || settingsPath->empty()) return 0.0;
  std::ifstream stream(*settingsPath, std::ios::binary);
  const std::string content((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
  MBXEngine engine{};
  double cutOff = engine.largestCutOff(content);
  if (hasFrameworkTopology) cutOff = std::max(cutOff, 10.0);
  // One step above the cut-off: the cell is chosen with a width of at least twice this value, and MBX and the host
  // field ask for more than twice the cut-off. The step is taken towards the largest double and not towards an
  // infinity: with the flags of this file an infinity is a value that never occurs, and the compiler left that
  // argument out of the call. The step then went towards whatever was in its register, and could go down.
  return cutOff > 0.0 ? std::nextafter(cutOff, std::numeric_limits<double>::max()) : 0.0;
#else
  return 0.0;
#endif
}
