module;

module mbx_restart;

import std;

import json;
import forcefield;
import framework;
import component;
import mbx_engine;
import mbx_block_clock;
import system;
import mbx_state;
import mbx_monte_carlo;

namespace
{
/// An option that a continuation takes from the binary restart, unless its input names it.
struct InheritedOption
{
  const char* key;
  bool MBXMCAcceleration::* member;
};

// (these are taken over before the options of the dimer search are checked together)
constexpr InheritedOption dimerAndSolverOptions[] = {
    {"MBXGPUCO2PCGFusion", &MBXMCAcceleration::gpuCO2PCGFusion},
    {"MBXGPUCO2DampingTable", &MBXMCAcceleration::gpuCO2DampingTable},
    {"MBXGPUCO2SplineReuse", &MBXMCAcceleration::gpuCO2SplineReuse},
    {"MBXGPUWaterPairTensorReuse", &MBXMCAcceleration::gpuWaterPairTensorReuse},
    {"MBXGPUWaterPermanentPairReuse", &MBXMCAcceleration::gpuWaterPermanentPairReuse},
    {"MBXWaterOneBodyDA", &MBXMCAcceleration::waterOneBodyDA},
    {"MBXWaterCBMCSharedNeighbors", &MBXMCAcceleration::waterCBMCSharedNeighbors},
    {"MBXGPUInductionBlockCache", &MBXMCAcceleration::gpuInductionBlockCache},
    {"MBXGPUWaterElectrostaticNeighborList", &MBXMCAcceleration::gpuWaterElectrostaticNeighborList},
    {"MBXGPUOptimizedPMEInterpolation", &MBXMCAcceleration::gpuOptimizedPMEInterpolation},
    {"MBXGPUWaterPMEFirst", &MBXMCAcceleration::gpuWaterPMEFirst},
    {"MBXGPUWaterPolarizableSitesOnly", &MBXMCAcceleration::gpuWaterPolarizableSitesOnly},
    {"MBXGPUWaterPCGFusion", &MBXMCAcceleration::gpuWaterPCGFusion},
    {"MBXGPUWaterIncrementalField", &MBXMCAcceleration::gpuWaterIncrementalField},
    {"MBXGPUResidentWaterState", &MBXMCAcceleration::gpuResidentWaterState},
    {"MBXGPUWaterEvaluationGraph", &MBXMCAcceleration::gpuWaterEvaluationGraph},
    {"MBXGPUWaterTrialRollback", &MBXMCAcceleration::gpuWaterTrialRollback},
    {"MBXGPUInductionWarmStart", &MBXMCAcceleration::gpuInductionWarmStart},
    {"MBXGPUWaterDimerWarps", &MBXMCAcceleration::gpuWaterDimerWarps},
    {"MBXGPUWaterConcurrentPIP", &MBXMCAcceleration::gpuWaterConcurrentPIP},
    {"MBXGPUWaterPermanentFieldOverlap", &MBXMCAcceleration::gpuWaterPermanentFieldOverlap},
    {"MBXGPUInductionNeighborPreconditioner", &MBXMCAcceleration::gpuInductionNeighborPreconditioner},
    {"MBXGPUWaterCuFFTDx", &MBXMCAcceleration::gpuWaterCuFFTDx},
    {"MBXGPUWaterMixedGuess", &MBXMCAcceleration::gpuWaterMixedGuess},
    {"MBXGPUWaterESPGuess", &MBXMCAcceleration::gpuWaterESPGuess},
    {"MBXGPURealSpaceCellList", &MBXMCAcceleration::gpuRealSpaceCellList},
    {"MBXGPUOverlapNonElectrostatics", &MBXMCAcceleration::gpuOverlapNonElectrostatics},
    {"MBXGPUCO2PairTensorReuse", &MBXMCAcceleration::gpuCO2PairTensorReuse},
    {"MBXGPUCO2PermanentPairReuse", &MBXMCAcceleration::gpuCO2PermanentPairReuse},
    {"MBXAcceptedDimerCache", &MBXMCAcceleration::acceptedDimerCache},
    {"MBXGPUAcceptedDimerCache", &MBXMCAcceleration::gpuAcceptedDimerCache},
    {"MBXLocalRealSpaceDispersion", &MBXMCAcceleration::localRealDispersion},
    {"MBXGPULocalRealSpaceDispersion", &MBXMCAcceleration::gpuLocalRealDispersion},
    {"MBXGPURigidWaterDispersionRebuilds", &MBXMCAcceleration::gpuRigidWaterDispersionRebuilds},
    {"MBXAutoTunePressure", &MBXMCAcceleration::autoTunePressure},
    {"MBXProfileRealSpaceDispersion", &MBXMCAcceleration::profileRealDispersion},
    {"MBXVerifyLocalRealSpaceDispersion", &MBXMCAcceleration::verifyLocalRealDispersion},
    {"MBXGPUReciprocalDispersion", &MBXMCAcceleration::gpuReciprocalDispersion},
    {"MBXGPUCO2Trimers", &MBXMCAcceleration::gpuCO2Trimers},
    {"MBXDimerModelCutoff", &MBXMCAcceleration::dimerModelCutoff},
    {"MBXDimerLinearSearch", &MBXMCAcceleration::dimerLinearSearch},
    {"MBXGPUDimerList", &MBXMCAcceleration::gpuDimerList},
    {"MBXGPUIncrementalDimerSum", &MBXMCAcceleration::gpuIncrementalDimerSum},
    {"MBXProfileCBMC", &MBXMCAcceleration::profileCBMC},
    {"MBXDimerSkipHostPairRecords", &MBXMCAcceleration::dimerSkipHostPairRecords},
    {"MBXGPUCompactDimerList", &MBXMCAcceleration::gpuCompactDimerList},
};

constexpr InheritedOption scheduleOptions[] = {
    {"MBXGPUInductionStreamOverlap", &MBXMCAcceleration::gpuInductionStreamOverlap},
    {"MBXGPUInductionGraph", &MBXMCAcceleration::gpuInductionGraph},
    {"MBXGPUWaterDampingTable", &MBXMCAcceleration::gpuWaterDampingTable},
    {"MBXGPUPrelayoutInfluence", &MBXMCAcceleration::gpuPrelayoutInfluence},
    {"MBXGPUInductionGraphReuse", &MBXMCAcceleration::gpuInductionGraphReuse},
    {"MBXWaterTrimerIncidentList", &MBXMCAcceleration::waterTrimerIncidentList},
    {"MBXGPUWaterTrimerParallelPIP", &MBXMCAcceleration::gpuWaterTrimerParallelPIP},
    {"MBXGPUPackedTermResults", &MBXMCAcceleration::gpuPackedTermResults},
    {"MBXGPUFusedDimerRows", &MBXMCAcceleration::gpuFusedDimerRows},
    {"MBXLocalMonomerEnergy", &MBXMCAcceleration::localMonomerEnergy},
    {"MBXGPUFrameworkPairDifference", &MBXMCAcceleration::gpuFrameworkPairDifference},
    {"MBXGPUCBMCReusePacking", &MBXMCAcceleration::gpuCBMCReusePacking},
    {"MBXGPUCBMCTrialGeometry", &MBXMCAcceleration::mbxGPUCBMCTrialGeometry},
};

/// Takes the work of the CUDA device out of the options of a binary restart that is continued on the CPU: what is
/// inherited from them below is then what a CPU run can do. These are the options that choose how an energy is
/// evaluated. The ones that change what is solved (the solver, the ESP split, the polynomial backend, the pressure
/// estimator) are not among them: a restart that has them is refused on the CPU.
void disableDeviceOptions(MBXMCAcceleration& stored)
{
  const auto disable = [&](std::span<const InheritedOption> list)
  {
    for (const InheritedOption& option : list)
      if (std::string_view(option.key).starts_with("MBXGPU")) stored.*option.member = false;
  };
  disable(dimerAndSolverOptions);
  disable(scheduleOptions);
  stored.gpuWaterTwoBody = false;
  stored.gpuWaterTwoBodyRebuilds = false;
  stored.gpuWaterTrimers = false;
  stored.gpuInductionDeviceConvergence = false;
  stored.gpuInductionConditionalGraph = false;
  stored.gpuInductionBatchedChecks = false;
  stored.gpuInductionPollInterval = 0;
  // (without a name that says so: the records are skipped of the pairs that the device holds, and the two search
  // options work on a cache of accepted dimers, which went with the device where that was the only one)
  stored.dimerSkipHostPairRecords = false;
  if (!stored.acceptedDimerCache) stored.dimerModelCutoff = stored.dimerLinearSearch = false;
}

/// The scheduling choice that AutoTune made in the run that wrote the restart.
void restoreAutoTune(System& system, const MBXMCAcceleration& stored, bool monteCarlo)
{
  auto& resumed = system.mbx.acceleration;
  // Only restore an AutoTune choice when continuing the same policy.
  // Never start pilot moves on a resumed chain.
  auto snapshot = nlohmann::json::parse(stored.tuneSnapshot);
  const auto flags = resumed.schedulingOptions();
  MBXMCAcceleration::TunedMap parsedOverrides;
  for (const auto& [key, value] : snapshot.at("overrides").items())
  {
    const auto it = flags.find(key);
    if (it == flags.end()) throw std::invalid_argument("Incompatible AutoTune continuation option " + key);
    const auto parsed = MBXMCAcceleration::parseTunedJsonValue(it->second, value);
    if (!parsed.has_value()) throw std::invalid_argument("Incompatible AutoTune continuation value type for " + key);
    // (a choice of device work says nothing on the CPU: as the other inherited device options, it is left out there)
    const bool selected = std::visit([](auto x) { return x != decltype(x){}; }, *parsed);
    if (selected && !system.mbx.useGPUPME && std::string_view(key).starts_with("MBXGPU")) continue;
    parsedOverrides.emplace(key, *parsed);
  }
  const bool rigidWater = !system.mbx.flexibleWater && !system.framework && system.components.size() == 1 &&
                          system.components.front().rigid && system.components.front().name == "h2o";
  const bool bulkWaterCont =
      monteCarlo && (system.mbx.flexibleWater ? system.mbx.gpuFlexibleWaterElectrostatics : rigidWater);
  const bool frameworkWaterCont = system.framework && system.components.size() == 1 &&
                                  system.components.front().name == "h2o" && system.components.front().rigid;
  const bool frameworkCO2Cont =
      system.framework && system.framework->rigid && system.components.size() == 1 && system.components.front().rigid &&
      (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
  const bool bulkCO2Cont = !system.framework && !system.hasExternalField && system.components.size() == 1 &&
                           system.components.front().rigid &&
                           (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
  const bool fullSolverCont = system.usesMBX() && system.mbx.useGPUPME && system.mbx.mutualInduction &&
                              !resumed.genericElectrostatics && !resumed.mixedMolecularPCG;
  const bool rigidDispSupported = rigidWater && !system.hasExternalField && !system.components.front().swappable &&
                                  MBXEngine::supportsWaterDispersionBase(system.mbx.settings, system.mbxHost());
  std::string reason;
  if (!resumed.applyTunedOverrides(parsedOverrides, system.mbx.useGPUPME, system.mbx.flexibleWater,
                                   fullSolverCont && bulkWaterCont && system.mbx.flexibleWater && !system.framework &&
                                       system.components.size() == 1 && !system.components.front().swappable,
                                   fullSolverCont && (bulkWaterCont || frameworkWaterCont || frameworkCO2Cont ||
                                                      (bulkCO2Cont && resumed.gpuBulkCO2Electrostatics)),
                                   fullSolverCont && bulkWaterCont && rigidWater && !system.hasExternalField &&
                                       !system.components.front().swappable,
                                   rigidDispSupported, &reason))
    throw std::invalid_argument("Incompatible AutoTune continuation option: " + reason);
  resumed.tuneSnapshot = stored.tuneSnapshot;
  snapshot["status"] = "restored";
  resumed.tuneReport = std::make_shared<nlohmann::json>(snapshot);
}
}  // namespace

MBXRestart::MBXRestart(std::span<const System> inputSystems, bool monteCarlo, bool singleBoxTMMC)
    : monteCarlo(monteCarlo), allowDedicatedCO2MC(monteCarlo || (singleBoxTMMC && inputSystems.size() == 1))
{
  for (const System& system : inputSystems)
  {
    inputs.push_back(
        {.usesMBX = system.usesMBX(),
         .cacheHost = system.mbx.cacheFrameworkField,
         .reuseEnergy = system.mbx.reuseStateEnergy,
         .blockLength = system.mbx.cbmcBlockLength,
         .reuseSites = system.mbx.reuseFrameworkSiteFields,
         .blockDuringEquilibration = system.mbx.blockDuringEquilibration,
         .useGPUPME = system.mbx.useGPUPME,
         .flexibleWater = system.mbx.flexibleWater,
         .delayedAcceptance = system.mbx.delayedAcceptanceInput,
         .volumeDelayedAcceptance = system.mbx.volumeDelayedAcceptance,
         .polarizationEnabled = system.mbxPolarizationEnabled(),
         .mutualInduction = system.mbx.mutualInductionInput,
         .settingOverrides = system.mbx.settingOverrides,
         .blockGuestEwald = system.mbx.blockGuestEwald,
         .blockClassical = system.mbx.blockClassicalReference,
         .mc = system.mbx.acceleration,
         .parallelCO2CBMC = system.forceField.mbxCBMC.parallelCO2,
         .gpuCBMCTrialEnergies = system.forceField.mbxCBMC.gpuTrialEnergies,
         .gpuCBMCResidentGuests = system.forceField.mbxCBMC.gpuResidentGuests,
         .gpuCBMCBufferedTransfers = system.forceField.mbxCBMC.gpuBufferedTransfers,
         .minimizationCluster = system.mbx.minimizationBoundarySpecified
                                    ? std::optional<bool>{system.mbx.minimizationCluster}
                                    : std::nullopt,
         .minimizationGPUWaterTrimer = system.mbx.minimizationGPUWaterTrimerCalls && !system.mbx.minimizationGPUWater,
         .minimizationGPUWater = system.mbx.minimizationGPUWater,
         .minimizationWaterTerms = system.mbx.minimizationWaterTerms,
         .minimizationLBFGS = system.mbx.minimizationLBFGS});
  }
}

void MBXRestart::apply(std::span<System> systems) const
{
  for (std::size_t i = 0; i < std::min(systems.size(), inputs.size()); ++i)
  {
    if (systems[i].usesMBX() != inputs[i].usesMBX)
      throw std::runtime_error("UseMBX in the input does not match the energy model in the binary restart");
    merge(systems[i], inputs[i], systems.size());
  }
}

void MBXRestart::apply(std::span<System> systems, MBXGrandBlockClock& clock,
                       std::optional<bool> blockWasteRecycling) const
{
  // The input switches the blocks off: the waste recycling of the restart, which needs them, goes with them
  // unless the input asks for it (it was kept when the restart had no blocks during equilibration, and the
  // run then refused to start).
  const bool disablingBlocks = !inputs.empty() && inputs.front().blockLength == 0;
  // How MBX gets the framework (its charges, or their field at the sites) and where its mesh is evaluated
  // (CPU or device) change the energies in their last digits. A block that is pending in the restart took
  // its first energies one way: it has to end the same way, or its acceptance compares two energy functions
  // (and its own check of the energies at the endpoint fails).
  // The mode of the field is the one in effect ('mbxBlockUsesHostField': the option, or without it the
  // environment), as the block itself compares it. The options as given were compared: a run that left
  // MBXCacheFrameworkField out and a continuation that gives the value that was in effect differ as options and
  // not as modes, and the continuation was refused.
  std::vector<std::pair<bool, bool>> storedModes;
  for (const System& system : systems) storedModes.emplace_back(system.mbx.useGPUPME, system.mbxBlockUsesHostField());
  apply(systems);
  for (std::size_t i = 0; i < systems.size(); ++i)
  {
    System& system = systems[i];
    if (!system.usesMBX()) continue;
    const bool device = system.mbx.useGPUPME != storedModes[i].first;
    const bool field = system.mbxBlockUsesHostField() != storedModes[i].second;
    if (!device && !field) continue;
    // (a pending block of the guest Ewald reference that loses the field of the framework says so itself, with
    // the reason, when it continues)
    const bool reported = clock.guestEwaldReference && field && !device;
    if (clock.candidate && !reported)
      throw std::runtime_error(std::format(
          "The binary restart holds a pending MBX block, and the input changes '{}' for it. Continue with the "
          "value of the run that wrote the restart until a block has ended: a restart that is written when "
          "the steps of the run are a whole number of blocks holds none.",
          device ? "MBXUseGPUPME" : "MBXCacheFrameworkField"));
    // (between blocks: the next one takes its reference energies anew)
    clock.retainedInduction.reset();
    clock.retainedGap.reset();
  }
  if (blockWasteRecycling.has_value())
    clock.wasteRecycling.enabled = *blockWasteRecycling;
  else if (disablingBlocks)
    clock.wasteRecycling.enabled = false;
}

void MBXRestart::merge(System& system, const InputOptions& options, std::size_t numberOfSystems) const
{
  if (system.usesMBX() && options.polarizationEnabled != system.mbxPolarizationEnabled())
    throw std::runtime_error("MBXPolarization differs from the binary restart. Keep the original Hamiltonian.");
  if (system.mbx.flexibleWater != options.flexibleWater)
    throw std::runtime_error(
        "MBXFlexibleWater differs from the binary restart; use a coordinate restart to change the model");
  if (const auto v = options.mc.requested.find("MBXGPUFlexibleWaterPressureVirial");
      v != options.mc.requested.end() && v->second != system.mbx.gpuFlexibleWaterPressureVirial)
    throw std::runtime_error(
        "Switch pressure estimators using a coordinate restart to keep pressure averages consistent.");
  if (const auto v = options.mc.requested.find("MBXGPURigidWaterPressureVirial");
      v != options.mc.requested.end() && v->second != system.mbx.gpuRigidWaterPressureVirial)
    throw std::runtime_error("Switch rigid pressure estimators using a coordinate restart.");
  if (const auto selected = options.mc.requested.find("MBXGPUFlexibleWaterElectrostatics");
      selected != options.mc.requested.end() && selected->second != system.mbx.gpuFlexibleWaterElectrostatics)
    throw std::runtime_error("Changing MBXGPUFlexibleWaterElectrostatics requires a coordinate restart.");
  const auto requestedPME = options.mc.requested.find("MBXUseGPUPME");
  if (system.mbx.flexibleWater && requestedPME != options.mc.requested.end() &&
      requestedPME->second != system.mbx.gpuFlexibleWaterElectrostatics)
    throw std::runtime_error(
        "MBXUseGPUPME differs from the flexible-water electrostatics device in the binary restart; "
        "use a coordinate restart to change devices.");
  if (options.minimizationCluster && *options.minimizationCluster != system.mbx.minimizationCluster)
    throw std::invalid_argument(
        "MBXMinimizationBoundary in the input differs from the binary restart; "
        "use a coordinate restart to change the boundary");
  system.mbx.minimizationLBFGS = options.minimizationLBFGS;
  system.mbx.minimizationGPUWater = options.minimizationGPUWater;
  system.mbx.minimizationWaterTerms = options.minimizationWaterTerms;
  system.mbx.waterDerivativeStats = {};
  if (options.minimizationGPUWaterTrimer || options.minimizationGPUWater || options.minimizationWaterTerms)
  {
    if ((options.minimizationGPUWater || options.minimizationWaterTerms) && system.mbx.minimizationCluster)
      throw std::invalid_argument("MBXMinimizationGPUWater requires a periodic checkpoint");
    if (options.minimizationGPUWaterTrimer && !system.mbx.minimizationCluster)
      throw std::invalid_argument("MBXMinimizationGPUWaterTrimer requires a cluster checkpoint");
    if (options.minimizationGPUWaterTrimer || options.minimizationGPUWater)
      system.mbx.minimizationGPUWaterTrimerCalls = std::make_shared<std::atomic_size_t>(0);
  }
  const bool storedDevice = system.mbx.useGPUPME;
  const bool storedPCG = system.mbx.acceleration.gpuInductionMolecularPCG;
  const bool nativeCM590CG =
      !storedPCG &&
      ((system.framework && system.framework->rigid) ||
       (!system.framework && !system.hasExternalField && system.mbx.acceleration.gpuBulkCO2Electrostatics)) &&
      system.components.size() == 1 && system.components.front().rigid && system.components.front().name == "co2cm590";
  const bool storedWaterCache = system.mbx.acceleration.waterTrimerCache;
  // Buffered transfers are written with the GPU trial scoring enabled only.
  const bool storedBufferedCBMC = system.forceField.mbxCBMC.gpuBufferedTransfers;
  // (the scoring of the trials on the device, which is archived by itself as well: on without the buffered
  // transfers, it was taken for off)
  const bool storedTrialEnergies = system.forceField.mbxCBMC.gpuTrialEnergies || storedBufferedCBMC;
  const bool storedCO2Cache = system.mbx.acceleration.localCO2Clusters;
  MBXMCAcceleration stored = system.mbx.acceleration;
  if ((options.mc.requested.contains("MBXMolecularPCG") && stored.mixedMolecularPCG != options.mc.mixedMolecularPCG) ||
      (options.mc.requested.contains("MBXGPUGeneratedPIPs") && stored.generatedPIPs != options.mc.generatedPIPs) ||
      (options.mc.requested.contains("MBXGPUGeneratedPIPGradients") &&
       stored.generatedPIPGradients != options.mc.generatedPIPGradients) ||
      (options.mc.requested.contains("MBXGPUMixedDipoleField") &&
       stored.gpuMixedDipoleField != options.mc.gpuMixedDipoleField))
    throw std::runtime_error("Changing the MBX molecular solver or polynomial backend requires a coordinate restart.");
  if ((options.mc.requested.contains("MBXGPUFP32DefectCorrection") &&
       options.mc.gpuFP32DefectCorrection != stored.gpuFP32DefectCorrection) ||
      (options.mc.requested.contains("MBXGPUHylleraasEnergy") &&
       options.mc.gpuHylleraasEnergy != stored.gpuHylleraasEnergy))
    throw std::runtime_error("Changing the GPU induction precision or energy requires a coordinate restart.");
  if (options.mc.requested.contains("MBXGPUWaterESP") && options.mc.gpuWaterESP != stored.gpuWaterESP)
    throw std::runtime_error("Changing MBXGPUWaterESP requires a coordinate restart.");
  if (options.mc.requested.contains("MBXGPUCO2ESP") && options.mc.gpuCO2ESP != stored.gpuCO2ESP)
    throw std::runtime_error("Changing MBXGPUCO2ESP requires a coordinate restart.");
  if (options.mc.requested.contains("MBXGPUBulkCO2Electrostatics") &&
      options.mc.gpuBulkCO2Electrostatics != stored.gpuBulkCO2Electrostatics)
    throw std::runtime_error("Changing MBXGPUBulkCO2Electrostatics requires a coordinate restart.");
  if (options.mc.requested.contains("MBXGPUInductionGeometryGuess") &&
      options.mc.gpuInductionGeometryGuess != stored.gpuInductionGeometryGuess)
    throw std::runtime_error("Change the induction initial guess using a coordinate restart.");
  if (system.usesMBX() && options.mc.requested.contains("MBXGPUInductionMolecularPCG") &&
      options.mc.gpuInductionMolecularPCG != storedPCG)
    throw std::runtime_error(
        "MBXGPUInductionMolecularPCG differs from the binary restart. "
        "To change the dipole solver, start from the coordinate restart.");
  // Retained energies, pending block endpoints and accumulated statistics all use the archived solver.
  // Continue on the archived device when the solver or cluster options were active and the input omits it.
  // (either of the two pressure virials of the device on rigid water: the one named for rigid water was left
  // out, and a continuation that the input takes to the CPU was not refused below, but left with the virial of
  // the device asked for and no device)
  const bool rigidGPUPressure = (!system.mbx.flexibleWater && system.mbx.gpuFlexibleWaterPressureVirial) ||
                                system.mbx.gpuRigidWaterPressureVirial;
  if (requestedPME != options.mc.requested.end())
    system.mbx.useGPUPME = requestedPME->second;
  else if (!(system.mbx.gpuFlexibleWaterElectrostatics || system.mbx.gpuRigidWaterPressureVirial || storedPCG ||
             stored.mixedMolecularPCG || stored.generatedPIPs || stored.generatedPIPGradients || storedWaterCache ||
             storedCO2Cache || storedTrialEnergies || stored.gpuAcceptedDimerCache || rigidGPUPressure ||
             stored.gpuWaterTwoBody || stored.gpuWaterTwoBodyRebuilds || stored.gpuWaterPairTensorReuse ||
             stored.gpuInductionStreamOverlap || stored.gpuCO2ESP || stored.gpuBulkCO2Electrostatics ||
             stored.gpuCO2PairTensorReuse || stored.gpuCO2DampingTable || stored.gpuCO2SplineReuse ||
             stored.gpuWaterDampingTable || stored.gpuPrelayoutInfluence ||
             stored.gpuLocalRealDispersion || stored.gpuRigidWaterDispersionRebuilds ||
             stored.gpuReciprocalDispersion || stored.gpuCO2Trimers || stored.gpuFrameworkPairDifference ||
             stored.gpuCBMCReusePacking || stored.mbxGPUCBMCTrialGeometry || stored.gpuPackedTermResults ||
             // (the native co2cm590 CG graph has no PCG flag; the cell list is a CUDA kernel option)
             stored.gpuInductionGraph || stored.gpuInductionPollInterval || stored.gpuRealSpaceCellList ||
             // (the batched convergence checks stand on their own with the native CG of co2cm590 in a framework
             // and with rigid bulk water: left out of this list, a checkpoint with only that option of the device
             // was continued on the CPU when the input did not name the device)
             stored.gpuInductionBatchedChecks))
    system.mbx.useGPUPME = options.useGPUPME;
  if (storedPCG && !system.mbx.useGPUPME)
    throw std::runtime_error("The binary restart uses molecular PCG and requires MBXUseGPUPME.");
  if (stored.gpuBulkCO2Electrostatics && !system.mbx.useGPUPME)
    throw std::runtime_error("The binary restart uses bulk CO2 CUDA electrostatics and requires MBXUseGPUPME.");
  if (rigidGPUPressure && !system.mbx.useGPUPME)
    throw std::runtime_error("The binary restart uses the rigid-water GPU pressure and requires MBXUseGPUPME.");
  // An explicit CPU continuation disables inherited GPU work, before the options are checked together: the GPU
  // options of the dimer search ended it there. A newly requested option on a CPU checkpoint must satisfy the
  // fresh-input rule. (The flexible-water model has GPU terms without the GPU electrostatics.)
  if (!system.mbx.useGPUPME && !system.mbx.flexibleWater)
  {
    for (const auto& [key, selected] : options.mc.requested)
      if (selected && std::string_view(key).starts_with("MBXGPU"))
        throw std::runtime_error(std::string(key) + " requires MBXUseGPUPME");
    disableDeviceOptions(stored);
  }
  system.mbx.blockGuestEwald = options.blockGuestEwald;
  if (options.blockClassical) system.mbx.blockClassicalReference = options.blockClassical;
  system.mbx.acceleration = options.mc;
  const auto inherit = [&](std::span<const InheritedOption> list)
  {
    for (const InheritedOption& option : list)
      if (!options.mc.requested.contains(option.key)) system.mbx.acceleration.*option.member = stored.*option.member;
  };
  if ((stored.generatedPIPs || stored.generatedPIPGradients || stored.gpuMixedDipoleField) && !system.mbx.useGPUPME)
    throw std::runtime_error("The archived mixture backend requires MBXUseGPUPME.");
  system.mbx.acceleration.mixedMolecularPCG = stored.mixedMolecularPCG;
  system.mbx.acceleration.gpuMixedDipoleField = stored.gpuMixedDipoleField;
  system.mbx.acceleration.generatedPIPs = stored.generatedPIPs;
  system.mbx.acceleration.generatedPIPGradients = stored.generatedPIPGradients;
  // A run that stays on the device keeps the electrostatics it had there, the dedicated kernels as well as the generic
  // ones: the remembered energies and the statistics are those of that solver. Only the generic ones were kept, and a
  // continuation on the dedicated ones went over to the generic ones without a word where its own plan chose them,
  // as it does when the input leaves the device to the checkpoint or the environment of the first run is not set. A run
  // that comes from the CPU or goes there had no kernels of the device, and has what the plan of its input says.
  // (The environment is not asked for here: a run without a plan leaves the flag off as well, also where MBX itself
  // does the electrostatics. What needs the full CUDA path refuses to go on without MBX_GPU_ELECTROSTATICS=1 by itself:
  // the molecular PCG in the engine, bulk CO2, flexible water and the isotropic pressure in System::validateMBX.)
  const bool storedGeneric = stored.genericElectrostatics || stored.mixedMolecularPCG;
  if (storedGeneric || stored.gpuBulkCO2Electrostatics || (storedDevice && system.mbx.useGPUPME))
  {
    if (options.mc.genericElectrostatics && !storedGeneric)
      system.mbx.acceleration.planNotes.emplace_back(
          "The dedicated CUDA electrostatics of the binary restart is kept; the plan of this input is the generic one. "
          "Set the environment of the first run (MBX_GPU_ELECTROSTATICS, MBX_GPU_FRAMEWORK_FIELD) for the full CUDA path");
    system.mbx.acceleration.genericElectrostatics = storedGeneric;
  }
  // (the stored value either way: only a stored 'true' was taken over, and a run that had switched the cache off
  // continued with the default of the plan, which is on for a guest that MBX does not know)
  if (!options.mc.requested.contains("MBXMixtureClusterCache"))
    system.mbx.acceleration.genericLocalClusters = stored.genericLocalClusters;
  auto& next = system.mbx.acceleration;
  if (!options.mc.requested.contains("MBXGPUWaterTwoBody")) next.gpuWaterTwoBody = stored.gpuWaterTwoBody;
  if (!options.mc.requested.contains("MBXGPUWaterTwoBodyRebuilds"))
    next.gpuWaterTwoBodyRebuilds = stored.gpuWaterTwoBodyRebuilds;
  if (!options.mc.requested.contains("MBXLocalWaterClusters"))
    next.localWaterClusters = stored.localWaterClusters || next.gpuWaterTwoBody || next.gpuWaterTwoBodyRebuilds;
  if (!next.localWaterClusters && (next.gpuWaterTwoBody || next.gpuWaterTwoBodyRebuilds))
    throw std::runtime_error("GPU water dimer updates and rebuilds require MBXLocalWaterClusters.");
  if (!system.mbx.flexibleWater && !system.mbx.useGPUPME &&
      (system.mbx.acceleration.gpuWaterTwoBody || system.mbx.acceleration.gpuWaterTwoBodyRebuilds))
    throw std::runtime_error("Rigid GPU water dimers require MBXUseGPUPME on restart.");
  system.mbx.acceleration.gpuCO2ESP = stored.gpuCO2ESP;
  system.mbx.acceleration.gpuWaterESP = stored.gpuWaterESP;
  inherit(dimerAndSolverOptions);
  const bool savedSchedule = stored.gpuInductionBatchedChecks || stored.gpuInductionDeviceConvergence ||
                             stored.gpuInductionPollInterval != 0 || stored.gpuInductionConditionalGraph;
  if (!options.mc.requested.contains("MBXGPUInductionDeviceConvergence") ||
      (savedSchedule && !options.mc.locked("MBXGPUInductionDeviceConvergence")))
    system.mbx.acceleration.gpuInductionDeviceConvergence = stored.gpuInductionDeviceConvergence;
  if (!options.mc.requested.contains("MBXGPUInductionConditionalGraph") ||
      (savedSchedule && !options.mc.locked("MBXGPUInductionConditionalGraph")))
    system.mbx.acceleration.gpuInductionConditionalGraph = stored.gpuInductionConditionalGraph;
  if (!options.mc.overlapPolicySpecified)
    system.mbx.acceleration.overlapPolicySpecified = stored.overlapPolicySpecified;
  system.mbx.acceleration.gpuBulkCO2Electrostatics = stored.gpuBulkCO2Electrostatics;
  system.mbx.acceleration.validateDimerSearch(system.mbx.useGPUPME || system.mbx.flexibleWater);
  system.forceField.mbxCBMC.profile = system.mbx.acceleration.profileCBMC;
  system.mbx.acceleration.gpuInductionMolecularPCG = storedPCG;
  system.mbx.acceleration.gpuFP32DefectCorrection = stored.gpuFP32DefectCorrection;
  system.mbx.acceleration.gpuHylleraasEnergy = stored.gpuHylleraasEnergy;
  if (!options.mc.requested.contains("MBXESPValidationEvery"))
    system.mbx.acceleration.espValidationEvery = stored.espValidationEvery;
  if (!options.mc.requested.contains("MBXESPWarningThreshold"))
    system.mbx.acceleration.espWarningThreshold = stored.espWarningThreshold;
  inherit(scheduleOptions);
  if (system.mbx.acceleration.pcgLogEvery && !(stored.gpuHylleraasEnergy || stored.gpuFP32DefectCorrection))
    throw std::runtime_error("MBXPCGLogEvery requires a checkpoint with Hylleraas or FP32 defect correction.");
  if (system.mbx.acceleration.espValidationEvery && !(stored.gpuWaterESP || stored.gpuCO2ESP))
    throw std::runtime_error("MBXESPValidationEvery requires an ESP checkpoint.");
  system.mbx.acceleration.gpuInductionGeometryGuess = stored.gpuInductionGeometryGuess;
  // Keep the archived PCG schedule unless explicitly overridden.
  if (!options.mc.requested.contains("MBXGPUInductionPollInterval") ||
      (savedSchedule && !options.mc.locked("MBXGPUInductionPollInterval")))
    system.mbx.acceleration.gpuInductionPollInterval = stored.gpuInductionPollInterval;
  if (!system.mbx.useGPUPME)
  {
    // An explicit CPU continuation disables inherited GPU work. A newly
    // requested option on a CPU checkpoint must satisfy the fresh-input rule.
    for (const auto key : {"MBXGPUFrameworkPairDifference", "MBXGPUCBMCReusePacking", "MBXGPUCBMCTrialGeometry",
                           "MBXGPUCO2SplineReuse"})
      if (const auto selected = options.mc.requested.find(key);
          selected != options.mc.requested.end() && selected->second)
        throw std::runtime_error(std::string(key) + " requires MBXUseGPUPME");
    system.mbx.acceleration.gpuCO2SplineReuse = false;
    system.mbx.acceleration.gpuFrameworkPairDifference = false;
    system.mbx.acceleration.gpuCBMCReusePacking = false;
    system.mbx.acceleration.mbxGPUCBMCTrialGeometry = false;
  }
  auto& resumed = system.mbx.acceleration;
  // Restore the effective schedule even when AutoTune kept its baseline and archived no override.
  // Explicit input (including false) or a new competing schedule takes precedence.
  if (!options.mc.locked("MBXGPUInductionBatchedChecks"))
    resumed.gpuInductionBatchedChecks = (stored.gpuInductionBatchedChecks || resumed.gpuInductionBatchedChecks) &&
                                        !resumed.gpuInductionDeviceConvergence &&
                                        !resumed.gpuInductionConditionalGraph && resumed.gpuInductionPollInterval == 0;
  if (!options.mc.requested.contains("MBXGPUWaterTrimers"))
    system.mbx.acceleration.gpuWaterTrimers = stored.gpuWaterTrimers;
  if (!options.mc.requested.contains("MBXWaterTrimerCache"))
    system.mbx.acceleration.waterTrimerCache = storedWaterCache;
  if (resumed.autoTune && !stored.tuneSnapshot.empty()) restoreAutoTune(system, stored, monteCarlo);
  system.forceField.mbxCBMC.gpuFrameworkPairDifference = system.mbx.acceleration.gpuFrameworkPairDifference;
  system.forceField.mbxCBMC.gpuReusePacking = system.mbx.acceleration.gpuCBMCReusePacking;
  system.forceField.mbxCBMC.gpuTrialGeometry = system.mbx.acceleration.mbxGPUCBMCTrialGeometry;
  if ((system.mbx.acceleration.gpuInductionGraph || system.mbx.acceleration.gpuInductionPollInterval) &&
      !(system.mbx.useGPUPME && system.mbx.mutualInduction &&
        (storedPCG || (nativeCM590CG && system.mbx.acceleration.gpuInductionPollInterval == 0))))
    throw std::runtime_error("Archived GPU iteration options require GPU mutual induction with a compatible solver.");
  if ((system.mbx.acceleration.gpuInductionStreamOverlap || stored.gpuInductionGeometryGuess) &&
      (!system.mbx.useGPUPME || !system.mbx.mutualInduction))
    throw std::runtime_error("Archived induction solver requires CUDA and mutual induction.");
  if (system.mbx.acceleration.gpuWaterPairTensorReuse && !system.mbx.useGPUPME)
    throw std::runtime_error("Water-pair tensor reuse requires CUDA electrostatics on continuation.");
  if (!options.mc.requested.contains("MBXLocalCO2Clusters")) system.mbx.acceleration.localCO2Clusters = storedCO2Cache;
  system.forceField.mbxCBMC.parallelCO2 = options.parallelCO2CBMC;
  if (system.mbx.acceleration.gpuWaterTrimers)
  {
    if (!system.mbx.acceleration.waterTrimerCache)
      throw std::runtime_error("GPU water trimers require MBXWaterTrimerCache on restart.");
    if (!system.mbx.flexibleWater && !system.mbx.useGPUPME)
      throw std::runtime_error("Rigid GPU water trimers require MBXUseGPUPME on restart.");
  }
  system.forceField.mbxCBMC.gpuTrialEnergies =
      options.mc.requested.contains("MBXGPUCBMCTrialEnergies") ? options.gpuCBMCTrialEnergies
                                                                : system.mbx.useGPUPME && storedTrialEnergies;
  system.forceField.mbxCBMC.gpuResidentGuests = options.gpuCBMCResidentGuests;
  system.forceField.mbxCBMC.gpuBufferedTransfers =
      options.mc.requested.contains("MBXGPUCBMCBufferedTransfers")
          ? options.gpuCBMCBufferedTransfers
          : storedBufferedCBMC && system.forceField.mbxCBMC.gpuTrialEnergies;
  if (system.forceField.mbxCBMC.gpuTrialEnergies && !system.mbx.useGPUPME)
    throw std::runtime_error("GPU CBMC trial energies require MBXUseGPUPME on restart.");
  // This execution-only option is read from the continuation input.
  const auto inlineRotations = options.mc.requested.find("MBXGPUCBMCInlineRotations");
  system.forceField.mbxCBMC.gpuInlineRotations =
      inlineRotations != options.mc.requested.end() && inlineRotations->second;
  if (system.forceField.mbxCBMC.gpuInlineRotations &&
      !(system.forceField.mbxCBMC.gpuTrialGeometry && system.forceField.mbxCBMC.gpuTrialEnergies))
    throw std::runtime_error("Inline CO2 rotations on restart require GPU CBMC trial geometry and trial energies.");
  if (system.forceField.mbxCBMC.gpuBufferedTransfers && !system.forceField.mbxCBMC.gpuTrialEnergies)
    throw std::runtime_error("Buffered GPU CBMC transfers require MBXGPUCBMCTrialEnergies on restart.");
  // (checked here for a continuation that does not name the trial energies, which the input leaves to this place)
  if (system.forceField.mbxCBMC.gpuResidentGuests && !system.forceField.mbxCBMC.gpuTrialEnergies)
    throw std::runtime_error("Resident GPU CBMC guests require MBXGPUCBMCTrialEnergies on restart.");
  if (system.usesMBX())
  {
    // The binary restart contains the MBX settings of the first run. A different PME setting changes the
    // energy function, thus a requested value must agree with the stored value.
    system.requireMBXSettingOverrides(options.settingOverrides);
    system.mbx.settingOverrides = options.settingOverrides;
  }
  // (the two ways of testing a move sample the same distribution: the input chooses if it names one, and the
  // stored choice stays otherwise, as for the options below)
  if (system.usesMBX() && options.delayedAcceptance) system.mbx.delayedAcceptance = *options.delayedAcceptance;
  const auto& accel = system.mbx.acceleration;
  if ((accel.gpuWaterESP || accel.gpuWaterIncrementalField || accel.gpuWaterPMEFirst ||
       accel.gpuWaterPolarizableSitesOnly || accel.gpuWaterPCGFusion) &&
      (!system.usesMBX() || system.framework || system.components.size() != 1 || system.components.front().swappable ||
       !system.mbx.useGPUPME || !system.mbx.mutualInduction || !accel.gpuInductionMolecularPCG ||
       (system.mbx.flexibleWater && (!system.mbx.gpuFlexibleWaterElectrostatics ||
                                     (accel.gpuWaterESP && !system.mbx.gpuFlexibleWaterPressureVirial)))))
    throw std::runtime_error("Archived water acceleration requires compatible solver and pressure settings.");
  // (as at the start of a run, see System::validateMBX: the pressure of water ESP is not there with a field)
  if (accel.gpuWaterESP && system.hasExternalField)
    throw std::runtime_error("Archived MBXGPUWaterESP requires bulk water without an external field.");
  const bool waterPCGSchedules = accel.gpuInductionBlockCache || accel.gpuWaterElectrostaticNeighborList ||
                                 accel.gpuOptimizedPMEInterpolation || accel.gpuWaterConcurrentPIP ||
                                 accel.gpuWaterDimerWarps;
  const bool rigidBulkWater = !system.mbx.flexibleWater && !system.framework && system.components.size() == 1 &&
                              system.components.front().rigid && system.components.front().name == "h2o";
  const bool bulkWaterRestart =
      monteCarlo && (system.mbx.flexibleWater ? system.mbx.gpuFlexibleWaterElectrostatics : rigidBulkWater);
  const bool frameworkCO2Restart =
      system.framework && system.framework->rigid && system.components.size() == 1 && system.components.front().rigid &&
      (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
  const bool bulkCO2Restart = !system.framework && !system.hasExternalField && system.components.size() == 1 &&
                              system.components.front().rigid &&
                              (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
  const bool fullSolver = system.usesMBX() && system.mbx.useGPUPME && system.mbx.mutualInduction &&
                          !accel.genericElectrostatics && !accel.mixedMolecularPCG;
  const bool frameworkWaterExtensions = system.framework && system.components.size() == 1 &&
                                        system.components.front().name == "h2o" && system.components.front().rigid;
  accel.validateExperimentalSchedules(
      fullSolver && bulkWaterRestart && system.mbx.flexibleWater && !system.framework &&
          system.components.size() == 1 && !system.components.front().swappable,
      fullSolver && (bulkWaterRestart || frameworkWaterExtensions || frameworkCO2Restart ||
                     (bulkCO2Restart && accel.gpuBulkCO2Electrostatics)),
      fullSolver && bulkWaterRestart && rigidBulkWater && !system.hasExternalField &&
          !system.components.front().swappable);
  if (accel.gpuRigidWaterDispersionRebuilds &&
      (!system.usesMBX() || !rigidBulkWater || system.hasExternalField || system.components.front().swappable ||
       !system.mbx.useGPUPME || !accel.gpuLocalRealDispersion ||
       !MBXEngine::supportsWaterDispersionBase(system.mbx.settings, system.mbxHost())))
    throw std::runtime_error(
        "Archived MBXGPURigidWaterDispersionRebuilds requires fixed-N rigid bulk MB-pol water with "
        "MBXUseGPUPME, MBXGPULocalRealSpaceDispersion and full-state GPU dispersion support.");
  if (accel.gpuBulkCO2Electrostatics && (!system.usesMBX() || !bulkCO2Restart || !system.mbx.useGPUPME ||
                                         !system.mbx.mutualInduction || accel.mixedMolecularPCG))
    throw std::runtime_error("Archived MBXGPUBulkCO2Electrostatics requires bulk CO2 CUDA mutual induction.");
  if (bulkCO2Restart && !accel.gpuBulkCO2Electrostatics &&
      (accel.gpuCO2Trimers || accel.localCO2Clusters || accel.acceptedDimerCache || accel.gpuAcceptedDimerCache ||
       accel.localRealDispersion || accel.gpuLocalRealDispersion || accel.gpuInductionStreamOverlap ||
       accel.gpuInductionGraph || accel.gpuInductionPollInterval || accel.gpuInductionBatchedChecks))
    throw std::invalid_argument(
        "Dedicated CO2 CUDA or local-cluster options on a bulk CO2 restart require an "
        "MBXGPUBulkCO2Electrostatics checkpoint");
  const bool dedicatedCO2Restart = frameworkCO2Restart || (bulkCO2Restart && accel.gpuBulkCO2Electrostatics);
  if (accel.gpuCO2DampingTable && (!(allowDedicatedCO2MC && dedicatedCO2Restart) || !system.mbx.useGPUPME))
    throw std::invalid_argument("MBXGPUCO2DampingTable requires a dedicated CUDA CO2 GPU restart");
  if (accel.gpuCO2PCGFusion && (!(allowDedicatedCO2MC && dedicatedCO2Restart) || !system.mbx.mutualInduction ||
                                !system.mbx.useGPUPME || !accel.gpuInductionMolecularPCG))
    throw std::invalid_argument("MBXGPUCO2PCGFusion requires a dedicated CUDA CO2 molecular-PCG GPU restart");
  const bool pcgConvergenceRestart = bulkWaterRestart || (allowDedicatedCO2MC && dedicatedCO2Restart);
  // Input validation cannot see conflicting schedule options inherited from the checkpoint.
  if (accel.gpuInductionBatchedChecks &&
      (accel.gpuInductionDeviceConvergence || accel.gpuInductionConditionalGraph || accel.gpuInductionPollInterval))
    throw std::invalid_argument(
        "MBXGPUInductionBatchedChecks conflicts with device convergence, a conditional graph or positive "
        "polling on restart. Explicitly disable the conflicting archived option.");
  if (accel.gpuInductionDeviceConvergence &&
      (!pcgConvergenceRestart || !system.mbx.mutualInduction || !system.mbx.useGPUPME ||
       !accel.gpuInductionMolecularPCG || accel.gpuInductionPollInterval))
    throw std::invalid_argument(
        "MBXGPUInductionDeviceConvergence requires a compatible water or CO2 molecular-PCG GPU restart");
  if (waterPCGSchedules &&
      (!bulkWaterRestart || !system.mbx.mutualInduction || !system.mbx.useGPUPME || !accel.gpuInductionMolecularPCG))
    throw std::invalid_argument("Water PCG optimizations require a compatible bulk-water GPU restart");
  const bool frameworkWaterRestart = system.framework && system.framework->rigid && system.components.size() == 1 &&
                                     system.components.front().rigid && system.components.front().name == "h2o";
  if (accel.gpuInductionWarmStart &&
      (!(bulkWaterRestart || frameworkWaterRestart || dedicatedCO2Restart) || !system.mbx.mutualInduction ||
       !system.mbx.useGPUPME || !accel.gpuInductionMolecularPCG))
    throw std::invalid_argument(
        "MBXGPUInductionWarmStart requires a water, water-in-framework or dedicated CUDA CO2 molecular-PCG GPU "
        "restart");
  if (accel.gpuWaterPermanentPairReuse && !(accel.gpuWaterPairTensorReuse && bulkWaterRestart))
    throw std::invalid_argument("Water permanent pair reuse requires bulk water and GPU pair tensor reuse");
  if (accel.gpuWaterIncrementalField && !accel.gpuWaterPermanentPairReuse)
    throw std::invalid_argument("MBXGPUWaterIncrementalField requires MBXGPUWaterPermanentPairReuse");
  if (accel.gpuWaterPMEFirst && !accel.gpuInductionStreamOverlap)
    throw std::invalid_argument("Water PME first requires MBXGPUInductionStreamOverlap");
  if (accel.gpuWaterConcurrentPIP && (!accel.gpuPackedTermResults || !accel.gpuWaterTrimers))
    throw std::invalid_argument("Concurrent PIPs require packed results and GPU water trimers");
  if ((accel.gpuWaterDimerWarps || accel.gpuWaterConcurrentPIP) && !accel.gpuFusedDimerRows)
    throw std::invalid_argument("Water pair scheduling requires MBXGPUFusedDimerRows");
  if (accel.waterOneBodyDA && (!system.mbx.flexibleWater || !system.mbx.delayedAcceptance))
    throw std::runtime_error("Water deformation screening requires flexible water with delayed acceptance.");
  if (system.mbx.flexibleWater &&
      (accel.gpuInductionGraph || accel.gpuInductionPollInterval || accel.gpuInductionBatchedChecks ||
       accel.gpuInductionStreamOverlap || accel.gpuWaterDampingTable || accel.gpuPrelayoutInfluence) &&
      !(system.mbx.gpuFlexibleWaterElectrostatics && storedPCG && system.mbx.mutualInduction))
    throw std::runtime_error("Flexible water GPU solver options require molecular PCG and GPU electrostatics.");
  if (system.usesMBX() && options.volumeDelayedAcceptance)
    system.mbx.volumeDelayedAcceptance = options.volumeDelayedAcceptance;
  // (with or without the mutual induction is another energy function: a continuation keeps the stored one)
  if (system.usesMBX() && options.mutualInduction && *options.mutualInduction != system.mbx.mutualInduction)
    throw std::runtime_error(
        "MBXMutualInduction in the input does not match the energy model in the binary "
        "restart");
  if (options.cacheHost) system.mbx.cacheFrameworkField = options.cacheHost;
  if ((storedPCG || accel.gpuInductionStreamOverlap) && system.framework && system.components.size() == 1 &&
      system.components.front().name == "h2o")
  {
    const char* hostCache = std::getenv("RASPA_MBX_HOST_CACHE");
    if (!system.mbx.cacheFrameworkField.value_or(hostCache && std::string_view(hostCache) == "1"))
      throw std::runtime_error("Continuing GPU induction for water in a framework requires MBXCacheFrameworkField");
  }
  // (the field of the framework as it is in effect, 'mbxBlockUsesHostField': an option that is not given is the
  // environment, off without it, and was taken as on here, so that the run stopped at its first energy instead)
  if (system.mbx.acceleration.gpuCO2ESP &&
      (!system.framework || !system.mbx.useGPUPME || !(storedPCG || nativeCM590CG) || !system.mbx.mutualInduction ||
       !system.mbxBlockUsesHostField()))
    throw std::runtime_error(
        "Archived MBXGPUCO2ESP requires the framework field and a compatible CUDA induction solver.");
  if (system.mbx.acceleration.gpuCO2PairTensorReuse &&
      !(system.framework && nativeCM590CG && system.mbx.useGPUPME && system.mbx.mutualInduction &&
        system.mbxBlockUsesHostField()))
    throw std::runtime_error("CO2 pair tensor reuse requires the framework field and GPU native co2cm590 CG.");
  if (system.mbx.acceleration.gpuCO2PermanentPairReuse && !system.mbx.acceleration.gpuCO2PairTensorReuse)
    throw std::runtime_error("Permanent CO2 pair reuse requires CO2 pair tensor reuse.");
  if (options.reuseEnergy) system.mbx.reuseStateEnergy = options.reuseEnergy;
  if (options.blockLength) system.mbx.cbmcBlockLength = options.blockLength;
  if (options.blockLength == 0 && !options.blockClassical.has_value()) system.mbx.blockClassicalReference = false;
  if (system.mbx.blockClassicalReference.value_or(false) &&
      // (the block length the run has, which without 'MBXCBMCBlockLength' in the input is that of
      // RASPA_MBX_CBMC_BLOCK: by the option alone, a run set up through the environment could not be continued
      // from its own checkpoint)
      (!configuredMBXBlockLength(system) || system.mbx.blockGuestEwald.value_or(false) || !monteCarlo ||
       numberOfSystems != 1))
    throw std::runtime_error("Incompatible MBXBlockClassicalReference continuation");
  if (options.reuseSites) system.mbx.reuseFrameworkSiteFields = options.reuseSites;
  if (options.blockDuringEquilibration)
    system.mbx.blockDuringEquilibration = options.blockDuringEquilibration;
  else if (options.blockLength == 0 && system.mbx.blockDuringEquilibration.value_or(false))
    system.mbx.blockDuringEquilibration = false;
}

void reportMBXStatistics(std::span<const System> systems)
{
  const char* requested = std::getenv("RASPA_MBX_CACHE_STATS");
  if (!requested || std::string_view(requested) != "1") return;
  MBXEngine::Statistics total{};
  for (const System& system : systems) total += system.mbx.engine.statistics;
  std::println(std::cerr,
               "MBX_CACHE_STATS exact_calls={} surrogate_calls={} exact_hits={} surrogate_hits={} host_builds={} "
               "host_calls={} site_evaluations={} site_hits={} gpu_pme_calls={} gpu_framework_calls={} "
               "gpu_framework_fallbacks={} "
               "guest_ewald_reference_calls={} electrostatics_skipped={} guest_ewald_rebuilds={} "
               "guest_ewald_commits={} guest_ewald_trials={} water_cluster_updates={} water_cluster_rebuilds={} "
               "water_gpu_2b_rebuilds={} water_gpu_2b_rebuild_dimers={} "
               "water_trimer_updates={} water_trimer_rebuilds={} water_trimer_old_terms={} water_trimer_new_terms={} "
               "co2_cluster_updates={} co2_cluster_rebuilds={} "
               "pair_updates={} pair_rebuilds={} pair_old_reused={} pair_new_evaluated={} pair_gpu_updates={} "
               "pair_gpu_rebuilds={} pair_fallbacks={}",
               total.exactCalls, total.surrogateCalls, total.exactHits, total.surrogateHits, total.fieldBuilds,
               total.fieldCalls, total.siteEvaluations, total.siteHits, total.gpuPMECalls, total.gpuFrameworkCalls,
               total.gpuFrameworkFallbacks, total.guestEwaldCalls, total.guestEwaldSkipped, total.guestEwaldRebuilds,
               total.guestEwaldCommits, total.guestEwaldTrials, total.waterClusterUpdates, total.waterClusterRebuilds,
               total.waterGPURebuilds, total.waterGPURebuildDimers, total.waterTrimerUpdates, total.waterTrimerRebuilds,
               total.waterTrimerOldTerms, total.waterTrimerNewTerms, total.co2ClusterUpdates, total.co2ClusterRebuilds,
               total.pairUpdates, total.pairRebuilds, total.pairOldPairsReused, total.pairNewPairsEvaluated,
               total.pairGpuUpdates, total.pairGpuRebuilds, total.pairFallbacks);
}
