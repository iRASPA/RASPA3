module;

module run_simulation;

import std;
import json;
import minimization_cell_layout;
import system;
import forcefield;
import mbx_engine;
import energy_evaluation;

import archive;
import threadpool;
import input_reader;
import monte_carlo;
import monte_carlo_transition_matrix;
import molecular_dynamics;
import minimization;
import thermodynamic_integration;
import parallel_thermodynamic_integration;
import parallel_tempering;
import parallel_tempering_molecular_dynamics;
import molecular_dynamics_spatial_decomposition;
import hyper_parallel_tempering;
import reweighted_histogram;
import parallel_tmmc;
import nldft;
import dctst;
import dctst_free_energy;
import polymerization;

void runSimulation(InputReader& inputReader)
{
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type>::instance();
  pool.init(inputReader.numberOfThreads, inputReader.threadingType);

  // The device of the multiple-try CBMC grower is a property of the machine running the job, not of the state: it
  // is not stored in a binary restart (a resumed run may lack the device), and the systems read from one come back
  // with the default. The choice of the input the run was started with is put back after reading.
  // Drivers take ownership of the input systems before the checkpoint is read.
  std::vector<bool> inputUsesMBX;
  struct InputAcceleration
  {
    std::optional<bool> cacheHost;
    std::optional<bool> reuseEnergy;
    std::optional<std::size_t> blockLength;
    std::optional<bool> reuseSites;
    std::optional<bool> blockDuringEquilibration;
    bool useGPUPME;
    bool flexibleWater;
    std::optional<bool> delayedAcceptance;
    std::optional<bool> volumeDelayedAcceptance;
    bool polarizationEnabled;
    std::optional<bool> mutualInduction;
    System::MBXSettingOverrides settingOverrides;
    std::optional<bool> blockGuestEwald;
    std::optional<bool> blockClassical;
    System::MBXMCAcceleration mc;
    std::optional<bool> parallelCO2CBMC;
    bool gpuCBMCTrialEnergies;
    bool gpuCBMCResidentGuests;
    bool gpuCBMCBufferedTransfers;
    std::optional<bool> minimizationCluster;
    bool minimizationGPUWaterTrimer;
    bool minimizationGPUWater;
    unsigned minimizationWaterTerms;
    bool minimizationLBFGS;
  };
  std::vector<InputAcceleration> acceleration;
  if (inputReader.restartFromBinary)
  {
    for (const System& system : inputReader.systems)
    {
      inputUsesMBX.push_back(system.usesMBX());
      acceleration.push_back(
          {system.mbxCacheFrameworkField,
           system.mbxReuseStateEnergy,
           system.mbxCBMCBlockLength,
           system.mbxReuseFrameworkSiteFields,
           system.mbxBlockDuringEquilibration,
           system.mbxUseGPUPME,
           system.mbxFlexibleWater,
           system.mbxDelayedAcceptanceInput,
           system.mbxVolumeDelayedAcceptance,
           system.mbxPolarizationEnabled(),
           system.mbxMutualInductionInput,
           system.mbxSettingOverrides,
           system.mbxBlockGuestEwald,
           system.mbxBlockClassicalReference,
           system.mbxMCAcceleration,
           system.forceField.mbxParallelCO2CBMC,
           system.forceField.mbxGPUCBMCTrialEnergies,
           system.forceField.mbxGPUCBMCResidentGuests,
           system.forceField.mbxGPUCBMCBufferedTransfers,
           system.mbxMinimizationBoundarySpecified ? std::optional<bool>{system.mbxMinimizationCluster} : std::nullopt,
           system.mbxMinimizationGPUWaterTrimerCalls && !system.mbxMinimizationGPUWater,
           system.mbxMinimizationGPUWater,
           system.mbxMinimizationWaterTerms,
           system.mbxMinimizationLBFGS});
    }
  }
  auto applyInputDevices = [&](std::vector<System>& systems)
  {
    for (std::size_t i = 0; i < systems.size(); ++i)
    {
      System& system = systems[i];
      if (i < inputUsesMBX.size() && system.usesMBX() != inputUsesMBX[i])
        throw std::runtime_error("UseMBX in the input does not match the energy model in the binary restart");
      if (i < acceleration.size())
      {
        const auto& options = acceleration[i];
        if (system.usesMBX() && options.polarizationEnabled != system.mbxPolarizationEnabled())
          throw std::runtime_error("MBXPolarization differs from the binary restart. Keep the original Hamiltonian.");
        if (system.mbxFlexibleWater != options.flexibleWater)
          throw std::runtime_error(
              "MBXFlexibleWater differs from the binary restart; use a coordinate restart to change the model");
        if (const auto v = options.mc.requested.find("MBXGPUFlexibleWaterPressureVirial");
            v != options.mc.requested.end() && v->second != system.mbxGPUFlexibleWaterPressureVirial)
          throw std::runtime_error(
              "Switch pressure estimators using a coordinate restart to keep pressure averages consistent.");
        if (const auto v = options.mc.requested.find("MBXGPURigidWaterPressureVirial");
            v != options.mc.requested.end() && v->second != system.mbxGPURigidWaterPressureVirial)
          throw std::runtime_error("Switch rigid pressure estimators using a coordinate restart.");
        if (const auto selected = options.mc.requested.find("MBXGPUFlexibleWaterElectrostatics");
            selected != options.mc.requested.end() && selected->second != system.mbxGPUFlexibleWaterElectrostatics)
          throw std::runtime_error("Changing MBXGPUFlexibleWaterElectrostatics requires a coordinate restart.");
        const auto requestedPME = options.mc.requested.find("MBXUseGPUPME");
        if (system.mbxFlexibleWater && requestedPME != options.mc.requested.end() &&
            requestedPME->second != system.mbxGPUFlexibleWaterElectrostatics)
          throw std::runtime_error(
              "MBXUseGPUPME differs from the flexible-water electrostatics device in the binary restart; "
              "use a coordinate restart to change devices.");
        if (options.minimizationCluster && *options.minimizationCluster != system.mbxMinimizationCluster)
          throw std::invalid_argument(
              "MBXMinimizationBoundary in the input differs from the binary restart; "
              "use a coordinate restart to change the boundary");
        system.mbxMinimizationLBFGS = options.minimizationLBFGS;
        system.mbxMinimizationGPUWater = options.minimizationGPUWater;
        system.mbxMinimizationWaterTerms = options.minimizationWaterTerms;
        system.mbxWaterDerivativeStats = {};
        if (options.minimizationGPUWaterTrimer || options.minimizationGPUWater || options.minimizationWaterTerms)
        {
          if ((options.minimizationGPUWater || options.minimizationWaterTerms) && system.mbxMinimizationCluster)
            throw std::invalid_argument("MBXMinimizationGPUWater requires a periodic checkpoint");
          if (options.minimizationGPUWaterTrimer && !system.mbxMinimizationCluster)
            throw std::invalid_argument("MBXMinimizationGPUWaterTrimer requires a cluster checkpoint");
          if (options.minimizationGPUWaterTrimer || options.minimizationGPUWater)
            system.mbxMinimizationGPUWaterTrimerCalls = std::make_shared<std::atomic_size_t>(0);
        }
        const bool storedPCG = system.mbxMCAcceleration.gpuInductionMolecularPCG;
        const bool nativeCM590CG =
            !storedPCG &&
            ((system.framework && system.framework->rigid) ||
             (!system.framework && !system.hasExternalField && system.mbxMCAcceleration.gpuBulkCO2Electrostatics)) &&
            system.components.size() == 1 && system.components.front().rigid &&
            system.components.front().name == "co2cm590";
        const bool storedWaterCache = system.mbxMCAcceleration.waterTrimerCache;
        // A v11 buffered checkpoint was written with GPU trial scoring enabled.
        const bool storedBufferedCBMC = system.forceField.mbxGPUCBMCBufferedTransfers;
        const bool storedCO2Cache = system.mbxMCAcceleration.localCO2Clusters;
        const auto savedPairOptions = system.mbxMCAcceleration;
        const auto& stored = savedPairOptions;
        if ((options.mc.requested.contains("MBXMolecularPCG") &&
             stored.mixedMolecularPCG != options.mc.mixedMolecularPCG) ||
            (options.mc.requested.contains("MBXGPUGeneratedPIPs") &&
             stored.generatedPIPs != options.mc.generatedPIPs) ||
            (options.mc.requested.contains("MBXGPUGeneratedPIPGradients") &&
             stored.generatedPIPGradients != options.mc.generatedPIPGradients) ||
            (options.mc.requested.contains("MBXGPUMixedDipoleField") &&
             stored.gpuMixedDipoleField != options.mc.gpuMixedDipoleField))
          throw std::runtime_error(
              "Changing the MBX molecular solver or polynomial backend requires a coordinate restart.");
        if ((options.mc.requested.contains("MBXGPUFP32DefectCorrection") &&
             options.mc.gpuFP32DefectCorrection != stored.gpuFP32DefectCorrection) ||
            (options.mc.requested.contains("MBXGPUHylleraasEnergy") &&
             options.mc.gpuHylleraasEnergy != stored.gpuHylleraasEnergy))
          throw std::runtime_error("Changing the GPU induction precision or energy requires a coordinate restart.");
        if (options.mc.requested.contains("MBXGPUWaterESP") && options.mc.gpuWaterESP != savedPairOptions.gpuWaterESP)
          throw std::runtime_error("Changing MBXGPUWaterESP requires a coordinate restart.");
        if (options.mc.requested.contains("MBXGPUCO2ESP") && options.mc.gpuCO2ESP != savedPairOptions.gpuCO2ESP)
          throw std::runtime_error("Changing MBXGPUCO2ESP requires a coordinate restart.");
        if (options.mc.requested.contains("MBXGPUBulkCO2Electrostatics") &&
            options.mc.gpuBulkCO2Electrostatics != savedPairOptions.gpuBulkCO2Electrostatics)
          throw std::runtime_error("Changing MBXGPUBulkCO2Electrostatics requires a coordinate restart.");
        if (options.mc.requested.contains("MBXGPUInductionGeometryGuess") &&
            options.mc.gpuInductionGeometryGuess != savedPairOptions.gpuInductionGeometryGuess)
          throw std::runtime_error("Change the induction initial guess using a coordinate restart.");
        if (system.usesMBX() && options.mc.requested.contains("MBXGPUInductionMolecularPCG") &&
            options.mc.gpuInductionMolecularPCG != storedPCG)
          throw std::runtime_error(
              "MBXGPUInductionMolecularPCG differs from the binary restart. "
              "To change the dipole solver, start from the coordinate restart.");
        // Retained energies, pending block endpoints and accumulated statistics all use the archived solver.
        // Continue on the archived device when the solver or cluster options were active and the input omits it.
        const bool rigidGPUPressure = !system.mbxFlexibleWater && system.mbxGPUFlexibleWaterPressureVirial;
        if (requestedPME != options.mc.requested.end())
          system.mbxUseGPUPME = requestedPME->second;
        else if (!(system.mbxGPUFlexibleWaterElectrostatics || system.mbxGPURigidWaterPressureVirial || storedPCG ||
                   stored.mixedMolecularPCG || stored.generatedPIPs || stored.generatedPIPGradients ||
                   storedWaterCache || storedCO2Cache || storedBufferedCBMC || savedPairOptions.gpuAcceptedDimerCache ||
                   rigidGPUPressure || savedPairOptions.gpuWaterTwoBody || savedPairOptions.gpuWaterTwoBodyRebuilds ||
                   options.mc.gpuWaterPairTensorReuse || savedPairOptions.gpuInductionStreamOverlap ||
                   savedPairOptions.gpuCO2ESP || savedPairOptions.gpuBulkCO2Electrostatics ||
                   savedPairOptions.gpuCO2PairTensorReuse || savedPairOptions.gpuWaterDampingTable ||
                   savedPairOptions.gpuPrelayoutInfluence || savedPairOptions.gpuLocalRealDispersion ||
                   savedPairOptions.gpuRigidWaterDispersionRebuilds || savedPairOptions.gpuReciprocalDispersion ||
                   savedPairOptions.gpuCO2Trimers || savedPairOptions.gpuFrameworkPairDifference ||
                   savedPairOptions.gpuCBMCReusePacking || savedPairOptions.mbxGPUCBMCTrialGeometry ||
                   savedPairOptions.gpuPackedTermResults ||
                   // (the native co2cm590 CG graph has no PCG flag; the cell list is a CUDA kernel option)
                   savedPairOptions.gpuInductionGraph || savedPairOptions.gpuInductionPollInterval ||
                   savedPairOptions.gpuRealSpaceCellList))
          system.mbxUseGPUPME = options.useGPUPME;
        if (storedPCG && !system.mbxUseGPUPME)
          throw std::runtime_error("The binary restart uses molecular PCG and requires MBXUseGPUPME.");
        if (savedPairOptions.gpuBulkCO2Electrostatics && !system.mbxUseGPUPME)
          throw std::runtime_error("The binary restart uses bulk CO2 CUDA electrostatics and requires MBXUseGPUPME.");
        if (rigidGPUPressure && !system.mbxUseGPUPME)
          throw std::runtime_error("The binary restart uses the rigid-water GPU pressure and requires MBXUseGPUPME.");
        system.mbxBlockGuestEwald = options.blockGuestEwald;
        if (options.blockClassical) system.mbxBlockClassicalReference = options.blockClassical;
        system.mbxMCAcceleration = options.mc;
        if ((stored.generatedPIPs || stored.generatedPIPGradients || stored.gpuMixedDipoleField) &&
            !system.mbxUseGPUPME)
          throw std::runtime_error("The archived mixture backend requires MBXUseGPUPME.");
        system.mbxMCAcceleration.mixedMolecularPCG = stored.mixedMolecularPCG;
        system.mbxMCAcceleration.gpuMixedDipoleField = stored.gpuMixedDipoleField;
        system.mbxMCAcceleration.generatedPIPs = stored.generatedPIPs;
        system.mbxMCAcceleration.generatedPIPGradients = stored.generatedPIPGradients;
        if (stored.genericElectrostatics || stored.mixedMolecularPCG)
          system.mbxMCAcceleration.genericElectrostatics = true;
        if (!options.mc.requested.contains("MBXMixtureClusterCache") && stored.genericLocalClusters)
          system.mbxMCAcceleration.genericLocalClusters = true;
        if (savedPairOptions.hasArchivedWaterDimerOptions)
        {
          auto& next = system.mbxMCAcceleration;
          if (!options.mc.requested.contains("MBXGPUWaterTwoBody"))
            next.gpuWaterTwoBody = savedPairOptions.gpuWaterTwoBody;
          if (!options.mc.requested.contains("MBXGPUWaterTwoBodyRebuilds"))
            next.gpuWaterTwoBodyRebuilds = savedPairOptions.gpuWaterTwoBodyRebuilds;
          if (!options.mc.requested.contains("MBXLocalWaterClusters"))
            next.localWaterClusters =
                savedPairOptions.localWaterClusters || next.gpuWaterTwoBody || next.gpuWaterTwoBodyRebuilds;
          if (!next.localWaterClusters && (next.gpuWaterTwoBody || next.gpuWaterTwoBodyRebuilds))
            throw std::runtime_error("GPU water dimer updates and rebuilds require MBXLocalWaterClusters.");
        }
        if (!system.mbxFlexibleWater && !system.mbxUseGPUPME &&
            (system.mbxMCAcceleration.gpuWaterTwoBody || system.mbxMCAcceleration.gpuWaterTwoBodyRebuilds))
          throw std::runtime_error("Rigid GPU water dimers require MBXUseGPUPME on restart.");
        system.mbxMCAcceleration.gpuCO2ESP = savedPairOptions.gpuCO2ESP;
        system.mbxMCAcceleration.gpuWaterESP = savedPairOptions.gpuWaterESP;
        if (!options.mc.requested.contains("MBXGPUResidentWaterState"))
          system.mbxMCAcceleration.gpuResidentWaterState = savedPairOptions.gpuResidentWaterState;
        if (!options.mc.requested.contains("MBXGPUWaterEvaluationGraph"))
          system.mbxMCAcceleration.gpuWaterEvaluationGraph = savedPairOptions.gpuWaterEvaluationGraph;
        if (!options.mc.requested.contains("MBXGPUWaterTrialRollback"))
          system.mbxMCAcceleration.gpuWaterTrialRollback = savedPairOptions.gpuWaterTrialRollback;
        if (!options.mc.requested.contains("MBXGPUInductionWarmStart"))
          system.mbxMCAcceleration.gpuInductionWarmStart = savedPairOptions.gpuInductionWarmStart;
        if (!options.mc.requested.contains("MBXGPUInductionDeviceConvergence") ||
            (stored.gpuInductionBatchedChecks && !options.mc.locked("MBXGPUInductionDeviceConvergence")))
          system.mbxMCAcceleration.gpuInductionDeviceConvergence = savedPairOptions.gpuInductionDeviceConvergence;
        if (!options.mc.requested.contains("MBXGPUWaterDimerWarps"))
          system.mbxMCAcceleration.gpuWaterDimerWarps = savedPairOptions.gpuWaterDimerWarps;
        if (!options.mc.requested.contains("MBXGPUWaterConcurrentPIP"))
          system.mbxMCAcceleration.gpuWaterConcurrentPIP = savedPairOptions.gpuWaterConcurrentPIP;
        if (!options.mc.requested.contains("MBXGPUInductionConditionalGraph") ||
            (stored.gpuInductionBatchedChecks && !options.mc.locked("MBXGPUInductionConditionalGraph")))
          system.mbxMCAcceleration.gpuInductionConditionalGraph = savedPairOptions.gpuInductionConditionalGraph;
        if (!options.mc.requested.contains("MBXGPUWaterPermanentFieldOverlap"))
          system.mbxMCAcceleration.gpuWaterPermanentFieldOverlap = savedPairOptions.gpuWaterPermanentFieldOverlap;
        if (!options.mc.requested.contains("MBXGPUInductionNeighborPreconditioner"))
          system.mbxMCAcceleration.gpuInductionNeighborPreconditioner =
              savedPairOptions.gpuInductionNeighborPreconditioner;
        if (!options.mc.requested.contains("MBXGPUWaterCuFFTDx"))
          system.mbxMCAcceleration.gpuWaterCuFFTDx = savedPairOptions.gpuWaterCuFFTDx;
        if (!options.mc.requested.contains("MBXGPUWaterMixedGuess"))
          system.mbxMCAcceleration.gpuWaterMixedGuess = savedPairOptions.gpuWaterMixedGuess;
        if (!options.mc.requested.contains("MBXGPUWaterESPGuess"))
          system.mbxMCAcceleration.gpuWaterESPGuess = savedPairOptions.gpuWaterESPGuess;
        if (!options.mc.requested.contains("MBXGPURealSpaceCellList"))
          system.mbxMCAcceleration.gpuRealSpaceCellList = savedPairOptions.gpuRealSpaceCellList;
        if (!options.mc.requested.contains("MBXGPUOverlapNonElectrostatics"))
          system.mbxMCAcceleration.gpuOverlapNonElectrostatics = savedPairOptions.gpuOverlapNonElectrostatics;
        if (!options.mc.overlapPolicySpecified)
          system.mbxMCAcceleration.overlapPolicySpecified = savedPairOptions.overlapPolicySpecified;
        system.mbxMCAcceleration.gpuBulkCO2Electrostatics = savedPairOptions.gpuBulkCO2Electrostatics;
        if (savedPairOptions.gpuBulkCO2Electrostatics && !stored.genericElectrostatics && !stored.mixedMolecularPCG)
          system.mbxMCAcceleration.genericElectrostatics = false;
        if (!options.mc.requested.contains("MBXGPUCO2PairTensorReuse"))
          system.mbxMCAcceleration.gpuCO2PairTensorReuse = savedPairOptions.gpuCO2PairTensorReuse;
        if (!options.mc.requested.contains("MBXGPUCO2PermanentPairReuse"))
          system.mbxMCAcceleration.gpuCO2PermanentPairReuse = savedPairOptions.gpuCO2PermanentPairReuse;
        if (!options.mc.requested.contains("MBXAcceptedDimerCache"))
          system.mbxMCAcceleration.acceptedDimerCache = savedPairOptions.acceptedDimerCache;
        if (!options.mc.requested.contains("MBXGPUAcceptedDimerCache"))
          system.mbxMCAcceleration.gpuAcceptedDimerCache = savedPairOptions.gpuAcceptedDimerCache;
        if (!options.mc.requested.contains("MBXLocalRealSpaceDispersion"))
          system.mbxMCAcceleration.localRealDispersion = savedPairOptions.localRealDispersion;
        if (!options.mc.requested.contains("MBXGPULocalRealSpaceDispersion"))
          system.mbxMCAcceleration.gpuLocalRealDispersion = savedPairOptions.gpuLocalRealDispersion;
        if (!options.mc.requested.contains("MBXGPURigidWaterDispersionRebuilds"))
          system.mbxMCAcceleration.gpuRigidWaterDispersionRebuilds = savedPairOptions.gpuRigidWaterDispersionRebuilds;
        if (!options.mc.requested.contains("MBXAutoTunePressure"))
          system.mbxMCAcceleration.autoTunePressure = savedPairOptions.autoTunePressure;
        if (!options.mc.requested.contains("MBXProfileRealSpaceDispersion"))
          system.mbxMCAcceleration.profileRealDispersion = savedPairOptions.profileRealDispersion;
        if (!options.mc.requested.contains("MBXVerifyLocalRealSpaceDispersion"))
          system.mbxMCAcceleration.verifyLocalRealDispersion = savedPairOptions.verifyLocalRealDispersion;
        if (!options.mc.requested.contains("MBXGPUReciprocalDispersion"))
          system.mbxMCAcceleration.gpuReciprocalDispersion = savedPairOptions.gpuReciprocalDispersion;
        if (!options.mc.requested.contains("MBXGPUCO2Trimers"))
          system.mbxMCAcceleration.gpuCO2Trimers = savedPairOptions.gpuCO2Trimers;
        if (!options.mc.requested.contains("MBXDimerModelCutoff"))
          system.mbxMCAcceleration.dimerModelCutoff = savedPairOptions.dimerModelCutoff;
        if (!options.mc.requested.contains("MBXDimerLinearSearch"))
          system.mbxMCAcceleration.dimerLinearSearch = savedPairOptions.dimerLinearSearch;
        if (!options.mc.requested.contains("MBXGPUDimerList"))
          system.mbxMCAcceleration.gpuDimerList = savedPairOptions.gpuDimerList;
        if (!options.mc.requested.contains("MBXGPUIncrementalDimerSum"))
          system.mbxMCAcceleration.gpuIncrementalDimerSum = savedPairOptions.gpuIncrementalDimerSum;
        if (!options.mc.requested.contains("MBXProfileCBMC"))
          system.mbxMCAcceleration.profileCBMC = savedPairOptions.profileCBMC;
        if (!options.mc.requested.contains("MBXDimerSkipHostPairRecords"))
          system.mbxMCAcceleration.dimerSkipHostPairRecords = savedPairOptions.dimerSkipHostPairRecords;
        if (!options.mc.requested.contains("MBXGPUCompactDimerList"))
          system.mbxMCAcceleration.gpuCompactDimerList = savedPairOptions.gpuCompactDimerList;
        system.mbxMCAcceleration.validateDimerSearch(system.mbxUseGPUPME || system.mbxFlexibleWater);
        system.forceField.mbxProfileCBMC = system.mbxMCAcceleration.profileCBMC;
        system.mbxMCAcceleration.gpuInductionMolecularPCG = storedPCG;
        system.mbxMCAcceleration.gpuFP32DefectCorrection = stored.gpuFP32DefectCorrection;
        system.mbxMCAcceleration.gpuHylleraasEnergy = stored.gpuHylleraasEnergy;
        if (!options.mc.requested.contains("MBXESPValidationEvery"))
          system.mbxMCAcceleration.espValidationEvery = stored.espValidationEvery;
        if (!options.mc.requested.contains("MBXESPWarningThreshold"))
          system.mbxMCAcceleration.espWarningThreshold = stored.espWarningThreshold;
        if (system.mbxMCAcceleration.pcgLogEvery && !(stored.gpuHylleraasEnergy || stored.gpuFP32DefectCorrection))
          throw std::runtime_error("MBXPCGLogEvery requires a checkpoint with Hylleraas or FP32 defect correction.");
        if (system.mbxMCAcceleration.espValidationEvery && !(stored.gpuWaterESP || stored.gpuCO2ESP))
          throw std::runtime_error("MBXESPValidationEvery requires an ESP checkpoint.");
        if (!options.mc.requested.contains("MBXGPUInductionStreamOverlap"))
          system.mbxMCAcceleration.gpuInductionStreamOverlap = savedPairOptions.gpuInductionStreamOverlap;
        system.mbxMCAcceleration.gpuInductionGeometryGuess = savedPairOptions.gpuInductionGeometryGuess;
        if (!options.mc.requested.contains("MBXGPUInductionGraph"))
          system.mbxMCAcceleration.gpuInductionGraph = savedPairOptions.gpuInductionGraph;
        // An Auto-injected poll interval must not override a saved batched host schedule.
        if (!options.mc.requested.contains("MBXGPUInductionPollInterval") ||
            (stored.gpuInductionBatchedChecks && !options.mc.locked("MBXGPUInductionPollInterval")))
          system.mbxMCAcceleration.gpuInductionPollInterval = savedPairOptions.gpuInductionPollInterval;
        if (!options.mc.requested.contains("MBXGPUWaterDampingTable"))
          system.mbxMCAcceleration.gpuWaterDampingTable = savedPairOptions.gpuWaterDampingTable;
        if (!options.mc.requested.contains("MBXGPUPrelayoutInfluence"))
          system.mbxMCAcceleration.gpuPrelayoutInfluence = savedPairOptions.gpuPrelayoutInfluence;
        if (!options.mc.requested.contains("MBXGPUInductionGraphReuse"))
          system.mbxMCAcceleration.gpuInductionGraphReuse = savedPairOptions.gpuInductionGraphReuse;
        if (!options.mc.requested.contains("MBXWaterTrimerIncidentList"))
          system.mbxMCAcceleration.waterTrimerIncidentList = savedPairOptions.waterTrimerIncidentList;
        if (!options.mc.requested.contains("MBXGPUWaterTrimerParallelPIP"))
          system.mbxMCAcceleration.gpuWaterTrimerParallelPIP = savedPairOptions.gpuWaterTrimerParallelPIP;
        if (!options.mc.requested.contains("MBXGPUPackedTermResults"))
          system.mbxMCAcceleration.gpuPackedTermResults = savedPairOptions.gpuPackedTermResults;
        if (!options.mc.requested.contains("MBXGPUFusedDimerRows"))
          system.mbxMCAcceleration.gpuFusedDimerRows = savedPairOptions.gpuFusedDimerRows;
        if (!options.mc.requested.contains("MBXLocalMonomerEnergy"))
          system.mbxMCAcceleration.localMonomerEnergy = savedPairOptions.localMonomerEnergy;
        if (!options.mc.requested.contains("MBXGPUFrameworkPairDifference"))
          system.mbxMCAcceleration.gpuFrameworkPairDifference = savedPairOptions.gpuFrameworkPairDifference;
        if (!options.mc.requested.contains("MBXGPUCBMCReusePacking"))
          system.mbxMCAcceleration.gpuCBMCReusePacking = savedPairOptions.gpuCBMCReusePacking;
        if (!options.mc.requested.contains("MBXGPUCBMCTrialGeometry"))
          system.mbxMCAcceleration.mbxGPUCBMCTrialGeometry = savedPairOptions.mbxGPUCBMCTrialGeometry;
        if (!system.mbxUseGPUPME)
        {
          // An explicit CPU continuation disables inherited GPU trial work. A newly
          // requested option on a CPU checkpoint must satisfy the fresh-input rule.
          for (const auto key : {"MBXGPUFrameworkPairDifference", "MBXGPUCBMCReusePacking", "MBXGPUCBMCTrialGeometry"})
            if (const auto selected = options.mc.requested.find(key);
                selected != options.mc.requested.end() && selected->second)
              throw std::runtime_error(std::string(key) + " requires MBXUseGPUPME");
          system.mbxMCAcceleration.gpuFrameworkPairDifference = false;
          system.mbxMCAcceleration.gpuCBMCReusePacking = false;
          system.mbxMCAcceleration.mbxGPUCBMCTrialGeometry = false;
        }
        auto& resumed = system.mbxMCAcceleration;
        // Restore the effective schedule even when AutoTune kept its baseline and archived no override.
        // Explicit input (including false) or a new competing schedule takes precedence.
        if (!options.mc.locked("MBXGPUInductionBatchedChecks"))
          resumed.gpuInductionBatchedChecks = (stored.gpuInductionBatchedChecks || resumed.gpuInductionBatchedChecks) &&
                                              !resumed.gpuInductionDeviceConvergence &&
                                              !resumed.gpuInductionConditionalGraph &&
                                              resumed.gpuInductionPollInterval == 0;
        if (resumed.autoTune && !stored.tuneSnapshot.empty())
        {
          // Only restore an AutoTune choice when continuing the same policy.
          // Never start pilot moves on a resumed chain.
          auto snapshot = nlohmann::json::parse(stored.tuneSnapshot);
          const auto flags = resumed.schedulingOptions();
          System::MBXMCAcceleration::TunedMap parsedOverrides;
          for (const auto& [key, value] : snapshot.at("overrides").items())
          {
            const auto it = flags.find(key);
            if (it == flags.end()) throw std::invalid_argument("Incompatible AutoTune continuation option " + key);
            const auto parsed = System::MBXMCAcceleration::parseTunedJsonValue(it->second, value);
            if (!parsed.has_value())
              throw std::invalid_argument("Incompatible AutoTune continuation value type for " + key);
            parsedOverrides.emplace(key, *parsed);
          }
          const bool rigidWater = !system.mbxFlexibleWater && !system.framework && system.components.size() == 1 &&
                                  system.components.front().rigid && system.components.front().name == "h2o";
          const bool bulkWaterCont = inputReader.simulationType == InputReader::SimulationType::MonteCarlo &&
                                     (system.mbxFlexibleWater ? system.mbxGPUFlexibleWaterElectrostatics : rigidWater);
          const bool frameworkWaterCont = system.framework && system.components.size() == 1 &&
                                          system.components.front().name == "h2o" && system.components.front().rigid;
          const bool frameworkCO2Cont =
              system.framework && system.framework->rigid && system.components.size() == 1 &&
              system.components.front().rigid &&
              (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
          const bool bulkCO2Cont =
              !system.framework && !system.hasExternalField && system.components.size() == 1 &&
              system.components.front().rigid &&
              (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
          const bool fullSolverCont = system.usesMBX() && system.mbxUseGPUPME && system.mbxMutualInduction &&
                                      !resumed.genericElectrostatics && !resumed.mixedMolecularPCG;
          const bool rigidDispSupported = rigidWater && !system.hasExternalField &&
                                          !system.components.front().swappable &&
                                          MBXEngine::supportsWaterDispersionBase(system.mbxSettings, system.mbxHost());
          std::string reason;
          if (!resumed.applyTunedOverrides(parsedOverrides, system.mbxUseGPUPME, system.mbxFlexibleWater,
                                           fullSolverCont && bulkWaterCont && system.mbxFlexibleWater &&
                                               !system.framework && system.components.size() == 1 &&
                                               !system.components.front().swappable,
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
        system.forceField.gpuFrameworkPairDifference = system.mbxMCAcceleration.gpuFrameworkPairDifference;
        system.forceField.gpuCBMCReusePacking = system.mbxMCAcceleration.gpuCBMCReusePacking;
        system.forceField.mbxGPUCBMCTrialGeometry = system.mbxMCAcceleration.mbxGPUCBMCTrialGeometry;
        if (!options.mc.requested.contains("MBXGPUWaterTrimers"))
          system.mbxMCAcceleration.gpuWaterTrimers = savedPairOptions.gpuWaterTrimers;
        if ((system.mbxMCAcceleration.gpuInductionGraph || system.mbxMCAcceleration.gpuInductionPollInterval) &&
            !(system.mbxUseGPUPME && system.mbxMutualInduction &&
              (storedPCG || (nativeCM590CG && system.mbxMCAcceleration.gpuInductionPollInterval == 0))))
          throw std::runtime_error(
              "Archived GPU iteration options require GPU mutual induction with a compatible solver.");
        if ((system.mbxMCAcceleration.gpuInductionStreamOverlap || savedPairOptions.gpuInductionGeometryGuess) &&
            (!system.mbxUseGPUPME || !system.mbxMutualInduction))
          throw std::runtime_error("Archived induction solver requires CUDA and mutual induction.");
        if (system.mbxMCAcceleration.gpuWaterPairTensorReuse && !system.mbxUseGPUPME)
          throw std::runtime_error("Water-pair tensor reuse requires CUDA electrostatics on continuation.");
        if (!options.mc.requested.contains("MBXWaterTrimerCache"))
          system.mbxMCAcceleration.waterTrimerCache = storedWaterCache;
        if (!options.mc.requested.contains("MBXLocalCO2Clusters"))
          system.mbxMCAcceleration.localCO2Clusters = storedCO2Cache;
        system.forceField.mbxParallelCO2CBMC = options.parallelCO2CBMC;
        if (system.mbxMCAcceleration.gpuWaterTrimers)
        {
          if (!system.mbxMCAcceleration.waterTrimerCache)
            throw std::runtime_error("GPU water trimers require MBXWaterTrimerCache on restart.");
          if (!system.mbxFlexibleWater && !system.mbxUseGPUPME)
            throw std::runtime_error("Rigid GPU water trimers require MBXUseGPUPME on restart.");
        }
        system.forceField.mbxGPUCBMCTrialEnergies = options.mc.requested.contains("MBXGPUCBMCTrialEnergies")
                                                        ? options.gpuCBMCTrialEnergies
                                                        : storedBufferedCBMC;
        system.forceField.mbxGPUCBMCResidentGuests = options.gpuCBMCResidentGuests;
        system.forceField.mbxGPUCBMCBufferedTransfers =
            options.mc.requested.contains("MBXGPUCBMCBufferedTransfers")
                ? options.gpuCBMCBufferedTransfers
                : storedBufferedCBMC && system.forceField.mbxGPUCBMCTrialEnergies;
        if (system.forceField.mbxGPUCBMCTrialEnergies && !system.mbxUseGPUPME)
          throw std::runtime_error("GPU CBMC trial energies require MBXUseGPUPME on restart.");
        // This execution-only option is read from the continuation input.
        const auto inlineRotations = options.mc.requested.find("MBXGPUCBMCInlineRotations");
        system.forceField.mbxGPUCBMCInlineRotations =
            inlineRotations != options.mc.requested.end() && inlineRotations->second;
        if (system.forceField.mbxGPUCBMCInlineRotations &&
            !(system.forceField.mbxGPUCBMCTrialGeometry && system.forceField.mbxGPUCBMCTrialEnergies))
          throw std::runtime_error(
              "Inline CO2 rotations on restart require GPU CBMC trial geometry and trial energies.");
        if (system.forceField.mbxGPUCBMCBufferedTransfers && !system.forceField.mbxGPUCBMCTrialEnergies)
          throw std::runtime_error("Buffered GPU CBMC transfers require MBXGPUCBMCTrialEnergies on restart.");
        if (system.usesMBX())
        {
          // The binary restart contains the MBX settings of the first run. A different PME setting changes the
          // energy function, thus a requested value must agree with the stored value.
          system.requireMBXSettingOverrides(options.settingOverrides);
          system.mbxSettingOverrides = options.settingOverrides;
        }
        // (the two ways of testing a move sample the same distribution: the input chooses if it names one, and the
        // stored choice stays otherwise, as for the options below)
        if (system.usesMBX() && options.delayedAcceptance) system.mbxDelayedAcceptance = *options.delayedAcceptance;
        const auto& accel = system.mbxMCAcceleration;
        if ((accel.gpuWaterESP || accel.gpuWaterIncrementalField || accel.gpuWaterPMEFirst ||
             accel.gpuWaterPolarizableSitesOnly || accel.gpuWaterPCGFusion) &&
            (!system.usesMBX() || system.framework || system.components.size() != 1 ||
             system.components.front().swappable || !system.mbxUseGPUPME || !system.mbxMutualInduction ||
             !accel.gpuInductionMolecularPCG ||
             (system.mbxFlexibleWater && (!system.mbxGPUFlexibleWaterElectrostatics ||
                                          (accel.gpuWaterESP && !system.mbxGPUFlexibleWaterPressureVirial)))))
          throw std::runtime_error("Archived water acceleration requires compatible solver and pressure settings.");
        const bool waterPCGSchedules = accel.gpuInductionBlockCache || accel.gpuWaterElectrostaticNeighborList ||
                                       accel.gpuOptimizedPMEInterpolation || accel.gpuWaterConcurrentPIP ||
                                       accel.gpuWaterDimerWarps;
        const bool rigidBulkWater = !system.mbxFlexibleWater && !system.framework && system.components.size() == 1 &&
                                    system.components.front().rigid && system.components.front().name == "h2o";
        const bool bulkWaterRestart =
            inputReader.simulationType == InputReader::SimulationType::MonteCarlo &&
            (system.mbxFlexibleWater ? system.mbxGPUFlexibleWaterElectrostatics : rigidBulkWater);
        const bool frameworkCO2Restart =
            system.framework && system.framework->rigid && system.components.size() == 1 &&
            system.components.front().rigid &&
            (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
        const bool bulkCO2Restart =
            !system.framework && !system.hasExternalField && system.components.size() == 1 &&
            system.components.front().rigid &&
            (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
        const bool fullSolver = system.usesMBX() && system.mbxUseGPUPME && system.mbxMutualInduction &&
                                !accel.genericElectrostatics && !accel.mixedMolecularPCG;
        const bool frameworkWaterExtensions = system.framework && system.components.size() == 1 &&
                                              system.components.front().name == "h2o" &&
                                              system.components.front().rigid;
        accel.validateExperimentalSchedules(
            fullSolver && bulkWaterRestart && system.mbxFlexibleWater && !system.framework &&
                system.components.size() == 1 && !system.components.front().swappable,
            fullSolver && (bulkWaterRestart || frameworkWaterExtensions || frameworkCO2Restart ||
                           (bulkCO2Restart && accel.gpuBulkCO2Electrostatics)),
            fullSolver && bulkWaterRestart && rigidBulkWater && !system.hasExternalField &&
                !system.components.front().swappable);
        if (accel.gpuRigidWaterDispersionRebuilds &&
            (!system.usesMBX() || !rigidBulkWater || system.hasExternalField || system.components.front().swappable ||
             !system.mbxUseGPUPME || !accel.gpuLocalRealDispersion ||
             !MBXEngine::supportsWaterDispersionBase(system.mbxSettings, system.mbxHost())))
          throw std::runtime_error(
              "Archived MBXGPURigidWaterDispersionRebuilds requires fixed-N rigid bulk MB-pol water with "
              "MBXUseGPUPME, MBXGPULocalRealSpaceDispersion and full-state GPU dispersion support.");
        if (accel.gpuBulkCO2Electrostatics && (!system.usesMBX() || !bulkCO2Restart || !system.mbxUseGPUPME ||
                                               !system.mbxMutualInduction || accel.mixedMolecularPCG))
          throw std::runtime_error("Archived MBXGPUBulkCO2Electrostatics requires bulk CO2 CUDA mutual induction.");
        if (bulkCO2Restart && !accel.gpuBulkCO2Electrostatics &&
            (accel.gpuCO2Trimers || accel.localCO2Clusters || accel.acceptedDimerCache || accel.gpuAcceptedDimerCache ||
             accel.localRealDispersion || accel.gpuLocalRealDispersion || accel.gpuInductionStreamOverlap ||
             accel.gpuInductionGraph || accel.gpuInductionPollInterval || accel.gpuInductionBatchedChecks))
          throw std::invalid_argument(
              "Dedicated CO2 CUDA or local-cluster options on a bulk CO2 restart require an "
              "MBXGPUBulkCO2Electrostatics checkpoint");
        const bool dedicatedCO2Restart = frameworkCO2Restart || (bulkCO2Restart && accel.gpuBulkCO2Electrostatics);
        if (accel.gpuCO2DampingTable &&
            (!(inputReader.simulationType == InputReader::SimulationType::MonteCarlo && dedicatedCO2Restart) ||
             !system.mbxUseGPUPME))
          throw std::invalid_argument("MBXGPUCO2DampingTable requires a dedicated CUDA CO2 GPU restart");
        if (accel.gpuCO2PCGFusion &&
            (!(inputReader.simulationType == InputReader::SimulationType::MonteCarlo && dedicatedCO2Restart) ||
             !system.mbxMutualInduction || !system.mbxUseGPUPME || !accel.gpuInductionMolecularPCG))
          throw std::invalid_argument("MBXGPUCO2PCGFusion requires a dedicated CUDA CO2 molecular-PCG GPU restart");
        const bool pcgConvergenceRestart =
            bulkWaterRestart ||
            (inputReader.simulationType == InputReader::SimulationType::MonteCarlo && dedicatedCO2Restart);
        // Input validation cannot see conflicting schedule options inherited from the checkpoint.
        if (accel.gpuInductionBatchedChecks && (accel.gpuInductionDeviceConvergence ||
                                                accel.gpuInductionConditionalGraph || accel.gpuInductionPollInterval))
          throw std::invalid_argument(
              "MBXGPUInductionBatchedChecks conflicts with device convergence, a conditional graph or positive "
              "polling on restart. Explicitly disable the conflicting archived option.");
        if (accel.gpuInductionDeviceConvergence &&
            (!pcgConvergenceRestart || !system.mbxMutualInduction || !system.mbxUseGPUPME ||
             !accel.gpuInductionMolecularPCG || accel.gpuInductionPollInterval))
          throw std::invalid_argument(
              "MBXGPUInductionDeviceConvergence requires a compatible water or CO2 molecular-PCG GPU restart");
        if (waterPCGSchedules && (!bulkWaterRestart || !system.mbxMutualInduction || !system.mbxUseGPUPME ||
                                  !accel.gpuInductionMolecularPCG))
          throw std::invalid_argument("Water PCG optimizations require a compatible bulk-water GPU restart");
        const bool frameworkWaterRestart = system.framework && system.framework->rigid &&
                                           system.components.size() == 1 && system.components.front().rigid &&
                                           system.components.front().name == "h2o";
        if (accel.gpuInductionWarmStart &&
            (!(bulkWaterRestart || frameworkWaterRestart || dedicatedCO2Restart) || !system.mbxMutualInduction ||
             !system.mbxUseGPUPME || !accel.gpuInductionMolecularPCG))
          throw std::invalid_argument(
              "MBXGPUInductionWarmStart requires a water, water-in-framework or dedicated CUDA CO2 molecular-PCG GPU "
              "restart");
        if (accel.gpuWaterIncrementalField && !accel.gpuWaterPermanentPairReuse)
          throw std::invalid_argument("MBXGPUWaterIncrementalField requires MBXGPUWaterPermanentPairReuse");
        if (accel.gpuWaterPMEFirst && !accel.gpuInductionStreamOverlap)
          throw std::invalid_argument("Water PME first requires MBXGPUInductionStreamOverlap");
        if (accel.gpuWaterConcurrentPIP && (!accel.gpuPackedTermResults || !accel.gpuWaterTrimers))
          throw std::invalid_argument("Concurrent PIPs require packed results and GPU water trimers");
        if ((accel.gpuWaterDimerWarps || accel.gpuWaterConcurrentPIP) && !accel.gpuFusedDimerRows)
          throw std::invalid_argument("Water pair scheduling requires MBXGPUFusedDimerRows");
        if (accel.waterOneBodyDA && (!system.mbxFlexibleWater || !system.mbxDelayedAcceptance))
          throw std::runtime_error("Water deformation screening requires flexible water with delayed acceptance.");
        if (system.mbxFlexibleWater &&
            (accel.gpuInductionGraph || accel.gpuInductionPollInterval || accel.gpuInductionBatchedChecks ||
             accel.gpuInductionStreamOverlap || accel.gpuWaterDampingTable || accel.gpuPrelayoutInfluence) &&
            !(system.mbxGPUFlexibleWaterElectrostatics && storedPCG && system.mbxMutualInduction))
          throw std::runtime_error("Flexible water GPU solver options require molecular PCG and GPU electrostatics.");
        if (system.usesMBX() && options.volumeDelayedAcceptance)
          system.mbxVolumeDelayedAcceptance = options.volumeDelayedAcceptance;
        // (with or without the mutual induction is another energy function: a continuation keeps the stored one)
        if (system.usesMBX() && options.mutualInduction && *options.mutualInduction != system.mbxMutualInduction)
          throw std::runtime_error("MBXMutualInduction in the input does not match the energy model in the binary "
                                   "restart");
        if (options.cacheHost) system.mbxCacheFrameworkField = options.cacheHost;
        if ((storedPCG || accel.gpuInductionStreamOverlap) && system.framework && system.components.size() == 1 &&
            system.components.front().name == "h2o")
        {
          const char* hostCache = std::getenv("RASPA_MBX_HOST_CACHE");
          if (!system.mbxCacheFrameworkField.value_or(hostCache && std::string_view(hostCache) == "1"))
            throw std::runtime_error(
                "Continuing GPU induction for water in a framework requires MBXCacheFrameworkField");
        }
        if (system.mbxMCAcceleration.gpuCO2ESP &&
            (!system.framework || !system.mbxUseGPUPME || !(storedPCG || nativeCM590CG) || !system.mbxMutualInduction ||
             system.mbxCacheFrameworkField == false))
          throw std::runtime_error(
              "Archived MBXGPUCO2ESP requires the framework field and a compatible CUDA induction solver.");
        if (system.mbxMCAcceleration.gpuCO2PairTensorReuse &&
            !(system.framework && nativeCM590CG && system.mbxUseGPUPME && system.mbxMutualInduction &&
              system.mbxCacheFrameworkField != false))
          throw std::runtime_error("CO2 pair tensor reuse requires the framework field and GPU native co2cm590 CG.");
        if (system.mbxMCAcceleration.gpuCO2PermanentPairReuse && !system.mbxMCAcceleration.gpuCO2PairTensorReuse)
          throw std::runtime_error("Permanent CO2 pair reuse requires CO2 pair tensor reuse.");
        if (options.reuseEnergy) system.mbxReuseStateEnergy = options.reuseEnergy;
        if (options.blockLength) system.mbxCBMCBlockLength = options.blockLength;
        if (options.blockLength == 0 && !options.blockClassical.has_value()) system.mbxBlockClassicalReference = false;
        if (system.mbxBlockClassicalReference.value_or(false) &&
            (!system.mbxCBMCBlockLength.value_or(0) || system.mbxBlockGuestEwald.value_or(false) ||
             inputReader.simulationType != InputReader::SimulationType::MonteCarlo || systems.size() != 1))
          throw std::runtime_error("Incompatible MBXBlockClassicalReference continuation");
        if (options.reuseSites) system.mbxReuseFrameworkSiteFields = options.reuseSites;
        if (options.blockDuringEquilibration)
          system.mbxBlockDuringEquilibration = options.blockDuringEquilibration;
        else if (options.blockLength == 0 && system.mbxBlockDuringEquilibration.value_or(false))
          system.mbxBlockDuringEquilibration = false;
      }
      system.cbmcDevice = inputReader.cbmcDevice;
    }
  };

  // One record of what the MBX engines of the systems did, for the scripts that count the evaluations.
  auto reportMBXStatistics = [](const std::vector<System>& systems)
  {
    const char* requested = std::getenv("RASPA_MBX_CACHE_STATS");
    if (!requested || std::string_view(requested) != "1") return;
    MBXEngine::Statistics total{};
    for (const System& system : systems) total += system.mbx.statistics;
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
                 total.waterGPURebuilds, total.waterGPURebuildDimers, total.waterTrimerUpdates,
                 total.waterTrimerRebuilds, total.waterTrimerOldTerms, total.waterTrimerNewTerms,
                 total.co2ClusterUpdates, total.co2ClusterRebuilds, total.pairUpdates, total.pairRebuilds,
                 total.pairOldPairsReused, total.pairNewPairsEvaluated, total.pairGpuUpdates, total.pairGpuRebuilds,
                 total.pairFallbacks);
  };

  switch (inputReader.simulationType)
  {
    case InputReader::SimulationType::EnergyEvaluation:
    {
      EnergyEvaluation evaluation(inputReader);
      evaluation.run();
      reportMBXStatistics(evaluation.systems);
      break;
    }
    case InputReader::SimulationType::MonteCarlo:
    {
      MonteCarlo mc(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(mc, inputReader.restartFromBinaryFileName);
        // The input switches the blocks off: the waste recycling of the restart, which needs them, goes with them
        // unless the input asks for it (it was kept when the restart had no blocks during equilibration, and the
        // run then refused to start).
        const bool disablingBlocks = !acceleration.empty() && acceleration.front().blockLength == 0;
        // How MBX gets the framework (its charges, or their field at the sites) and where its mesh is evaluated
        // (CPU or device) change the energies in their last digits. A block that is pending in the restart took
        // its first energies one way: it has to end the same way, or its acceptance compares two energy functions
        // (and its own check of the energies at the endpoint fails).
        std::vector<std::pair<bool, decltype(System::mbxCacheFrameworkField)>> storedModes;
        for (const System& system : mc.systems)
          storedModes.emplace_back(system.mbxUseGPUPME, system.mbxCacheFrameworkField);
        applyInputDevices(mc.systems);
        for (std::size_t i = 0; i < mc.systems.size(); ++i)
        {
          System& system = mc.systems[i];
          if (!system.usesMBX()) continue;
          const bool device = system.mbxUseGPUPME != storedModes[i].first;
          const bool field = system.mbxCacheFrameworkField != storedModes[i].second;
          if (!device && !field) continue;
          // (a pending block of the guest Ewald reference that loses the field of the framework says so itself, with
          // the reason, when it continues)
          const bool reported = mc.mbxBlockClock.guestEwaldReference && field && !device;
          if (mc.mbxBlockClock.candidate && !reported)
            throw std::runtime_error(std::format(
                "The binary restart holds a pending MBX block, and the input changes '{}' for it. Continue with the "
                "value of the run that wrote the restart until a block has ended: a restart that is written when "
                "the steps of the run are a whole number of blocks holds none.",
                device ? "MBXUseGPUPME" : "MBXCacheFrameworkField"));
          // (between blocks: the next one takes its reference energies anew)
          mc.mbxBlockClock.retainedInduction.reset();
          mc.mbxBlockClock.retainedGap.reset();
        }
        if (inputReader.trackMBXInductionFraction.has_value())
          mc.inductionFraction.enabled = *inputReader.trackMBXInductionFraction;
        if (inputReader.mbxBlockWasteRecycling.has_value())
          mc.mbxBlockClock.wasteRecycling.enabled = *inputReader.mbxBlockWasteRecycling;
        else if (disablingBlocks)
          mc.mbxBlockClock.wasteRecycling.enabled = false;
        // the output files are opened in append mode (the header is already in the file), and
        // the interpolation grids are not stored in the restart file and must be rebuilt
        mc.createOutputFiles();
        mc.createInterpolationGrids();
      }

      mc.run();
      reportMBXStatistics(mc.systems);
      break;
    }
    case InputReader::SimulationType::MonteCarloTransitionMatrix:
    {
      MonteCarloTransitionMatrix mc(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(mc, inputReader.restartFromBinaryFileName);
        applyInputDevices(mc.systems);
        // the resumed stage jumps past setup(), so the output streams must exist, and the
        // interpolation grids are not stored in the restart file and must be rebuilt
        mc.createOutputFiles(true);
        mc.createInterpolationGrids();
      }
      mc.run();
      reportMBXStatistics(mc.systems);
      break;
    }
    case InputReader::SimulationType::MolecularDynamics:
    {
      MolecularDynamics md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(md, inputReader.restartFromBinaryFileName);
        applyInputDevices(md.systems);
        md.createOutputFiles();
        // the grids are not stored in the restart file and must be rebuilt
        md.createInterpolationGrids();
      }

      md.run();
      break;
    }
    case InputReader::SimulationType::Minimization:
    {
      Minimization minimization(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(minimization, inputReader.restartFromBinaryFileName);
        applyInputDevices(minimization.systems);
        for (const System& system : minimization.systems)
          if (system.usesMBX()) system.checkMinimumImageCutOffs();
      }
      minimization.run();
      break;
    }
    case InputReader::SimulationType::ThermodynamicIntegration:
    {
      // this driver has no restart file format: continuing from scratch without a word would look like a resume
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'ThermodynamicIntegration' does not support 'RestartFromBinary'\n");
      }
      ThermodynamicIntegration ti(inputReader);
      ti.run();
      break;
    }
    case InputReader::SimulationType::ParallelThermodynamicIntegration:
    {
      ParallelThermodynamicIntegration parallel_ti(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_ti, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_ti.systems);
      }
      parallel_ti.run();
      break;
    }
    case InputReader::SimulationType::ParallelTempering:
    {
      ParallelTempering parallel_tempering(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_tempering, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_tempering.systems);
      }
      parallel_tempering.run();
      break;
    }
    case InputReader::SimulationType::ParallelTemperingMolecularDynamics:
    {
      ParallelTemperingMolecularDynamics parallel_tempering_md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_tempering_md, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_tempering_md.systems);
      }
      parallel_tempering_md.run();
      break;
    }
    case InputReader::SimulationType::MolecularDynamicsSpatialDecomposition:
    {
      MolecularDynamicsSpatialDecomposition md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(md, inputReader.restartFromBinaryFileName);
        applyInputDevices(md.systems);
        md.createOutputFiles();
        // the force engines are not stored in the restart file; the resumed stage rebuilds them
      }
      md.run();
      break;
    }
    case InputReader::SimulationType::HyperParallelTempering:
    {
      HyperParallelTempering hyper_parallel_tempering(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(hyper_parallel_tempering, inputReader.restartFromBinaryFileName);
        applyInputDevices(hyper_parallel_tempering.systems);
      }
      hyper_parallel_tempering.run();
      break;
    }
    case InputReader::SimulationType::ReweightedHistogram:
    {
      ReweightedHistogram reweighted_histogram(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(reweighted_histogram, inputReader.restartFromBinaryFileName);
        applyInputDevices(reweighted_histogram.systems);
      }
      reweighted_histogram.run();
      break;
    }
    case InputReader::SimulationType::ParallelTMMC:
    {
      ParallelTMMC parallel_tmmc(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_tmmc, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_tmmc.systems);
      }
      parallel_tmmc.run();
      break;
    }
    case InputReader::SimulationType::NLDFT:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'NLDFT' does not support 'RestartFromBinary'\n");
      }
      NLDFT nldft(inputReader);
      nldft.run();
      break;
    }
    case InputReader::SimulationType::DynamicallyCorrectedTST:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'DynamicallyCorrectedTST' does not support 'RestartFromBinary'\n");
      }
      DynamicallyCorrectedTST dctst(inputReader);
      dctst.run();
      break;
    }
    case InputReader::SimulationType::DynamicallyCorrectedTSTFreeEnergy:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error(
            "[Input reader]: 'DynamicallyCorrectedTSTFreeEnergy' does not support 'RestartFromBinary'\n");
      }
      DynamicallyCorrectedTSTFreeEnergy dctst(inputReader);
      dctst.run();
      break;
    }
    case InputReader::SimulationType::Polymerization:
    {
      Polymerization polymerization(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(polymerization, inputReader.restartFromBinaryFileName);
        applyInputDevices(polymerization.md.systems);
        polymerization.createOutputFiles();
      }
      polymerization.run();
      break;
    }
    default:
      break;
  }
}
