#!/usr/bin/env python3
"""Generate and validate the MBX switch inventory. Run from any directory with Python 3.10+.

The policy notes are reviewed manually. Discovery, references, preset writes and
the comparison to the reference commit are computed from both source trees.
"""
import argparse
import csv
import io
import re
import subprocess
from collections import Counter
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src/raspakit"
BASE = "b89200a783322284cdf50aa8b0108a0ed9e3ab02"
READER = "mbx/mbx_input.cpp"
BASE_READER = "input_reader.cpp"  # where the reference commit parses the options
PLAN = "mbx/acceleration_plan.inc"
TUNER = "mbx/mbx_autotune.cpp"
PREFIX = {
    "p": PLAN, "i": READER, "e": "mbx/engine.cpp", "s": "system.cpp", "m": "mbx/system_mbx.cpp",
    "d": "drivers/monte_carlo.cpp", "b": "mbx/mbx_monte_carlo.cpp",
    "w": "mbx/gpu-pme/full-electrostatics/full_water.cu",
    "a": "mbx/gpu-pme/energy-terms/accepted_pair_pip.cu",
    "g": "cbmc/energy/gpu_trial_pairs.inc", "t": TUNER,
}

# Each row is a JSON key, purpose, runtime handoff or use, and policy note.
# Source needles are intentionally specific. Missing references break the audit.
RULES = """
UseMBX|model|s:return usesMBX() ? computeMBXEnergies|Explicit target selection. High-level presets require UseMBX in MC or single-box TMMC.
MBXSettingsFile|model|m:mbx.engine.energyAndGradients(|MBX potential and numerical settings. Never switch models for speed.
MBXAcceleration|selector|p:choice("MBXAcceleration"|Policy selection. No preset without a high-level key. Custom delegates to individual controls.
MBXDevice|selector|p:const bool explicitGPU|Auto tests CUDA availability. Explicit CUDA requires the companion. CPU suppresses automatic GPU execution.
MBXElectrostatics|selector|p:const bool requestedESP|PME by default. ESP needs explicit selection, model and solver support and CUDA.
MBXPolarizationSolver|selector|p:const bool wantPCG|Auto follows model defaults. Native and MolecularPCG are explicit alternatives.
MBXCache|selector|p:choice("MBXCache"|Off suppresses automatic state and field caches and defaults local updates to off. Explicit overrides and implementation workspaces are separate.
MBXLocalUpdates|selector|p:if (!local)|Defaults to the cache policy. Controls local-cluster presets independently of solver and CBMC selection.
MBXMixtureClusterCache|local|e:slot.genericLocalClusters =|Explicit for mixtures. A rigid single generic species can also use the native local ledger. Requires built-in MBX parameters.
MBXGPUGeneratedPIPs|local|e:slot.generatedPIPs, slot.genericLocalClusters|Explicit generated polynomial backend. Requires linked evaluators for the active cluster types.
MBXGPUGeneratedPIPGradients|gradients|mbx/gpu-pme/prepare.py:gpu_generated_pip_gradients|Explicit gradients in patched MBX. Built-in parameters only.
MBXMolecularPCG|solver|e:options.mixedMolecularPCG|Native MBX operator with molecular blocks for requested MolecularPCG when no dedicated CUDA solver applies. Requires CG and mutual induction.
MBXGPUMixedDipoleField|solver|e:options.gpuMixedDipoleField|Reader defaults on with native molecular PCG and GPU PME. Requires MBXMolecularPCG.
MBXUseGPUPME|device|m:if (mbx.useGPUPME) MBXEngine|CUDA availability test. Does not imply full real-space GPU execution.
MBXCacheFrameworkField|cache|m:return system.mbx.cacheFrameworkField|Framework plus cache policy. Dedicated guest CUDA needs rigid host and cached site field.
MBXReuseStateEnergy|cache|e:options.reuseEnergies && facts|Cache policy. MBX memo checks model and finite coordinates before reuse.
MBXReuseFrameworkSiteFields|cache|m:.reuseSiteFields =|Framework, cache and host field. Only identical site positions can reuse host values.
MBXFrameworkTopology|model|mbx/uff_host.inc:System::configureUFFHost|Optional fixed-cell UFF topology for ordinary single-box MBX Monte Carlo. Requires one rigid species, mutual induction and a reduced X-aligned cell with perpendicular widths above 20 angstrom. No binary restart or AutoTune.
MBXFrameworkAttempts|sampling|mbx/uff_host.inc:const std::size_t repeats|Default 1. Number of production HMC proposals per cycle or local UFF moves per host update.
MBXFrameworkEquilibrationAttempts|sampling|mbx/uff_host.inc:u.equilibrationSteps|Optional equilibration host attempts per cycle (0 freezes the host during equilibration). Defaults to 1 in HMC mode and MBXFrameworkAttempts in local host MC.
MBXFrameworkTrace|report|mbx/uff_host.inc:if(u.trace)|Default true. Keep persistent buffered uff-hmc.csv or uff-host.csv proposal logs; false disables per-attempt CSV output.
MBXFrameworkWriteEvery|report|mbx/uff_host.inc:u.writeEvery|Default 10. Cycle interval for uff-host.xyz coordinate snapshots (also writes cycle 1 when positive); 0 disables XYZ output.
MBXFrameworkMDSteps|sampling|mbx/uff_hmc.inc:step<u.mdSteps|One to 256 guide steps per proposal for a single rigid guest (1 to 32 sites). Absence selects local host Monte Carlo.
MBXFrameworkMDTimeStepFs|sampling|mbx/uff_hmc.inc:const double dt=u.dtFs|Positive and at most 5 fs. Requires MD steps and GPU UFF.
MBXFrameworkMaxDisplacement|sampling|mbx/uff_host.inc:u.amplitude*|Local host Monte Carlo only. Default 0.03 angstrom per coordinate and maximum 2.5.
MBXFrameworkVerify|report|mbx/uff_host.inc:if(u.verify|Default false. Add repeated host checks and HMC performance output.
MBXGPUFrameworkInternal|device|mbx/uff_host.inc:int error=raspa_uff_gpu_energy|Default false; enabled by Auto for joint HMC when built with BUILD_MBX_UFF_CUDA and CUDA is selected. Required for the fixed-cell HMC proposal. Local host MC keeps the CPU evaluator.
MBXGPUJointIntegration|device|mbx/uff_hmc.inc:const int rc=raspa_uff_joint_verlet|Default false; enabled by Auto for joint HMC when built with BUILD_MBX_UFF_CUDA. GPU rigid body and host integrator.
MBXHMCReuseUFFEnergy|cache|mbx/uff_host.inc:if(hmc && uffReuseEnergy)|Default false; enabled by Auto for joint HMC. Read the endpoint UFF energy already included in the trial.
MBXHMCRollback|cache|mbx/uff_host.inc:if(uffRollback && hmc)|Default false; enabled by Auto for joint HMC. Restore retained coordinates and energies and invalidate trial caches on rejection.
MBXHMCDeferEwald|cache|mbx/uff_host.inc:const bool defer=uffDeferEwald|Default false; enabled by Auto with caching for joint HMC. Defer the classical proposal structure factor update until the next guest sweep.
MBXHMCDeferBareHost|cache|mbx/uff_host.inc:const bool lazyBare=uffDeferBare|Default false; enabled by Auto with caching for joint HMC. Defer bare host self energy on compatible external-field CO2 paths only.
MBXGPUHMCHostGuest|device|m:usedGPU = fullJointHG|Default false; enabled by Auto for joint HMC when built with BUILD_MBX_UFF_CUDA unless PrintHostGuestTerms is explicitly true.
MBXHMCReuseEngineSlots|cache|mbx/uff_host.inc:if(uffKeepSlots && lazyBare|Default false. Retain MBX storage on the deferred bare-host path while invalidating energies.
MBXCBMCBlockLength|sampling|b:system.mbx.cbmcBlockLength|Manual block length. No change of the chain by tuning.
TrackMBXInductionFraction|report|d:reader.trackMBXInductionFraction|One MBX MC system. Optional observable.
MBXBlockWasteRecycling|sampling|d:reader.mbxBlockWasteRecycling|Single MC system with a fixed induction block. Estimator choice.
MBXBlockGuestEwald|sampling|b:mbx.blockGuestEwald.value_or|Manual eligible guest block path. Not a GPU PME tuning parameter.
MBXBlockDuringEquilibration|sampling|b:const bool equilibrationBlocks|Manual. Requires a configured block.
MBXDelayedAcceptance|sampling|m:if (mbx.delayedAcceptance)|Reader default true. Trial algorithm fixed by user and move support.
MBXVolumeDelayedAcceptance|sampling|mbx/mbx_trial.cpp:system.mbx.volumeDelayedAcceptance|Requires global DA. Reader defaults to direct volume acceptance.
MBXFlexibleWater|model|m:if (mbx.flexibleWater && (framework|Explicit bulk water geometry. Incompatible with TMMC.
MBXPolarization|model|i:mbx["raspa_permanent_only"] = true|Default true. False removes direct and mutual polarization for built-in rigid co2 in a rigid framework with dedicated CUDA PME and no induction block.
MBXMutualInduction|model|m:if (!mbx.mutualInduction)|Default true. False retains direct polarization and conflicts with MBXPolarization=false.
MBXGPUCBMCTrialEnergies|CBMC|cbmc/energy/external_energy.cpp:mbxCBMC.gpuTrialEnergies|CUDA and at least one compatible rigid CBMC component, compatible FF and box, no external field or applicable interpolation grid.
MBXGPUCBMCResidentGuests|CBMC|g:mbxCBMC.gpuResidentGuests|Manual. Requires GPU trial energies. Guest data must remain valid after updates.
MBXGPUCBMCBufferedTransfers|CBMC|g:mbxCBMC.gpuBufferedTransfers|Requires selected GPU trial energies.
MBXGPUCBMCReusePacking|CBMC|g:const bool reuseFramework|Requires GPU trial energies for reuse. Checks force-field dimensions.
MBXGPUCBMCTrialGeometry|CBMC|cbmc/engine/operators.cpp:mbxCBMC.gpuTrialGeometry|Manual. GPU trial scoring does not imply device-side pose generation.
MBXGPUCBMCInlineRotations|CBMC|cbmc/engine/operators.cpp:mbxCBMC.gpuInlineRotations|Requires GPU trial geometry and trial energies.
MBXParallelCO2CBMC|CBMC|cbmc/energy/external_energy.cpp:mbxCBMC.parallelCO2|Compatible rigid CO2 composition with CBMC. Also has a legacy reader default for ordinary framework CO2.
MBXGPUFrameworkPairDifference|CBMC|mc_moves/component/translation.cpp:mbxCBMC.gpuFrameworkPairDifference|Rigid framework and eligible rigid guest. Can apply without CBMC.
MBXWaterOneBodyDA|sampling|mc_moves/component/bead_displacement.cpp:waterOneBodyDA|Explicit flexible water deformation screen. Requires DA without an induction block.
MBXWaterCBMCSharedNeighbors|CBMC|mc_moves/component/partial_reinsertion_cbmc.cpp:waterCBMCSharedNeighbors|Explicit flexible water partial regrowth. No effect without that move.
MBXLocalWaterClusters|local|e:options.localWaterClusters|Local water route. Reader also enables rigid bulk clusters by default.
MBXGPUWaterTwoBody|local|e:slot.gpuWaterTwoBody =|Explicit water dimer kernel. Requires local water clusters. Accepted-pair route can take precedence.
MBXGPUWaterTwoBodyRebuilds|local|e:slot.gpuWaterTwoBodyRebuilds =|Reader defaults on with explicit flexible water GPU two-body. Requires local water.
MBXWaterTrimerCache|local|e:options.waterTrimerCache|Local water clusters. Legacy tested rigid bulk protocol and explicit flexible GPU trimers also have defaults.
MBXLocalCO2Clusters|local|e:slot.useCO2Clusters =|Local rigid framework CO2 or co2cm590. Also has a legacy tested CO2 protocol default.
MBXAcceptedDimerCache|local|e:slot.usePairCache =|Flexible water local path. Enabling both dimer caches selects GPU work on eligible calls.
MBXGPUAcceptedDimerCache|local|e:slot.gpuPairCache =|Local dedicated CUDA path. Host-bound water excludes concurrent mixture or generated cluster settings.
MBXLocalRealSpaceDispersion|dispersion|e:options.localRealDispersion  ?|Flexible water local path. GPU real dispersion takes precedence.
MBXGPULocalRealSpaceDispersion|dispersion|e:slot.dispersionMode = options|Dedicated local bulk water or framework CO2. Flexible water and rigid water with MBXGPURigidWaterDispersionRebuilds include cold and changed-cell modes.
MBXGPURigidWaterDispersionRebuilds|dispersion|e:options.gpuRigidWaterDispersionRebuilds)|Fixed-N rigid bulk MB-pol water with MBXGPULocalRealSpaceDispersion and full-state GPU dispersion base support (modes 5/6 vs 3/4). Auto for eligible rigid ESP; opt-in and AutoTune candidate for rigid PME.
MBXProfileRealSpaceDispersion|report|e:slot.profileDispersion =|Explicit profiling.
MBXVerifyLocalRealSpaceDispersion|report|e:slot.dispersionMode = options|Changing the real-space verification mode can disable packed results.
MBXGPUReciprocalDispersion|dispersion|e:slot.gpuReciprocalDispersion =|CUDA plus local updates and reciprocal-dispersion companion support. Also considered on native fallback.
MBXGPUCO2Trimers|local|e:slot.useGPUCO2Trimers =|Standard CO2 with local clusters. Explicitly omitting the CO2 trimer in ignore_3b_poly skips this kernel while keeping other eligible Auto paths. Excludes co2cm590.
MBXDimerModelCutoff|local|e:slot.dimerModelCutoff =|Rigid water with accepted dimer cache. Not globally transferable to other polynomial cutoffs.
MBXDimerLinearSearch|local|e:slot.dimerLinearSearch =|Rigid dedicated route and GPU accepted-dimer cache. Manual use requires a dimer cache.
MBXGPUDimerList|local|e:slot.gpuDimerList =|Requires GPU accepted-dimer cache.
MBXGPUIncrementalDimerSum|local|e:slot.gpuIncrementalDimerSum =|Explicit incremental accumulation. Prevents selection of fused rows.
MBXProfileCBMC|report|g:mbxCBMC.profile|Manual CBMC profiling.
MBXDimerSkipHostPairRecords|local|e:slot.dimerSkipHostPairRecords =|Manual. Requires GPU accepted-dimer cache.
MBXGPUCompactDimerList|local|e:slot.gpuCompactDimerList =|Manual. Requires GPU dimer list. Prevents selection of fused rows.
MBXGPUInductionMolecularPCG|solver|e:savedPCG =|Dedicated CUDA support and mutual induction. Model-dependent default. Distinct from native molecular PCG.
MBXGPUFP32DefectCorrection|numerics|w:mbx_gpu::fp32DefectCorrection|Experimental explicit molecular PCG. Changes inner arithmetic. Never infer support from device name.
MBXGPUHylleraasEnergy|numerics|w:const bool variational=|Explicit variational energy estimator after molecular PCG convergence. Does not alter the stopping test.
MBXPCGLogEvery|report|m:mbx.acceleration.pcgLogEvery|Explicit molecular trial diagnostics with Hylleraas or defect correction. Re-enter after binary restart.
MBXESPValidationEvery|report|e:if (options.espValidationEvery|Optional CPU PME reference checks for ESP. Adds wall time.
MBXESPWarningThreshold|report|e:statistics.espEnergy.observe|Comparison threshold in kcal/mol per box. Does not set solver tolerance.
MBXGPUInductionStreamOverlap|solver|e:savedOverlap =|Full CUDA molecular PCG or native co2cm590 CG. Framework water excluded from automatic overlap.
MBXGPUInductionWarmStart|solver|e:const WarmStartScope warmScope(|Accepted-state PCG start for bulk water, water in a rigid framework and dedicated CUDA CO2 (MC and TMMC). Content-keyed promotion and survivor remapping. Same-index bulk water replacements retain the previous correction. Other new or moved molecules use one block Gauss-Seidel step. Changes the iterate within the dipole tolerance. For cached fresh rigid PME, rigid ESP or flexible bulk water, Auto requires an explicit 0 < dipole_tolerance <= 1e-22.
MBXGPUInductionDeviceConvergence|solver|e:o.gpuInductionDeviceConvergence|Bulk water or dedicated CUDA CO2 PCG with zero fixed polling interval. Auto for eligible rigid PME, rigid ESP and flexible bulk water.
MBXGPUInductionBlockCache|solver|e:o.gpuInductionBlockCache|Manual bulk water molecular PCG preconditioner cache.
MBXGPUWaterElectrostaticNeighborList|solver|e:o.gpuWaterElectrostaticNeighborList|Manual bulk water GPU molecular PCG.
MBXGPUOptimizedPMEInterpolation|solver|e:o.gpuOptimizedPMEInterpolation|Fixed-population bulk water GPU molecular PCG preset with M-site matvec block skip.
MBXGPUWaterPMEFirst|solver|w:mainStream,(w.paths & WaterPMEFirst)|Requires overlap. Controls submission order.
MBXGPUWaterPolarizableSitesOnly|solver|w:bool compact=paths|Skip only nonpolarizable dipole sites. Permanent sites are retained.
MBXGPUWaterConcurrentPIP|local|a:paths & WaterConcurrentPIP|Bulk water preset with fused dimer rows, packed results and GPU trimers.
MBXGPUWaterPCGFusion|solver|w:w.paths & WaterPCGFusion|Combine PCG vector work. Some fusion depends on overlap and matching device buffers.
MBXGPUWaterDimerWarps|local|a:paths & WaterDimerWarps|Bulk water preset with fused GPU dimer rows.
MBXGPUWaterIncrementalField|solver|w:const bool reuseField=|Requires both water pair caches. Reuse only if the local field row is unchanged.
MBXBlockClassicalReference|sampling|b:mbx.blockClassicalReference.value_or|Explicit classical reference inside a corrected block. Requires a single rigid CO2 or bulk rigid water component and excludes guest Ewald blocks.
MBXGPURealSpaceCellList|local|e:options.gpuRealSpaceCellList|Explicit periodic cell list on the dedicated water and CO2 CUDA paths.
MBXGPUOverlapNonElectrostatics|local|e:slot.overlapPolicySpecified|Explicit overlap policy. Omission preserves packed-term scheduling. Enabling requires dedicated CUDA electrostatics and GPU reciprocal dispersion.
MBXGPUInductionConditionalGraph|solver|e:o.gpuInductionConditionalGraph|Fixed-N rigid or flexible bulk water molecular PCG. Auto for eligible rigid bulk PME. Requires induction graph, interval 0, CUDA 12.4+ and no stream profiling.
MBXGPUWaterPermanentFieldOverlap|solver|e:o.gpuWaterPermanentFieldOverlap|Flexible bulk water molecular PCG AutoTune candidate; fixed-N rigid bulk water PCG permits manual opt-in while Auto and AutoTune keep it off. Overlap real and reciprocal permanent fields.
MBXGPUInductionNeighborPreconditioner|solver|e:o.gpuInductionNeighborPreconditioner|Flexible bulk water molecular PCG. Excludes FP32 defect correction.
MBXGPUWaterCuFFTDx|solver|e:o.gpuWaterCuFFTDx|Flexible bulk water molecular PCG. Requires MathDx and a 63 cubed PME grid.
MBXGPUWaterMixedGuess|solver|e:o.gpuWaterMixedGuess|Flexible bulk water molecular PCG with a mixed precision predictor followed by the FP64 solve.
MBXGPUWaterESPGuess|solver|e:o.gpuWaterESPGuess|Flexible bulk water molecular PCG with an ESP predictor followed by the FP64 PME solve.
MBXGPUWaterESP|numerics|w:const bool esp=!withFramework|Explicit ESP electrostatic operator. Requires fixed-population bulk molecular PCG. Flexible water requires GPU pressure virial.
MBXGPUInductionGeometryGuess|solver|e:savedGuess =|Bulk molecular water PCG. Uses current geometry and field.
MBXGPUInductionGraph|solver|e:savedGraph =|Full molecular GPU PCG or native co2cm590 CG. Excludes host-bound water.
MBXGPUCO2ESP|numerics|e:savedESP =|Explicit ESP for standard framework CO2 molecular PCG or framework co2cm590 native CG. Needs host field.
MBXGPUCO2PairTensorReuse|solver|e:savedCO2Pairs =|Manual rigid framework co2cm590 native CG only. Requires cached host field.
MBXGPUCO2PermanentPairReuse|solver|e:options.gpuCO2PermanentPairReuse)|Requires the co2cm590 native CG pair tensor option.
MBXGPUCO2PCGFusion|solver|e:savedCO2PCGFusion =|Combine CO2 PCG field assembly, partial dot products, preconditioning updates and reciprocal-first overlap.
MBXGPUCO2DampingTable|solver|e:savedCO2Damping =|Cache 3x3 CO2 Thole damping coefficients and skip sub-ulp far-field incomplete-gamma tails.
MBXGPUBulkCO2Electrostatics|solver|e:savedCO2Bulk =|Opt-in dedicated full CUDA electrostatics for pure rigid bulk CO2 or co2cm590 boxes. Conflicts with generic MBXMolecularPCG.
MBXGPUInductionPollInterval|solver|e:savedPoll =|Integer 0, 1 or 2. Automatic conditional PME and device-convergence ESP water schedules use 0; host-polled rigid molecular PCG paths use 2. Native CG requires zero. Positive polling conflicts with batched and device checks.
MBXGPUWaterTrimers|local|e:slot.gpuWaterTrimers =|Requires supported water trimer cache and local route.
MBXGPUWaterDampingTable|solver|e:options.gpuWaterDampingTable)|Bulk water molecular PCG.
MBXGPUPrelayoutInfluence|solver|e:options.gpuPrelayoutInfluence)|Bulk water molecular PCG preset.
MBXGPUInductionGraphReuse|solver|e:savedGraphReuse =|Framework CO2 graph enabled. No automatic reuse for bulk water.
MBXWaterTrimerIncidentList|local|e:slot.waterTrimerIncidentList =|GPU water trimers. Restrict work to incident clusters.
MBXGPUWaterTrimerParallelPIP|local|e:slot.gpuWaterTrimerParallelPIP =|GPU water trimers. Parallel polynomial evaluation.
MBXGPUPackedTermResults|local|e:slot.gpuPackedTermResults &&|Water and CO2 presets need fused dimer rows, GPU real and reciprocal dispersion. Water needs GPU trimers. CO2 needs local monomer energy, disabled 4B and either no 3B (co2cm590) or the device CO2 trimer ledger.
MBXGPUFusedDimerRows|local|e:slot.gpuFusedDimerRows =|GPU accepted dimers and device list without incremental sums or compact lists.
MBXPerformanceSummary|report|mbx/mbx_production_performance.ixx:requested.find("MBXPerformanceSummary")|Enabled by reader default with MBX. Reports normalized production timings.
MBXWriteProductionFrames|report|s:requested.find("MBXWriteProductionFrames")|Explicit ordinary MC without pending block.
MBXKeepCacheOnCheckpointWrite|io|m:if (mbx.acceleration.keepCacheOnCheckpointWrite)|Explicit checkpoint write policy. Not a promise that runtime caches survive loading.
MBXBufferedEnergyLog|io|s:if (!mbx.acceleration.bufferedEnergyLog|Explicit buffering. Checkpoint writing flushes the sink.
MBXLocalMonomerEnergy|local|e:slot.localMonomerEnergy =|Dedicated local updates except water in a framework.
MBXGPUWaterPairTensorReuse|solver|w:const bool reuseTensors =|Bulk water cache, supported exact GPU solve and compatible site geometry.
MBXGPUWaterPermanentPairReuse|solver|w:bool reusePermanent =|Requires water tensor reuse. Applies current site charges.
MBXGPUCO2SplineReuse|solver|e:savedSpline =|CO2 reciprocal spline reuse. Selected for permanent-only rigid framework CO2. Environment fallback.
MBXGPUInductionBatchedChecks|solver|e:savedBatched =|Bulk molecular PCG. Check fixed polling before scheduling a batched test.
MBXGPUFlexibleWaterElectrostatics|solver|m:.gpuFlexibleWaterElectrostatics =|Flexible bulk water full CUDA. Cannot request as a rigid water switch.
MBXGPUFlexibleWaterPressureVirial|solver|m:if (mbx.gpuFlexibleWaterPressureVirial|Required by flexible ESP. Rigid ESP enables scalar pressure independently. Opt-in for rigid bulk PME water on the CUDA trial backend with the local GPU probe route. Persistent per-endpoint probe engines.
MBXGPURigidWaterPressureVirial|solver|m:if (mbx.gpuRigidWaterPressureVirial &&|Auto for eligible fixed-N rigid bulk MB-pol PME. Set false for the tensor. Scalar molecular virial from two volume perturbations with an independent engine. PME falls back to analytic virials for unsupported stencils.
MBXGPUResidentWaterState|local|m:.gpuResidentWaterState = mbx.acceleration.gpuResidentWaterState|Opt-in fixed-N bulk water GPU molecular PCG with the accepted GPU dimer cache and GPU trimers.
MBXGPUWaterEvaluationGraph|local|m:.gpuWaterEvaluationGraph = mbx.acceleration.gpuWaterEvaluationGraph|Opt-in fixed-N bulk water GPU molecular PCG with packed term results.
MBXGPUWaterTrialRollback|local|m:.gpuWaterTrialRollback = mbx.acceleration.gpuWaterTrialRollback|Opt-in fixed-N bulk water GPU molecular PCG with the accepted GPU dimer cache and GPU trimers.
MBXMinimizationBoundary|minimization|m:if (!mbx.minimizationCluster &&|Explicit box or cluster geometry.
MBXMinimizationGPUWater|minimization|m:strainDerivative ? &virial|Periodic pure water GPU trimer terms and gradients.
MBXMinimizationGPUWaterDimer|minimization|m:mbx.minimizationWaterTerms,|Periodic water gradient bit 1.
MBXMinimizationGPUWaterDispersion|minimization|m:mbx.minimizationWaterTerms,|Periodic water gradient bit 2.
MBXMinimizationGPUWaterElectrostatics|minimization|m:mbx.minimizationWaterTerms,|Periodic water electrostatic gradient option.
MBXMinimizationMolecularPCG|minimization|m:mbx.minimizationWaterTerms,|Requires periodic GPU electrostatics.
MBXMinimizationGPUWaterTrimer|minimization|m:mbx.minimizationGPUWaterTrimerCalls.get()|Isolated three-water cluster only.
"""

for family in ("Electrostatics", "Dispersion"):
    for param in ("EwaldAlpha", "GridDensity", "SplineOrder"):
        option = "MBX" + param + family
        RULES += f'{option}|numerics|m:"{option}"|Explicit MBX {family.lower()} override. Keep fixed across candidates.\n'

# Quoted MBX literals in production sources, excluding status labels and test controls.
ENV = """
MBX_DIMER_ROUTE_COUNTS|report|Dimer cache updates and rebuilds.
MBX_DISPERSION_ENERGY_ONLY|dispersion|Defaults on. Zero requests the native reciprocal dispersion implementation.
MBX_DISPERSION_INCREMENTAL|dispersion|Zero for full mesh. Check mode evaluates both paths.
MBX_DISPERSION_STATS|report|Reciprocal dispersion counters.
MBX_GPU_CO2_SPLINE_REUSE|solver|CO2 spline reuse fallback.
MBX_GPU_ELECTROSTATICS|device|Set to 1 for dedicated GPU electrostatics.
MBX_GPU_FRAMEWORK_FIELD|device|Set to 1 for GPU framework field. Water can consume a CPU-cached host field.
MBX_GPU_FULL_SETUP_REUSE|device|Defaults on. Reuse compatible full CUDA setup.
MBX_GPU_PME_REUSE_STATS|report|PME setup and buffer counters.
MBX_GPU_PRELAYOUT_INFLUENCE|solver|CUDA influence layout fallback.
MBX_GPU_WATER_2B_STATS|report|Water dimer kernel counters.
MBX_GPU_WATER_2B_VERIFY|report|Water dimer CPU checks.
MBX_GPU_WATER_DAMPING_TABLE|solver|CUDA damping table fallback.
MBX_LOCAL_WATER_CLUSTERS|local|Local water cluster override when omitted.
MBX_PROFILE_INDUCTION_STREAMS|report|CUDA induction stream profiling.
MBX_VERIFY_GPU_CO2_TRIMERS|report|CO2 trimer checks.
MBX_VERIFY_GPU_DIMER_LIST|report|Device pair list checks.
MBX_VERIFY_GPU_DIMER_UPDATES|report|Device pair update checks.
MBX_VERIFY_GPU_RECIPROCAL_DISPERSION|report|Device reciprocal dispersion checks.
MBX_VERIFY_GPU_WATER_TRIMERS|report|Device water trimer checks.
MBX_VERIFY_NATIVE_CLUSTERS|report|Native cluster ledger checks.
RASPA_INFLUENCE_LAYOUT_REPORT|report|CUDA influence layout report.
RASPA_MBX_CACHE_STATS|report|Instrument cache and solver counters.
RASPA_MBX_CBMC_BLOCK|sampling|Block length fallback.
RASPA_MBX_CBMC_TRIAL_BATCH|CBMC|Parallel CBMC batch fallback.
RASPA_MBX_CO2_PAIR_TENSOR_PROFILE|report|CO2 tensor cache hit counters.
RASPA_MBX_GPU_DEVICE|device|Portable device backend selection. Separate from the CUDA solver switch.
RASPA_MBX_HOST_CACHE|cache|Host field cache fallback.
RASPA_MBX_OLD_CACHE|cache|State energy memo fallback.
RASPA_MBX_PCG_GRAPH_REUSE|solver|Device graph reuse fallback.
RASPA_MBX_PCG_GRAPH|solver|Device iteration graph fallback.
RASPA_MBX_PCG_POLL_INTERVAL|solver|Device solver polling fallback.
RASPA_MBX_STEPS_PER_CYCLE|sampling|Attempt-count override. Preserve across benchmark candidates.
RASPA_MBX_TIME_FLEX_VIRIAL|report|Flexible water virial timing.
RASPA_MBX_TRACE_BLOCKS|report|Block timing and proposal diagnostics.
RASPA_MBX_TRACE_FLEX_TRIALS|report|Flexible water trial tracing.
RASPA_MBX_TRACE_FLEX_VIRIAL|report|Flexible water virial checks.
RASPA_MBX_TRACE_GCMC|report|Per-attempt replay diagnostics for single-component, unblocked MBX GCMC with delayed acceptance.
RASPA_MBX_VERIFY_GPU_CBMC|report|CBMC scoring checks.
RASPA_PRESSURE_FD|report|Finite difference pressure diagnostics.
RASPA_NVRTC_LIBRARY|device|Path to the CUDA runtime compiler for portable kernels.
"""

BULK = {"MBXGPUWater" + k for k in ("PCGFusion", "PMEFirst", "PolarizableSitesOnly",
                                      "IncrementalField", "PermanentPairReuse")}
ADDITIONS = {
    "MBXAutoTuneSteps": "AutoTune budget, 16 to 4096 steps. Default 128.",
    "MBXAutoTuneRepeats": "AutoTune repeat count, 2 or 4. Default 2.",
    "MBXAutoTuneMinGain": "Minimum fractional gain in [0,1). Default 0.02.",
    "MBXAutoTunePressure": "Permit automatic pressure estimator switching when verified. Default false (recommendation only).",
}
SELECTORS = ("MBXAcceleration", "MBXDevice", "MBXElectrostatics", "MBXPolarizationSolver",
             "MBXLocalUpdates", "MBXCache")


def base_text(name):
    cmd = ["git", "show", f"{BASE}:src/raspakit/{name}"]
    return subprocess.check_output(cmd, cwd=ROOT).decode("utf8")


@cache
def entries(text):
    return {k for k in re.findall(r'^\s*"((?:MBX\w+)|UseMBX|TrackMBXInductionFraction)"\s*,\s*$',
                                  text, re.M) if "_" not in k}


def locations(name, text, matches):
    numbers = sorted({1 + text.count("\n", 0, m.start()) for m in matches})
    return name + ":" + ",".join(map(str, numbers)) if numbers else ""


def lines(name, text, pattern):
    return locations(name, text, re.finditer(pattern, text))


def handoff(tree, anchor):
    short, token = anchor.split(":", 1)
    name = PREFIX.get(short, short)
    text = tree[name]
    match = re.search(re.escape(token), text)
    if not match:
        raise ValueError(f"Unresolved runtime call site {name} {token}")
    return locations(name, text, [match])


def find_env(tree):
    envs = {}
    exp = r'"((?:MBX_|RASPA_MBX_)[A-Z0-9_]+|RASPA_INFLUENCE_LAYOUT_REPORT|RASPA_PRESSURE_FD|RASPA_NVRTC_LIBRARY)"'
    for name, text in sorted(tree.items()):
        for m in re.finditer(exp, text):
            key = m[1]
            # Event labels emitted to the log, not environment controls.
            if key in ("MBX_BLOCK", "MBX_EQUIL_BLOCK", "MBX_AUTOTUNE_PILOT_BEGIN", "MBX_AUTOTUNE_PILOT_END"):
                continue
            site = locations(name, text, [m])
            if site not in envs.setdefault(key, []):
                envs[key].append(site)
    return envs


def references(key, reader, plan, reader_name=READER):
    quoted = f'"{key}"'
    chunks = [(reader_name, reader), (PLAN, plan)]
    matches = []
    for name, text in chunks:
        # Prefer the actual parse to an earlier eligibility allow-list or the registry.
        hit = re.search(r'(?:executionOption|cacheOption|choice|positiveNumberOption|integerOption|flag)'
                        r'\(\s*(?:input,\s*)?' + quoted, text)
        if not hit:
            hit = re.search(r'(?:contains|at|integer)\(' + quoted, text)
        if hit:
            matches.append(locations(name, text, [hit]))
    if not matches:
        matches = [lines(reader_name, reader, quoted)]
    return " / ".join(matches)


def route(key, reader, plan):
    if key not in entries(reader):
        return "absent"
    if key == "MBXAcceleration" and '"AutoTune"' in plan:
        return "selector incl. tuning"
    if key == "MBXGPUInductionDeviceConvergence" and '!polling && !flag(input,"MBXGPUInductionBatchedChecks")' in plan:
        return "preset guarded batching"
    if key == "MBXGPUInductionPollInterval" and 'pcg && !flexible && !flag(input,"MBXGPUInductionBatchedChecks")' in plan:
        return "preset guarded batching"
    if key in SELECTORS:
        return "selector"
    if key in ADDITIONS:
        return "tuning input"
    if key in ("MBXGPUWaterESP", "MBXGPUCO2ESP"):
        if key == "MBXGPUWaterESP" and "(cap.water && !flexible)" in plan:
            return "explicit flexible only"
        return "explicit operator"
    if key == "MBXMixtureClusterCache":
        return ("explicit + implicit native ledger" if re.search(r"plan(?:\.|->)nativeClusters \|\| mixtureCache", reader)
                else "explicit / native ledger")
    if key == "MBXMolecularPCG":
        return "requested solver"
    if key in BULK:
        # Distinguish the original if (flexible) branch from the shared bulk preset.
        start = plan.index("if (cap.water && !frameworkWater && pcg)")
        group = re.search(r'if \(flexible\)\s*\{(.*?)\n      \}', plan[start:], re.S)
        if group and f'"{key}"' in group[1]:
            return "preset flexible only"
    if key == "MBXGPUInductionBatchedChecks" and "if (!flexible || !input.contains" in plan:
        return "preset incl. rigid fixed poll"
    if key == "MBXGPUInductionBatchedChecks":
        return "preset guarded polling"
    writes = re.findall(r'(?:enable\(\{([^}]+)\}|set\(input,\s*"(\w+)")', plan)
    if any(f'"{key}"' in names or key == direct for names, direct in writes):
        return "preset bulk water" if key in BULK else "preset"
    if key in ("MBXDelayedAcceptance", "MBXPolarization", "MBXMutualInduction", "MBXPerformanceSummary",
               "MBXGPUWaterTwoBodyRebuilds", "MBXGPUMixedDipoleField"):
        return "reader default"
    return "outside preset"


def load_sources():
    exts = {".ixx", ".cpp", ".cu", ".cuh", ".h", ".hpp", ".inc"}
    return {f.relative_to(SRC).as_posix(): f.read_text(encoding="utf8", errors="replace")
            for f in SRC.rglob("*")
            if (f.suffix in exts or f.name == "prepare.py")
            and "tests" not in f.parts and not f.name.startswith("check-") and f.is_file()}


def reader_sites(reader):
    """Collect quoted input keys and explicit execution member checks in one pass."""
    fields = {m[2]: m[1] for m in re.finditer(
        r'((?:execution|current\.forceField)\.\w+)\s*=\s*executionOption\(\s*"(MBX\w+)"', reader)}
    by_name = {}
    for n, line in enumerate(reader.splitlines(), 1):
        if re.fullmatch(r'\s*"\w+",\s*', line):
            continue
        for m in re.finditer(r'"(\w+)"|(execution\.\w+|current\.forceField\.\w+)', line):
            by_name.setdefault(m[1] or m[2], set()).add(n)
    refs = {}
    for key in entries(reader):
        sites = by_name.get(key, set()) | by_name.get(fields.get(key), set())
        refs[key] = READER + ":" + ",".join(map(str, sorted(sites))) if sites else ""
    return refs


def inventory():
    src = load_sources()
    reader, plan = src[READER], src[PLAN]
    old_reader, old_plan = base_text(BASE_READER), base_text(PLAN)
    rules = {}
    for row in RULES.strip().splitlines():
        key, kind, anchor, note = row.split("|")
        if key in rules:
            raise ValueError(f"Duplicate audit row {key}")
        rules[key] = (kind, anchor, note)
    for key, note in ADDITIONS.items():
        if key in entries(reader):
            field = "tune" + key.removeprefix("MBXAutoTune")
            file = TUNER if field in src.get(TUNER, "") else READER
            rules[key] = ("tuning", f"{file}:{field}", note)
    unknown = (entries(reader) | entries(old_reader)) ^ rules.keys()
    if unknown:
        raise ValueError(f"Review unclassified or retired JSON options {sorted(unknown)}")
    rows = []
    checks = reader_sites(reader)
    iface = src["mbx/mbx_state.ixx"].split("schedulingOptions()", 1)[1].split("};", 1)[0]
    whitelist = set(re.findall(r'"(MBX\w+)"', iface))
    choices = src[TUNER].split("struct Step", 1)[0]
    candidates = set(re.findall(r'"(MBX[A-Za-z0-9]+)"', choices))
    if candidates - whitelist or whitelist - entries(reader):
        raise ValueError(f"Review tuner fields {sorted((candidates - whitelist) | (whitelist - entries(reader)))}")
    for key, (kind, anchor, note) in sorted(rules.items()):
        before = route(key, old_reader, old_plan)
        after = route(key, reader, plan)
        tuning = lines(TUNER, src.get(TUNER, ""), f'"{key}"')
        rows.append(dict(interface="Systems[]", option=key, purpose=kind,
                         reference_policy=before, current_policy=after,
                         reference_parse=references(key, old_reader, old_plan, BASE_READER),
                         parse=references(key, reader, plan), reader_checks=checks.get(key, ""),
                         auto_mentions=lines(PLAN, plan, f'"{key}"'),
                         tuner_mentions=tuning, pilot=("candidate" if key in candidates else
                                                         "whitelist only" if key in whitelist else "fixed"),
                         runtime_use=handoff(src, anchor), conditions=note))
    envs = find_env(src)
    notes = {row.split("|")[0]: row.split("|")[1:] for row in ENV.strip().splitlines()}
    if notes.keys() != envs.keys():
        raise ValueError(f"Review environment controls {sorted(notes.keys() ^ envs.keys())}")
    for key, (kind, note) in sorted(notes.items()):
        rows.append(dict(interface="environment", option=key, purpose=kind,
                         reference_policy="external", current_policy="external",
                         reference_parse=lines(PLAN, old_plan, f'"{key}"'),
                         parse=lines(READER, reader, f'"{key}"'), reader_checks="",
                         auto_mentions=lines(PLAN, plan, f'"{key}"'),
                         tuner_mentions=lines(TUNER, src.get(TUNER, ""), f'"{key}"'),
                         pilot="external", runtime_use=" / ".join(envs[key]), conditions=note))
    return rows

def report(rows):
    counts = Counter(r["interface"] for r in rows)
    selectors = sum(r["current_policy"].startswith("preset") for r in rows)
    base_n = sum(r["reference_policy"] != "absent" and r["interface"] == "Systems[]" for r in rows)
    pilots = [r for r in rows if r["pilot"] == "candidate"]
    dormant = [r["option"] for r in rows if r["pilot"] == "whitelist only"]
    coverage = ("No candidate uses " + ", ".join(dormant) + ".") if dormant else "Every whitelisted field has a candidate."
    delta = "\n".join(
        f"| `{r['option']}` | {r['reference_policy']} | {r['current_policy']} |"
        for r in rows if r["current_policy"] != r["reference_policy"]
    )
    return f"""# MBX acceleration audit

[Switch inventory](mbx-acceleration-audit.csv) · [Input guide](mbx-options.md) · [Preset implementation](../src/raspakit/mbx/acceleration_plan.inc)

This static comparison covers {base_n} reference and {counts['Systems[]']} current MBX system inputs and {counts['environment']} runtime environment controls. It compares the checkout with [`{BASE[:8]}`](https://github.com/iRASPA/RASPA3/commit/{BASE}). The inventory identifies {selectors} controls for which the preset can supply a value. A preset value may be false. Eligibility alone does not establish that a kernel ran or saved time.

## What changed

| Input | Reference | Current |
|---|---|---|
{delta}

### Rigid bulk water

The reference enabled permanent pair reuse, incremental field updates, reciprocal-first scheduling, polarizable-site compaction and PCG fusion together only for flexible water. A rigid simulation could explicitly request permanent pair reuse. The reader rejected the other four. The current preset shares those options with eligible fixed-population bulk water. It still requires the dedicated molecular PCG path and excludes guest block Ewald. Permanent pair reuse needs caching and pair tensors. Incremental updates require both reuse options. Reciprocal-first scheduling requires stream overlap. Neither the ESP operator nor a looser residual threshold is implied by these improvements.

### Polling and explicit overrides

The reference could request a fixed polling interval and batched checks together for rigid water, or batched checks and device-side convergence together for flexible water. The current preset suppresses redundant automatic choices. Explicit input is considered first. An explicit false for the native cluster cache now overrides the implicit single-species generic ledger. These settings do not globally disable other caches.

### Pilot coverage

[AutoTune](../src/raspakit/mbx/mbx_autotune.cpp) can vary {len(pilots)} of {len(pilots) + len(dormant)} fields in the [scheduling whitelist](../src/raspakit/mbx/mbx_state.ixx). {coverage} This is a count of controls across the supported systems. Each actual run sees a smaller set of compatible configurations. An explicit JSON setting locks the corresponding field.

The short pilot compares attempted moves on a copy of the starting state. It does not measure a production cycle with pressure, sampling and file output. Use an equilibrated representative loading for timing. An initially empty adsorption box, transition-matrix collection or a binary continuation can otherwise leave the initial preset or a stored profile in effect.

## Why a switch may stay off

| Route | Automatic selection and limits |
|---|---|
| Bulk water | Fixed population, full CUDA and mutual induction enable the dedicated path. Cell size, parameter compatibility and memory still matter. A fresh solve can bypass local reuse. Automatic warm starts require a positive squared residual tolerance of at most 1e-22 on new rigid PME and flexible water runs. |
| Adsorbed water | The rigid host can supply cached fields. The default solver is native CG. No automatic graph, polling, packed results or ESP. Empty insertion states and population changes are distinct from bulk-water updates. |
| Framework CO2 | The standard model defaults to molecular PCG. The cm590 model defaults to native CG. Their ESP prerequisites differ. Native cm590 pair tensor and permanent pair reuse are separate opt-ins. |
| CO2 packing | Requires local monomer and accepted GPU dimer work, GPU real and reciprocal dispersion, no active trimer ledger and disabled 4B. Enabling a flag alone need not trigger a transfer. |
| Generic or mixed | Native electrostatics can coexist with eligible reciprocal GPU work. The generic molecular PCG route uses the native operator. Generated polynomial evaluation and gradients require matching built-in parameters and companion support. |
| CBMC | The trial force field, molecular geometry, interpolation grids and box determine eligibility independently of the polarization solver. Trial energy scoring, trial geometry and inline rotations have separate controls. |
| Dimer list | Fused rows require the device list. Compact lists or incremental summation preempt the fused mode. Checking only the fused-row input can misidentify the selected kernel. |
| Logging and sampling | Buffering, checkpoint writes, diagnostics, DA, block sampling, deformation moves and virial checks can change cost or the protocol. They should remain fixed in a device timing comparison. |
| Minimization | The gradient options belong to a separate driver and boundary condition. MC presets do not certify gradient support. |

The [model dispatch](../src/raspakit/mbx/gpu-pme/electrostatics_dispatch.h), [energy engine](../src/raspakit/mbx/engine.cpp) and [pair cache](../src/raspakit/mbx/accepted_pair_pip.hpp) implement these restrictions. Direct PME, ESP, altered solver tolerances, alternative estimators and FP32 correction require separate accuracy checks. A numerically close trajectory is evidence for that replay only.

## Reading the CSV

- Entries cover all registered `Systems[]` names starting with `MBX`, plus `UseMBX` and `TrackMBXInductionFraction`. Controls outside the preset include sampling, logging and minimization options. Direct presets, indirect reader defaults, selectors, explicit operators and tuning-only inputs are distinguished.
- Environment discovery scans quoted MBX selectors in production RASPAKit C++ and CUDA sources and the MBX overlay, plus the related NVRTC, pressure and layout controls. Test-only knobs, labels, generic CUDA/OpenMP variables, build switches, force-field parameters and ordinary RASPA output controls are outside this scope.
- Source references are relative to `src/raspakit/`. The reference parse column uses the pinned commit. Other anchors use the current source. Reader checks include explicit key and parsed member references. A policy reference is not a guarantee of invocation. Runtime use identifies a consuming branch or the handoff to the evaluation backend.
- The pilot column is derived from the scheduling whitelist and the candidate builder. Tuner mentions are literal option references in the pilot source, including guards. The tuner does not search the Cartesian product of these flags. Check the selected configuration, actual GPU counters and fallback counts in a completed run.
- Static evidence cannot establish equivalent sampling or performance. Replay a fixed starting state and seed, compare criteria and acceptance records, and measure uninstrumented production time separately for each workload.

## Regeneration

Run `python tools/mbx/audit_acceleration.py` from a clone containing the reference commit. Use `--check` to detect stale tables. The generator fails for an unclassified input, a missing runtime anchor or an unreviewed environment selector. Review the policy notes when guards change.
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify generated files without writing")
    args = parser.parse_args()
    rows = inventory()
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    for ext, data in [("csv", buf.getvalue()), ("md", report(rows))]:
        target = ROOT / "docs" / f"mbx-acceleration-audit.{ext}"
        if args.check:
            if not target.exists() or target.read_text(encoding="utf8") != data:
                raise SystemExit(f"Outdated or missing audit {target}")
        else:
            target.write_bytes(data.encode("utf8"))
    print(f"Checked {len(rows)} system and environment controls against {BASE[:8]}")


if __name__ == "__main__":
    main()
