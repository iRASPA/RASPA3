# MBX acceleration audit
\page mbx_acceleration_audit MBX acceleration audit

[Switch inventory](mbx-acceleration-audit.csv) · [Input guide](mbx-options.md) · [Preset implementation](../src/raspakit/mbx/acceleration_plan.inc)

This static comparison covers 88 reference and 152 current MBX system inputs and 41 runtime environment controls. It compares the checkout with [`b89200a7`](https://github.com/iRASPA/RASPA3/commit/b89200a783322284cdf50aa8b0108a0ed9e3ab02). The inventory identifies 62 controls for which the preset can supply a value. A preset value may be false. Eligibility alone does not establish that a kernel ran or saved time.

## What changed

| Input | Reference | Current |
|---|---|---|
| `MBXAcceleration` | selector | selector incl. tuning |
| `MBXAcceptedDimerCache` | outside preset | preset |
| `MBXAutoTuneMinGain` | absent | tuning input |
| `MBXAutoTunePressure` | absent | tuning input |
| `MBXAutoTuneRepeats` | absent | tuning input |
| `MBXAutoTuneSteps` | absent | tuning input |
| `MBXBlockClassicalReference` | absent | outside preset |
| `MBXESPValidationEvery` | absent | outside preset |
| `MBXESPWarningThreshold` | absent | outside preset |
| `MBXFrameworkAttempts` | absent | outside preset |
| `MBXFrameworkEquilibrationAttempts` | absent | outside preset |
| `MBXFrameworkMDSteps` | absent | outside preset |
| `MBXFrameworkMDTimeStepFs` | absent | outside preset |
| `MBXFrameworkMaxDisplacement` | absent | outside preset |
| `MBXFrameworkTopology` | absent | outside preset |
| `MBXFrameworkTrace` | absent | outside preset |
| `MBXFrameworkVerify` | absent | outside preset |
| `MBXFrameworkWriteEvery` | absent | outside preset |
| `MBXGPUBulkCO2Electrostatics` | absent | outside preset |
| `MBXGPUCO2DampingTable` | absent | preset |
| `MBXGPUCO2PCGFusion` | absent | preset |
| `MBXGPUCO2SplineReuse` | outside preset | preset |
| `MBXGPUFP32DefectCorrection` | absent | outside preset |
| `MBXGPUFlexibleWaterPressureVirial` | outside preset | preset |
| `MBXGPUFrameworkInternal` | absent | preset |
| `MBXGPUHMCHostGuest` | absent | preset |
| `MBXGPUHylleraasEnergy` | absent | outside preset |
| `MBXGPUInductionBlockCache` | absent | outside preset |
| `MBXGPUInductionConditionalGraph` | absent | preset |
| `MBXGPUInductionDeviceConvergence` | absent | preset guarded batching |
| `MBXGPUInductionNeighborPreconditioner` | absent | outside preset |
| `MBXGPUInductionPollInterval` | preset | preset guarded batching |
| `MBXGPUInductionWarmStart` | absent | preset |
| `MBXGPUJointIntegration` | absent | preset |
| `MBXGPUOptimizedPMEInterpolation` | absent | preset |
| `MBXGPUOverlapNonElectrostatics` | absent | outside preset |
| `MBXGPURealSpaceCellList` | absent | outside preset |
| `MBXGPUResidentWaterState` | absent | outside preset |
| `MBXGPURigidWaterDispersionRebuilds` | absent | preset |
| `MBXGPURigidWaterPressureVirial` | absent | preset |
| `MBXGPUWaterConcurrentPIP` | absent | preset |
| `MBXGPUWaterCuFFTDx` | absent | outside preset |
| `MBXGPUWaterDimerWarps` | absent | preset |
| `MBXGPUWaterESP` | absent | explicit operator |
| `MBXGPUWaterESPGuess` | absent | outside preset |
| `MBXGPUWaterElectrostaticNeighborList` | absent | outside preset |
| `MBXGPUWaterEvaluationGraph` | absent | outside preset |
| `MBXGPUWaterIncrementalField` | absent | preset bulk water |
| `MBXGPUWaterMixedGuess` | absent | outside preset |
| `MBXGPUWaterPCGFusion` | absent | preset bulk water |
| `MBXGPUWaterPMEFirst` | absent | preset bulk water |
| `MBXGPUWaterPermanentFieldOverlap` | absent | outside preset |
| `MBXGPUWaterPermanentPairReuse` | absent | preset bulk water |
| `MBXGPUWaterPolarizableSitesOnly` | absent | preset bulk water |
| `MBXGPUWaterTrialRollback` | absent | outside preset |
| `MBXHMCDeferBareHost` | absent | preset |
| `MBXHMCDeferEwald` | absent | preset |
| `MBXHMCReuseEngineSlots` | absent | outside preset |
| `MBXHMCReuseUFFEnergy` | absent | preset |
| `MBXHMCRollback` | absent | preset |
| `MBXLocalRealSpaceDispersion` | outside preset | preset |
| `MBXMinimizationGPUWater` | absent | outside preset |
| `MBXMinimizationGPUWaterDimer` | absent | outside preset |
| `MBXMinimizationGPUWaterDispersion` | absent | outside preset |
| `MBXMinimizationGPUWaterElectrostatics` | absent | outside preset |
| `MBXMinimizationMolecularPCG` | absent | outside preset |
| `MBXMixtureClusterCache` | explicit + implicit native ledger | explicit / native ledger |
| `MBXPCGLogEvery` | absent | outside preset |
| `MBXPolarization` | absent | reader default |
| `MBXWaterCBMCSharedNeighbors` | absent | outside preset |
| `MBXWaterOneBodyDA` | absent | outside preset |

### Rigid bulk water

The reference enabled permanent pair reuse, incremental field updates, reciprocal-first scheduling, polarizable-site compaction and PCG fusion together only for flexible water. A rigid simulation could explicitly request permanent pair reuse. The reader rejected the other four. The current preset shares those options with eligible fixed-population bulk water. It still requires the dedicated molecular PCG path and excludes guest block Ewald. Permanent pair reuse needs caching and pair tensors. Incremental updates require both reuse options. Reciprocal-first scheduling requires stream overlap. Neither the ESP operator nor a looser residual threshold is implied by these improvements.

### Polling and explicit overrides

The reference could request a fixed polling interval and batched checks together for rigid water, or batched checks and device-side convergence together for flexible water. The current preset suppresses redundant automatic choices. Explicit input is considered first. An explicit false for the native cluster cache now overrides the implicit single-species generic ledger. These settings do not globally disable other caches.

### Pilot coverage

[AutoTune](../src/raspakit/mbx/mbx_autotune.cpp) can vary 25 of 25 fields in the [scheduling whitelist](../src/raspakit/mbx/mbx_state.ixx). Every whitelisted field has a candidate. This is a count of controls across the supported systems. Each actual run sees a smaller set of compatible configurations. An explicit JSON setting locks the corresponding field.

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
