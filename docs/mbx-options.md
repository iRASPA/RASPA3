# MBX input and execution options

See the [MBX model catalog](mbx-models.md) for model identifiers, available cross terms, example settings and local parameter extraction.

## Automatic acceleration for Monte Carlo

For a new system, keep the MBX potential, site order, sampling moves, and proposal potential in the input. Add these keys to the same `Systems[]` entry. Omitting all six common options preserves individual flag handling.

```json
{
  "UseMBX": true,
  "MBXSettingsFile": "mbx.json",
  "MBXAcceleration": "Auto",
  "MBXDevice": "CUDA",
  "MBXElectrostatics": "PME"
}
```

| Option | Values | Default with automatic selection |
|---|---|---|
| `MBXAcceleration` | `Auto`, `AutoTune` (short measured pilot), `Strict` (require dedicated electrostatics if using CUDA), `Custom` (individual flags only) | `Auto` |
| `MBXDevice` | `Auto`, `CPU`, `CUDA` (requires the GPU PME build) | `Auto` |
| `MBXElectrostatics` | `PME`, `ESP` (explicit request, checked against the model and solver) | `PME` |
| `MBXPolarizationSolver` | `Auto`, `Native`, `MolecularPCG` | `Auto` |
| `MBXLocalUpdates` | Enable eligible short-range updates | Follows `MBXCache` |
| `MBXCache` | `Auto` or `Off` for state and framework reuse defaults | `Auto` |

Enable the full scalar CUDA path with `MBX_GPU_ELECTROSTATICS=1`. For framework electrostatics also set `MBX_GPU_FRAMEWORK_FIELD=1`. Individual input flags override generated defaults, subject to the existing compatibility checks. Automatic selection leaves delayed acceptance, move probabilities, tolerances and energy logging under user control.

### Rigid CO₂ adsorption with polarization disabled

For a controlled comparison, start with the same built-in `co2` input and change only
`MBXPolarization` in the `Systems[]` entry. The following keys select permanent electrostatics.

```json
{
  "UseMBX": true,
  "MBXSettingsFile": "mbx.json",
  "MBXAcceleration": "Auto",
  "MBXDevice": "CUDA",
  "MBXElectrostatics": "PME",
  "MBXCBMCBlockLength": 0,
  "MBXPolarization": false
}
```

The target retains the permanent charges, CO₂ polynomials, dispersion and framework interactions.
The permanent charge kernel reuses CO₂ damping factors and PME spline storage. The induced energy is zero.
Keep `MBXMutualInduction` at its default. Setting that control to
`false` on its own retains direct polarization. Keep `TrackMBXInductionFraction` enabled if desired
to check the induced energy. The ratio is undefined when the interaction energy vanishes.

This mode requires ordinary single-box Monte Carlo, a fixed rigid framework, one rigid `co2` species
and the dedicated CUDA PME path. Use `Auto` or `Strict`, enable the framework field cache and set
`MBX_GPU_ELECTROSTATICS=1` and `MBX_GPU_FRAMEWORK_FIELD=1`. Keep automatic mesh dimensions, order-6
electrostatic interpolation and the built-in MBX parameters. Remove external parameter file references,
including a previous zero-polarizability override. Hybrid MC, external fields, omitted polynomial terms, ESP,
induction controls and molecular PCG are incompatible. For a change of model, start a new run from
coordinates. New OFF checkpoints use System v35 so that older binaries reject them. Continue an OFF
checkpoint with the same setting. Existing ON checkpoint layouts are unchanged.
Verify each implementation against the same configurations evaluated with zero CO₂
polarizabilities in native MBX.

### Rigid bulk water with CUDA PME and ESP

For new fixed-population MB-pol runs using full CUDA electrostatics and molecular PCG, `Auto` and the starting profile of `AutoTune` select the following controls. These additions leave native CG, flexible water, adsorption, strict mode, external fields, block moves, FP32 defect correction and Hylleraas runs on their existing schedules.

| Controls in `Systems[]` | Automatic choice and override |
|---|---|
| `MBXGPUInductionWarmStart` | On fresh rigid PME or rigid ESP runs with state caching (`MBXCache` / `MBXReuseStateEnergy`), reuse the accepted dipole correction only when `MBX.dipole_tolerance` in the MBX settings file is finite, positive and at most `1e-22` (squared residual). A looser (`1e-9`), missing or invalid tolerance defaults to a fresh geometry guess. Rejected proposals and pressure probes never feed the cache. Explicit `true` or `false` takes precedence. |
| `MBXGPURigidWaterPressureVirial` | Rigid PME automatically samples scalar pressure with two fixed-grid energy evaluations (anisotropic volume moves skip this default). Rigid ESP uses scalar isotropic GPU pressure directly from the ESP operator without this PME flag. Set to `false` on PME for the full analytic pressure tensor. |
| `MBXGPUInductionDeviceConvergence` and `MBXGPUInductionPollInterval` | On both rigid PME and rigid ESP, device convergence (`true`, with `MBXGPUInductionPollInterval: 0`) is controlled independently of warm start. Explicit `false`, a positive poll interval (`1` or `2`) or `MBXGPUInductionBatchedChecks: true` suppresses automatic device convergence without silently overwriting conflicting user values. |
| `MBXGPUInductionConditionalGraph` | Enabled automatically on eligible rigid PME (CUDA 12.4+, `MBXGPUInductionGraph: true`, poll interval `0`, no stream profiling). Rigid ESP keeps ordinary CUDA Graph replay (`MBXGPUInductionGraph: true`, `MBXGPUInductionConditionalGraph: false`) as its `Auto` default. |
| `MBXGPURigidWaterDispersionRebuilds` | With `MBXGPULocalRealSpaceDispersion`, selects full real-space dispersion base rebuilds on CUDA (modes `5`/`6`; `false` uses CPU full rebuilds in modes `3`/`4`, where `4` and `6` are verification-only). Automatically enabled on eligible fixed-N rigid bulk ESP when the companion provides `raspa_mbx_gpu_dispersion_base_available` (if unavailable in `Auto`, remains `false` and records a reason in `MBXPlanNotes`; explicit `true` raises an error). Remains `false` by default in `Auto` on rigid PME while available for manual selection and `AutoTune`. |

Binary continuation keeps the archived pressure estimator, dispersion-rebuild mode and PCG schedule unless a compatible override is supplied. `MBXGPUResidentWaterState`, `MBXGPUWaterEvaluationGraph` and `MBXGPUWaterTrialRollback` remain opt-in (and are evaluated by `AutoTune`). Inspect `MBXAutomaticOptions`, `MBXPlanNotes`, `MBXEffectiveTwoBodyRoute` and `MBXMCExecution` in the JSON output to confirm selection.

#### Summary of new and updated water acceleration keys

| Key in `Systems[]` | Default | Supported scope | Conflict conditions | Manual OFF method |
|---|---|---|---|---|
| `MBXGPURigidWaterDispersionRebuilds` | `false` (`true` in `Auto` on eligible fixed-N rigid bulk ESP) | Fixed-N pure rigid bulk MB-pol water MC with `MBXUseGPUPME`, `MBXGPULocalRealSpaceDispersion`, built-in parameters, orthorhombic MIC cell and `raspa_mbx_gpu_dispersion_base_available` | `MBXFlexibleWater: true`, framework/external field, swappable $N$, missing `MBXGPULocalRealSpaceDispersion` or companion without full-state dispersion base | `"MBXGPURigidWaterDispersionRebuilds": false` |
| `MBXAutoTunePressure` | `false` | Single-box `MonteCarlo` with `"MBXAcceleration": "AutoTune"` | `"MBXAutoTunePressure": true` without `"MBXAcceleration": "AutoTune"`; non-boolean values | `"MBXAutoTunePressure": false` (or omit) |
| `MBXGPUInductionWarmStart` | `false` (`true` in `Auto` for fresh cached rigid PME/ESP or flexible bulk water when `0 < dipole_tolerance <= 1e-22`) | Full CUDA molecular PCG for bulk water, rigid-framework water or dedicated CUDA CO₂ | Native CG, generic `MBXMolecularPCG`, CPU electrostatics | `"MBXGPUInductionWarmStart": false` |
| `MBXGPUInductionDeviceConvergence` | `false` (`true` in `Auto` for eligible rigid PME/ESP and flexible bulk water PCG) | Bulk water or dedicated CUDA CO₂ with full CUDA molecular PCG | Positive `MBXGPUInductionPollInterval` (`1` or `2`), `MBXGPUInductionBatchedChecks: true`, native CG | `"MBXGPUInductionDeviceConvergence": false` |
| `MBXGPUInductionPollInterval` | `0` (`2` on host-polled rigid molecular PCG; `0` with device convergence or conditional graph) | Integer `0`, `1` or `2` on full CUDA molecular PCG (`0` only on native `co2cm590` CG) | Values outside `{0, 1, 2}`, booleans/floats, positive values combined with `MBXGPUInductionDeviceConvergence`, `MBXGPUInductionConditionalGraph` or `MBXGPUInductionBatchedChecks` | `"MBXGPUInductionPollInterval": 0` (locks interval to `0`) |
| `MBXGPUWaterPermanentFieldOverlap` | `false` | Fixed-N flexible or rigid bulk MB-pol water MC with full CUDA molecular PCG (`AutoTune` candidate on flexible water; manual opt-in only on rigid water) | Framework/adsorption, variable $N$, native CG or generic solver | `"MBXGPUWaterPermanentFieldOverlap": false` |

**Legacy two-body rebuild implicit defaults.** Under the legacy `MBXLocalWaterClusters` route (`"MBXGPUWaterTwoBody": true` without `MBXGPUAcceptedDimerCache`), `input_reader.cpp` defaults `MBXGPUWaterTwoBodyRebuilds` to **`false` on rigid water** (GPU incremental dimer updates, CPU full dimer rebuilds) and **`true` on flexible water** (GPU incremental updates and GPU full rebuilds). Under `Auto`, `MBXGPUAcceptedDimerCache` takes precedence over `MBXGPUWaterTwoBody`. Check `MBXEffectiveTwoBodyRoute` in `output.MBXMCExecution` and the text diagnostics to verify the active two-body implementation.

### Optional performance calibration

For ordinary single-box Monte Carlo, add these settings to an existing `Systems[]` item. The example below calibrates a rigid or flexible water ESP system over 512 attempted moves and 4 alternating passes without locking individual solver switches.

```json
{
  "UseMBX": true,
  "MBXAcceleration": "AutoTune",
  "MBXDevice": "CUDA",
  "MBXElectrostatics": "ESP",
  "MBXAutoTuneSteps": 512,
  "MBXAutoTuneRepeats": 4,
  "MBXAutoTuneMinGain": 0.02
}
```

| Control | Accepted values | Meaning |
|---|---|---|
| `MBXAutoTuneSteps` | integer 16–4096 (default `128`) | Timed attempted moves per candidate per pass |
| `MBXAutoTuneRepeats` | 2 or 4 (default `2`) | Passes in alternating forward/reverse order |
| `MBXAutoTuneMinGain` | fraction in [0, 1) (default `0.02`) | Minimum reduction in mean time per attempted move |
| `MBXAutoTunePressure` | boolean (default `false`) | Request a same-snapshot pressure comparison. The recommendation is diagnostic only (`applied: false`). |

Use a representative starting configuration. A warm-up of min(32, steps / 4) moves precedes each timed sample. Each candidate starts from the same coordinates with the same separate random stream. Each trial uses its own system, MBX engine and worker thread. The simulation RNG, move counts, adaptation, sampling, pressure caches, energy logs and checkpoints exclude these pilot moves. GPU libraries can print their own counters between `MBX_AUTOTUNE_PILOT_BEGIN` and `MBX_AUTOTUNE_PILOT_END`. Startup tuning elapsed time (`MBXAutoTuneStartupSeconds` / `startup_autotune_wall_seconds`) is reported separately and excluded from production wall time.

The tuner runs a bounded two-stage search followed by head-to-head confirmation against `Auto`:
1. **Core combinations (Stage 1):** Evaluates compatible combinations of PCG initial guess (`MBXGPUInductionWarmStart` ON/OFF when `MBXReuseStateEnergy` and `0 < dipole_tolerance <= 1e-22`), convergence schedule (`MBXGPUInductionDeviceConvergence` ON with `MBXGPUInductionPollInterval: 0` vs OFF with the host schedule, e.g. poll interval `2` on rigid water or batched checks on flexible water), and rigid full dispersion rebuilds (`MBXGPURigidWaterDispersionRebuilds` ON/OFF on eligible rigid water — up to 8 deduplicated combinations on rigid ESP, including the candidate reverting to previous defaults) directly without summing single-flag gains. When a locked schedule excludes both presets, the tuner keeps that schedule fixed while comparing the remaining choices.
2. **Single-option additions (Stage 2):** On top of the best Stage-1 combination, tests remaining compatible single-option toggles one at a time (`MBXGPUInductionConditionalGraph`, `MBXGPUResidentWaterState`, `MBXGPUWaterEvaluationGraph`, `MBXGPUWaterTrialRollback`, `MBXGPUWaterPermanentFieldOverlap` on flexible water, poll interval `1`, plus existing field-reuse, site-compaction, PCG-fusion, stream-overlap, packed-transfer, CO₂, CBMC and generic-cluster candidates). The CO₂ spline workspace is part of the path comparison. Candidates with identical effective GPU paths are deduplicated, and bundled candidates that would alter any user-specified key (including explicit `false` or explicit `0`) are excluded as `"locked"`.
3. **Final re-pairing (Stage 3):** Whenever Stage 2 stacks onto a non-`Auto` Stage-1 combination, the final candidate is re-paired directly against original `Auto` in alternating passes before selection.

Every candidate is tagged with a distinct status (`"locked"`, `"unsupported"`, `"unexercised"`, `"validation_failed"`, or `"measured"`). Changed code paths (warm-start hits, full real-space dispersion rebuilds without fallbacks, conditional or evaluation graph launches, resident site updates, rollback slot commits, packed transfers, CBMC trials) must execute during the timed window or the candidate is marked `"unexercised"`. If a short pilot observes zero full real-space dispersion rebuilds on eligible rigid water, the tuner runs an isolated cell-change and restore probe (`dispersion_full_rebuild_probe`) checking the `1e-11` kcal/mol/box dispersion gate and reporting `mean_cell_change_restore_ms` for a full pair of MBX evaluations, including box deformation and restoration. Error maxima cover both states and all repeats. An explicitly locked rebuild option skips this probe (`locked`). Compatible pressure estimators are benchmarked separately via `updateMolecularPressureForMC()` at the production cadence (`sampleIndex % 10 == 0 || sampleIndex % printEvery == 0`, distinct from volume moves and never testing native gradients on ESP) in `pressure_probe`; because no general box-independent runtime pressure tolerance is defined, `pressure_probe` reports same-snapshot differences and recommendations while holding automatic estimator switches (`applied: false`).

A candidate must reproduce the Auto move sequence, draw counts, acceptance counters, population and final coordinates and cell. Recorded molecular DA differences, per-step retained energies and final cold MBX components must agree within `1e-8` kcal/mol of the whole box (`1e-11` kcal/mol/box for dispersion-only changes, with dispersion and PCG electrostatic errors reported separately, and `first_mismatch` recording the step, move, uniform draw, acceptance probability and cause on failure). With the same AutoTune input, binary restarts restore the saved decision without re-tuning. Saved AutoTune decisions require System archive v31 or later. Water trial schedules can require v32, rigid-water dispersion rebuilds and automatic pressure tuning require v33, and batched PCG checks require v34.

The tuning report records the second-stage reference (`stage2_baseline`) and the two mean times used for `gain_vs_auto`. `molecular_da_tests` counts only the timed molecular tests. With `RASPA_MBX_TRACE_FLEX_TRIALS=1`, flexible trial diagnostics use the production evaluation path and omit pilot moves. The report records `production_flex_trial_trace`.

Run `python tests/mbx_autotune_replay.py /path/to/raspa3 /path/to/prepared/input` on a CUDA host to compare the seeded Auto and AutoTune paths, including explicit false overrides and invalid control values.

### Scope by system

| Declared system | Eligible execution |
|---|---|
| Bulk water, fixed population | Water CUDA kernels, including 3B and molecular PCG. Rigid and flexible bulk water can request ESP. |
| Rigid framework with one rigid MB-pol water species | Single-box MC or TMMC, variable population, CUDA PME with native CG or optional molecular PCG, local 2B/3B and eligible CBMC trials. |
| Rigid framework with `co2` or `co2cm590` | Guest and framework kernels. Standard CO₂ supports molecular PCG. The cm590 variant defaults to native CG and allows explicit molecular PCG with PME. |
| Other rigid single species | Native MBX with eligible GPU reciprocal terms. A bounded 2B/3B cache uses native MBX 1.4.0 scalar polynomials for eligible built-in models. |
| Mixtures | Native MBX cross terms and eligible reciprocal acceleration, even if a species is temporarily absent. |

### Water adsorption with transition-matrix Monte Carlo

Use the options above with "SimulationType" set to "MonteCarloTransitionMatrix" for one simulation box. Rebuild both MBX and the CUDA companion with the framework-field hooks. The full scalar solver requires built-in MB-pol, mutual induction, sixth-order PME, an X-aligned periodic cell and cutoffs shorter than half each cell height. The classical force field must specify all CBMC pairs, including guest–framework pairs. Declare deliberately absent interactions as described below.

The water adsorption solver defaults to the MBX conjugate-gradient initial iterate on the GPU. Select `"MBXPolarizationSolver": "MolecularPCG"` to use molecular preconditioning. Compare both solvers at a converged dipole tolerance before production. Different iterates can meet the same residual threshold.

Supply the three physical atoms O, H, H. MBX constructs the virtual M site. At all four sites the fixed framework supplies a potential and electric field. A site can reuse its framework contribution only at matching coordinates. The polarization solve uses the current guest configuration. The CPU builds the static framework mesh. With `MBX_GPU_FRAMEWORK_FIELD=1` the GPU samples that mesh and adds the screened framework contribution. With the switch off, a cached CPU field can feed the same water solver.

For skew cells MBX enumerates trimers and the GPU evaluates their polynomials. Unchanged pairs and trimers are remapped only after comparing the surviving molecules on insertion or deletion. Both bulk and adsorbed water use the actual population to size the GPU pair buffer. Each water has four sites. The dense storage for this buffer is 48 × (4N)² bytes, or 3 GiB at 2,048 molecules, in addition to mesh and other work arrays. Check the GPU counters for fallback if pair storage is unavailable. Empty boxes need no guest solve. ESP, graph capture and packed term transfers are outside this route.

Inspect `output.MBXMCExecution.TMMCRunTotals` for device and cache counts. `RASPA_MBX_CACHE_STATS=1` also reports `framework_water_exact`, site hits and CBMC trials. The collection matrix uses the existing transition probabilities, including rejected attempts. The final MBX TMMC coordinate file records the production endpoint. Continue a biased simulation from a binary checkpoint to retain its collection matrix and bias.

The model must be supplied by MBX. The native cache checks its first nonempty sum against full MBX (absolute tolerance `1e-8` kcal/mol), keys terms by all participating coordinates, and resets on cell or model changes. For validation, set `MBX_VERIFY_NATIVE_CLUSTERS=1` to compare every eligible sum. Unsupported local terms use the native calculation. Unsupported ESP and incompatible solver requests are rejected.

Inspect `output.MBXMCExecution` for `MBXAccelerationPlan`, `MBXAutomaticOptions`, and `MBXNativeClusterTotals` (2B followed by 3B). Check actual device counters in `MBXPerformanceSummary`. Use `prepare_gpu_npt.py DEST --preset esp --auto` in the flexible W512 example to generate a compact input.

### Molecular PCG and mixed species

Use the following additions to the CUDA example above for a mixture of built-in MBX models. Rebuild the companion and MBX together. All options belong to the same system.

```json
{
  "MBXMixtureClusterCache": true,
  "MBXGPUGeneratedPIPs": true,
  "MBXGPUGeneratedPIPGradients": true,
  "MBXPolarizationSolver": "MolecularPCG",
  "MBXGPUMixedDipoleField": true
}
```

| Option | Default | Scope |
|---|---|---|
| `MBXMixtureClusterCache` | off | Reuse a scalar dimer or trimer only at matching model IDs, atom counts, cell and imaged coordinates. |
| `MBXGPUGeneratedPIPs` | off | Batch uncached clusters by ordered model tuple. A native MBX evaluator handles unsupported tuples. |
| `MBXGPUGeneratedPIPGradients` | off | Evaluate short-range derivatives and cluster virials in native MBX gradient calls. Other derivatives keep their usual paths. |
| `MBXMolecularPCG` | off | Select molecular block Jacobi on the native MBX operator. The solver choice above sets this for generic systems. |
| `MBXGPUMixedDipoleField` | on with generic PCG and GPU PME | Apply intermolecular real-space dipole tensors on CUDA. Switch off to retain CPU real space with GPU PME. |

PCG uses MBX electrostatic sites, including virtual sites, and requires `dipole_method` set to `cg`. Permanent real-space fields, intramolecular fields, the block factorization and a final residual check use the CPU. A failed factorization, a monomer with more than 64 sites or a failed residual check returns the solve to native CG. Check `mixed_pcg_calls`, `mixed_pcg_fallbacks` and `mixed_pcg_gpu_matvecs` in `MBXNativeClusterTotals`. Solver agreement depends on the squared residual target. For numerical comparisons set the same `dipole_tolerance` in both `mbx.json` files, for example `1e-26`. The input tolerance is never changed automatically.

For a single `co2cm590` component in a rigid framework, add only `"MBXPolarizationSolver": "MolecularPCG"` to the automatic PME example above. Inspect `MBXGPUInductionMolecularPCG` for this dedicated path. Leave the solver at `Auto` to use native CG. ESP with this component requires native CG.

The generated code evaluates only fitted MBX tuples. For example, Li⁺–H₂O–H₂O has a fitted trimer, whereas H₂O–CO₂ has a fitted dimer and no corresponding mixed trimer in this release. Native MBX still handles the long-range and many-body polarization of the mixture. Check `generated_2b_3b` and `generated_gradient_calls` for actual usage. The existing single-species kernels retain priority. GPU trial scoring checks the force field for each component and can run alongside CPU trial scoring for another component.

Ordinary runs retain System archive v24. Mixed backends retain the published v30 layout unless an additional option requires v31 or later. The reader rejects incompatible experimental versions 18 and 25 through 29. Use coordinates to resume from these versions or from an experimental bulk CO₂ build that used a different v30 layout. Use a coordinate restart to change the solver or polynomial backend. The optional generic solver and generated-polynomial hooks use ELF weak symbols. See [build and regression checks](../src/raspakit/mbx/gpu-pme/generated/README.md).

### Classical CBMC force field

In `Auto` or `Strict` mode, RASPA checks the declared sites and the classical force field at startup, including when the pore is empty. Supply an element, mass, charge (including zero for an uncharged site when electrostatics is enabled), and pair parameters for each new guest type. The component can override the charge at individual sites.

For example, this entry in `force_field.json` under `PseudoAtoms` sets the carbon charge and Lennard-Jones parameters together. The two parameters are ε/kB in K and σ in Å.

```json
{
  "name": "Cco2", "element": "C", "mass": 12.0, "charge": 0.7,
  "selfInteraction": {"type": "lennard-jones", "parameters": [27.0, 2.8]}
}
```

Use either the inline entry or a separate `SelfInteractions` entry for a given type. Types can use different input styles. Supply guest–guest and framework–guest pairs through mixing or `BinaryInteractions`. To disable a pair explicitly, set its `type` to `none` and `parameters` to `[]`. Missing required pairs and duplicate inline/table definitions stop the run. Changing framework–guest parameters can change the target energy. The MBX monomer in the component definition still selects the many-body potential.

GPU trial scoring uses the site composition and pair table independently of the MBX polarization solver. Automatic selection currently covers a single rigid guest species with one to three recognized atomic sites, at most 256 types, and Lennard-Jones, Morse or disabled pairs. It requires truncated or shifted interactions, Ewald electrostatics if charged, and cutoffs inside the minimum-image range. External fields, interpolation grids on the guest sites, flexible frameworks and classical polarization preclude automatic selection. Other compatible CPU paths remain available.

| System option | Operation selected on CUDA |
|---|---|
| `MBXGPUCBMCTrialEnergies` | Evaluate trial energies for CBMC moves. |
| `MBXGPUCBMCBufferedTransfers` | Reuse transfer buffers for GPU trial scoring. |
| `MBXGPUCBMCReusePacking` | Reuse the packed trial environment while valid. |
| `MBXGPUFrameworkPairDifference` | Evaluate framework–guest pair differences for rigid frameworks. |

Set individual keys to `false` to opt out. Trial geometry generation is separate. For `co2cm590`, automatic selection keeps native CG. With `RASPA_MBX_CACHE_STATS=1`, check `RASPA_GPU_CBMC_TRIALS` in the run log for executed trials and fallbacks.

## Selecting the potential

Set `"UseMBX": true` and `"MBXSettingsFile": "mbx.json"` in the same `Systems[]` entry of `simulation.json`. The path is relative to `simulation.json`. Defaults below apply to a fresh run with no environment overrides.

| System option | Default | Effect |
|---|---|---|
| `UseMBX` | `false` | Evaluate guest interactions with MBX. |
| `MBXFlexibleWater` | `false` | Sample flexible bulk MB-pol water with internal atomic displacements and include the monomer deformation energy. |
| `MBXGPUFlexibleWaterElectrostatics` | `false` | Compute geometry-dependent permanent fields and mutual induction on CUDA. Requires the full water electrostatics backend. |
| `MBXGPUInductionMolecularPCG` | `false` | Solve the mutual-induction equations using molecular block-Jacobi preconditioning on CUDA. For flexible water, rebuild each molecule's preconditioner from its current four electrostatic sites. |
| `MBXGPUFP32DefectCorrection` | `false` | Use FP32 inner corrections in GPU molecular PCG. Certify each candidate with the FP64 operator. |
| `MBXGPUHylleraasEnergy` | `false` | Evaluate the variational induction energy from the dipoles and their FP64 residual. |
| `MBXPCGLogEvery` | `0` | Sample every Nth molecular trial with a PCG solve when Hylleraas or FP32 correction is enabled. Set again on binary restart. |
| `MBXESPValidationEvery` | `0` | Compare every Nth eligible uncached scalar ESP evaluation with native CPU PME. Zero disables comparisons. |
| `MBXESPWarningThreshold` | `1e-4` | Positive absolute warning level in kcal/mol for the simulation box. |
| `MBXMinimizationBoundary` | `"Periodic"` | Use the periodic box or select `"Cluster"` for isolated molecules at fixed cell. |
| `MinimizationAlgorithm` | `"Baker"` | Select `"LBFGS"` for a gradient-based MBX minimization. Required for a variable periodic cell, which minimizes U + PV at the hydrostatic `ExternalPressure` in Pa. |
| `MBXMinimizationGPUWater` | `false` | Periodic pure MB-pol water. Evaluate 3B energies, Cartesian gradients and virials on CUDA. |
| `MBXMinimizationGPUWaterDimer` | `false` | Evaluate periodic 2B water polynomials and derivatives on CUDA with the native dimer list. |
| `MBXMinimizationGPUWaterDispersion` | `false` | Compute real-space, mesh and self dispersion energies and derivatives on CUDA. Requires a sixth-order spline and even FFT dimensions. |
| `MBXMinimizationGPUWaterElectrostatics` | `false` | Compute permanent and induced electrostatic energies, gradients and virial for periodic water in an orthorhombic box. Native MBX handles tilted cells. |
| `MBXMinimizationMolecularPCG` | `false` | Precondition the CUDA minimization dipole solve with the current molecular blocks. Requires `MBXMinimizationGPUWaterElectrostatics`. |
| `MBXGPUInductionGeometryGuess` | `false` | Monte Carlo. Initialize molecular PCG from the current geometry and permanent field of rigid or flexible water. |
| `MBXGPUInductionWarmStart` | `false` | Start the exact molecular-PCG solve from the converged dipole correction of the accepted MC state, for bulk rigid or flexible water, water in a rigid framework and dedicated CUDA CO2 (Monte Carlo and single-box TMMC, including insertions and deletions). Configurations are identified by content keys, so a correction is reused only after the chain reached that state, never after a Stage-2 rejection. Surviving molecules retain their correction after index remapping. A same-index replacement in single-component bulk water also keeps the previous correction of the moved molecule. Full-state refreshes of that system start cold and populate the cache. Other moved or inserted molecules take one block Gauss-Seidel step against their real-space neighbors. The cell and induction settings must match. The full trial system is always solved to `dipole_tolerance`, but trial energies then depend on the accepted history at the level of that tolerance. Use a tight tolerance or `MBXGPUHylleraasEnergy` when detailed balance at the solver-error level matters. Requires `MBXGPUInductionMolecularPCG`. On fresh rigid PME, rigid ESP or flexible bulk-water runs, Auto requires state-energy reuse and an explicit `0 < dipole_tolerance <= 1e-22`. AutoTune can also test eligible molecular-PCG paths for confined water and CO₂. |
| `MBXGPURigidWaterPressureVirial` | `false` | Fixed-N rigid bulk MB-pol. Estimate scalar pressure from two GPU energies at fixed PME grid dimensions by straining molecular centers. Use the native molecular virial at grid or cutoff boundaries. This affects pressure output only. The two strained endpoints use the trial operator and persistent probe engines without the single-slot trial caches. Takes precedence over `MBXGPUFlexibleWaterPressureVirial` for rigid water. |
| `MBXGPUResidentWaterState` | `false` | Keep MBX site coordinates and real-space neighbor masks on the device. Update the OHH trimer slot from its parent. Rebuild on invalidation. Requires GPU dimers and trimers. |
| `MBXGPUWaterEvaluationGraph` | `false` | Launch fused dimer rows, trimers, local real and reciprocal dispersion updates and the packed return as a CUDA graph. Sparse paths use normal streams. The induction solver has its own graph. Requires packed results, fused GPU dimer rows, GPU trimers, GPU local real and reciprocal dispersion. Disable incremental or compact dimers and real-space dispersion verification. |
| `MBXGPUWaterTrialRollback` | `false` | Select retained dimer and trimer device slots by the original RASPA coordinates before the next trial. Reclaim rejected trimer entries without restoring the full table. Requires GPU dimers and trimers. |
| `MBXGPUInductionDeviceConvergence` | `false` | Test convergence on the GPU every iteration. Conditional graphs return after the device loop. Without a conditional graph, read progress after at most 11 iterations, then every two. Requires poll interval zero. |
| `MBXGPUInductionBlockCache` | `false` | Reuse each unchanged molecule's block-Jacobi inverse. |
| `MBXGPUWaterElectrostaticNeighborList` | `false` | Update the exact real-space cutoff adjacency for changed sites. Use the current charges. |
| `MBXGPUOptimizedPMEInterpolation` | `false` | Use a two-warp reduction to interpolate the water PME potential and field in FP64. |
| `MBXGPUWaterPMEFirst` | `false` | Submit reciprocal work first when `MBXGPUInductionStreamOverlap` is enabled. |
| `MBXGPUWaterPolarizableSitesOnly` | `false` | Skip zero-polarizability sites in the dipole tensor. Retain all permanent charges. |
| `MBXGPUWaterConcurrentPIP` | `false` | Run fused water dimer and trimer polynomials on separate streams. Requires packed results and GPU trimers. |
| `MBXGPUWaterPCGFusion` | `false` | Combine PCG updates with molecular preconditioning and, with stream overlap, field assembly with partial dot products. |
| `MBXGPUWaterDimerWarps` | `false` | Schedule four incident pairs per thread block. Requires fused dimer rows. |
| `MBXGPUWaterIncrementalField` | `false` | Reuse a real-space field row only when no changed site contributes in either geometry. Requires water pair tensor and permanent pair reuse. |
| `MBXGPUWaterESP` | `false` | Use Ewald summation with prolates for fixed-population water permanent electrostatics and mutual induction. See the W512 settings below. |
| `MBXGPUWaterPairTensorReuse` | `false` | Monte Carlo. Reuse real-space tensor coefficients only at unchanged water sites with matching damping parameters, cell and Ewald split. |
| `MBXGPUWaterPermanentPairReuse` | `false` | Reuse radial coefficients for the potential and permanent field, using current charges. Requires `MBXGPUWaterPairTensorReuse` and GPU water electrostatics. |
| `MBXWaterOneBodyDA` | `false` | Include the change in monomer energy in both delayed-acceptance tests for a flexible water bead move or H regrowth. Use zero classical bond and angle force constants to avoid counting deformation twice in the screen. |
| `MBXWaterCBMCSharedNeighbors` | `false` | Gather a common neighborhood and evaluate the old H contribution once per partial regrowth with more than one trial. |
| `MBXLocalMonomerEnergy` | `false` | Monte Carlo. Recompute the deformation energy of changed monomers and reuse the accepted coordinates for eligible delayed-acceptance trials. |
| `MBXMinimizationGPUWaterTrimer` | `false` | In fixed-cell minimization of three isolated MB-pol waters, evaluate the three-body polynomial energy and its Cartesian gradient on CUDA. The remaining terms use native MBX. Set this option again to use CUDA when resuming a minimization. |
| `MBXGPUFlexibleWaterPressureVirial` | `false` | Evaluate isotropic pressure from two GPU energy evaluations at fixed PME dimensions. An explicit electrostatic or dispersion grid, a strain that crosses a mesh or cutoff boundary, or a non-orthorhombic cell selects the native analytic molecular virial of the same Hamiltonian in the unstrained cell. Even with CPU trial energies, set `MBX_GPU_ELECTROSTATICS=1` (checked at startup) and use matching MBX and CUDA libraries with water electrostatics, dimer, trimer and dispersion support. Native MBX provides analytic forces and the pressure tensor. Rigid bulk MB-pol water Monte Carlo can also select this estimator with `MBXUseGPUPME`; its default remains the native analytic virial, and `MBXGPURigidWaterPressureVirial` takes precedence when both are set. Both strained energies use the local GPU cluster, trimer and dispersion route; with the CUDA trial backend they add only the per-call solver schedules (no graph capture, warm start, energy memo, ESP validation or pair, field and block caches), and each strained endpoint keeps a persistent engine between samples. Changing the option requires a coordinate restart. |
| `MBXPolarization` | `true` | Set to `false` to omit both direct and mutual polarization in [rigid CO₂ adsorption](#rigid-co₂-adsorption-with-polarization-disabled). |
| `MBXMutualInduction` | `true` | Solve for mutually induced dipoles. Disabling this option selects a direct-polarization model. |
| `MBXDelayedAcceptance` | `true` | Screen eligible molecular moves with the classical force field and apply the MBX correction to proposals that pass. |
| `MBXVolumeDelayedAcceptance` | `false` | Isotropic volume moves use a direct MBX acceptance test by default. Enable both delayed-acceptance flags to screen them with the classical force field. |
| `MBXCBMCBlockLength` | `0` | A positive value groups that many attempted molecular moves into one proposal with a full-energy correction at the endpoint. |
| `MBXReuseStateEnergy` | `true` | Reuse full or reference energies of a matching configuration. |
| `MBXGPUCO2ESP` | `false` | Use Ewald summation with prolates (ESP) for scalar CO₂ electrostatics in a rigid, charged framework. The default uses the configured PME operator. |
| `MBXUseGPUPME` | `false` | Enable device PME for supported guest calculations. |

**Bulk water.** Fixed-population rigid and flexible water MC can select `MBXGPUWaterPMEFirst`, `MBXGPUWaterPolarizableSitesOnly`, `MBXGPUWaterPCGFusion`, `MBXGPUWaterIncrementalField` and `MBXGPUWaterESP`. Use mutual induction, `MBXUseGPUPME`, molecular PCG and `MBX_GPU_ELECTROSTATICS=1`. The incremental field also needs both water pair reuse options. Flexible water requires `MBXGPUFlexibleWaterElectrostatics`. Auto now selects the eligible five rigid-water scheduling and cache optimizations, including permanent pair reuse. Explicit false switches preserve individual opt-outs. See the rigid bulk water preset above for the additional induction and pressure controls.

**Rigid water.** For an existing automatic CUDA run use `"MBXElectrostatics": "ESP"` to switch the electrostatic operator. The rigid ESP pressure estimator uses a central difference in log volume at fixed molecular geometry. Only isotropic pressure is available. Eligible rigid PME runs in Auto can also use the GPU isotropic estimator. The analytical estimator remains available for PME. Do not infer NPT performance from a fixed-volume timing.

**Flexible water.** The [matched W512 inputs](../examples/raspa3_mbx/10_flexible_water512/README.md#matched-water-electrostatics) select PME or ESP. Water ESP uses a fixed 20 × 20 × 20 mesh, splitting parameter 16.5, window width 6 and window parameter 14.5. It changes the numerical electrostatic energy, including the operator in the polarization solve. Dispersion retains its own PME grid. The settings were tested near a 25 Å box length with a 9 Å real-space cutoff. Each orthorhombic cell length must satisfy `16.5 L < 20 π r_c`. Check energy differences before applying this grid to a different system.

Flexible water ESP also requires `MBXGPUFlexibleWaterPressureVirial`. The isotropic pressure calculation uses the same ESP settings in both strained cells. The run stops if the GPU operator or pressure calculation is unavailable. Analytic ESP forces are unsupported. Rebuild the CUDA companion together with RASPA3. Use coordinates to switch operators. Water ESP, bulk CO₂ GPU electrostatics, either experimental PCG option, an active ESP comparison or a nondefault warning level require System archive v31 or later. The options persist across restarts. Diagnostic counts refer to the current process.

**Trial records.** Either logging interval opens `output/mbx_validation.energy_terms.s0.csv` independently of `PrintEnergyTerms`. Rows include cycle, step and move. For sampled molecular DA trials the logger records the actual second-stage uniform draw and decision. Where a CPU PME reference is available, the same draw gives a comparison decision with the original first stage held fixed. Blank reference columns mean that no reference was evaluated. These comparisons do not alter the Markov chain. Read the PCG residual, the signed Hylleraas correction, the box energy difference and the trial energy difference as distinct observables. CPU reference checks can be expensive. For a low-overhead record of PCG diagnostics alone, set `MBXGPUHylleraasEnergy` to true, `MBXPCGLogEvery` to 100 and `MBXESPValidationEvery` to zero. Neither a small residual nor the correction estimates the ESP grid error.

**Numerical checks.** Rebuild both the executable and the CUDA companion. Set the following keys in the system object of an existing ESP run for a short accuracy test.

```json
{
  "MBXESPValidationEvery": 53,
  "MBXESPWarningThreshold": 0.0001
}
```

The text report and `output.MBXMCExecution.MBXNumericalDiagnostics` in the JSON report summarize these checks. The `esp_validation_run` section gives counts, signed means, RMS and maximum absolute differences, and exceedances for retained MBX energy, permanent and induced electrostatics, and molecular trial ΔU. The reference uses native CPU PME with the configured input. Differences include solver and other backend effects. A trial comparison evaluates both ends of the same proposal before the decision, including proposals that can be rejected. Nontrial samples contribute only to state energies. Cache hits, surrogate steps, virial probes and gradients do not generate validation samples. Check the sample and failure counts. Use an interval of 1 on a short run to avoid sampling only one part of a periodic sequence. Reference failures are reported separately. Neither a warning nor a failed reference changes the MC acceptance test. Disable checks for timing.

The two experimental induction options require GPU molecular PCG and mutual induction. Native CG for `co2cm590` with ESP supports validation only. The inner solve uses FP32 for the real-space contraction, preconditioning and search vectors. The reciprocal FFT, scalar reductions and final residual test retain FP64. A failed correction retries the FP64 solver from the saved iterate. The variational estimator uses the same operator A and residual r = b − Ax. In scaled dipole coordinates the energy is −(xᵀb + xᵀr)/2 before Coulomb unit conversion. This corrects incomplete dipole convergence. Grid discretization still needs an independent check. Inspect `molecular_pcg_run` for inner steps, corrections, FP64 retries, maximum true squared residual and maximum absolute variational correction. Neither switch changes the requested tolerance.

**Rigid CO₂.** Build the standalone [CUDA companion](../src/raspakit/mbx/gpu-pme/README.md) with ESP support. The option is available in Monte Carlo for a single rigid MBX `co2` or `co2cm590` component. It uses the same Coulomb split for guest electrostatics, the framework field and mutual induction. Enable `UseMBX`, `MBXUseGPUPME`, `MBXCacheFrameworkField`, `MBXMutualInduction` and the solver for the selected model (molecular PCG for standard `co2`, native CG for `co2cm590`), and set `MBX_GPU_ELECTROSTATICS=1` and `MBX_GPU_FRAMEWORK_FIELD=1`. Change the operator when starting from coordinates. Read v16 binary checkpoints with the branch that wrote them because the laboratory and upstream v16 layouts differ. ESP forces and virials are unavailable. [ESP method](https://doi.org/10.1038/s41467-026-73232-8)

A binary continuation retains the sampled potential, PME parameters and dipole solver. Specify the intended device on continuation. Archived molecular PCG and supported GPU cache paths can inherit their saved GPU setting. To change the dipole solver, start from saved coordinates. [Restart and cache settings](mbx-cbmc-block.md#input-options)

The flexible-water GPU path supports pure MB-pol water, an orthorhombic cell and order-6 PME. Set `MBX_GPU_ELECTROSTATICS=1`. Changing O–H lengths or the H–O–H angle changes the charge sites and the molecular preconditioner. The full intermolecular polarization field is updated at every solve. PCG tests the squared residual against `dipole_tolerance`. [Flexible W512 inputs and solver settings](../examples/raspa3_mbx/10_flexible_water512/README.md)

## Additional CUDA options

The following `Systems[]` options default to `false`.

| Option | Effect |
|---|---|
| `MBXGPUPrelayoutInfluence` | Store the symmetrized reciprocal influence in cuFFT order for rigid or flexible water or CO₂. |
| `MBXGPUWaterDampingTable` | Cache homogeneous water-site damping factors for the permanent field. |
| `MBXGPUCO2PairTensorReuse` | Reuse unchanged real-space dipole tensors in rigid framework `co2cm590` with native CG. |
| `MBXGPUCO2PermanentPairReuse` | Also reuse unchanged permanent-field coefficients. Requires `MBXGPUCO2PairTensorReuse`. |
| `MBXGPUCO2PCGFusion` | Fuse CO₂ molecular-PCG direction/residual updates with preconditioning, active-aware partial dot products and PME-first overlap. |
| `MBXGPUCO2DampingTable` | Cache the 3×3 CO₂ site Thole damping factors and short-circuit sub-ulp incomplete-gamma tails. |
| `MBXGPUBulkCO2Electrostatics` | Opt-in dedicated full CUDA electrostatics for pure rigid bulk `co2` or `co2cm590` boxes (`ext = 0`). Conflicts with generic `MBXMolecularPCG`; changing it across binary continuation requires a coordinate restart. |
| `MBXGPUCBMCInlineRotations` | Pass host-drawn rotations to the GPU as kernel arguments. Requires parallel rigid CO₂ CBMC, GPU trial geometry and GPU trial energies. Repeat the flag in the input on binary continuation. |
| `MBXGPUPackedTermResults` | Combine short-range dimer and dispersion transfers. Water also transfers changed trimer energies. Rigid CO₂ requires local monomer energy, a GPU trimer cache or an omitted three-body term, and disabled four-body terms. |

For flexible water, use the full GPU electrostatics path with molecular PCG and mutual induction for graph capture, stream overlap, polling controls, the damping table and the prearranged influence function. Repeat all requested runtime flags in the input on binary continuation. See the [flexible water options](../examples/raspa3_mbx/10_flexible_water512/README.md#optional-acceleration).

`MBXGPUInductionGraph` can capture native CG iterations for `co2cm590` with the default polling interval of zero. Checkpoint version 19 records the four electrostatic reuse options. Experimental v18 archives require a coordinate restart.

The flexible NPT example defaults to direct volume acceptance. Its molecular PCG setting uses an MBX squared residual tolerance of `1e-22`.

## Optional Monte Carlo and CUDA controls

These Boolean keys belong in `Systems[]`. They are off by default except for the overlap policy, which inherits the existing scheduling when omitted. The rigid bulk water preset above can enable the conditional induction graph.

| Key | Effect and requirements |
| --- | --- |
| `MBXBlockClassicalReference` | Use the classical force field for a block of `MBXCBMCBlockLength` attempts. Correct the endpoint with the change in target minus reference energy. Requires one rigid `co2` component or bulk rigid `h2o`, ordinary MC and mutual induction. Excludes `MBXBlockGuestEwald`. |
| `MBXGPURealSpaceCellList` | Build a periodic cell list for the real-space interactions on the dedicated water and CO₂ GPU paths. The distance cutoff still applies to each candidate pair. |
| `MBXGPUOverlapNonElectrostatics` | With GPU electrostatics and `MBXGPUReciprocalDispersion`, defer completion of eligible dispersion and packed short-range work until the electrostatic calculation finishes. Set to `false` to serialize this work. Omit the key to retain the original packed-term policy. |
| `MBXGPUInductionConditionalGraph` | For fixed-N bulk water, run iterations to convergence on the device and return the progress and independently recomputed residual together. Requires CUDA 12.4 or later, `MBXGPUInductionGraph` and automatic polling (interval 0). |
| `MBXGPUWaterPermanentFieldOverlap` | Compute the real- and reciprocal-space permanent fields in separate CUDA streams for fixed-N flexible or rigid bulk water molecular PCG (`AutoTune` candidate on flexible water; manual opt-in only on rigid water). |
| `MBXGPUInductionNeighborPreconditioner` | Include neighboring molecules in the induction preconditioner (flexible bulk water only). |
| `MBXGPUWaterCuFFTDx` | Use cuFFTDx on a 63 × 63 × 63 PME mesh (flexible bulk water only). A different mesh, including after volume changes, raises an error. Set `MATHDX_INCLUDE_DIR` to the directory containing `cufftdx.hpp` when building the CUDA library. |
| `MBXGPUWaterMixedGuess` | Form a mixed-precision initial dipole estimate for the double-precision PME solve (flexible bulk water PME only). |
| `MBXGPUWaterESPGuess` | Form an ESP initial dipole estimate for the double-precision PME solve (flexible bulk water PME only). |

`MBXGPUInductionNeighborPreconditioner`, `MBXGPUWaterCuFFTDx`, `MBXGPUWaterMixedGuess` and `MBXGPUWaterESPGuess` (as well as internal-deformation `MBXWaterOneBodyDA` and `MBXWaterCBMCSharedNeighbors`) require flexible bulk MB-pol water in Monte Carlo with GPU molecular PCG and are rejected for rigid water. Choose at most one initial estimate. Both estimates retain the final PME residual check. The full `MBXGPUWaterESP` operator excludes both predictors and cuFFTDx. FP32 defect correction excludes conditional graphs and the neighbor preconditioner.

A checkpoint with an unfinished block saves the reference and numerical settings for that proposal. Use the updated executable to read it. Rebuild the CUDA companion library alongside the executable. For a flexible-water replay, run `python tests/mbx-tests/verify_water_extensions.py /path/to/raspa3 NEW_RESULT_DIR`. To check block acceptance and restart behavior, run `python tests/mbx-tests/verify_classical_block.py /path/to/raspa3 --output NEW_RESULT_DIR` with or without `--gpu`.

## PME parameters

The electrostatic and dispersion PME parameters inherit the values in `MBXSettingsFile`. To override them, set the corresponding key in `Systems[]`.

| Quantity | Electrostatics | Dispersion | Allowed values |
|---|---|---|---|
| Ewald splitting parameter | `MBXEwaldAlphaElectrostatics` | `MBXEwaldAlphaDispersion` | Positive, in Å⁻¹ |
| Mesh density | `MBXGridDensityElectrostatics` | `MBXGridDensityDispersion` | Positive, in grid points per Å |
| B-spline order | `MBXSplineOrderElectrostatics` | `MBXSplineOrderDispersion` | Integer ≥4 for electrostatics, ≥3 for dispersion |

When overriding mesh density, leave the corresponding `grid_fftdim_elec` or `grid_fftdim_disp` empty or unset in the MBX file. [Input manual](manual/commands.md) · [Explicit mesh dimensions](../src/raspakit/mbx/gpu-pme/README-grid.md)

## Monte Carlo and output

| Calculation | Settings and defaults |
|---|---|
| Block sampling, waste recycling, induction fractions and fixed-framework fields | [Block and field options](mbx-cbmc-block.md#input-options) |
| Local two- and three-body updates, parallel CO₂ CBMC and PME spline buffers | [Monte Carlo execution](mbx-cbmc-block.md#mbx-monte-carlo-execution-options) · [Local energy updates](mbx-cbmc-block.md#local-energy-updates-in-monte-carlo) |
| Dimer lists, CBMC timing and the dipole solver | [Dimer and CBMC options](mbx-cbmc-block.md#dimer-neighbor-search-and-cbmc-profiling) · [GPU mutual induction](mbx-cbmc-block.md#gpu-mutual-induction) |
| CUDA trimer energies, graph replay, resident trial data and batched component energies | [CUDA options and dependencies](release-notes-mbx-integration.md#optional-cuda-paths-for-monte-carlo-energy-evaluations) |
| Checkpoint caches, accepted-energy logs, production snapshots and per-evaluation timing | [Output options](release-notes-mbx-integration.md#npt-sampling-and-output) |

## Process environment

| Variable | Default | Effect |
|---|---|---|
| `MBX_GPU_ELECTROSTATICS` | `0` | With GPU PME, request full guest electrostatics, including mutual induction when enabled, for supported water and CO₂ systems. Flexible water requires `MBXGPUFlexibleWaterElectrostatics`. |
| `MBX_GPU_FRAMEWORK_FIELD` | `0` | With full guest electrostatics and `MBXCacheFrameworkField`, evaluate the rigid framework potential and field at CO₂ sites on the device. |
| `MBX_GPU_FULL_SETUP_REUSE` | `1` | Reuse compatible PME setup and molecular parameters on the full CUDA path. Coordinates update at each evaluation. |
| `MBX_DISPERSION_ENERGY_ONLY` | `1` | Use the energy-only reciprocal dispersion routine for scalar evaluations in a prepared MBX build. Gradients and virials use the native routine. |
| `RASPA_MBX_TRACE_GCMC` | `0` | Set to `1` for a short replay of unblocked, single-component MBX GCMC with delayed acceptance. Writes `mbx_gcmc_trace.csv` during equilibration and production for translation, rotation, CBMC reinsertion and CBMC swap. Leave disabled for timing runs. |
| `RASPA_MBX_GPU_DEVICE` | Automatic | Select `metal`, `cuda` or `opencl` for the RASPA device backend, subject to build and hardware support. |

Set `RASPA_MBX_CACHE_STATS=1` for energy, cache-hit and fallback counters, `MBX_DISPERSION_STATS=1` for dispersion reuse, or `MBX_GPU_PME_REUSE_STATS=1` for standalone CUDA mesh and transfer counters. [Supported devices and example launch settings](../src/raspakit/mbx/gpu-pme/README.md#run)

## Build options

`BUILD_MBX`, `BUILD_MBX_GPU_PME`, `RASPA_USE_SYSTEM_MBX` and `BUILD_TESTING_MBX` default to `OFF`. Enable `BUILD_MBX` for MBX support and `BUILD_MBX_GPU_PME` for the CUDA PME extension. The Linux x86-64 `raspa-mbx` preset selects an installed MBX library. [Installation and library selection](../INSTALLATION.md#optional-mbx-support)
