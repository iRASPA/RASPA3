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
| `MBXAcceleration` | `Auto`, `Strict` (require dedicated electrostatics if using CUDA), `Custom` (individual flags only) | `Auto` |
| `MBXDevice` | `Auto`, `CPU`, `CUDA` (requires the GPU PME build) | `Auto` |
| `MBXElectrostatics` | `PME`, `ESP` (explicit request for compatible rigid CO₂ models and solvers) | `PME` |
| `MBXPolarizationSolver` | `Auto`, `Native`, `MolecularPCG` | `Auto` |
| `MBXLocalUpdates` | Enable eligible short-range updates | Follows `MBXCache` |
| `MBXCache` | `Auto` or `Off` for state and framework reuse defaults | `Auto` |

Enable the full scalar CUDA path with `MBX_GPU_ELECTROSTATICS=1`. For framework electrostatics also set `MBX_GPU_FRAMEWORK_FIELD=1`. Individual input flags override generated defaults, subject to the existing compatibility checks. Automatic selection leaves delayed acceptance, move probabilities, tolerances and energy logging under user control.

| Declared system | Eligible execution |
|---|---|
| Rigid bulk water, fixed population up to 512 | Water CUDA kernels, including 3B and molecular PCG. |
| Rigid framework with `co2` or `co2cm590` | Guest and framework kernels. Standard CO₂ supports molecular PCG. The cm590 variant defaults to native CG and supports explicit molecular PCG with PME. |
| Other rigid single species | Native MBX with eligible GPU reciprocal terms. A bounded 2B/3B cache uses native MBX 1.4.0 scalar polynomials for eligible built-in models. |
| Mixtures | Native MBX cross terms and eligible reciprocal acceleration, even if a species is temporarily absent. |

The model must be supplied by MBX. The native cache checks its first nonempty sum against full MBX (absolute tolerance `1e-8` kcal/mol), keys terms by all participating coordinates, and resets on cell or model changes. For validation, set `MBX_VERIFY_NATIVE_CLUSTERS=1` to compare every eligible sum. Unsupported local terms use the native calculation. Unsupported explicit ESP or molecular PCG requests fail at startup.

Inspect `output.MBXMCExecution` for `MBXAccelerationPlan`, `MBXAutomaticOptions`, and `MBXNativeClusterTotals` (2B followed by 3B). Check actual device counters in `MBXPerformanceSummary`.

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

New mixed backends save System archive v30. Ordinary runs retain the v24 format, including flexible water and minimization. The reader rejects incompatible versions 18 and 25 through 29, including the earlier experimental v28 layout. Use a coordinate restart to change the solver or polynomial backend. The optional generic solver and generated-polynomial hooks use ELF weak symbols. See [build and regression checks](../src/raspakit/mbx/gpu-pme/generated/README.md).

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
| `MBXMinimizationGPUWaterTrimer` | `false` | In fixed-cell minimization of three isolated MB-pol waters, evaluate the three-body polynomial energy and its Cartesian gradient on CUDA. The remaining terms use native MBX. Set this option again to use CUDA when resuming a minimization. |
| `MBXGPUFlexibleWaterPressureVirial` | `false` | Evaluate isotropic pressure from two GPU energy evaluations at fixed PME dimensions. An explicit electrostatic or dispersion grid, or a strain that crosses a mesh or cutoff boundary, selects the native analytic molecular virial of the same Hamiltonian in the unstrained cell. Even with CPU trial energies, set `MBX_GPU_ELECTROSTATICS=1` and use matching MBX and CUDA libraries with water electrostatics, dimer, trimer and dispersion support. Native MBX provides analytic forces and the pressure tensor. |
| `MBXMutualInduction` | `true` | Solve for mutually induced dipoles. Disabling this option selects a direct-polarization model. |
| `MBXDelayedAcceptance` | `true` | Screen eligible molecular moves with the classical force field and apply the MBX correction to proposals that pass. |
| `MBXVolumeDelayedAcceptance` | `false` | Isotropic volume moves use a direct MBX acceptance test by default. Enable both delayed-acceptance flags to screen them with the classical force field. |
| `MBXCBMCBlockLength` | `0` | A positive value groups that many attempted molecular moves into one proposal with a full-energy correction at the endpoint. |
| `MBXReuseStateEnergy` | `true` | Reuse full or reference energies of a matching configuration. |
| `MBXGPUCO2ESP` | `false` | Use Ewald summation with prolates (ESP) for scalar CO₂ electrostatics in a rigid, charged framework. The default uses the configured PME operator. |
| `MBXUseGPUPME` | `false` | Enable device PME for supported guest calculations. |

Build the standalone [CUDA companion](../src/raspakit/mbx/gpu-pme/README.md) with ESP support. The option is available in Monte Carlo for a single rigid MBX `co2` or `co2cm590` component. It uses the same Coulomb split for guest electrostatics, the framework field and mutual induction. Enable `UseMBX`, `MBXUseGPUPME`, `MBXCacheFrameworkField`, `MBXMutualInduction` and the solver for the selected model (molecular PCG for standard `co2`, native CG for `co2cm590`), and set `MBX_GPU_ELECTROSTATICS=1` and `MBX_GPU_FRAMEWORK_FIELD=1`. Change the operator when starting from coordinates. Read v16 binary checkpoints with the branch that wrote them because the laboratory and upstream v16 layouts differ. ESP forces and virials are unavailable. [ESP method](https://doi.org/10.1038/s41467-026-73232-8)

A binary continuation retains the sampled potential, PME parameters and dipole solver. Specify the intended device on continuation. Archived molecular PCG and supported GPU cache paths can inherit their saved GPU setting. To change the dipole solver, start from saved coordinates. [Restart and cache settings](mbx-cbmc-block.md#input-options)

The flexible-water GPU path supports pure MB-pol water up to 512 molecules, an orthorhombic cell and order-6 PME. Set `MBX_GPU_ELECTROSTATICS=1`. Changing O–H lengths or the H–O–H angle changes the charge sites and the molecular preconditioner. The full intermolecular polarization field is updated at every solve. PCG tests the squared residual against `dipole_tolerance`. [Flexible W512 inputs and solver settings](../examples/raspa3_mbx/10_flexible_water512/README.md)

## Additional CUDA options

The following `Systems[]` options default to `false`.

| Option | Effect |
|---|---|
| `MBXGPUPrelayoutInfluence` | Store the symmetrized reciprocal influence in cuFFT order for rigid water or CO₂. |
| `MBXGPUWaterDampingTable` | Cache homogeneous water-site damping factors for the permanent field. |
| `MBXGPUCO2PairTensorReuse` | Reuse unchanged real-space dipole tensors in rigid framework `co2cm590` with native CG. |
| `MBXGPUCO2PermanentPairReuse` | Also reuse unchanged permanent-field coefficients. Requires `MBXGPUCO2PairTensorReuse`. |
| `MBXGPUCBMCInlineRotations` | Pass host-drawn rotations to the GPU as kernel arguments. Requires parallel rigid CO₂ CBMC, GPU trial geometry and GPU trial energies. Repeat the flag in the input on binary continuation. |
| `MBXGPUPackedTermResults` | Combine short-range dimer and dispersion transfers. Water also transfers changed trimer energies. Rigid CO₂ requires local monomer energy, inactive three-body and disabled four-body terms. |

`MBXGPUInductionGraph` can capture native CG iterations for `co2cm590` with the default polling interval of zero. Checkpoint version 19 records the four electrostatic reuse options. Experimental v18 archives require a coordinate restart.

The flexible NPT example defaults to direct volume acceptance. Its molecular PCG setting uses an MBX squared residual tolerance of `1e-22`.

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
| `RASPA_MBX_GPU_DEVICE` | Automatic | Select `metal`, `cuda` or `opencl` for the RASPA device backend, subject to build and hardware support. |

Set `RASPA_MBX_CACHE_STATS=1` for energy, cache-hit and fallback counters, `MBX_DISPERSION_STATS=1` for dispersion reuse, or `MBX_GPU_PME_REUSE_STATS=1` for standalone CUDA mesh and transfer counters. [Supported devices and example launch settings](../src/raspakit/mbx/gpu-pme/README.md#run)

## Build options

`BUILD_MBX`, `BUILD_MBX_GPU_PME`, `RASPA_USE_SYSTEM_MBX` and `BUILD_TESTING_MBX` default to `OFF`. Enable `BUILD_MBX` for MBX support and `BUILD_MBX_GPU_PME` for the CUDA PME extension. The Linux x86-64 `raspa-mbx` preset selects an installed MBX library. [Installation and library selection](../INSTALLATION.md#optional-mbx-support)
