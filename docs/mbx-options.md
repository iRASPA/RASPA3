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
| `MBXElectrostatics` | `PME`, `ESP` (explicit request, checked against the model and solver) | `PME` |
| `MBXPolarizationSolver` | `Auto`, `Native`, `MolecularPCG` | `Auto` |
| `MBXLocalUpdates` | Enable eligible short-range updates | Follows `MBXCache` |
| `MBXCache` | `Auto` or `Off` for state and framework reuse defaults | `Auto` |

Enable the full scalar CUDA path with `MBX_GPU_ELECTROSTATICS=1`. For framework electrostatics also set `MBX_GPU_FRAMEWORK_FIELD=1`. Individual input flags override generated defaults, subject to the existing compatibility checks. Automatic selection leaves delayed acceptance, move probabilities, tolerances and energy logging under user control.

| Declared system | Eligible execution |
|---|---|
| Bulk water, fixed population | Water CUDA kernels, including 3B and molecular PCG. Flexible water can request ESP. |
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

New mixed backends save System archive v27. The reader accepts prior v24/v26 checkpoints. Use a coordinate restart to change the solver or polynomial backend. The optional generic solver and generated-polynomial hooks use ELF weak symbols. See [build and regression checks](../src/raspakit/mbx/gpu-pme/generated/README.md).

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
| `MBXMinimizationBoundary` | `"Periodic"` | Use the periodic box or select `"Cluster"` for isolated molecules at fixed cell. |
| `MinimizationAlgorithm` | `"Baker"` | Select `"LBFGS"` for a gradient-based MBX minimization. Required for a variable periodic cell, which minimizes U + PV at the hydrostatic `ExternalPressure` in Pa. |
| `MBXMinimizationGPUWater` | `false` | Periodic pure MB-pol water. Evaluate 3B energies, Cartesian gradients and virials on CUDA. |
| `MBXMinimizationGPUWaterDimer` | `false` | Evaluate periodic 2B water polynomials and derivatives on CUDA with the native dimer list. |
| `MBXMinimizationGPUWaterDispersion` | `false` | Compute real-space, mesh and self dispersion energies and derivatives on CUDA. Requires a sixth-order spline and even FFT dimensions. |
| `MBXMinimizationGPUWaterElectrostatics` | `false` | Compute permanent and induced electrostatic energies, gradients and virial for periodic water in an orthorhombic box. Native MBX handles tilted cells. |
| `MBXMinimizationMolecularPCG` | `false` | Precondition the CUDA minimization dipole solve with the current molecular blocks. Requires `MBXMinimizationGPUWaterElectrostatics`. |
| `MBXGPUInductionGeometryGuess` | `false` | Monte Carlo. Initialize molecular PCG from the current geometry and permanent field of rigid or flexible water. |
| `MBXGPUInductionWarmStart` | `false` | Use the last converged dipole correction only when the cached coordinates match the retained MC state. Solve the full trial system. |
| `MBXGPUInductionDeviceConvergence` | `false` | Test convergence on the GPU every iteration. Read progress after at most 11 iterations, then every two. Requires poll interval zero. |
| `MBXGPUInductionBlockCache` | `false` | Reuse each unchanged molecule's block-Jacobi inverse. |
| `MBXGPUWaterElectrostaticNeighborList` | `false` | Update the exact real-space cutoff adjacency for changed sites. Use the current charges. |
| `MBXGPUOptimizedPMEInterpolation` | `false` | Use a two-warp reduction to interpolate the water PME potential and field in FP64. |
| `MBXGPUWaterPMEFirst` | `false` | Submit reciprocal work first when `MBXGPUInductionStreamOverlap` is enabled. |
| `MBXGPUWaterPolarizableSitesOnly` | `false` | Skip zero-polarizability sites in the dipole tensor. Retain all permanent charges. |
| `MBXGPUWaterConcurrentPIP` | `false` | Run fused water dimer and trimer polynomials on separate streams. Requires packed results and GPU trimers. |
| `MBXGPUWaterPCGFusion` | `false` | Combine PCG updates with molecular preconditioning and, with stream overlap, field assembly with partial dot products. |
| `MBXGPUWaterDimerWarps` | `false` | Schedule four incident pairs per thread block. Requires fused dimer rows. |
| `MBXGPUWaterIncrementalField` | `false` | Reuse a real-space field row only when no changed site contributes in either geometry. Requires water pair tensor and permanent pair reuse. |
| `MBXGPUWaterESP` | `false` | Use Ewald summation with prolates for flexible water permanent electrostatics and mutual induction. See the W512 settings below. |
| `MBXGPUWaterPairTensorReuse` | `false` | Monte Carlo. Reuse real-space tensor coefficients only at unchanged water sites with matching damping parameters, cell and Ewald split. |
| `MBXGPUWaterPermanentPairReuse` | `false` | Reuse radial coefficients for the potential and permanent field, using current charges. Requires `MBXGPUWaterPairTensorReuse` and GPU water electrostatics. |
| `MBXWaterOneBodyDA` | `false` | Include the change in monomer energy in both delayed-acceptance tests for a flexible water bead move or H regrowth. Use zero classical bond and angle force constants to avoid counting deformation twice in the screen. |
| `MBXWaterCBMCSharedNeighbors` | `false` | Gather a common neighborhood and evaluate the old H contribution once per partial regrowth with more than one trial. |
| `MBXLocalMonomerEnergy` | `false` | Monte Carlo. Recompute the deformation energy of changed monomers and reuse the accepted coordinates for eligible delayed-acceptance trials. |
| `MBXMinimizationGPUWaterTrimer` | `false` | In fixed-cell minimization of three isolated MB-pol waters, evaluate the three-body polynomial energy and its Cartesian gradient on CUDA. The remaining terms use native MBX. Set this option again to use CUDA when resuming a minimization. |
| `MBXGPUFlexibleWaterPressureVirial` | `false` | Evaluate isotropic pressure from two GPU energy evaluations at fixed PME dimensions. An explicit electrostatic or dispersion grid, a strain that crosses a mesh or cutoff boundary, or a non-orthorhombic cell selects the native analytic molecular virial of the same Hamiltonian in the unstrained cell. Even with CPU trial energies, set `MBX_GPU_ELECTROSTATICS=1` (checked at startup) and use matching MBX and CUDA libraries with water electrostatics, dimer, trimer and dispersion support. Native MBX provides analytic forces and the pressure tensor. |
| `MBXMutualInduction` | `true` | Solve for mutually induced dipoles. Disabling this option selects a direct-polarization model. |
| `MBXDelayedAcceptance` | `true` | Screen eligible molecular moves with the classical force field and apply the MBX correction to proposals that pass. |
| `MBXVolumeDelayedAcceptance` | `false` | Isotropic volume moves use a direct MBX acceptance test by default. Enable both delayed-acceptance flags to screen them with the classical force field. |
| `MBXCBMCBlockLength` | `0` | A positive value groups that many attempted molecular moves into one proposal with a full-energy correction at the endpoint. |
| `MBXReuseStateEnergy` | `true` | Reuse full or reference energies of a matching configuration. |
| `MBXGPUCO2ESP` | `false` | Use Ewald summation with prolates (ESP) for scalar CO₂ electrostatics in a rigid, charged framework. The default uses the configured PME operator. |
| `MBXUseGPUPME` | `false` | Enable device PME for supported guest calculations. |

The seven water options from `MBXGPUWaterPMEFirst` through `MBXGPUWaterESP` require flexible bulk water MC with mutual induction, `MBXUseGPUPME`, `MBXGPUFlexibleWaterElectrostatics`, `MBXGPUInductionMolecularPCG` and `MBX_GPU_ELECTROSTATICS=1`.

**Flexible water.** The [matched W512 inputs](../examples/raspa3_mbx/10_flexible_water512/README.md#matched-water-electrostatics) select PME or ESP. Water ESP uses a fixed 20 × 20 × 20 mesh, splitting parameter 16.5, window width 6 and window parameter 14.5. It changes the numerical electrostatic energy, including the operator in the polarization solve. Dispersion retains its own PME grid. The settings were tested near a 25 Å box length with a 9 Å real-space cutoff. Each orthorhombic cell length must satisfy `16.5 L < 20 π r_c`. Check energy differences before applying this grid to a different system.

Water ESP also requires `MBXGPUFlexibleWaterPressureVirial`. The isotropic pressure calculation uses the same ESP settings in both strained cells. The run stops if the GPU operator or pressure calculation is unavailable. Analytic ESP forces are unsupported. Rebuild the CUDA companion together with RASPA3. Use coordinates to switch operators or to restart from experimental v25 archives. ESP checkpoints use v26 and retain the selected operator. PME without the new mixture options continues to write v24.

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
| `MBXGPUCBMCInlineRotations` | Pass host-drawn rotations to the GPU as kernel arguments. Requires parallel rigid CO₂ CBMC, GPU trial geometry and GPU trial energies. Repeat the flag in the input on binary continuation. |
| `MBXGPUPackedTermResults` | Combine short-range dimer and dispersion transfers. Water also transfers changed trimer energies. Rigid CO₂ requires local monomer energy, inactive three-body and disabled four-body terms. |

For flexible water, use the full GPU electrostatics path with molecular PCG and mutual induction for graph capture, stream overlap, polling controls, the damping table and the prearranged influence function. Repeat all requested runtime flags in the input on binary continuation. See the [flexible water options](../examples/raspa3_mbx/10_flexible_water512/README.md#optional-acceleration).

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
