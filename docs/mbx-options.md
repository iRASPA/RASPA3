# MBX input and execution options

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
