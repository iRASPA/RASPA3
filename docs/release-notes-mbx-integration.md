# RASPA3–MBX integration
\page mbx_integration RASPA3–MBX integration

The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group), Pusan National University, contributed the RASPA3 Monte Carlo interface to MBX and nested sampling for polarizable adsorbates. This branch includes [RASPA3 v3.1.0](https://github.com/iRASPA/RASPA3/releases/tag/v3.1.0) and was tested with the Paesani Lab’s [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0) at [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50).

[MBX input and execution options](mbx-options.md)

## Features

- **Rigid-molecule Monte Carlo.** Build with `BUILD_MBX=ON` and select MBX per system. The supplied Mg-MOF-74/CO₂ example uses fitted Lennard–Jones framework–guest parameters. A separate Mg–CO₂ Morse parameter set is also available. [Build](../INSTALLATION.md#optional-mbx-support) · [Examples](../examples/raspa3_mbx/README.md) · [Morse parameters](../calculations/MOF74-CO2/morse/force_field.json)
- **Polarization blocks in bulk fluids and adsorption.** Pure components and mixtures support fixed-length molecular blocks, full-system induction corrections, and optional waste-recycled energy and component loadings. Bulk NPT uses separate full-energy volume trials. Matching configurations can reuse their energies. In fixed frameworks, unchanged sites can also reuse their framework fields. [Input options and estimators](mbx-cbmc-block.md)
- **Binary-mixture 2D NVT + W.** Collect virtual insertion and deletion probabilities at fixed particle numbers and reconstruct relative macrostate probabilities from adjacent states. [CALF-20 example](../examples/advanced/2d_nvt_w_calf20/README.md) · [Chen and Lin](https://doi.org/10.1021/acs.langmuir.3c02466)

## Bug fixes

Bulk MBX volume moves apply the classical overlap check to both endpoints. Rigid MBX CBMC deletion and whole-molecule reinsertion now reject the move when the guest–guest overlap criterion gives the original configuration zero reverse proposal probability. [Regression test](../tests/mbx-tests/verify_cbmc_retrace_support.py)

See [Citation and credit](../README.md#citation-and-credit) for the integration manuscript and software references.

## Optional CUDA paths for Monte Carlo energy evaluations

Set these options in the corresponding `Systems[]` entry of `simulation.json`.

| Input | Fresh-run default | Scope |
|---|---|---|
| `MBXGPUWaterTrimers` | `false` | Evaluate changed MB-pol water trimers on the GPU with `MBXWaterTrimerCache`. |
| `MBXGPUInductionGraph` | `false` | Replay a molecular PCG iteration with CUDA Graphs for supported rigid bulk water or framework CO₂. |
| `MBXGPUInductionPollInterval` | `0` | Use the original host convergence checks (0), or check after one or two iterations (1 or 2). The final residual check still applies. |
| `MBXGPUCBMCBufferedTransfers` | `false` | Reuse buffers for rigid CO₂ trial scoring when `MBXGPUCBMCTrialEnergies` is enabled. |

Explicit electrostatic and dispersion PME meshes are set in the MBX settings file. [PME mesh settings](../src/raspakit/mbx/gpu-pme/README-grid.md)

A binary continuation inherits buffered GPU trial scoring when both options are omitted. Disabling GPU trial scoring also disables inherited buffering.


### Local energy updates for rigid water and CO₂

| `Systems[]` key | Default | Function |
|---|---|---|
| `MBXGPUInductionGraphReuse` | `false` | Reuse the molecular PCG CUDA Graph across supported CO₂ population changes. |
| `MBXWaterTrimerIncidentList` | `false` | Enumerate water trimers that contain the moved molecule. |
| `MBXGPUWaterTrimerParallelPIP` | `false` | Evaluate each changed water three-body polynomial cooperatively on the GPU. |
| `MBXGPUFusedDimerRows` | `false` | Evaluate the changed dimer row and reduce the full pair sum in two kernels. |
| `MBXGPUPackedTermResults` | `false` | Return water dimer, trimer and dispersion results in one GPU-to-host transfer. |
| `MBXGPUFrameworkPairDifference` | `false` | Evaluate rigid framework–CO₂ pair-energy changes on the GPU for translations and rotations. |
| `MBXGPUCBMCReusePacking` | `false` | Reuse framework data across rigid CO₂ CBMC trial evaluations. |
| `MBXGPUCBMCTrialGeometry` | `false` | Place rigid CO₂ trial sites on the GPU using rotations drawn on the host. |
| `MBXVolumeDelayedAcceptance` | `false` | Screen isotropic volume moves with the classical force field when `MBXDelayedAcceptance` is enabled. |
| `MBXLocalMonomerEnergy` | `false` | Reuse unchanged one-body energies and the accepted state for eligible rigid moves. |

Water trimer options use `MBXWaterTrimerCache` and the GPU polynomial requires `MBXGPUWaterTrimers`. Packed results require matching MBX and CUDA libraries. Fused dimer rows apply to the full-sum path with `MBXGPUIncrementalDimerSum` disabled. The existing `MBXGPUCO2Trimers` switch selects the updated CO₂ trimer kernel.

Set `MBXVolumeDelayedAcceptance: true` to reproduce the SG11 two-stage volume test, including on restart from a version 15 checkpoint. Version 16 stores this choice. The default tests volume moves directly on MBX.

A binary continuation inherits supported settings unless the input overrides them. Version 15 stores `MBXGPUPackedTermResults` separately. Reading an experimental v14 checkpoint leaves this option disabled unless explicitly enabled in the input.

### NPT sampling and output

| `Systems[]` option | Default | Effect |
|---|---|---|
| `MBXKeepCacheOnCheckpointWrite` | `false` | Keep the in-memory MBX energy cache when writing a binary checkpoint. A restart rebuilds the cache. |
| `MBXBufferedEnergyLog` | `false` | Buffer accepted-move energy rows when `PrintEnergyTerms` is enabled. |
| `MBXPerformanceSummary` | `true` for MBX Monte Carlo | Report production and full-run wall time, scalar energy evaluations, memo hits and separate gradient calls in text and JSON. |
| `MBXWriteProductionFrames` | `false` | Save the periodic cell and molecular coordinates every `PrintEvery` completed production cycles. Requires unblocked sampling. |

Frames are written to `production_frames/s<system>-c<cycle>.json`. With energy logging enabled, each frame records the byte offset through the last accepted-move row at that cycle.
