# MBX Simulation Examples

Each directory is a self-contained workflow containing `simulation.json`, `mbx.json`, classical screening parameters (`force_field.json`), molecule definitions, and `./run.sh`.

## Quick Start

Copy an example directory to a scratch location and run `./run.sh` with your [MBX-enabled `raspa3` binary](../../README.md#building):

```bash
cp -r examples/raspa3_mbx/6_gcmc_co2_mg_mof74 /tmp/co2_mg_mof74
cd /tmp/co2_mg_mof74
RASPA3_EXECUTABLE=/absolute/path/to/raspa3 ./run.sh
```

Or launch directly from `examples/raspa3_mbx/`:

```bash
RASPA3_EXECUTABLE=/absolute/path/to/raspa3 ./run-example.sh 5_water_npt
```

> **Note:** Default decks run short functional checks. Examples `5_water_npt` and `6_gcmc_co2_mg_mof74` also provide longer manuscript production decks (`cp simulation.production.json simulation.json` before running).

---

## 1. Gas Adsorption in Porous Frameworks

| Directory | System & Ensemble | Key Features |
| --- | --- | --- |
| [`6_gcmc_co2_mg_mof74/`](6_gcmc_co2_mg_mof74/) | $\mathrm{CO_2}$ in Mg-MOF-74 (`GCMC`) | CBMC insertion/deletion/reinsertion with fitted open-metal-site LJ parameters (includes `simulation.production.json`) |
| [`7_gcmc_co2_irmof1/`](7_gcmc_co2_irmof1/) | $\mathrm{CO_2}$ in IRMOF-1 (`GCMC`) | Generic UFF (`force_field.json`) or DREIDING (`force_field.dreiding.json`) parameters; also includes flexible-framework `HybridMC` + energy-biased insertion (`simulation_flexible_energy_bias.json`) |
| [`4_gcmc_co2_adsorption/`](4_gcmc_co2_adsorption/) | $\mathrm{CO_2}$ in all-silica MFI (`GCMC`) | Conventional insertion and deletion with cached rigid-framework fields |
| [`2_widom_zero_loading_qst/`](2_widom_zero_loading_qst/) | $\mathrm{CO_2}$ in MFI (`Widom`) | Zero-loading isosteric heat of adsorption ($Q_{\mathrm{st}}^0$) |

## 2. Bulk Liquid Water (Rigid & Flexible MB-pol)

| Directory | System & Ensemble | Key Features |
| --- | --- | --- |
| [`5_water_npt/`](5_water_npt/) | Rigid MB-pol water (`NPT`) | Isotropic volume moves and full MB-pol energies (includes `simulation.production.json`) |
| [`10_flexible_water512/`](10_flexible_water512/) | 512 flexible MB-pol waters (`NVT` / CUDA `NPT`) | Internal atomic displacements and monomer deformation; includes `prepare_gpu_npt.py` to generate PME or ESP CUDA `NPT` decks |

To generate a CUDA-accelerated `NPT` input (PME or ESP, with optional `--auto`) from `10_flexible_water512`:

```bash
python3 examples/raspa3_mbx/10_flexible_water512/prepare_gpu_npt.py /tmp/w512_esp --preset esp --auto
```

## 3. CUDA GPU-Accelerated Benchmarks

Requires the [CUDA GPU-PME / ESP companion build](../../src/raspakit/mbx/gpu-pme/README.md) (`BUILD_MBX_GPU_PME=ON`). Validated on **NVIDIA RTX 4090, RTX 6000, A100, and H200** GPUs (`sm_80`, `sm_89`, `sm_90`).

| Directory | System & Ensemble | Key Features |
| --- | --- | --- |
| [`8_gpu_water512/`](8_gpu_water512/) | 512 rigid MB-pol waters (`NVT`, 298 K) | Full CUDA guest electrostatics (`MBX_GPU_ELECTROSTATICS=1`), energy-only dispersion, and 5-move polarization blocks |
| [`9_gpu_co2_mg_mof74/`](9_gpu_co2_mg_mof74/) | 495 $\mathrm{CO_2}$ in Mg-MOF-74 (`GCMC`, 298 K, 100 kPa) | Full CUDA guest electrostatics, GPU framework-field interpolation (`MBX_GPU_FRAMEWORK_FIELD=1`), and 20-move blocks |

## 4. Diagnostics, Restarts & Utilities

| Directory | Purpose |
| --- | --- |
| [`1_energy_logging_and_restarts/`](1_energy_logging_and_restarts/) | Per-move MBX energy decomposition (`PrintEnergyTerms`) and coordinate restarts (`CO2` in MFI) |
| [`3_snapshot_energy_evaluation/`](3_snapshot_energy_evaluation/) | Single-point MBX energy breakdown (`EnergyEvaluation`) on a saved configuration |
| [`cartesian_hessian/`](cartesian_hessian/) | Finite-difference Cartesian Hessian evaluation via the MBX C++/Python gradient bridge |

---

<a id="using-mbx-with-any-rigid-framework"></a>

## Using MBX with Any Rigid Framework (GCMC / TMMC)

MBX adsorption simulations (CPU and CUDA) are not restricted to the example frameworks above. Any porous crystal CIF (e.g., from the CoRE MOF Database or IZA zeolites) works when four conditions are met:

1. **Framework geometry (any crystal system):** Orthorhombic, monoclinic, hexagonal, and general **triclinic** cells are supported by both CPU and CUDA adsorption kernels (RASPA3 automatically aligns CIF lattice vectors into the required upper-triangular orientation). Cached-field and CUDA framework-field kernels require a rigid framework, whereas CPU MBX also supports live flexible frameworks via `"FrameworkType": "Flexible"` and `HybridMC` (see [`docs/energy-bias-insertion.md`](../../docs/energy-bias-insertion.md)) or fixed-cell UFF host sampling (`MBXFrameworkTopology`).
2. **Minimum-image supercell ($h_k > 2 r_c$):** Every perpendicular cell width must exceed twice the largest active real-space / many-body cutoff. Set `"NumberOfUnitCells": "auto"` (which automatically checks both `force_field.json` and `mbx.json` cutoffs) or specify `[nx, ny, nz]` explicitly.
3. **Host–guest & screening `force_field.json`:** MBX evaluates guest–guest many-body interactions, permanent electrostatics, and mutual induction, while `force_field.json` (`Lennard-Jones` or `Morse`) supplies framework–guest vdW interactions and classical CBMC / delayed-acceptance screening. Use generic UFF/DREIDING rules (template: [`7_gcmc_co2_irmof1/`](7_gcmc_co2_irmof1/)) or fitted parameters (template: [`6_gcmc_co2_mg_mof74/`](6_gcmc_co2_mg_mof74/)).
4. **Framework partial charges:** Provide atomic charges in the CIF (`"UseChargesFrom": "CIF_File"`) or in `force_field.json` (`"UseChargesFrom": "PseudoAtoms"`), with `"ChargeMethod": "Ewald"`.

### Minimal CUDA GCMC / TMMC `Systems[0]` Template

Export `MBX_GPU_ELECTROSTATICS=1` and `MBX_GPU_FRAMEWORK_FIELD=1`, place `<YOUR_MOF>.cif`, `force_field.json`, `mbx.json`, and `<guest>.json` in the run directory, and add:

```json
{
  "Type": "Framework",
  "Name": "YOUR_MOF",
  "NumberOfUnitCells": "auto",
  "UseChargesFrom": "CIF_File",
  "ChargeMethod": "Ewald",
  "ExternalTemperature": 298.0,
  "ExternalPressure": 100000.0,
  "UseMBX": true,
  "MBXSettingsFile": "mbx.json",
  "MBXAcceleration": "Auto",
  "MBXDevice": "CUDA",
  "MBXElectrostatics": "PME"
}
```

### CUDA Acceleration Coverage by Adsorbate

| Adsorbate in Rigid Framework | Stage-1 Classical CBMC Trial Scoring | Stage-2 MBX Many-Body & Electrostatics on CUDA |
| --- | --- | --- |
| **Single-component rigid `co2` / `co2cm590`** | GPU (`MBXGPUCBMCTrialEnergies`, `MBXGPUFrameworkPairDifference`)\* | Dedicated full CUDA solver (`PME` or `ESP`), GPU framework-field interpolation, molecular PCG/CG with graph reuse, GPU 2B/3B clusters, GPU reciprocal dispersion |
| **Single-component rigid `h2o` (MB-pol)** | GPU (3-site physical O,H,H)\* | Dedicated full CUDA solver (`PME`), GPU framework-field interpolation, molecular PCG/CG, GPU 2B/3B (`MBXGPUWaterTrimers`), GPU reciprocal dispersion |
| **Other single-component rigid MBX guests** (`ar`, `he`, `h2`, `ch4`, `nh3`, `n2o5`, …) | GPU for 1–3 atomic sites (`ar`, `he`, `h2`); CPU fallback for 4+ sites (`ch4`, `nh3`, `n2o5`)\* | `Auto`: CPU native MBX + GPU reciprocal PME & dispersion. Optional: add `"MBXGPUGeneratedPIPs": true`, `"MBXPolarizationSolver": "MolecularPCG"`, `"MBXGPUMixedDipoleField": true` |
| **Multi-component mixtures** (e.g., $\mathrm{CO_2 + H_2O}$) | GPU per eligible 1–3 site rigid species; CPU for others\* | Manual mixture CUDA preset (`MBXMixtureClusterCache`, `MBXGPUGeneratedPIPs`, `MBXPolarizationSolver: "MolecularPCG"`, `MBXGPUMixedDipoleField`) + GPU reciprocal PME & dispersion ([details](../../docs/mbx-options.md#molecular-pcg-and-mixed-species)) |

\* *GPU CBMC trial scoring requires $\le 256$ pseudo-atom types, truncated or shifted `Lennard-Jones`/`Morse`/disabled pairs, Ewald charges, and no external field or interpolation grid; systems outside these bounds automatically fall back to CPU CBMC trial scoring without interrupting GPU MBX evaluations.*

---

## Common Input Notes

- **Monomer & site order:** MBX identifiers and atom ordering are case-sensitive (`co2`: `C, O, O`; `h2o`: `O, H, H`; MBX constructs the water virtual M-site internally).
- **State-energy reuse:** `MBXReuseStateEnergy` defaults to `true`. Set `"MBXReuseStateEnergy": false` in `Systems[]` to force a fresh evaluation on every request ([details](../../docs/mbx-cbmc-block.md#reusing-the-energy-of-a-known-configuration)).
- **PME overrides:** `MBXEwaldAlphaElectrostatics`, `MBXGridDensityElectrostatics`, `MBXSplineOrderElectrostatics`, `MBXEwaldAlphaDispersion`, `MBXGridDensityDispersion`, and `MBXSplineOrderDispersion` in `Systems[]` override `mbx.json` ([option reference](../../docs/mbx-options.md)).

## Verify directory portability

Run all self-contained CPU functional checks in isolated temporary directories from the repository root:

```bash
python3 tests/run_mbx_examples.py --source . --executable /absolute/path/to/raspa3 \
  --output /absolute/path/to/new-example-checks
```
