<h1 align="center">RASPA3–MBX</h1>

<p align="center">
  <img src="docs/images/mbx-bulk-water.png" alt="Bulk liquid water with 512 rigid MB-pol molecules" width="31%">
  &nbsp;&nbsp;
  <img src="docs/images/mbx-co2-mg-mof-74.png" alt="CO₂ in Mg-MOF-74 at 50 kPa, viewed along the c axis" width="31%">
  <br>
  <sub>Bulk water (MB-pol, NPT) &nbsp; · &nbsp; CO₂ in Mg-MOF-74 (GCMC)</sub>
</p>

<h4 align="center">Many-body potential simulations in RASPA3 with MBX.</h4>

<p align="center">
  Developed and maintained by the <a href="https://chung-research-group.github.io/"><b>Chung Research Group</b></a> at Pusan National University in collaboration with the <a href="https://www.uva.nl/en/profile/d.dubbeldam">University of Amsterdam</a> and the <a href="https://paesanigroup.ucsd.edu/">University of California, San Diego</a>.
</p>

<p align="center">
  <a href="https://iraspa.github.io/RASPA3/"><img alt="Documentation" src="https://img.shields.io/badge/RASPA3-documentation-blue"></a>
  <a href="https://github.com/paesanilab/MBX/releases/tag/v1.4.0"><img alt="MBX v1.4.0" src="https://img.shields.io/badge/MBX-v1.4.0-teal"></a>
  <a href="src/raspakit/mbx/gpu-pme/README.md"><img alt="CUDA GPUs" src="https://img.shields.io/badge/CUDA-RTX%204090%20%7C%20RTX%206000%20%7C%20A100%20%7C%20H200-76B900"></a>
  <a href="LICENSE.md"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green"></a>
</p>

<p align="center">
  <a href="#highlights">Highlights</a> •
  <a href="#building">Building</a> •
  <a href="#examples">Examples</a> •
  <a href="#documentation">Documentation</a> •
  <a href="#authors">Authors</a> •
  <a href="#citing">Citing</a>
</p>

---

## Highlights

- **Data-driven many-body potentials:** Native [MBX](https://github.com/paesanilab/MBX) (MB-pol, MB-nrg) support across `NVT`, `NPT`, `GCMC`, `Widom`, `TMMC`, `EnergyEvaluation`, and `Minimization`.
- **Porous materials & bulk fluids:** Applicable to rigid and flexible nanoporous frameworks (orthorhombic, monoclinic, hexagonal, and triclinic cells) as well as bulk molecular phases.
- **Accelerated Monte Carlo sampling:** Two-stage delayed acceptance, nested polarization blocks, 3D energy-biased insertions (`UseEnergyBias`), and hybrid Monte Carlo (`HybridMC`).
- **CPU & CUDA GPU execution:** Automatic execution planning (`MBXAcceleration: "Auto"` / `"AutoTune"`) with optional CUDA GPU-PME and ESP electrostatics (`sm_80`, `sm_89`, `sm_90`).

## Building

CMake automatically fetches and compiles [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0) with the same compiler and C++ runtime during the build (or pass `-DMBX_ROOT=/path/to/mbx` to link an existing MBX installation).

**macOS (Apple Silicon & Intel, Conda):**

```bash
git clone https://github.com/Chung-Research-Group/RASPA3-MBX.git
cd RASPA3-MBX
conda env create -f env-mbx-macos.yml
conda activate raspa3-mbx
cmake --preset raspa-mbx-macos
cmake --build build-mbx-app --target raspa3 --parallel 4
```

**Linux (x86-64, Conda):**

```bash
git clone https://github.com/Chung-Research-Group/RASPA3-MBX.git
cd RASPA3-MBX
conda env create -f env-mbx.yml
conda activate raspa3-mbx
cmake --preset raspa-mbx
cmake --build build-mbx-app --target raspa3 --parallel 4
```

- **macOS (Homebrew) & detailed CPU build options:** [INSTALLATION.md](INSTALLATION.md#optional-mbx-support)
- **CUDA GPU acceleration (`BUILD_MBX_GPU_PME=ON`, Linux):** [src/raspakit/mbx/gpu-pme/README.md](src/raspakit/mbx/gpu-pme/README.md) — validated on **NVIDIA RTX 4090, RTX 6000, A100, and H200** GPUs.

## Examples

For **Xe/Kr adsorption in HKUST-1**, see the [PHAST GCMC example](examples/advanced/9_phast_xe_kr/README.md).
It supports mutual induction and [PHAST-MBD dispersion with optional CUDA acceleration](examples/advanced/9_phast_xe_kr/README.md#phast-mbd-and-cuda) in classical and MBX-enabled builds.

Enable MBX in `simulation.json` by setting `"UseMBX": true` and `"MBXSettingsFile": "mbx.json"` under `Systems[]`:

```bash
RASPA3_EXECUTABLE="$PWD/build-mbx-app/app/raspa3" examples/raspa3_mbx/6_gcmc_co2_mg_mof74/run.sh
```

| Category | Workflows in [`examples/raspa3_mbx/`](examples/raspa3_mbx/README.md) |
| --- | --- |
| **Gas Adsorption (GCMC & Widom)** | [`6_gcmc_co2_mg_mof74`](examples/raspa3_mbx/6_gcmc_co2_mg_mof74/) (Mg-MOF-74) · [`7_gcmc_co2_irmof1`](examples/raspa3_mbx/7_gcmc_co2_irmof1/) (IRMOF-1, rigid & flexible) · [`4_gcmc_co2_adsorption`](examples/raspa3_mbx/4_gcmc_co2_adsorption/) (MFI) · [`2_widom_zero_loading_qst`](examples/raspa3_mbx/2_widom_zero_loading_qst/) (zero-loading heat of adsorption) |
| **Bulk Liquid Water (MB-pol)** | [`5_water_npt`](examples/raspa3_mbx/5_water_npt/) (rigid `NPT`) · [`10_flexible_water512`](examples/raspa3_mbx/10_flexible_water512/) (512 flexible `NVT` / CUDA `NPT`) |
| **CUDA GPU Benchmarks** | [`8_gpu_water512`](examples/raspa3_mbx/8_gpu_water512/) (512 rigid MB-pol `NVT`) · [`9_gpu_co2_mg_mof74`](examples/raspa3_mbx/9_gpu_co2_mg_mof74/) (495 CO₂ in Mg-MOF-74 `GCMC`) |
| **Diagnostics & Utilities** | [`1_energy_logging_and_restarts`](examples/raspa3_mbx/1_energy_logging_and_restarts/) · [`3_snapshot_energy_evaluation`](examples/raspa3_mbx/3_snapshot_energy_evaluation/) · [`cartesian_hessian`](examples/raspa3_mbx/cartesian_hessian/) |

## Documentation

- [Example walkthroughs and framework setup guide](examples/raspa3_mbx/README.md)
- [MBX options and GPU acceleration (`Auto` / `AutoTune`)](docs/mbx-options.md)
- [Energy-biased insertions and flexible-framework MBX](docs/energy-bias-insertion.md)
- [Joint HMC and framework sampling](docs/mbx-joint-hmc.md)
- [Binary ParallelTMMC on Linux and the two-tracer regression](docs/joint-parallel-tmmc.md)
- [Nested MC blocks and local caching](docs/mbx-cbmc-block.md)
- [Supported MBX models](docs/mbx-models.md)
- [RASPA3 manual](https://iraspa.github.io/RASPA3/)

## Authors

Yu Chen, Pusan National University<br>
Muhammad Hassan, Pusan National University<br>
Ethan F. Bull-Vulpe, University of California, San Diego<br>
Youri A. Ran, University of Amsterdam<br>
Suman Saha, University of California, San Diego<br>
David Dubbeldam, University of Amsterdam<br>
Francesco Paesani, University of California, San Diego<br>
Yongchul G. Chung, Pusan National University

<a id="citation-and-credit"></a>

## Citing

- **RASPA3–MBX:** Y. Chen, M. Hassan, E. F. Bull-Vulpe, Y. A. Ran, S. Saha, D. Dubbeldam, F. Paesani, and Y. G. Chung, _"Efficient Monte Carlo Sampling of Many-Body Molecular Interactions across Thermodynamic Ensembles"_ (manuscript in preparation)
- **RASPA3:** Y. A. Ran, S. Sharma, S. R. G. Balestra, Z. Li, S. Calero, T. J. H. Vlugt, R. Q. Snurr, and D. Dubbeldam, _"RASPA3: A Monte Carlo code for computing adsorption and diffusion in nanoporous materials and thermodynamics properties of fluids"_, **2024**, *J. Chem. Phys.*, 161, 114106, [DOI](https://doi.org/10.1063/5.0226249)
- **MBX:** M. Riera, C. Knight, E. F. Bull-Vulpe, X. Zhu, H. Agnew, D. G. A. Smith, A. C. Simmonett, and F. Paesani, _"MBX: A many-body energy and force calculator for data-driven many-body simulations"_, **2023**, *J. Chem. Phys.*, 159, 054802, [DOI](https://doi.org/10.1063/5.0156036)
- **ESP electrostatics (when using `ESP`):** J. Liang, L. Lu, A. Barnett, L. Greengard, and S. Jiang, _"Accelerating molecular dynamics simulations using fast Ewald summation with prolates"_, **2026**, *Nat. Commun.*, 17, 6681, [DOI](https://doi.org/10.1038/s41467-026-73232-8)

## License

Copyright (c) 2026 Yongchul G. Chung, David Dubbeldam, and Francesco Paesani. Distributed under the [MIT License](LICENSE.md). MBX is distributed under its own [license](https://github.com/paesanilab/MBX/blob/v1.4.0/LICENSE).
