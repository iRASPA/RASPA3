# RASPA3–MBX

RASPA3–MBX uses many-body potentials from the Paesani Lab’s [MBX](https://github.com/paesanilab/MBX) library for Monte Carlo simulations of rigid molecules in bulk fluids and porous materials. The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group) at Pusan National University contributed the interface and the nested Monte Carlo implementation for polarizable adsorbates. This branch integrates [RASPA3 v3.1.0](https://github.com/iRASPA/RASPA3/releases/tag/v3.1.0) and was tested with [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0).

[Installation](#building) · [Examples](examples/raspa3_mbx/README.md) · [Release notes](docs/release-notes-mbx-integration.md) · [Citation](#citation-and-credit)

<a id="build-the-audited-public-mbx-dependency"></a>

## Building

On Linux x86-64, clone the integration branch and activate its Conda environment:

```bash
git clone --branch mbx-integration https://github.com/Chung-Research-Group/RASPA3-MBX.git
cd RASPA3-MBX
conda env create -f env-mbx.yml
conda activate raspa3-mbx
```

[Install MBX in this environment](INSTALLATION.md#optional-mbx-support), then build RASPA3:

```bash
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cmake --preset raspa-mbx -DMBX_ROOT="$CONDA_PREFIX"
cmake --build build-mbx-app --target raspa3 --parallel 4
```

For a classical force-field build, use the `raspa-classical` preset and the `build-classical` directory. For a shared installation, see the [Lmod template](packaging/modulefiles/raspa3-mbx.lua.example).

## Running

From the repository root with the environment active, run the short CO₂ adsorption example in Mg-MOF-74 at 298 K and 1 kPa:

```bash
RASPA3_EXECUTABLE="$PWD/build-mbx-app/app/raspa3" examples/raspa3_mbx/6_gcmc_co2_mg_mof74/run.sh
```

The launcher reads the example’s `simulation.json` and writes results to its `output/` directory. In your own MC input, set `"UseMBX": true` and `"MBXSettingsFile": "mbx.json"` in the relevant `Systems` entry.

| Calculation | Where to start |
| --- | --- |
| CO₂ adsorption and bulk water | [Mg-MOF-74 GCMC with fitted Lennard–Jones parameters](examples/raspa3_mbx/6_gcmc_co2_mg_mof74/README.md) · [Mg–CO₂ Morse parameter set](calculations/MOF74-CO2/morse/force_field.json) · [Water NPT](examples/raspa3_mbx/5_water_npt/README.md) |
| Polarizable adsorption in a rigid framework | [Framework-field caching, fixed-length nested MC, optional waste-recycling estimators and the induction-energy fraction](docs/mbx-cbmc-block.md) |
| Binary-mixture adsorption | [2D NVT + W in CALF-20](examples/advanced/2d_nvt_w_calf20/README.md) · [Transition-matrix MC particle-number windows](docs/manual/commands.md#joint-particle-number-windows-for-transition-matrix-monte-carlo) · [Macrostate probability reconstruction](mpd.ipynb) |
| Energy and restart analysis | [Widom insertion at zero loading, energy logs and single-point calculations](examples/raspa3_mbx/README.md) · [Coordinate and binary restarts](docs/manual/restart.md) |

For supported moves, ensembles and pressure-estimator limits, see the [MBX compatibility table](docs/mbx-upstream-sync.md#supported-mbx-moves-and-ensembles). The [RASPA3 manual](https://iraspa.github.io/RASPA3/) covers the underlying simulation package.

## Citation and credit

**RASPA3–MBX integration.** Yu Chen, Muhammad Hassan, Ethan F. Bull-Vulpe, Youri A. Ran, Suman Saha, David Dubbeldam, Francesco Paesani, and Yongchul G. Chung. “RASPA3–MBX: Monte Carlo with Many-Body Potentials for Bulk and Adsorbed Fluids.” Manuscript in preparation.

**Software.** Cite the original software papers and the potential used for your molecules. [Ran et al., RASPA3 (2024)](https://doi.org/10.1063/5.0226249) · [Riera et al., MBX (2023)](https://doi.org/10.1063/5.0156036) · [RASPA3 authors and contributors](https://github.com/iRASPA/RASPA3#authors)

**Sampling methods.** [Gelb, nested MC](https://doi.org/10.1063/1.1563597) · [Frenkel, waste recycling](https://doi.org/10.1073/pnas.0407950101) · [Delmas and Jourdain, estimator variance](https://doi.org/10.1239/jap/1261670681) · [Chen and Lin, binary-mixture NVT + W](https://doi.org/10.1021/acs.langmuir.3c02466)

## License

RASPA3–MBX is distributed under the [MIT License](LICENSE.md). MBX has its own [license](https://github.com/paesanilab/MBX/blob/v1.4.0/LICENSE).
