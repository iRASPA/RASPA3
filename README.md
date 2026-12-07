# RASPA3-MBX

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Upstream: iRASPA/RASPA3](https://img.shields.io/badge/upstream-iRASPA%2FRASPA3-2f80ed.svg)](https://github.com/iRASPA/RASPA3)
[![MBX: optional](https://img.shields.io/badge/MBX-optional-6f42c1.svg)](#building)

The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group) at Pusan National University
contributed this integration of the Paesani Lab's [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0)
into [RASPA3](https://github.com/iRASPA/RASPA3). The integration uses the MBX release commit [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50).
The classical RASPA3 build is also available. This branch supports Monte Carlo (MC)
sampling with MBX, Morse pair potentials, energy decomposition for accepted moves
and Widom test-particle insertions, coordinate restarts, and single-point energy
calculations for saved configurations.

The `mbx-integration` branch adds rigid-molecule sampling with MBX, nested Monte Carlo for polarizable adsorbates, and binary-mixture transition-matrix Monte Carlo (TMMC) to RASPA3.
The [standalone 2d-tmmc branch](https://github.com/Chung-Research-Group/RASPA3-MBX/tree/2d-tmmc)
provides the force-field implementation on the v3.0.30 release base. For the Linux
executable, start with the [branch installation guide](INSTALLATION.md). The version printed in simulation output identifies the upstream release. Record the fork commit (`git rev-parse HEAD`) alongside it to identify the MBX and TMMC code used.

## What this fork adds

| Capability | RASPA3-MBX behavior |
|---|---|
| Guest many-body interactions from MBX | Enabled per system with `"UseMBX": true` and an `MBXSettingsFile` |
| Rigid-framework MBX acceleration | For rigid CO₂, reuse the framework electrostatic potential on the particle-mesh Ewald (PME) grid. `MBXReuseFrameworkSiteFields` also reuses the framework potential and electric field at unchanged guest-site coordinates. In single-component grand canonical Monte Carlo (GCMC), `MBXCBMCBlockLength` sets the number of attempted moves under the reference potential before the Metropolis test for induction. `MBXBlockDuringEquilibration` applies the same procedure during equilibration. See [MBX block settings and supported moves](docs/mbx-cbmc-block.md). |
| Waste-recycling estimators | `MBXBlockWasteRecycling` estimates the mean number of adsorbed molecules and mean potential energy by weighting the initial and proposed configurations by their rejection and acceptance probabilities, respectively. The default is off. |
| Binary-mixture 2D NVT + W | At fixed molecule numbers (N₁, N₂), the [CALF-20 example](examples/advanced/2d_nvt_w_calf20/README.md) collects virtual insertion and deletion probabilities. The [notebook](mpd.ipynb) reconstructs the joint macrostate probability distribution from neighboring particle-number states. |
| Two-component TMMC | Set particle-number bounds for each component when sampling insertions and deletions using classical force fields or MBX with rigid molecules. See the [input reference](docs/manual/commands.md#joint-particle-number-windows-for-transition-matrix-monte-carlo). |
| Morse potential | The [Mg-MOF-74 Morse force field](calculations/MOF74-CO2/morse/force_field.json) specifies the short-range Mg–CO₂ pair interactions |
| Energy-term logs | Opt in with `PrintEnergyTerms: true` to write accepted moves to `output/energy_terms.s<id>.csv` and conventional Widom trials to `output/widom_energy_terms.s<id>.csv` |
| Isosteric heat of adsorption at zero loading | `ComputeZeroLoadingHeatOfAdsorption` estimates $Q_{\mathrm{st}}^{0}$ from Widom test-particle insertions at zero loading |
| Coordinate restart interval | Top-level `WriteRestartEvery` replaces the previous hard-coded interval of 5000 cycles |
| Single-point energy | `SimulationType: EnergyEvaluation` reads a coordinate-restart JSON, evaluates it once, and exits without a Monte Carlo move |
| Binary restart | Ordinary fixed-volume MC and joint TMMC can read supported pre-merge native checkpoints. The [SG migration guide](tools/sg-v3-restart/README.md) covers equilibration files from the pinned SG executable. |

The total potential energy used for Monte Carlo sampling with MBX is

```text
U = U_external-field + U_framework-guest-VDW + U_framework-tail + U_MBX
```

The interface converts MBX energies from kcal/mol to RASPA internal units (10 J/mol per unit).
An energy reported in K denotes energy divided by the Boltzmann constant.
For rigid molecules the MBX one-body energy is reported separately. The interaction energy
used in the acceptance criterion excludes this intramolecular contribution. See the
[energy-definition section](docs/mbx-upstream-sync.md#mbx-energy-definition)
before comparing results with another program.

## Supported MBX calculations

Monte Carlo sampling of rigid molecules with MBX supports the single-system `MonteCarlo` and
`MonteCarloTransitionMatrix` drivers. Supported state-changing moves include translation,
rotation, configurational-bias Monte Carlo (CBMC) reinsertion, conventional or CBMC insertion/deletion, and a
framework-free isotropic volume move without an external field. All guest components must be rigid, including for CBMC and `EnergyEvaluation`.
For TMMC use a fixed volume and a fixed host. The documented joint particle-number
windows support conventional and CBMC exchange of rigid guests.
See [component and system macrostate bounds](docs/manual/commands.md#joint-particle-number-windows-for-transition-matrix-monte-carlo).
Development branches also contain work on flexible guest molecules. This branch supports Widom test-particle insertions and single-point energy calculations (`EnergyEvaluation`).

The input reader rejects unported MBX combinations before starting a run. In
particular, do not enable MBX for molecular dynamics, minimization,
thermodynamic integration, CFCMC, Gibbs/reaction moves or
parallel-replica drivers, smart/gradient moves, anisotropic volume changes, or
flexible-framework volume changes. The full support matrix and pressure/virial
limitations are in
[Supported MC moves and ensembles](docs/mbx-upstream-sync.md#supported-mbx-moves-and-ensembles).

Classical RASPA3 calculations remain available by building with
`BUILD_MBX=OFF` or by leaving `UseMBX` false.

Known MBX monomers require database site order: `co2` is C,O,O and `h2o` is O,H,H.
The component definition and coordinate restart must use the same order; the
adapter does not sort atoms. Known definitions are checked using pseudo-atom
atomic numbers. Other monomers remain subject to the installed MBX model's
site count, order and supported interaction combinations.

The current maintenance and branch policy is in [Maintaining the MBX interface](docs/mbx-maintenance.md).
The archived synchronization report records earlier verification and must not
be read as the validation results for a new build.

## Building

The [installation guide](INSTALLATION.md) walks through cloning the right branch,
creating the compiler environment, building public MBX when needed, installing
the executable and checking it with a calculation.

| Linux x86-64 application | Configure preset | Build directory |
| --- | --- | --- |
| Rigid MBX and force-field calculations, including 2D-TMMC | `raspa-mbx` | `build-mbx-app` |
| Force-field calculations, including 2D-TMMC | `raspa-classical` | `build-classical` |

Both presets are available in a fresh checkout. For developer tests and the
optional AVX2 and server profiles, see [additional build profiles](INSTALLATION.md#additional-build-profiles).

### Use the executable from the build tree

RASPA3 reads a file named `simulation.json` from the current working directory;
it does not take the JSON path as a positional argument. Keep the Conda runtime
libraries active, enter the calculation directory, and run the executable:

```bash
conda activate raspa3-mbx
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

cd /path/to/calculation
/path/to/RASPA3-MBX/build-mbx-app/app/raspa3
```

Useful checks are:

```bash
raspa3 --help
raspa3 --opencl
```

The simulation writes its normal `output/`, restart, and other result files
relative to the calculation directory. An MBX settings path supplied in
`simulation.json` is also resolved relative to that input file.

### Install and expose RASPA3-MBX as a server module

For a shared server installation, install a tested build into a versioned
application directory. Do not expose only the build directory without its
matching Conda runtime libraries:

```bash
cmake --preset raspa-mbx
cmake --build build-mbx-app --target raspa3 --parallel 4
cmake --install build-mbx-app --component app --prefix /shared/apps/raspa3-mbx/REPLACE_WITH_VERSION
cmake --install build-mbx-app --component examples --prefix /shared/apps/raspa3-mbx/REPLACE_WITH_VERSION
```

An Lmod module template is provided at
[`packaging/modulefiles/raspa3-mbx.lua.example`](packaging/modulefiles/raspa3-mbx.lua.example).
Copy it into the server's module tree and edit its `root` and `deps` paths. The
module performs three required operations:

- adds the installed `bin` directory to `PATH`;
- adds the matching Conda `lib` directory to `LD_LIBRARY_PATH`;
- sets `RASPA_DIR` to the installation prefix for force-field lookup. Installed molecule definitions are available to copy from `$RASPA_DIR/share/raspa3/molecules`.

After the administrator installs the module file, users can run:

```bash
module load raspa3-mbx/REPLACE_WITH_VERSION
command -v raspa3
raspa3 --help

cd /path/to/calculation-containing-simulation.json
raspa3
```

For a single-process Slurm calculation, a minimal job body is:

```bash
module purge
module load raspa3-mbx/REPLACE_WITH_VERSION
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
srun --cpu-bind=cores raspa3
```

The module must refer to the same Conda dependency environment used when the
executable was linked. Without that library path, the system can select an
incompatible `libstdc++`, HDF5, OpenBLAS, or OpenMP library and fail before the
simulation starts.

### Classical build without MBX

On this branch, select the `raspa-classical` preset and follow the
[force-field build](INSTALLATION.md#build-and-install-raspa3).

## Running an MBX calculation

`raspa3` reads `simulation.json` from the current working directory.
[Self-contained MBX examples](examples/raspa3_mbx) include water NPT MC,
CO₂ adsorption in Mg-MOF-74 by GCMC, the isosteric heat of adsorption at zero loading from Widom test-particle insertions, energy logging,
coordinate restarts and single-point energy calculations. Every numbered directory
contains its own force field, molecular definition, MBX settings and any
framework or snapshot file. Each may be copied and run independently.

For example:

```bash
RASPA3_MBX_ROOT=/path/to/RASPA3-MBX
cd "$RASPA3_MBX_ROOT/examples/raspa3_mbx/5_water_npt"
RASPA3_EXECUTABLE="$RASPA3_MBX_ROOT/build-mbx-app/app/raspa3" ./run.sh
```

For adsorption, use `6_gcmc_co2_mg_mof74` instead. The default inputs are short
functional checks. Both directories also include a longer
`simulation.production.json` and instructions for selecting it in a fresh copy.

Add the following fields to a normal Monte Carlo input:

```json
{
  "SimulationType": "MonteCarlo",
  "WriteRestartEvery": 1000,
  "Systems": [
    {
      "UseMBX": true,
      "MBXSettingsFile": "mbx.json",
      "PrintEnergyTerms": true
    }
  ]
}
```

This fragment illustrates the RASPA3-MBX controls; a real input still needs the
normal system, force-field, component, temperature, pressure, and move fields.
Relative `MBXSettingsFile` paths are resolved from the directory containing
`simulation.json`.

### RASPA3-MBX input controls

| Input field | Location | Default | Meaning |
|---|---|---:|---|
| `UseMBX` | Per system | `false` | Use MBX for the supported guest-energy calculation |
| `MBXSettingsFile` | Per system | — | MBX JSON settings file; required when `UseMBX` is true |
| `PrintEnergyTerms` | Per system | `false` | Set true to write accepted-move and conventional-Widom diagnostic CSVs under `output/` |
| `ComputeZeroLoadingHeatOfAdsorption` | Per system | `false` | Accumulate and print (Q_{st}^0) from conventional Widom trials; requires zero guest loading, a positive `WidomProbability`, a rigid host/test component, and fixed volume |
| `WriteRestartEvery` | Top level | `5000` | Periodic coordinate-restart interval for regular MC and thermodynamic integration; `0` disables periodic writes |
| `SimulationType: EnergyEvaluation` | Top level | — | Evaluate a configuration once without changing it |

`WriteEnergyLog` remains a legacy alias for `PrintEnergyTerms`. Supplying both
with different values is an input error.

### Energy diagnostic CSVs

Energy diagnostic CSVs are disabled by default; set `PrintEnergyTerms` to
`true` when move/trial records are needed. Normal scientific summaries,
warnings, errors, and explicitly requested `EnergyEvaluation` results remain
available. Binary restarts that store the logging flag preserve its saved
value; older version-1 system archives without the flag resume with logging
disabled.

With logging enabled, a fresh run truncates `output/energy_terms.s<id>.csv`. A binary-resumed run
appends without duplicating the header. Each row represents an accepted move
and contains the move type, component, loading, total potential energy after acceptance, framework-guest
VDW and tail terms, the energy difference, and the acceptance factor. Classical
rows additionally contain guest-guest VDW, framework-guest and guest-guest
charge, and combined Ewald terms. MBX rows give the MBX contribution to the interaction energy plus its 2B, 3B, 4B, dispersion, permanent-electrostatic, and
induced-electrostatic terms. The raw MBX 1B diagnostic is not part of this
historical CSV schema.

Conventional Widom trials measure the insertion energy at fixed loading. When `PrintEnergyTerms` is enabled, each completed
test-particle insertion is instead written to
`output/widom_energy_terms.s<id>.csv`. Each row lists the actual loading `N`,
labels the hypothetical loading as `trial_N`, and contains the current and
hypothetical total energies, the hypothetical energy decomposition, insertion
energy `E_insert`, Widom/Rosenbluth `weight`, and `weighted_E_insert =
weight*E_insert`. Failed growths and blocked-pocket trials have zero statistical
weight but no well-defined complete energy decomposition, so they are not CSV
rows.

CSV rows are flushed independently of binary checkpoints. After an abrupt
crash, replaying moves from an older binary checkpoint can therefore duplicate
the CSV rows written after that checkpoint.

### Zero-loading heat of adsorption from Widom trials

Set `ComputeZeroLoadingHeatOfAdsorption` to `true` on a system and give the
rigid component a positive `WidomProbability`. Use a rigid host at fixed volume,
start with zero guest molecules, and do not enable insertion moves that can
change that loading. For example, the relevant parts of a single-component
input are:

```json
{
  "Systems": [
    {
      "ComputeZeroLoadingHeatOfAdsorption": true
    }
  ],
  "Components": [
    {
      "Name": "CO2",
      "CreateNumberOfMolecules": 0,
      "WidomProbability": 1.0
    }
  ]
}
```

RASPA reports block values, an average, and an uncertainty in K and kJ/mol using

```text
Qst^0 = kB*T - <weight * E_insert> / <weight>.
```

The run stops instead of silently relabeling a finite-loading result if any
guest molecule is present initially or appears during sampling. The current
estimator is intentionally restricted to a rigid host and rigid Widom
components at fixed volume; flexible adsorbates require an additional ideal-gas
intramolecular contribution, while flexible/NPT hosts require host-energy or
volume fluctuation terms.

## Evaluating a saved snapshot

Use `EnergyEvaluation` instead of forcing a zero-displacement translation:

```json
{
  "SimulationType": "EnergyEvaluation",
  "ForceField": ".",
  "Systems": [
    {
      "Type": "Framework",
      "Name": "Mg_MOF74_pacman",
      "NumberOfUnitCells": [2, 2, 5],
      "ExternalTemperature": 298.0,
      "ChargeMethod": "Ewald",
      "RestartFileName": "co2_snapshot.json",
      "UseMBX": true,
      "MBXSettingsFile": "mbx.json"
    }
  ],
  "Components": [
    {
      "Name": "co2",
      "MoleculeDefinition": ".",
      "CreateNumberOfMolecules": 0
    }
  ]
}
```

The program prints a human-readable decomposition to standard output and
writes `output/energy_evaluation.json`. The JSON contains the simulation box,
molecule counts, the RASPA energy decomposition in kelvin, and all seven raw
MBX terms in kcal/mol when MBX is enabled.

This mode reads lightweight coordinate-restart JSON, not a binary driver
checkpoint. It requires whole-molecule coordinates and rejects generated extra
molecules, CFCMC/fixed-lambda state, and ambiguous component mappings. For a
framework system, the framework coordinates and cell come from the configured
CIF; a coordinate snapshot containing `SimulationBox` is rejected because the
JSON does not contain matching framework coordinates. See
[restart and snapshot evaluation](docs/manual/restart.md#evaluating-the-energy-of-a-coordinate-snapshot)
for the full format and restrictions.

## Morse-potential inputs

Morse interactions are selected in `force_field.json`, for example:

```json
{
  "names": ["Mg", "Cco2"],
  "type": "morse",
  "parameters": [19.7068, 1.3677, 4.5000],
  "source": "Fit"
}
```

The [Morse parameter set for Mg-MOF-74](calculations/MOF74-CO2/morse/force_field.json) specifies explicit Mg–CO₂ pair potentials. Use the
direct CPU energy routes documented in the synchronization report; do not
assume that every interpolation or OpenCL path implements a Morse override.

## Testing

After configuring and building the [developer test profile](INSTALLATION.md#additional-build-profiles), run its suite with:

```bash
ctest --preset mbx-local
```

Run only the MBX and new diagnostic controls with:

```bash
ctest --preset mbx-local \
  -R '^(mbx_static_energy|mbx_energy_log|run_control|energy_evaluation)' \
  --output-on-failure
```

The combined branch validation on `e6659c5d` is recorded in the [hosted build and calculation results](https://github.com/Chung-Research-Group/RASPA3-MBX/actions/runs/44571393370). Earlier MBX-specific repair results are recorded in
[Maintained verification](docs/validation-current.md). Earlier synchronization
counts are preserved as historical evidence, not as this edition's results.

For the optional CBMC block and electrostatic cache controls, see [MBX CBMC blocks](docs/mbx-cbmc-block.md).

## Keeping the fork synchronized

The daily release check stages each new published stable release in
`sync-to-upstream/<tag>`. After validation with MBX enabled and disabled,
the job advances `main` and `mbx` together. The independent `2d-tmmc`
branch retains its release base. See the [release synchronization guide](docs/mbx-upstream-sync.md#published-release-synchronization-19-november-2026).

## Documentation

- [RASPA3-MBX synchronization and compatibility report](docs/mbx-upstream-sync.md)
- [Public MBX replacement and validation report](docs/mbx-public-migration.md)
- [Input-command reference](docs/manual/commands.md)
- [Coordinate and binary restarts](docs/manual/restart.md)
- [Full RASPA3 manual](docs/manual/manual.md)
- [Official upstream RASPA3 documentation](https://iraspa.github.io/RASPA3/)

## Citation and credit

For the RASPA3–MBX interface and its applications to fluid and adsorption simulations, cite the integration manuscript:

Yu Chen, Muhammad Hassan, Ethan F. Bull-Vulpe, Youri A. Ran, Suman Saha, David Dubbeldam, Francesco Paesani, and Yongchul G. Chung. “RASPA3–MBX: Monte Carlo with Many-Body Potentials for Bulk and Adsorbed Fluids.” Manuscript in preparation.

For the RASPA3 simulation package, cite:

Y. A. Ran, S. Sharma, S. R. G. Balestra, Z. Li, S. Calero, T. J. H. Vlugt,
R. Q. Snurr, and D. Dubbeldam, “RASPA3: A Monte Carlo code for computing
adsorption and diffusion in nanoporous materials and thermodynamics properties
of fluids,” *Journal of Chemical Physics* **161**, 114106 (2024),
[doi:10.1063/5.0226249](https://doi.org/10.1063/5.0226249).

Also cite the MBX/MB-nrg model papers appropriate to the species and parameter
set used by your `mbx.json`, including:

M. Riera, C. Knight, E. F. Bull-Vulpe, X. Zhu, H. Agnew, D. G. A. Smith,
A. C. Simmonett, and F. Paesani, “MBX: A many-body energy and force calculator
for data-driven many-body simulations,” *Journal of Chemical Physics* **159**,
054802 (2023),
[doi:10.1063/5.0156036](https://doi.org/10.1063/5.0156036).

For nested Monte Carlo, see [Gelb (2003)](https://doi.org/10.1063/1.1563597). For the waste-recycling estimator, see [Frenkel (2004)](https://doi.org/10.1073/pnas.0407950101) and [Delmas and Jourdain (2009)](https://doi.org/10.1239/jap/1261670681). For the binary-mixture 2D NVT + W method, see [Chen and Lin (2023)](https://doi.org/10.1021/acs.langmuir.3c02466).

RASPA3 authors and contributors remain credited in the upstream repository and
source history.

## License

RASPA3-MBX source code is distributed under the [MIT License](LICENSE.md).
MBX is a separately obtained dependency with separate licensing terms; this
repository does not relicense MBX.

# Authors

Drs. Youri Ran, University of Amsterdam<br>
Drs. Shrinjay Sharma, Delft University of Technology<br>
Dr. Salvador R.G. Balestra, Universidad Pablo de Olavide<br>
Drs. Zhao Li, Northwestern University<br>
Prof. Sofia Calero,  Eindhoven University of Technology<br>
Prof. Thijs Vlugt, Delft University of Technology<br>
Prof. Randall Q. Snurr, Northwestern University<br>
Dr. David Dubbeldam, University of Amsterdam

# Contributors

Olivier Marchand, equitable binning and site resolved density grid support<br>
Alvaro Vazquez Mayagoitia, Argonne National Lab, contribution to threading-implementation discussion<br>
Anserme, better README.md and packaging
Samiha Sharlin, canonical identity-switch move

# Citing RASPA3

For the RASPA3–MBX integration manuscript and the MBX reference, see [Citation and credit](#citation-and-credit).

Y.A. Ran, S. Sharma, S.R.G. Balestra, Z. Li, S. Calero, T.J.H. Vlugt, R.Q. Snurr, D. Dubbeldam, _"RASPA3: A Monte Carlo code for computing adsorption and diffusion in nanoporous materials and thermodynamics properties of fluids"_, **2024**, J. Chem. Phys., 161, 114106, [DOI](https://doi.org/10.1063/5.0226249)
