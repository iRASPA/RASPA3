# MBX Monte Carlo examples

Each directory contains the full input for one calculation, including its launcher, force field, component definitions and any framework or snapshot. Use the [MBX-enabled build](../../README.md#building) with its runtime libraries.

| Example | Calculation |
| --- | --- |
| [1. Energy logging and restarts](1_energy_logging_and_restarts/) | Accepted-move energy decomposition and coordinate restarts for CO₂ in MFI |
| [2. Widom insertion](2_widom_zero_loading_qst/) | Isosteric heat of adsorption at zero loading |
| [3. Single-point energy](3_snapshot_energy_evaluation/) | Energy decomposition of a saved CO₂/MFI configuration |
| [4. CO₂ adsorption in MFI](4_gcmc_co2_adsorption/) | Grand canonical Monte Carlo with conventional insertion and deletion |
| [5. Liquid-water model](5_water_npt/) | Rigid MB-pol water with isotropic volume moves |
| [6. CO₂ adsorption in Mg-MOF-74](6_gcmc_co2_mg_mof74/) | GCMC with configurational-bias insertion, deletion and reinsertion |
| [7. CO₂ adsorption in IRMOF-1](7_gcmc_co2_irmof1/) | Generic UFF or DREIDING linker LJ parameters for a fixed MOF without open metal sites |
| [8. Bulk water with CUDA electrostatics](8_gpu_water512/) | 512 rigid MB-pol waters, NVT at 298 K, five attempted moves per polarization block |
| [9. CO₂ adsorption with CUDA electrostatics](9_gpu_co2_mg_mof74/) | Mg-MOF-74 at 100 kPa and 298 K, initially 495 CO₂ molecules, twenty attempted moves per block |
| [10. Flexible bulk water](10_flexible_water512/) | 512 flexible MB-pol waters, NVT at 298 K, single-atom displacements and full MBX energies |

Examples 8 and 9 require the [CUDA-enabled MBX build](../../src/raspakit/mbx/gpu-pme/). Each launcher enables full guest electrostatics, energy-only reciprocal dispersion and early state-energy lookup. Each input runs four production cycles from a supplied configuration. The water snapshot uses oxygen positions and orientations from the MBX 512-water LAMMPS example with the RASPA rigid geometry. The CO₂ snapshot is from the Mg-MOF-74 adsorption calculation.

## Run directly in an example

Copy the desired example to a fresh directory and run `./run.sh`. The launcher uses `raspa3` from `PATH` unless you set `RASPA3_EXECUTABLE`:

```sh
RASPA3_EXECUTABLE=/absolute/path/to/raspa3 ./run.sh
```

The launcher sets `RASPA_DIR` to the example directory and defaults `OMP_NUM_THREADS` to 1. From this parent directory, `./run-example.sh 5_water_npt` is also supported. MBX monomer names and site order are case-sensitive: `co2` uses C,O,O and `h2o` uses O,H,H.

## MBX options of the examples

The examples do not set `MBXReuseStateEnergy`. The reuse of state energies is thus on, which is the default. Set `"MBXReuseStateEnergy": false` in the `Systems` entry to get one MBX evaluation for each energy request. [Reuse rules](../../docs/mbx-cbmc-block.md#reusing-the-energy-of-a-known-configuration)

The PME settings of MBX are in the `mbx.json` file of each example. Six keys in the `Systems` entry of `simulation.json` can replace them: `MBXEwaldAlphaElectrostatics`, `MBXGridDensityElectrostatics`, `MBXSplineOrderElectrostatics`, `MBXEwaldAlphaDispersion`, `MBXGridDensityDispersion` and `MBXSplineOrderDispersion`. [Description of the keys](../../docs/manual/commands.md#force-field-definition)

## Short examples and longer calculations

The defaults are short functional runs. Examples 5 and 6 also include `simulation.production.json` from the [integration manuscript](../../README.md#citation-and-credit). In a fresh copy, select the longer input with `cp simulation.production.json simulation.json` before starting. Assess equilibration and statistical uncertainty for any physical estimate.

## Verify directory portability

From the repository root, run each short example in a separate, self-contained directory:

```sh
python tests/run_mbx_examples.py --source . --executable /absolute/path/to/raspa3 \
  --output /absolute/path/to/new-example-checks
```
