# Restart-files `RASPA`
\page restart Restart Files

## Writing restart-files

Regular Monte Carlo and thermodynamic-integration coordinate restart files are
automatically written and, by default, updated every 5000 completed cycles in
each stage. Set the top-level `"WriteRestartEvery"` value to choose another
interval; `0` disables periodic writes, while the drivers' existing initial and
final snapshots are still written. Consider the following Gibbs-ensemble simulation:
```json
{
  "SimulationType" : "MonteCarlo",
  "NumberOfProductionCycles" : 25000,
  "NumberOfInitializationCycles" : 10000,
  "PrintEvery" : 1000,
  "WriteRestartEvery" : 2000,

  "Systems" :
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 240.0,
      "ChargeMethod" : "Ewald",
      "GibbsVolumeMoveProbability" : 0.01
    },
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 240.0,
      "ChargeMethod" : "Ewald",
      "GibbsVolumeMoveProbability" : 0.01
    }
  ],

  "Components" :
  [
    {
      "Name" : "CO2",
      "MoleculeDefinition" : "example_definitions",
      "TranslationProbability" : 0.5,
      "RotationProbability" : 0.5,
      "ReinsertionProbability" : 0.5,
      "GibbsSwapCBMCProbability" : 1.0,
      "CreateNumberOfMolecules" : [256, 256]
    }
  ]
}
```
At the end of the simulation you will find in the `output`-directory the files
```
output/restart_240_0.s0.json
output/restart_240_0.s1.json
```


----------------------------------------------------------------------------------

## Using restart-files

To start from the saved (and hopefully equilibrated) positions, point each
system's `"RestartFileName"` at the corresponding file. Relative paths are
resolved from the directory containing `simulation.json`, so the files do not
need to be copied out of `output/`. Because a new run can overwrite those
paths, copy them to a separately named snapshot if they must be preserved.

The contents of the restart files look like
```
{
  "CO2": [
    [ 16.640068355882505, 9.764919807611305, 4.333198721377549 ],
    [ 17.15733718188185, 8.82872907970449, 4.75293778631024 ],
    [ 17.67460600788119, 7.892538351797674, 5.172676851242931 ],
    [ 3.815549021105568, 8.879311693833092, 17.616704775297364 ],
    [ 4.677375964586537, 8.549547910646638, 18.30132961182377 ],
    [ 5.539202908067507, 8.219784127460183, 18.985954448350178 ]
  ],
  "SimulationBox": {
    "angle-alpha": 90.0,
    "angle-beta": 90.0,
    "angle-gamma": 90.0,
    "length-a": 31.881622110825266,
    "length-b": 31.881622110825266,
    "length-c": 31.881622110825266
  }
}

```
So, the component-name as the key, and the value is an array of positions,
and information on the simulation-box (during NPT or Gibbs the box changes).
A file written by hand or by a converter may also hold `"Velocities"`: an object with, per component-name,
a velocity in Å/ps for every position, in the same order. Molecular dynamics starts the molecules read from
the file with these velocities; the restart-files `RASPA` writes hold positions only.
CO<sub>2</sub> molecules are usually modeled as `rigid` and implemented using quaternions.
```json
{
  "CriticalTemperature": 304.1282,
  "CriticalPressure": 7377300.0,
  "AcentricFactor": 0.22394,
  "pseudoAtoms": [
    ["O_co2", [0.0, 0.0, 1.149]],
    ["C_co2", [0.0, 0.0, 0.0]],
    ["O_co2", [0.0, 0.0, -1.149]]
  ]
}
```
The quaternions are computed from the positions using singular-value decompositions.
The advantage is that, even when the positions are input by hand and do not satisfy
the rigid constraints, an optimal mapping or best fit is obtained.
For output restart-files, reading these in, should result in the exact same
positions and energies.



```json
{
  "SimulationType" : "MonteCarlo",
  "NumberOfProductionCycles" : 25000,
  "NumberOfInitializationCycles" : 1000,
  "PrintEvery" : 1000,

  "Systems" :
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 240.0,
      "ChargeMethod" : "Ewald",
      "GibbsVolumeMoveProbability" : 0.01,
      "RestartFileName" : "output/restart_240_0.s0.json"
    },
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 240.0,
      "ChargeMethod" : "Ewald",
      "GibbsVolumeMoveProbability" : 0.01,
      "RestartFileName" : "output/restart_240_0.s1.json"
    }
  ],

  "Components" :
  [
    {
      "Name" : "CO2",
      "MoleculeDefinition" : "example_definitions",
      "TranslationProbability" : 0.5,
      "RotationProbability" : 0.5,
      "ReinsertionProbability" : 0.5,
      "GibbsSwapCBMCProbability" : 1.0,
      "CreateNumberOfMolecules" : [0, 0]
    }
  ]
}
```
Note because the positions are already equilibrated in this case, you can lower the amount of initialization cycles.
This is the main point of using restart-file. But if you use the files to run at different conditions (for example
a different temperature) you would still need a significant amount of initialization cycles.

The number of `CreateNumberOfMolecules` should be put to zero, since the molecules are read from the restart-files.
For a normal simulation, additional molecules may still be created on top of
the loaded coordinates. This can be useful for constructing high-density
systems. For a single-point energy calculation, additional random molecules would
change the snapshot and are therefore rejected, as described below.

----------------------------------------------------------------------------------

## Evaluating the energy of a coordinate snapshot

Use `"SimulationType": "EnergyEvaluation"` and set each system’s `RestartFileName` to a coordinate JSON file. Set `CreateNumberOfMolecules` to zero for each component and supply its coordinate array, even when empty. A box can read `SimulationBox` from the snapshot. A framework uses its CIF and replication factors and rejects a snapshot that also supplies `SimulationBox`. [Runnable input](../../examples/raspa3_mbx/3_snapshot_energy_evaluation/simulation.json)

The calculation prints the potential energy and writes `output/energy_evaluation.json` with the cell, molecule counts and RASPA energy terms in K. With MBX enabled, it also reports seven MBX terms in kcal/mol. The one-body term is excluded from the rigid-molecule interaction energy.

Coordinate JSON stores whole-molecule positions. Fractional molecules and flexible-framework coordinates require more information. Use a binary restart to resume a trajectory with its random-number state and statistics.

----------------------------------------------------------------------------------

## Using binary-restart-files

A binary restart restores the simulation state, including the random-number generator and running statistics. See the \ref mbx_extension "MBX extension manual", including the \ref mbx_cbmc_block "block settings", for options that can be overridden on continuation.

During the simulation a file named `restart_data.bin` is written out.
The option to continue from this file is
```json
{
  "RestartFromBinaryFile" : true
}
```
Note not everything can be recovered, like written pdb-movies.
The setting
```json
{
  "WriteBinaryRestartEvery" : 5000
}
```
controls how often the file is written out. The default is every 5000 cycles.

Binary restart files are version- and layout-sensitive. Use the same RASPA3-MBX
build (ideally the same commit) to resume them; compatibility with another
RASPA release or fork is not guaranteed. Coordinate JSON is more portable for
whole-molecule positions, but it does not preserve the complete simulation
state described above.

### Bond dipoles

Binary restarts preserve guest and framework definitions, the atom order
for mixed frameworks and the guest Ewald polarization setting. ParallelTMMC
and WHAM use the saved worker count unless you set `NumberOfThreads`
in the restart input. Each walker keeps
its accepted structure factors, electric fields and random stream.
Temporary phase tables and trial sums are rebuilt as needed.
With a mobile dipolar framework, WHAM and ParallelTMMC resume the host
and guest configuration of each walker together. To check a change of
worker count with both drivers, run
`python3 tests/check_bond_dipoles_reproducibility.py --mobile`.

For direct polarization, energy records store the contribution of each
source to each target separately from the total polarization energy.
When an older record lacks this breakdown, RASPA initializes the
accumulators to zero. Start a fresh production average if you need source
contributions for every sample.

When reading an older compatible record without dipoles, RASPA defaults
to empty definitions and omits the reciprocal guest field from direct
polarization. A binary restart continues the saved model. To add dipoles
to existing whole-molecule coordinates, start a run with revised definitions
and a coordinate restart. Re-equilibrate before collecting statistics.
Keep the original checkpoint if you may need to return to an older build.
