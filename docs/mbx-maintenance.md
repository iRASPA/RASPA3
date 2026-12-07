# Maintaining the MBX interface

The [supported moves](mbx-upstream-sync.md#supported-mbx-moves-and-ensembles) and [block sampling guide](mbx-cbmc-block.md) describe the rigid-guest model. The [archived maintenance notes](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-maintenance.md) retain the branch history and original maintenance decisions.

<a id="retained-target-and-state-contract"></a>

## Potential energy for rigid-molecule Monte Carlo

Use the [full potential](mbx-upstream-sync.md#mbx-energy-definition) in the final acceptance test. Classical guest energies used to generate or screen CBMC trials enter through their proposal corrections. Insertion and deletion retain the reservoir, particle-number and Rosenbluth factors. In nested MC, the outer test accounts for the remaining induction energy.

Coordinates are in ångströms. The adapter reports seven MBX energy terms in kcal/mol: `[1B, 2B, 3B, 4B, dispersion, permanent-minus-bare-host, induction]`. `RunningEnergy` uses RASPA internal units. Supply `co2` sites in C,O,O order, `h2o` in O,H,H order and other monomers in their MBX model order.

## Optional MBX caches

- The fixed-charge framework PME grid supplies the reciprocal-space potential. The calculation adds the real-space Ewald term and evaluates the potential and electric field at the current guest sites, including virtual sites. Site-field reuse requires identical site coordinates. Full-target evaluations include the response of all guest induced dipoles. The framework-grid optimization requires built-in MBX parameters, density-selected PME grids, an X-aligned cell and perpendicular cell heights greater than twice the cutoff. Other inputs use explicit framework charges.
- Configuration-energy reuse is on by default. `System::mbxEnergy` looks for the configuration in a memo before it builds the MBX system. The key contains the component index of each molecule and, for each atom in intramolecular order, the pseudo-atom type and the exact coordinates. The cache checks the MBX settings, the cell, the framework, the component names and the cache settings, and erases the memo when one of them changes. The memo stores full and induction-free reference energies separately. Configurations that load separate monomer, nonbonded or connectivity parameter files use direct MBX evaluation. Set `RASPA_MBX_CACHE_STATS=1` to inspect the per-thread counters. To compare fixed configurations, use explicit framework charges and set `MBXReuseStateEnergy` to `false`. [Cache options and restart behavior](mbx-cbmc-block.md#reusing-the-energy-of-a-known-configuration)

### Rules for the memo of state energies

The memo is in `src/raspakit/mbx/energy.cpp`. The function `makeKey` makes the key of a configuration. The function `Cache::synchronize` compares the data that are the same for all configurations of a run, and erases the memo when they change. A reused energy is correct only if these three rules stay true:

1. Each input of the MBX energy is in the key or in the comparison of `Cache::synchronize`. The key contains the molecules. `Cache::synchronize` contains the system object, the MBX settings text, the cell, the positions and charges of the framework atoms, the bare-framework energy, the component names, the framework-cache setting and the GPU PME setting. The full potential and the reference potential have separate entries.
2. If you add data to `System` that change the MBX energy, add them to the key or to `Cache::synchronize` in the same change. Without this step, a changed input can return the energy of the old input.
3. The key describes only the RASPA input that `addSystemMonomers` and `addMonomer` give to MBX. Do not put data that MBX calculates into the key. RASPA can then make the key before it builds the MBX system.

MBX gets the component name as the monomer name and the pseudo-atom type index as the site name. The key contains the type index and the component index. `Cache::synchronize` compares the component names, because the key does not contain them. The memo is a `thread_local` object, thus each thread has its own memo and its own counters.

In a test, the default is on for a `System` object without a value of `mbxReuseStateEnergy`. A test that compares two MBX evaluations of the same configuration must set `mbxReuseStateEnergy` to `false`. If not, the second energy is the stored first energy.

## Adapter entrypoints

| Operation | Function | Result |
| --- | --- | --- |
| Entire configuration | `System::mbxEnergy()` | MBX contribution for all guests |
| Replace, insert or perform Widom insertion | `System::mbxEnergy`, with the trial atoms | MBX contribution including the replacement or new molecule |
| Delete | `System::mbxEnergy`, with the molecule to remove and no trial atoms | MBX contribution with the selected molecule removed |
| Energy difference of a trial | `System::mbxTrialDifference` | New minus old MBX contribution, with the given short-range terms |

Molecular storage is component-major. Replacement and deletion require an existing molecule ID. Insertion gives no molecule ID. A diagnostic output array, when requested, has seven elements.

## MBX PME settings in `simulation.json`

The numerical PME settings of MBX are in the `"MBX"` object of the MBX settings file. Six keys in the `Systems` entry of `simulation.json` can replace them for that system:

| Key in `simulation.json` | Key in the MBX settings | Permitted values |
| --- | --- | --- |
| `MBXEwaldAlphaElectrostatics` | `alpha_ewald_elec` | A number greater than zero |
| `MBXGridDensityElectrostatics` | `grid_density_elec` | A number greater than zero |
| `MBXSplineOrderElectrostatics` | `spline_order_elec` | An integer of 4 or more |
| `MBXEwaldAlphaDispersion` | `alpha_ewald_disp` | A number greater than zero |
| `MBXGridDensityDispersion` | `grid_density_disp` | A number greater than zero |
| `MBXSplineOrderDispersion` | `spline_order_disp` | An integer of 3 or more |

The keys require `UseMBX`. A key that is not in `simulation.json` keeps the value of the settings file. `System::configureMBX` reads the settings file, and `System::mbxSettingsWithOverrides` writes the given values into the settings text before MBX reads it. RASPA refuses a grid-density key when the settings file gives the mesh dimensions in a non-empty `grid_fftdim_elec` or `grid_fftdim_disp`, because MBX then ignores the grid density. The output reports the given values. The [manual](manual/commands.md#force-field-definition) gives the full description of each key.

The input type `System::MBXSettingOverrides` holds the six values. The binary archive has no field for them, because the stored settings text contains their values. If you add a key, add it to `System::MBXSettingOverrides`, to the input reader, to the function `forEachMBXSettingOverride` in `system.cpp`, to the status output and to the manual.

## Settings, restart and verification

The binary checkpoint stores the text of the MBX settings, the MBX settings path and the bare-framework electrostatic reference. The stored text includes the PME values that `simulation.json` gave. A continued run takes the MBX settings from the stored text. It can omit the six PME keys. If it gives one of them, `System::requireMBXSettingOverrides` compares the value with the stored value, and a different value stops the run. Preserve the settings file and its hash across continuation. Record both code revisions, compiler flags and the input and MBX library hashes. [Dependency and ABI requirements](mbx-public-migration.md)

For changes to an energy or move routine, compare an accepted configuration to a full energy recalculation and verify the state after rejection and restart. The drift check at the end of a run calculates the final state again without the stored energy. For other comparisons, set `MBXReuseStateEnergy` to `false`, because with the reuse on, the recalculation of a known configuration returns the stored energy. Exercise empty boxes, multiple-component indexing and unsupported moves. Run the [MBX-enabled and classical CI configurations](../.github/workflows/mbx-validation.yml) and [self-contained examples](../examples/raspa3_mbx/README.md). The short example inputs check execution. Adsorption averages require equilibrated trajectories.
