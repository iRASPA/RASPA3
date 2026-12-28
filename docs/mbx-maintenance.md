# Maintaining the MBX interface
\page mbx_maintenance Maintaining the MBX interface

The \ref mbx_upstream_sync "supported moves" and \ref mbx_cbmc_block "block sampling guide" describe the rigid-guest model. The [archived maintenance notes](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-maintenance.md) retain the branch history and original maintenance decisions.

<a id="retained-target-and-state-contract"></a>

## Potential energy for rigid-molecule Monte Carlo

Use the [full potential](mbx-upstream-sync.md#mbx-energy-definition) in the final acceptance test. Classical guest energies used to generate or screen CBMC trials enter through their proposal corrections. Insertion and deletion retain the reservoir, particle-number and Rosenbluth factors. In nested MC, the outer test accounts for the remaining induction energy. With [delayed acceptance](mbx-upstream-sync.md#delayed-acceptance) the classical force field is the first test and the full potential the second.

Coordinates are in ångströms. The adapter reports seven MBX energy terms in kcal/mol: `[1B, 2B, 3B, 4B, dispersion, permanent-minus-bare-host, induction]`. `RunningEnergy` uses RASPA internal units. Supply `co2` sites in C,O,O order, `h2o` in O,H,H order and other monomers in their MBX model order.

## Optional MBX caches

- The fixed-charge framework PME grid supplies the reciprocal-space potential. The calculation adds the real-space Ewald term and evaluates the potential and electric field at the current guest sites, including virtual sites. Site-field reuse requires identical site coordinates. Full-target evaluations include the response of all guest induced dipoles. The framework-grid optimization requires built-in MBX parameters, density-selected PME grids, an X-aligned cell and perpendicular cell heights greater than twice the cutoff. Other inputs use explicit framework charges.
- Configuration-energy reuse is on by default. `MBXEngine::energy` looks for the configuration among the remembered ones before it touches an MBX system. A configuration is the monomer name, the site names and the number of molecules of each component, and the exact coordinates in the order of the system. The engine compares the MBX settings, the cell, the framework charges and the GPU PME setting with those of the call, and forgets the energies when one of them changes. Full and induction-free reference energies are remembered separately. Configurations that load separate monomer, nonbonded or connectivity parameter files use direct MBX evaluation. Set `RASPA_MBX_CACHE_STATS=1` to inspect the counters, summed over the systems. To compare fixed configurations, use explicit framework charges and set `MBXReuseStateEnergy` to `false`. [Cache options and restart behavior](mbx-cbmc-block.md#reusing-the-energy-of-a-known-configuration)

### Rules for the remembered state energies

The remembered energies are in `MBXEngine::memo` (`src/raspakit/mbx/mbx_engine.ixx`), a member of the engine that each `System` holds by value. `System::mbxConfiguration` and `System::mbxHost` turn the system into the arguments of an evaluation, and `synchronize` in `src/raspakit/mbx/engine.cpp` compares the settings and the host with those of the evaluation before. A reused energy is correct only if these three rules stay true:

1. Each input of the MBX energy is an argument of `MBXEngine::energy`: the settings text, the host (cell, positions and charges of the framework atoms), the configuration and the options. The engine reads nothing else, so it can not return the energy of another input.
2. If you add data to `System` that change the MBX energy, pass them to the engine in one of these arguments in the same change, and compare them in `synchronize` or in the configuration.
3. The configuration holds only what RASPA gives to MBX. Do not put data that MBX calculates into it. The engine can then compare it before it touches an MBX system.

MBX gets the component name as the monomer name and the pseudo-atom type index as the site name; both are in the configuration. A trial molecule takes the place of the molecule it replaces, and an inserted molecule comes behind the last one of its component, so the configuration of an accepted trial is the configuration of the system afterwards. The engine has no global or `thread_local` state: a copy of a `System` has its own engine, with the remembered energies and its own counters.

In a test, the default is on for a `System` object without a value of `mbx.reuseStateEnergy`. A test that compares two MBX evaluations of the same configuration must set `mbx.reuseStateEnergy` to `false`. If not, the second energy is the stored first energy.

## Adapter entrypoints

| Operation | Function | Result |
| --- | --- | --- |
| Entire configuration | `System::mbxEnergy()` | MBX contribution for all guests |
| Replace, insert or perform Widom insertion | `System::mbxEnergy`, with trial atoms | MBX contribution including the replacement or new molecule |
| Delete | `System::mbxEnergy`, with a molecule and no trial atoms | MBX contribution with the selected molecule removed |
| Energy difference of a move | `System::mbxTrialDifference` | New minus old sampled energy, with the retained classical terms |
| Second test of the delayed acceptance | `System::acceptMBX` | Whether the move the classical force field accepted is accepted |
| Gradients and virial | `System::mbxGradients` | MBX gradients added to the atoms, MBX virial taken from the strain derivative |

The MBX library is behind `MBXEngine` (`src/raspakit/mbx/`), a value member of `System`: it keeps the MBX systems, the framework field and the remembered energies of that system. A copy of a `System` takes the settings and what is remembered and builds its own MBX systems when it first needs them.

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

The binary checkpoint stores the text of the MBX settings, the MBX settings path and the bare-framework electrostatic reference. The stored text includes the PME values that `simulation.json` gave. A continued run takes the MBX settings from the stored text. It can omit the six PME keys. If it gives one of them, `System::requireMBXSettingOverrides` compares the value with the stored value, and a different value stops the run. Preserve the settings file and its hash across continuation. Record both code revisions, compiler flags and the input and MBX library hashes. See \ref mbx_public_migration "dependency and ABI requirements".

For changes to an energy or move routine, compare an accepted configuration to a full energy recalculation and verify the state after rejection and restart. The drift check at the end of a run calculates the final state again without the stored energy. For other comparisons, set `MBXReuseStateEnergy` to `false`, because with the reuse on, the recalculation of a known configuration returns the stored energy. Exercise empty boxes, multiple-component indexing and unsupported moves. Run the [MBX-enabled and classical CI configurations](../.github/workflows/mbx-validation.yml) and [self-contained examples](../examples/raspa3_mbx/README.md). The short example inputs check execution. Adsorption averages require equilibrated trajectories.
