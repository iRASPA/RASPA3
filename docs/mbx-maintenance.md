# Maintaining the MBX interface

The [supported moves](mbx-upstream-sync.md#supported-mbx-moves-and-ensembles) and [block sampling guide](mbx-cbmc-block.md) describe the rigid-guest model. The [archived maintenance notes](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-maintenance.md) retain the branch history and original maintenance decisions.

<a id="retained-target-and-state-contract"></a>

## Potential energy for rigid-molecule Monte Carlo

Use the [full potential](mbx-upstream-sync.md#mbx-energy-definition) in the final acceptance test. Classical guest energies used to generate or screen CBMC trials enter through their proposal corrections. Insertion and deletion retain the reservoir, particle-number and Rosenbluth factors. In nested MC, the outer test accounts for the remaining induction energy.

Coordinates are in ångströms. The adapter reports seven MBX energy terms in kcal/mol: `[1B, 2B, 3B, 4B, dispersion, permanent-minus-bare-host, induction]`. `RunningEnergy` uses RASPA internal units. Supply `co2` sites in C,O,O order, `h2o` in O,H,H order and other monomers in their MBX model order.

## Optional MBX caches

- The fixed-charge framework PME grid supplies the reciprocal-space potential. The calculation adds the real-space Ewald term and evaluates the potential and electric field at the current guest sites, including virtual sites. Site-field reuse requires identical site coordinates. Full-target evaluations include the response of all guest induced dipoles. The framework-grid optimization requires built-in MBX parameters, density-selected PME grids, an X-aligned cell and perpendicular cell heights greater than twice the cutoff. Other inputs use explicit framework charges.
- Configuration-energy reuse checks the species, ordered site labels, coordinates, cell and host settings and stores full and induction-free reference energies separately. Configurations that load separate monomer, nonbonded or connectivity parameter files use direct MBX evaluation. Set `RASPA_MBX_CACHE_STATS=1` to inspect the per-thread counters. Use explicit charges and uncached energies when comparing fixed configurations. [Cache options and restart behavior](mbx-cbmc-block.md)

## Adapter entrypoints

| Operation | Function | Result |
| --- | --- | --- |
| Entire configuration | `computeMBXEnergySystem` | MBX contribution for all guests |
| Replace, insert or perform Widom insertion | `computeMBXEnergy`, include trial atoms | MBX contribution including the replacement or new molecule |
| Delete | `computeMBXEnergy`, exclude selected atoms | MBX contribution with the selected molecule removed |
| Replacement energy difference | `computeMBXEnergyDifference` | New minus old MBX contribution for the same existing molecule |

Molecular storage is component-major. Replacement and deletion require an existing molecule ID. Insertion requires a new ID. A diagnostic output span, when requested, has seven elements.

## Settings, restart and verification

The binary checkpoint stores the MBX settings path and the bare-framework electrostatic reference. Preserve the settings file and its hash across continuation. Record both code revisions, compiler flags and the input and MBX library hashes. [Dependency and ABI requirements](mbx-public-migration.md)

For changes to an energy or move routine, compare an accepted configuration to a full energy recalculation and verify the state after rejection and restart. Exercise empty boxes, multiple-component indexing and unsupported moves. Run the [MBX-enabled and classical CI configurations](../.github/workflows/mbx-validation.yml) and [self-contained examples](../examples/raspa3_mbx/README.md). The short example inputs check execution. Adsorption averages require equilibrated trajectories.
