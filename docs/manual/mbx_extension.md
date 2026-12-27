# MBX Extension
\page mbx_extension MBX Extension

MBX is an optional many-body potential library for molecular simulations.
RASPA3 uses it for supported rigid-molecule Monte Carlo models, including
MB-nrg and MB-pol potentials. MBX supplies the many-body interactions and
electrostatics; RASPA3 supplies the simulation driver, force-field proposal,
and supported sampling moves.

## Build and enable MBX

Build with the MBX extension enabled:

```sh
cmake -S . -B build -DBUILD_MBX=ON
cmake --build build -j 8
```

The build fetches MBX and its required data. To use an installed MBX library,
set `RASPA_USE_SYSTEM_MBX=ON` and `MBX_ROOT` as described in the
\ref installing_from_source "source installation guide" and the project
\ref mbx_public_migration "MBX build notes".

Select MBX per system in `simulation.json` with `UseMBX` and provide an MBX
settings file with `MBXSettingsFile`. See the
[system input reference](commands.md#mbx-extension-options) for those keys,
the CUDA options, delayed acceptance, and the per-system PME overrides.

## User guide

- \subpage mbx_integration
- \subpage mbx_options
- \subpage mbx_cbmc_block
- \subpage mbx_models
- \subpage mbx_fft_mesh
- \subpage bond_dipole_benchmarks
- [Rigid CO₂ in MFI example](../../examples/advanced/8_mbx_co2_in_mfi)

## Validation and implementation records

- \subpage mbx_validation_record
- \subpage mbx_r153_report
- \subpage mbx_r153_reproduce
- \subpage mbx_upstream_sync
- \subpage mbx_maintenance
- \subpage mbx_public_migration
- \subpage mbx_acceleration_audit

