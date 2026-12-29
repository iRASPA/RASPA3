# MBX integration tests

Enable `BUILD_MBX`, `BUILD_TESTING`, `BUILD_TESTING_MBX` and `BUILD_TESTING_RASPAKIT` at configure time, and build `raspa3`, `unit_tests_mbx` and `unit_tests_raspakit`. From the repository root, use your MBX test build directory in place of `build-mbx`:

```sh
ctest --test-dir build-mbx -R '^(MBX[.]|mbx_|energy_evaluation|run_control|widom_heat)' --output-on-failure
python3 tests/mbx-tests/grand_block_balance.py
python3 tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new-output
```

| Check | What it measures |
| --- | --- |
| Energy and components | Full and selected-molecule energies for two CO₂ in MFI, successive rigid moves, monomer site order, and the pressure/virial reporting convention. The stored reference energies predate this suite; their generation script is unavailable. Investigate differences when updating MBX. |
| Volume moves and output | Accepted, rejected and screened proposals, cutoff restoration, subsequent moves, random-number sequences and energy statistics. |
| CBMC and polarization | Single-trial dual-cutoff insertion/deletion against full-energy differences, zero reverse support, and finite-state detailed balance of corrected blocks. Pure water and CO₂–water mixture trajectories check field and energy reuse, NPT volume moves, restart, component-resolved waste recycling and induction fractions. |
| Default reuse and PME settings | `MBX.DefaultReuseAndPMESettings` runs one CO₂ and two water molecules in a bulk box. It checks the default reuse of state energies with the counters of `RASPA_MBX_CACHE_STATS=1`, the switch `RASPA_MBX_OLD_CACHE=0`, and the priority of `simulation.json` and of a binary restart. It checks that the six MBX PME keys of `simulation.json` give the same run as the same values in the MBX settings file, that wrong values stop the run, and that a continued run keeps the PME settings of the binary restart. |

The state-energy reuse is on by default. A test that compares two MBX evaluations of the same configuration sets `MBXReuseStateEnergy` to `false` in the input, or `mbx.reuseStateEnergy` to `false` on the `System` object. To write the input files of `MBX.DefaultReuseAndPMESettings` without a run, use:

```sh
python3 tests/mbx-tests/verify_default_reuse_and_pme_settings.py --inputs-only --output /path/to/new-output
```

Short runs check implementation consistency. Assess equilibrium convergence on production trajectories and test the underlying potentials with the MBX project’s own tests. [Block sampling and diagnostics](../../docs/mbx-cbmc-block.md) · [Run the supplied examples](../../examples/raspa3_mbx/README.md#verify-directory-portability)
