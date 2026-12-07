# MBX integration tests

Enable `BUILD_MBX`, `BUILD_TESTING` and `BUILD_TESTING_MBX` at configure time. From the repository root, use your MBX test build directory in place of `build-mbx`:

```sh
ctest --test-dir build-mbx -R '^(MBX[.]|mbx_|energy_evaluation|run_control|widom_heat)' --output-on-failure
python tests/mbx-tests/grand_block_balance.py
python tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new-output
```

| Check | What it measures |
| --- | --- |
| Energy and components | Full and selected-molecule energies for two CO₂ in MFI, successive rigid moves, monomer site order, and the pressure/virial reporting convention. The stored reference energies predate this suite; their generation script is unavailable. Investigate differences when updating MBX. |
| Volume moves and output | Accepted, rejected and screened proposals, cutoff restoration, subsequent moves, random-number sequences and energy statistics. |
| CBMC and polarization | Single-trial dual-cutoff insertion/deletion against full-energy differences, zero reverse support, and finite-state detailed balance of corrected blocks. Pure water and CO₂–water mixture trajectories check field and energy reuse, NPT volume moves, restart, component-resolved waste recycling and induction fractions. |

Short runs check implementation consistency. Assess equilibrium convergence on production trajectories and test the underlying potentials with the MBX project’s own tests. [Block sampling and diagnostics](../../docs/mbx-cbmc-block.md) · [Run the supplied examples](../../examples/raspa3_mbx/README.md#verify-directory-portability)
