# MBX integration regression scope

The stored energy constants in `energy.cpp` and `mbx.cpp` come from the earlier two-CO₂ MFI regressions. The tests compare full-system and selected-molecule energies and successive rigid moves. This suite does not run a separate
MBX driver. No original generation script has been recovered for those constants.
A changed dependency or target must be investigated, not accommodated by silently
regenerating the values. Public MBX's own model tests are a separate check.

`component_validation.cpp` checks site ordering and rigid-molecule constraints,
and distinguishes the imposed pressure from the classical virial pressure estimate.
`reporting.cpp` checks the reported MBX energy statistics
without modifying serialized accumulators. `volume_integration.cpp` checks
accepted/rejected and screened volume proposals, cutoff restoration, next-move
behavior and unchanged RNG when diagnostics are toggled. Its nonfinite injection
is deliberately observed through object bytes under the supported fast-math build.

The command `ctest --test-dir build-mbx -R '^(MBX[.]|mbx_|energy_evaluation|run_control|widom_heat)' --output-on-failure`
runs the integration cases registered with `BUILD_MBX=ON`, `BUILD_TESTING=ON` and `BUILD_TESTING_MBX=ON`. Run `python tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new-output` for the paired native cache and block trajectories.
Run `python tests/run_mbx_examples.py --help` for copied functional examples.
Short fixtures do not establish equilibrium convergence, reversibility of all CBMC
trial proposals, or a validated MBX virial. The single-trial dual-cutoff test checks the native insertion/deletion ratio against a full-energy difference. The finite-state test separately checks detailed balance of the corrected block.
