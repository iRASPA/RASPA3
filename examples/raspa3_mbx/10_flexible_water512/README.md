# Flexible MB-pol water

This input starts from the same 512-water configuration as `8_gpu_water512`, at 298 K and fixed volume. The starting geometry is rigid. Cartesian displacements of individual atoms allow both O–H distances and the H–O–H angle to fluctuate. Whole-molecule translations and rotations sample intermolecular configurations. MBX evaluates the full potential, including the geometry-dependent one-body energy. The classical bond and bend coefficients and the intermolecular Lennard-Jones parameters and charges are zero.

Run `sh run.sh` in a copy of this directory with `RASPA3_EXECUTABLE` set to the MBX-enabled executable. The shipped three cycles check the input. Increase equilibration and production separately for a property estimate, and measure the sampling uncertainty for each observable. A coordinate restart from rigid water supplies initial coordinates. A flexible restart preserves all three positions per molecule in O,H,H order. Keep the matching periodic cell and make each molecule whole across periodic boundaries before importing external coordinates.

The `MBXFlexibleWater` system option selects classical nuclear Monte Carlo for flexible MB-pol. For a physical-time trajectory the MBX project also supplies LAMMPS inputs in `plugins/lammps/examples/512h2o`.

For scalar GPU electrostatics, set `MBXGPUFlexibleWaterElectrostatics` and `MBXUseGPUPME` to `true` in the system entry and export `MBX_GPU_ELECTROSTATICS=1` before launching. Set `MBXLocalWaterClusters` to `true` for CPU updates of the affected dimers and trimers. The CUDA solver receives the site positions and charges of the current molecular geometry at each evaluation. CG uses the native MBX initial iterate and stopping criterion. With `MBXGPUInductionMolecularPCG`, the same initial dipoles are refined using a molecular block-Jacobi preconditioner built from the current geometry. PCG checks the squared residual of the full polarization equation at convergence. It supports up to 512 waters in an orthorhombic cell with sixth-order PME, standard MB-pol damping and CG mutual induction. Native MBX gradients supply the default pressure estimator. Use a coordinate restart to change electrostatics devices.

The real-space, cluster, and PME parameters in this example follow the MBX 512-water LAMMPS input, with a dipole convergence tolerance of 1e-9. To check flexible energies against an installed MBX shared library (`libmbx.so` on Linux, `libmbx.dylib` on macOS), run from the RASPA3 repository root.

~~~sh
python3 tests/mbx-tests/verify_flexible_water.py /path/to/raspa3 --library /path/to/libmbx.so
~~~

<a id="matched-water-electrostatics"></a>

## GPU NPT input

Generate the input (including an executable `run.sh`) in a new directory. The example uses 298 K, 1 bar, one attempted molecular move per water per cycle on average, and a volume-move weight of 0.002 relative to each of translation, rotation and single-atom displacement.

~~~sh
python3 prepare_gpu_npt.py w512-npt --equilibration 10000 --production 10000
cd w512-npt
OMP_NUM_THREADS=32 ./run.sh
~~~

<a id="optional-acceleration"></a>

| Calculation | Systems[] switches enabled in the generated input |
| --- | --- |
| Two-body polynomials and accepted pair energies | `MBXAcceptedDimerCache`, `MBXGPUAcceptedDimerCache`, `MBXGPUDimerList`, `MBXGPUFusedDimerRows` |
| Three-body polynomials and accepted trimers | `MBXWaterTrimerCache`, `MBXWaterTrimerIncidentList`, `MBXGPUWaterTrimers`, `MBXGPUWaterTrimerParallelPIP` |
| Real-space and reciprocal-space dispersion | `MBXLocalRealSpaceDispersion`, `MBXGPULocalRealSpaceDispersion`, `MBXGPUReciprocalDispersion` |
| Single transfer of available dimer, trimer and dispersion results | `MBXGPUPackedTermResults` |
| Permanent electrostatics and mutual induction | `MBXGPUFlexibleWaterElectrostatics`, `MBXUseGPUPME`, `MBXGPUInductionMolecularPCG` |
| Isotropic molecular pressure | `MBXGPUFlexibleWaterPressureVirial` |
| Two-stage acceptance | `MBXDelayedAcceptance` |
| Live caches across checkpoint writes and buffered energy logging | `MBXKeepCacheOnCheckpointWrite`, `MBXBufferedEnergyLog`, `PrintEnergyTerms` |

Use `--disable` followed by one or more groups listed in `--help` to generate comparison runs. Use `--disable molecular-pcg` to select GPU CG with the same energy terms. Disabling GPU electrostatics also disables molecular PCG. The generated PCG input uses a squared residual tolerance of `1e-22`. Pass `--dipole-tolerance 1e-22` when timing the CG control at equal accuracy. On identical flexible W512 atomic displacements, the maximum induction energy difference from independent CPU MBX was 1.81e-10 kcal/mol per box at this tolerance and 1.09e-4 at `1e-9`. By default volume trials use the direct MB-pol acceptance test. Pass `--volume-da` to reproduce the molecular and volume screening used in the paired NPT solver benchmark. Disabling a producer also disables four-term result packing in the generated input. The GPU dimer and trimer paths use the current O,H,H coordinates, so an internal displacement invalidates terms involving the deformed water. Prepare matching MBX and CUDA libraries from this checkout to enable full real-space dispersion rebuilds on the GPU.

Stage 1 uses the SPC/E nonbonded parameters with Ewald electrostatics on the current flexible geometry. Stage 2 corrects to the full flexible MB-pol energy, including monomer deformation. The NPT volume trial scales molecular centers of mass and preserves each molecule's internal coordinates. The pressure option estimates the isotropic excess pressure by a centered difference in log volume (step `1e-5`) at fixed PME dimensions. If either PME grid is set explicitly or either trial strain crosses a grid or cutoff boundary, native MBX evaluates the analytic molecular virial in the original cell with the same Hamiltonian. Volume acceptance uses the energy difference and external pressure. For native analytic pressure and tensor components, disable `pressure-virial`.

Binary checkpoint writes preserve the live energy caches. Reading a checkpoint rebuilds them from the saved configuration. Buffered accepted-move records are flushed at restart writes and normal termination.
