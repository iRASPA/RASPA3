# PHAST Xe/Kr implementation checks

These are numerical regression and timing checks for 12 Å unshifted pair truncation, ideal reservoir fugacities, and minimum-image dipolar coupling. A production isotherm needs independently equilibrated sampling, uncertainty estimates and comparison to relevant adsorption data.

## Reproduce

Build as described in the [example guide](README.md#phast-mbd-and-cuda). In a shell with the CUDA-enabled binary selected through `RASPA3_EXECUTABLE`, set one OpenMP and BLAS thread and use fresh output directories.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ex=examples/advanced/9_phast_xe_kr
python "$ex/check_clusters.py" checks/clusters-cpu
python "$ex/check_clusters.py" checks/clusters-gpu --gpu
python "$ex/compare_backends.py" checks/mbd
python "$ex/compare_backends.py" checks/induction --model phast
python "$ex/run.py" checks/standard --model phast-mbd --gpu
python "$ex/check_snapshot.py" checks/standard
```

The last command needs NumPy and Gemmi. Each timing directory contains a `comparison.json` and all staged inputs and outputs. The scripts test energies in K ($U/k_B$). Pressure tensor values are in Pa.

## Timings

On 2026-12-28 the test machine ran Linux under WSL2 with an Intel Core i9-13900KF and one GeForce RTX 4090. The CUDA toolkit was 12.9, with cuBLAS 12.9.3.13 and cuSOLVER 11.7.5.82. Clang 20.1.6 used a Release configuration with `-O1 -ffast-math` for these checks. Both paths used the same MBX-enabled executable with `UseMBX` disabled. A separate CPU-only build had both MBX and PHAST CUDA disabled.

Each run used the example's one rigid HKUST-1 cell (624 sites), 298.15 K, 100000 Pa, 20 mol% Xe, seed 24081, 10 initialization and 60 production cycles. Wall time includes startup and output. The two backends alternated order across three repetitions. Speedup is CPU median divided by GPU median.

| Model | CPU runs (s) | GPU runs (s) | CPU median (s) | GPU median (s) | Speedup |
|---|---|---|---:|---:|---:|
| PHAST-MBD with mutual induction | 23.709, 22.687, 22.793 | 5.635, 5.529, 5.593 | 22.793 | 5.593 | 4.08× |
| PHAST with mutual induction | 3.682, 3.616, 3.799 | 2.066, 1.980, 2.208 | 3.682 | 2.066 | 1.78× |

The CPU and CUDA paths gave identical final positions, mean loadings and move statistics within each model. In the MBD case, 847 of 2400 production trials were accepted. The largest absolute CPU–GPU difference in recomputed total energy was $1.33\times10^{-7}$ K ($8.07\times10^{-12}$ relative to the CPU value of $-16516.84$ K). Each matched pressure tensor component passed an absolute tolerance of 0.001 Pa or a relative tolerance of $10^{-9}$. Repeating the seed measures timing variation. Absolute speed depends on host size, guest count, libraries and hardware.

## Independent checks

- **Six isolated clusters.** [check_clusters.py](check_clusters.py) uses the three dimers at 4.2 Å and equilateral Kr₂Xe, KrXe₂ and Xe₃ at the same separation in a 32 Å box. The reference values came from a small C driver calling the unmodified [MPMC dispersion expansion](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/disp_expansion.c), [Thole matrix](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_matrix.c) and [coupled dipole routine](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/vdw.c) at revision `bab2c062`, with the example coefficients, London frequencies, 3.042 Å⁻¹ exponential damping, no tails and no Feynman–Hibbs terms. The difference between the two calls with `disp_expansion_mbvdw` on and off is the correction. Maximum total energy errors were $1.86\times10^{-10}$ K (CPU) and $1.47\times10^{-10}$ K (GPU). This comparison covers the kernel for isolated structures. It does not establish equivalence of full adsorption protocols.
- **HKUST-1.** [check_snapshot.py](check_snapshot.py) independently expands the CIF and solves dense loaded and empty matrices. It passed on ten saved states, including both backends with and without MBD, pure-component adsorption, dispersion with static induction disabled, and 2.1304 Å⁻¹ dispersion damping. The largest MBD correction discrepancy was $9.03\times10^{-7}$ K across the eight MBD states ($1.90\times10^{-9}$ relative to the NumPy result of $475.30789136$ K for that state). The checker uses a relative tolerance of $10^{-10}$ plus an absolute tolerance of $3\times10^{-6}$ K because the reference subtracts large zero-point sums.
- **Longer smoke test.** The GPU mixture with 100 initialization and 500 production cycles ended with 14 guests. After 20,000 production trials the running total differed from a fresh diagonalization by $1.45\times10^{-7}$ K. The final collective dispersion and original damped pair C6 sum were −21061.338457 and −22039.330310 K, giving a net correction of +977.991853 K. The comparison concerns implementation accuracy only.
- **Input and restart behavior.** Twelve invalid configurations failed explicitly, including unavailable CUDA, a CPU-only build with GPU requested, incompatible induction, unsupported moves, invalid coefficients and an unstable host spectrum. Re-evaluating a saved GPU mixture via `EnergyEvaluation` reproduced its reported total, induction and correction. Binary round-trip tests cover the force-field flags, running energies and accumulated energy state.
- **Native regression scope.** Of 129 selected tests from 30 suites, 112 passed, including all nine PHAST tests. The other 17 tests required an OpenCL device and were skipped. CUDA tests ran separately on the RTX 4090. The PHAST cases include rejected moves, alternative dampings, energy tracking, half-cell symmetry, analytic strain versus finite differences, a pair beyond the cutoff and unstable modes. The entire project suite was outside this check.

The CPU test executable used the following filter.

```bash
./unit_tests_raspakit --gtest_filter='phast.*:vdw_*:*olarization*:*orcefield*:*estart*:energy_*:static_energy.*:framework_vdw_replicas.*:electrostatic_field.*:*running_energy*:*block_average*'
```
