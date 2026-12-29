# CUDA guest electrostatics for MBX 1.4.0

The CPU proposes Monte Carlo moves and applies the acceptance tests. The reciprocal-only GPU path evaluates the PME mesh for guest charges and dipoles in double precision. The full guest electrostatics option also runs the real-space sums and induced-dipole solver on the GPU for the systems listed below.

## Build on Linux

Use an MBX working copy at [commit 0e01b75](https://github.com/paesanilab/MBX/tree/0e01b75b47611d7d51f27a34b112bdc5e2090a50), a CUDA toolkit with nvcc and cuFFT, autotools, FFTW3 and the C/C++ environment used to build RASPA. The helper modifies the specified MBX source copy and installs the library, headers and CUDA companion in the chosen prefix.

```sh
gpu_tools="$PWD/src/raspakit/mbx/gpu-pme"
mbx_prefix="$HOME/opt/mbx-1.4-cuda"
export FFTW_HOME="$CONDA_PREFIX"
export CC="$CONDA_PREFIX/bin/clang" CXX="$CONDA_PREFIX/bin/clang++"
bash "$gpu_tools/install.sh" /path/to/MBX-working-copy "$mbx_prefix"
export LD_LIBRARY_PATH="$mbx_prefix/lib:$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"

cmake --preset raspa-mbx -B build-gpu-pme -DBUILD_MBX=ON -DBUILD_MBX_GPU_PME=ON -DMBX_ROOT="$mbx_prefix"
cmake --build build-gpu-pme --target raspa3 --parallel 4
```

`CC` and `CXX` select the MBX host compilers. `NVCC`, `CUDAHOSTCXX`, `CUDAARCH` (for example `sm_89`) and `JOBS` control the companion build. Make CUDA's runtime and cuFFT libraries available through your toolkit module or library search path. The helper checks the pinned upstream source before applying the hook. CUDA-enabled binaries require the CUDA runtime and cuFFT shared libraries even when a system selects CPU. A stock MBX build with `BUILD_MBX_GPU_PME=OFF` retains the CPU-only installation.

## Run

Add `"MBXUseGPUPME": true` to the desired entry in `simulation.json`'s `Systems` array with MBX enabled. Omission or `false` selects CPU. Select the visible device with `CUDA_VISIBLE_DEVICES`. Set `RASPA_MBX_CACHE_STATS=1` to inspect `gpu_pme_calls`, summed over the systems.

The reciprocal-only path covers conventional, single-rank Coulomb PME for permanent charges and induced dipoles, including potential derivatives through second order. Real-space interactions, dispersion, explicit reciprocal virial requests and the cached framework calculation use their existing CPU paths. GPU FFT plans and buffers persist between evaluations. The spread uses the current site order, coordinates and source moments after translations, rotations, insertions and deletions. Reciprocal influence data follow the mesh and cell geometry.

The prepared MBX library checks the actual conventional electrostatic and dispersion PME grids in CPU and GPU mode. It warns when the normalized cell volume `|V|/(abc) < 0.5` or the largest axis spacing exceeds twice the smallest, using `a/Na`, `b/Nb`, and `c/Nc`. The corner angles of a standard hexagonal cell give `|V|/(abc) ≈ 0.866`. Each reason is reported once per interaction type on the root rank. A cubic grid can be too coarse even when it passes both shape checks. Test energy convergence by refining the grid at fixed physical settings.

## Full guest electrostatics and polarization blocks

With `MBXUseGPUPME` enabled, `MBX_GPU_ELECTROSTATICS=1` selects the real- and reciprocal-space GPU kernels for eligible scalar MC energy calls. They evaluate permanent electrostatics and solve the induced dipoles at each full-energy endpoint. The specialized sixth-order kernels cover up to 512 rigid MB-pol waters in an orthorhombic cell and MB-nrg CO₂ in an X-aligned cell with external site potentials and fields supplied by a rigid framework. The real-space cutoff must be shorter than half the minimum cell-face separation. Other supported MBX systems use the regular evaluator. The framework field is evaluated at each new guest position.

| Process option | Effect when set to `1` |
| --- | --- |
| `MBX_GPU_ELECTROSTATICS` | GPU guest real space, reciprocal space and induction on supported systems with `MBXUseGPUPME` |
| `MBX_GPU_FRAMEWORK_FIELD` | Evaluate the rigid framework potential and electric field at CO₂ sites on the device. Requires full GPU electrostatics and `MBXCacheFrameworkField`, and either the CUDA companion installed with `MBX_ROOT` or the device electrostatics of RASPA (OpenCL, Metal, CUDA). Default: `0` (CPU). |
| `MBX_DISPERSION_ENERGY_ONLY` | Default on (`0` uses the native MBX routine for energies too). CPU energy-only reciprocal dispersion for scalar MC evaluations: the transforms and the influence function of a cell are kept (for the two cells used last), and the energy of a configuration is taken from the sites that differ from an earlier one. Gradient and virial evaluations use the native MBX routine |
| `MBX_DISPERSION_INCREMENTAL` | With the energy-only dispersion. Default on: the reciprocal energy from the moved sites and the mesh potential of an earlier configuration (`dispersion/mc_dispersion.inc`), equal to the energy of the whole mesh to rounding. `0` evaluates the whole mesh for every energy. `check` computes both and reports the largest difference at the end of the run |

Full GPU electrostatics reuses the PME mesh setup for matching cell and grid parameters. Site charges, polarizabilities and damping factors on the device are reused only when their values and site count match. The solver always uploads current coordinates and recomputes the fields. Set `MBX_GPU_FULL_SETUP_REUSE=0` to rebuild the full-solver mesh and upload all site parameters on every call. With the standalone CUDA companion, `MBX_GPU_PME_REUSE_STATS=1` reports mesh hits, builds and site-parameter transfers.

Set `RASPA_MBX_CACHE_STATS=1` to inspect full and reference electrostatic evaluations, fallbacks and memo hits. Set `MBX_DISPERSION_STATS=1` for dispersion plan builds and hits, and for the number of energies from moved sites (`incremental`), of renewed bases (`rebases`) and of energies of the whole mesh (`whole_mesh`).

The CPU builds the fixed reciprocal potential grid once per framework and cell. The CUDA companion interpolates that grid at each new CO₂ site and adds the screened real-space contribution from the framework charges. With `MBXReuseFrameworkSiteFields` enabled, sites with identical coordinates reuse their potential and field. The Mg-MOF-74 launcher enables this mode. Use `MBX_GPU_FRAMEWORK_FIELD=0 ./run.sh` there to select CPU framework fields.

The device electrostatics of RASPA (`src/raspakit/mbx/device`: OpenCL, Metal and CUDA) has the same switch. It samples every site at every evaluation and keeps no sites of the last one. In single precision (Metal, OpenCL on Apple GPUs) the framework potential at the sites then has about seven digits, where the CPU supplies it in double precision. On an Apple M4 Max it gave no gain over the CPU fields (60 CO₂ in Mg-MOF-74).

Full GPU electrostatics and energy-only dispersion default to off. A remembered energy is looked up before an MBX system is touched; set `"MBXReuseStateEnergy": false` to disable energy reuse. The [water input](../../../../examples/raspa3_mbx/8_gpu_water512/) and [CO₂/Mg-MOF-74 input](../../../../examples/raspa3_mbx/9_gpu_co2_mg_mof74/) enable them in their launchers. At 298 K these inputs use a 9 Å real-space cutoff, sixth-order interpolation, electrostatic Ewald coefficient 0.385 Å⁻¹ and dispersion Ewald coefficient 0.4 Å⁻¹. Requested mesh densities are approximately 1.135 Å⁻¹ for electrostatics and 1.67 Å⁻¹ for dispersion. For another system, check representative MC energy differences against a refined mesh.

`MBXCBMCBlockLength` counts attempted molecular moves. The [nested MC endpoint correction](../../../../docs/mbx-cbmc-block.md) restores the full induction energy after each block. In four-cycle runs with four seeds, `m=5` gave water translational and orientational changes per wall time close to `m=1`. At 100 kPa, `m=20` gave the largest measured acceptance-weighted squared change in CO₂ loading per wall time. Select a fixed production block length in a pilot using the observable of interest. Long equilibrium runs are needed to compare effective samples per hour.

For a CPU-only build with the energy-only dispersion option, run `python3 src/raspakit/mbx/gpu-pme/prepare_dispersion.py /path/to/MBX-working-copy` before building the pinned MBX normally. Configure RASPA with `BUILD_MBX=ON` and `BUILD_MBX_GPU_PME=OFF`. When RASPA builds MBX itself (no `MBX_ROOT`) nothing has to be prepared: every such build applies `prepare.py` to a copy of the fetched sources, with `--without-device-hooks` unless `BUILD_MBX_GPU_PME` is on, and so has the energy-only dispersion and the gradients without mutual induction (`MBXMutualInduction` false). A stock MBX installation uses its native dispersion evaluator.

## Numerical check

For a CPU-only check of PME preparation, reciprocal numerics, invalidation and failed uploads, run `bash "$gpu_tools/tests/check-cpu-standin.sh" /path/to/MBX /path/to/new-test-directory` with FFTW installed.

Run the comparison on a visible GPU. It checks CPU and CUDA site potentials, gradients and second derivatives for two cell shapes, changes in the mesh and guest configuration, repeated identical inputs, and CPU virial evaluations.

```sh
"${CXX:-c++}" -std=c++17 -O2 -fopenmp -DHAVE_FFTWD=1 \
    -I"$mbx_prefix/include" -I"$FFTW_HOME/include" "$gpu_tools/check-reciprocal.cpp" \
    -L"$mbx_prefix/lib" -L"$FFTW_HOME/lib" -lmbx_guest_pme_cuda -lfftw3 -o check-reciprocal
OMP_NUM_THREADS=1 ./check-reciprocal
```

### Li⁺–water mixed triplets

In the `MBX` object of the file named by `MBXSettingsFile`, set
`"gpu_li_water_trimers": true` to batch the built-in MB-nrg Li⁺–water–water
three-body polynomial on the CUDA companion. The default is `false`.
Native MBX selects clusters, checks `ignore_3b_poly` and images molecules
before the energy-only batches are combined across OpenMP workers. Other
triplets and all forces and virials retain their native evaluation paths.
Pure-water and CO₂ acceleration options keep their existing eligibility rules.

`tests/check-li-water-dispatch.cpp` compares the native and CUDA routes on a
three-water/one-ion cluster, including a periodic image, a displaced water,
an ignored polynomial and a gradient evaluation. The counter
`raspa_mbx_li_water_trimer_counts` reports successful device batches and
triplets in the process. Read it before and after a matching CPU/GPU test
to distinguish numerical agreement from an unused accelerator.
