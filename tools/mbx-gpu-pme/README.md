# CUDA guest PME for MBX 1.4.0

RASPA can offload guest electrostatic PME to one NVIDIA GPU. The MC process proposes moves and applies its usual acceptance tests on the CPU. CUDA performs charge or dipole spreading, forward FFT, reciprocal convolution, inverse FFT and site interpolation in double precision. MBX supplies spline coefficients, reciprocal influence factors and Cartesian transformations.

## Build on Linux

Use an MBX working copy at [commit 0e01b75](https://github.com/paesanilab/MBX/tree/0e01b75b47611d7d51f27a34b112bdc5e2090a50), a CUDA toolkit with nvcc and cuFFT, autotools, FFTW3 and the C/C++ environment used to build RASPA. The helper modifies the specified MBX source copy and installs the library, headers and CUDA companion in the chosen prefix.

```sh
gpu_tools="$PWD/tools/mbx-gpu-pme"
mbx_prefix="$HOME/opt/mbx-1.4-cuda"
export FFTW_HOME="$CONDA_PREFIX"
bash "$gpu_tools/install.sh" /path/to/MBX-working-copy "$mbx_prefix"
export LD_LIBRARY_PATH="$mbx_prefix/lib:$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"

cmake --preset raspa-mbx -B build-gpu-pme -DBUILD_MBX=ON -DBUILD_MBX_GPU_PME=ON -DMBX_ROOT="$mbx_prefix"
cmake --build build-gpu-pme --target raspa3 --parallel 4
```

`CC` and `CXX` select the MBX host compilers. `NVCC`, `CUDAHOSTCXX`, `CUDAARCH` (for example `sm_89`) and `JOBS` control the companion build. Make CUDA's runtime and cuFFT libraries available through your toolkit module or library search path. The helper checks the pinned upstream source before applying the hook. CUDA-enabled binaries require the CUDA runtime and cuFFT shared libraries even when a system selects CPU. A stock MBX build with `BUILD_MBX_GPU_PME=OFF` retains the CPU-only installation.

## Run

Add `"MBXUseGPUPME": true` to the desired entry in `simulation.json`'s `Systems` array with MBX enabled. Omission or `false` selects CPU. Select the visible device with `CUDA_VISIBLE_DEVICES`. Set `RASPA_MBX_CACHE_STATS=1` to inspect `gpu_pme_calls` for the current process thread.

The GPU path covers conventional, single-rank Coulomb PME for permanent charges and induced dipoles, including potential derivatives through second order. Real-space interactions, dispersion, explicit reciprocal virial requests and the cached framework calculation use their existing CPU paths. GPU FFT plans and buffers persist between evaluations. The spread uses the current site order, coordinates and source moments after translations, rotations, insertions and deletions. Reciprocal influence data follow the mesh and cell geometry.

## Numerical check

Run the comparison on a visible GPU. It checks CPU and CUDA site potentials, gradients and second derivatives for two cell shapes, changes in the mesh and guest configuration, repeated identical inputs, and CPU virial evaluations.

```sh
"${CXX:-c++}" -std=c++17 -O2 -fopenmp -DHAVE_FFTWD=1 \
    -I"$mbx_prefix/include" -I"$FFTW_HOME/include" "$gpu_tools/check-reciprocal.cpp" \
    -L"$mbx_prefix/lib" -L"$FFTW_HOME/lib" -lmbx_guest_pme_cuda -lfftw3 -o check-reciprocal
OMP_NUM_THREADS=1 ./check-reciprocal
```
