# Public MBX dependency
\page mbx_public_migration Public MBX dependency

RASPA3-MBX uses [Paesani Lab MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0), commit [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50). The August 2026 migration audit found that the legacy private fork added an OpenMP source fix and carried no RASPA-specific interaction parameters. The public release supplies the energy and electrostatic interface used by RASPA. [Complete audit and revision comparison](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-public-migration.md)

## Build and ABI rules

- Build the standard MBX library and the RASPA interface with compatible C++ compilers, standard libraries, FFTW precision and OpenMP runtimes. Use the headers and library from one installation prefix. After changing MBX versions, recompile the RASPA interface in a fresh build directory.
- The Linux configuration uses double-precision FFTW and LLVM OpenMP. The validated Conda build sets `FFTW_HOME="$CONDA_PREFIX"` and passes `-L$CONDA_PREFIX/lib` to MBX's configure step so its OpenMP probe resolves the same runtime. Check the executable with `ldd`. [Build instructions](../INSTALLATION.md#optional-mbx-support) · [Pinned CI recipe](../.github/workflows/mbx-validation.yml)
- Record the source commit, compiler, flags, headers and library hashes. The separately distributed MBX library retains its [own license](https://github.com/paesanilab/MBX/blob/0e01b75b47611d7d51f27a34b112bdc5e2090a50/LICENSE).

## Verification results

| August 2026 comparison | Result |
| --- | --- |
| Upstream MBX tests, public v1.4.0 | 34/34 passed |
| CO₂ test energies, original vs. public MBX | Same printed energies in the gas and periodic examples |
| MB-pol water, original vs. public MBX | Absolute differences of about $2\times10^{-9}$ kcal/mol in the gas and periodic examples |
| Fixed Mg-MOF-74/CO₂ configuration, original vs. public MBX | Largest difference across seven raw terms: $8.731\times10^{-11}$ kcal/mol. Difference in total energy divided by the Boltzmann constant: $4.394\times10^{-8}$ K. |

For a later MBX version, repeat the upstream MBX tests, the RASPA interface and Morse regressions and the matched fixed-coordinate energy decomposition. [Original controls and results](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-public-migration.md#verification-results) · [Interface tests](../tests/mbx-tests/README.md)
