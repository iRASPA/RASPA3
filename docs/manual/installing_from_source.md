# Installing `RASPA` from Source
\page installing_from_source Installing from Source

To install the native executable from this branch, follow the [Linux installation guide](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx/INSTALLATION.md). It includes the matching CMake preset, dependency versions and an installed calculation.

To add the optional MBX potential, pass `-DBUILD_MBX=ON`: MBX is fetched and built with RASPA3, from a copy of its sources in the build directory to which a few hooks of RASPA3 are added (this needs Python 3 when configuring). Set `MBX_ROOT` to use an installed MBX instead. The standard build defaults to `BUILD_MBX=OFF`. See the \ref mbx_extension "MBX extension manual" and the [MBX source-build instructions](../../INSTALLATION.md#optional-mbx-support).

## 1. Building from Source

### 1.1 Prerequisites

| Package                | Min. version |
| ---------------------- | ------------ |
| clang/clang++          | 19           |
| cmake                  | 4.3.0        |
| ninja                  | 1.11         |
| python                 | 3.10         |
| BLAS + LAPACK          | 64‑bit ints  |
| HDF5                   | 1.12         |
| OpenCL                 | latest       |

### 1.2 Build with Conda (recommended)

```bash
git clone https://github.com/raspa3/raspa3.git
cd raspa3
conda env create -f env.yml
conda activate raspa3
cmake --preset=linux_conda  # or mac_conda / windows_conda_raspa3
ninja -C build
ninja -C build install      # optional
```

**Note**: remove the package ocl-icd from env.yml for Mac and Windows installations, as OpenCL is only available for Linux. For MacOS using the system OpenCL is recommended.

**Note**: it is often necessary to add the conda installed libraries raspa3 links against to your dynamic library path using `export LD_LIBRARY_PATH=${CONDA_PREFIX}/lib:$LD_LIBRARY_PATH`.

### 1.3 Linux examples

#### Ubuntu 24.04

```bash
sudo apt install -y git ca-certificates cmake ninja-build \
  llvm lld clang clang-tidy libc++-dev libc++abi-dev \
  libclang-rt-dev python3 python3-dev \
  liblapack64-dev libblas64-dev

git clone https://github.com/raspa3/raspa3.git
cd raspa3
cmake -B build --preset=linux-x86_64-ubuntu-24
ninja -C build
ninja -C build install
```

#### Fedora 40

```bash
sudo dnf install -y git llvm lld cmake clang clang-tools-extra ninja-build \
  libcxx libcxx-devel libcxxabi libcxxabi-devel \
  lapack64 blas64 python3 python3-devel

git clone https://github.com/raspa3/raspa3.git
cd raspa3
cmake -B build --preset=linux-x86_64-fedora-40
ninja -C build
ninja -C build install
```

### 1.4 macOS (Homebrew)

```zsh
brew install llvm lld hdf5 libaec ninja cmake doxygen graphviz lapack
export PATH="$(brew --prefix llvm)/bin:$PATH"  # clang‑18
export HDF5_ROOT="$(brew --prefix hdf5)"
git clone https://github.com/raspa3/raspa3.git
cd raspa3
cmake -B build --preset=macos-apple-silicon  # or macos-x64
ninja -C build
ninja -C build install
```

---

## 2. CMake Presets

Run `cmake --list-presets` to see every preset.
Common shortcuts:

| Preset                                 | Target                |
| -------------------------------------- | --------------------- |
| linux\_conda                           | Generic Linux + Conda |
| linux-x86\_64-ubuntu-24                | Ubuntu 24             |
| linux-x86\_64-fedora-40                | Fedora 40             |
| mac\_conda                             | macOS + Conda         |
| macos-apple-silicon                    | macOS Apple Silicon   |
| windows\_conda\_raspa3                 | Windows + Conda       |

---


For upstream release builds on other platforms, see the [upstream source guide](https://github.com/iRASPA/RASPA3/blob/main/docs/manual/installing_from_source.md).
