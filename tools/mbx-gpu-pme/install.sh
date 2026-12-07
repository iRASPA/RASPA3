#!/usr/bin/env bash
# Build the CUDA companion and patched MBX headers/library into the selected prefix.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash install.sh MBX_WORKING_SOURCE INSTALL_PREFIX" >&2
    exit 2
fi
tools_dir=$(cd "$(dirname "$0")" && pwd)
source_dir=$(cd "$1" && pwd)
mkdir -p "$2/lib"
prefix=$(cd "$2" && pwd)
nvcc=${NVCC:-nvcc}
# The companion and MBX must use compatible host C++ ABIs. CUDAHOSTCXX can select nvcc's host compiler.
host_flags=()
if [[ -n ${CUDAHOSTCXX:-} ]]; then host_flags=(-ccbin "$CUDAHOSTCXX"); fi
arch_flags=()
if [[ -n ${CUDAARCH:-} ]]; then arch_flags=(-arch "$CUDAARCH"); fi
python3 "$tools_dir/prepare.py" "$source_dir"
"$nvcc" -std=c++17 -O3 --cudart shared -Xcompiler=-fPIC -shared "${arch_flags[@]}" "${host_flags[@]}" \
    "$tools_dir/guest_pme_cuda.cu" -lcufft -o "$prefix/lib/libmbx_guest_pme_cuda.so"
cd "$source_dir"
autoreconf -fi
# MBX's standalone tools request static linkage; RASPA only requires the shared library and the public headers.
export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
LDFLAGS="-L$prefix/lib ${LDFLAGS:-}" LIBS="-lmbx_guest_pme_cuda ${LIBS:-}" \
    ./configure --prefix="$prefix" --enable-shared --disable-static
make -C src -j"${JOBS:-4}" libmbx.la
make -C src install-libLTLIBRARIES install-nobase_includeHEADERS
make install-nobase_includeHEADERS install-pkgconfigDATA
