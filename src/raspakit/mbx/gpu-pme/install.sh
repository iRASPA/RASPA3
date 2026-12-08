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
python3 "$tools_dir/prepare.py" "$source_dir" --with-cuda-framework-field
objects=$(mktemp -d)
trap 'rm -rf -- "$objects"' EXIT
for unit in guest_pme_cuda full-electrostatics/full_water full-electrostatics/full_co2; do
    "$nvcc" -std=c++17 -O3 -Xcompiler=-fPIC "${arch_flags[@]}" "${host_flags[@]}" \
        -c "$tools_dir/$unit.cu" -o "$objects/${unit##*/}.o"
done
"$nvcc" --cudart shared -shared "${arch_flags[@]}" "${host_flags[@]}" "$objects"/*.o -lcufft \
    -o "$objects/libmbx_guest_pme_cuda.so"
install -m 755 "$objects/libmbx_guest_pme_cuda.so" "$prefix/lib/"
cd "$source_dir"
autoreconf -fi
# MBX's standalone tools request static linkage; RASPA only requires the shared library and the public headers.
export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
LDFLAGS="-L$prefix/lib ${LDFLAGS:-}" LIBS="-lmbx_guest_pme_cuda ${LIBS:-}" \
    ./configure --prefix="$prefix" --enable-shared --disable-static
make -C src -j"${JOBS:-4}" libmbx.la
make -C src install-libLTLIBRARIES install-nobase_includeHEADERS
make install-nobase_includeHEADERS install-pkgconfigDATA
