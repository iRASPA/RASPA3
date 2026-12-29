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
if [[ -n ${CONDA_PREFIX:-} ]]; then
    if [[ -z ${CC:-} && -x "$CONDA_PREFIX/bin/clang" ]]; then export CC="$CONDA_PREFIX/bin/clang"; fi
    if [[ -z ${CXX:-} && -x "$CONDA_PREFIX/bin/clang++" ]]; then export CXX="$CONDA_PREFIX/bin/clang++"; fi
fi
# The companion and MBX must use compatible host C++ ABIs. CUDAHOSTCXX can select nvcc's host compiler.
host_flags=()
if [[ -n ${CUDAHOSTCXX:-} ]]; then host_flags=(-ccbin "$CUDAHOSTCXX"); fi
if [[ -n ${NVCCFLAGS:-} ]]; then
    read -r -a extra_nvcc_flags <<< "$NVCCFLAGS"
    host_flags+=("${extra_nvcc_flags[@]}")
fi
arch_flags=()
if [[ -n ${CUDAARCHS:-} ]]; then
    cuda_archs=$CUDAARCHS
elif [[ -n ${CUDAARCH:-} ]]; then
    cuda_archs=$CUDAARCH
else
    cuda_archs="80;89;90"
fi
if [[ -n $cuda_archs ]]; then
    IFS=';, ' read -r -a arch_list <<< "$cuda_archs"
    last_arch=
    for raw_arch in "${arch_list[@]}"; do
        arch=${raw_arch#sm_}
        arch=${arch#compute_}
        [[ -n $arch ]] || continue
        if [[ $arch == *-real ]]; then
            num=${arch%-real}
            arch_flags+=(-gencode "arch=compute_${num},code=sm_${num}")
        elif [[ $arch == *-virtual ]]; then
            num=${arch%-virtual}
            arch_flags+=(-gencode "arch=compute_${num},code=compute_${num}")
        else
            arch_flags+=(-gencode "arch=compute_${arch},code=sm_${arch}")
            last_arch=$arch
        fi
    done
    if [[ -n $last_arch ]]; then
        arch_flags+=(-gencode "arch=compute_${last_arch},code=compute_${last_arch}")
    fi
fi
python3 "$tools_dir/prepare.py" "$source_dir" --with-cuda-framework-field
objects=$(mktemp -d)
trap 'rm -rf -- "$objects"' EXIT
python3 "$tools_dir/water-dimer/prepare.py" "$source_dir" "$objects/mbpol_dimer_generated.cuh"
"$nvcc" -std=c++17 -O3 --fmad=false -Xcompiler=-fPIC "${arch_flags[@]}" "${host_flags[@]}" \
    -I"$objects" -c "$tools_dir/water-dimer/water_dimer.cu" -o "$objects/water_dimer.o"
python3 "$tools_dir/energy-terms/prepare_co2_dimer.py" "$source_dir" "$objects/co2_dimer_generated.cuh"
python3 "$tools_dir/energy-terms/prepare_co2_trimer.py" "$source_dir" "$objects/co2_trimer_model.cuh"
python3 "$tools_dir/energy-terms/prepare_li_water_trimer.py" "$source_dir" "$objects/li_water_trimer_model.cuh"
python3 "$tools_dir/energy-terms/prepare_water_trimer.py" "$source_dir" "$objects/water_trimer_model.cuh"
for unit in term_result_batch accepted_pair_pip local_real_dispersion reciprocal_dispersion co2_trimer water_trimer water_trimer_gradient li_water_trimer co2_trial_geometry; do
    optimization=-O3
    [[ $unit != co2_trimer && $unit != water_trimer && $unit != water_trimer_gradient && $unit != li_water_trimer ]] || optimization=-O2
    "$nvcc" -std=c++17 "$optimization" --fmad=false -Xcompiler=-fPIC "${arch_flags[@]}" "${host_flags[@]}" \
        -I"$objects" -I"$tools_dir/full-electrostatics" -I"$tools_dir/dispersion" \
        -c "$tools_dir/energy-terms/$unit.cu" -o "$objects/$unit.o"
done
dx_flags=()
if [[ -n ${MATHDX_INCLUDE_DIR:-} ]]; then
    if [[ ! -r "$MATHDX_INCLUDE_DIR/cufftdx.hpp" ]]; then
        echo "install.sh: cannot read $MATHDX_INCLUDE_DIR/cufftdx.hpp" >&2
        exit 1
    fi
    dx_flags=(-DRASPA_WATER_CUFFTDX -I"$MATHDX_INCLUDE_DIR")
fi
for unit in guest_pme_cuda full-electrostatics/full_water full-electrostatics/full_co2 full-electrostatics/mixed_real; do
    "$nvcc" -std=c++17 -O3 -Xcompiler=-fPIC "${arch_flags[@]}" "${host_flags[@]}" \
        "${dx_flags[@]}" -c "$tools_dir/$unit.cu" -o "$objects/${unit##*/}.o"
done
bash "$tools_dir/generated/install.sh" "$source_dir" "$objects" "$nvcc" "${arch_flags[@]}" "${host_flags[@]}"
"$nvcc" --cudart shared -shared -Xlinker -soname,libmbx_guest_pme_cuda.so \
    "${arch_flags[@]}" "${host_flags[@]}" "$objects"/*.o -lcufft \
    -o "$objects/libmbx_guest_pme_cuda.so"
install -m 755 "$objects/libmbx_guest_pme_cuda.so" "$prefix/lib/"
cd "$source_dir"
autoreconf -fi
# MBX's standalone tools request static linkage; RASPA only requires the shared library and the public headers.
export LD_LIBRARY_PATH="$prefix/lib${CONDA_PREFIX:+:$CONDA_PREFIX/lib}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cfg_cppflags="-Dfftw_cleanup=raspa_mbx_fftw_cleanup${FFTW_HOME:+ -I$FFTW_HOME/include}${CONDA_PREFIX:+ -I$CONDA_PREFIX/include}${CPPFLAGS:+ $CPPFLAGS}"
cfg_cxxflags="${CXXFLAGS:--O2} -include algorithm"
cfg_ldflags="-L$prefix/lib${FFTW_HOME:+ -L$FFTW_HOME/lib}${CONDA_PREFIX:+ -L$CONDA_PREFIX/lib}${LDFLAGS:+ $LDFLAGS}"
CPPFLAGS="$cfg_cppflags" CXXFLAGS="$cfg_cxxflags" LDFLAGS="$cfg_ldflags" LIBS="-lmbx_guest_pme_cuda ${LIBS:-}" \
    ./configure --prefix="$prefix" --enable-shared --disable-static
make -C src -j"${JOBS:-4}" libmbx.la
make -C src install-libLTLIBRARIES install-nobase_includeHEADERS
make install-nobase_includeHEADERS install-pkgconfigDATA
