#!/usr/bin/env bash
set -euo pipefail
source_dir=$1
objects=$2
nvcc=$3
shift 3
here=$(cd "$(dirname "$0")" && pwd)
has_arch=0
for arg in "$@"; do
    case "$arg" in
        -arch|-arch=*|--gpu-architecture|--gpu-architecture=*|-gencode|-gencode=*|--generate-code|--generate-code=*)
            has_arch=1
            break
            ;;
    esac
done
arch_flags=()
if [[ $has_arch -eq 0 ]]; then
    if [[ -n ${CUDAARCHS:-} ]]; then
        cuda_archs=$CUDAARCHS
    elif [[ -n ${CUDAARCH:-} ]]; then
        arch_flags=(-arch "$CUDAARCH")
        cuda_archs=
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
fi
python3 "$here/prepare.py" "$source_dir" "$objects"
"$nvcc" -std=c++17 -O3 --fmad=false -Xcompiler=-fPIC "${arch_flags[@]}" "$@" -I"$objects" \
    -c "$here/generated_pip.cu" -o "$objects/generated-pip.o"
