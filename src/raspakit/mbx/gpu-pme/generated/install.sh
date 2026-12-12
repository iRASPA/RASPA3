#!/usr/bin/env bash
set -euo pipefail
source_dir=$1
objects=$2
nvcc=$3
shift 3
here=$(cd "$(dirname "$0")" && pwd)
python3 "$here/prepare.py" "$source_dir" "$objects"
"$nvcc" -std=c++17 -O3 --fmad=false -Xcompiler=-fPIC "$@" -I"$objects" \
    -c "$here/generated_pip.cu" -o "$objects/generated-pip.o"
