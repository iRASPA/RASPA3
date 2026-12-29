#!/usr/bin/env bash
# Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme/tests.
# Runs the numerical check of the CUDA PME path on a computer without a GPU and without the CUDA toolkit.
# The script compiles the companion source as host C++ with the stand-in headers in cpu-standin/ (the
# kernels run on the host, and FFTW does the transforms of cuFFT). It tests prepare.py and
# prepare_dispersion.py, the helPME bridge and the spread, convolution and interpolation logic. It compiles the
# prepared electrostatics.cpp and dispersion.cpp and checks that they import the companion functions weakly.
# It does not test nvcc, cuFFT, a device or the kernels of the full GPU electrostatics (full-electrostatics/).
#
# Usage: bash check-cpu-standin.sh MBX_SOURCE NEW_WORK_DIRECTORY
# MBX_SOURCE is a pristine or prepared working copy of MBX 0e01b75. The script copies src/Makefile.am, the headers and the
# sources that prepare.py changes, and does not change MBX_SOURCE. NEW_WORK_DIRECTORY must not exist. The
# variables CXX, FFTW_HOME, CPPFLAGS and LDFLAGS select the compiler, an FFTW installation and more compiler
# and linker flags.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash check-cpu-standin.sh MBX_SOURCE NEW_WORK_DIRECTORY" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
tools=$(dirname "$here")
source_dir=$(cd "$1" && pwd)
mkdir "$2"
work=$(cd "$2" && pwd)
is_darwin=0
if [[ $(uname) == Darwin ]]; then
    is_darwin=1
fi
if [[ -n ${CXX:-} ]]; then
    cxx=$CXX
elif [[ $is_darwin -eq 1 && -n ${CONDA_PREFIX:-} && -x "$CONDA_PREFIX/bin/clang++" ]]; then
    cxx="$CONDA_PREFIX/bin/clang++"
elif [[ $is_darwin -eq 1 && -x "/opt/homebrew/opt/llvm/bin/clang++" ]]; then
    cxx="/opt/homebrew/opt/llvm/bin/clang++"
elif [[ $is_darwin -eq 1 && -x "/usr/local/opt/llvm/bin/clang++" ]]; then
    cxx="/usr/local/opt/llvm/bin/clang++"
else
    cxx=c++
fi
fftw_include=()
fftw_lib=()
if [[ -n ${FFTW_HOME:-} ]]; then
    fftw_include=(-I"$FFTW_HOME/include")
    fftw_lib=(-L"$FFTW_HOME/lib")
elif [[ -n ${CONDA_PREFIX:-} && -f "$CONDA_PREFIX/include/fftw3.h" ]]; then
    fftw_include=(-I"$CONDA_PREFIX/include")
    fftw_lib=(-L"$CONDA_PREFIX/lib")
elif [[ $is_darwin -eq 1 && -f "/opt/homebrew/include/fftw3.h" ]]; then
    fftw_include=(-I"/opt/homebrew/include")
    fftw_lib=(-L"/opt/homebrew/lib")
    if [[ -d "/opt/homebrew/opt/libomp" ]]; then
        fftw_include+=(-I"/opt/homebrew/opt/libomp/include")
        fftw_lib+=(-L"/opt/homebrew/opt/libomp/lib")
    fi
elif [[ $is_darwin -eq 1 && -f "/usr/local/include/fftw3.h" ]]; then
    fftw_include=(-I"/usr/local/include")
    fftw_lib=(-L"/usr/local/lib")
    if [[ -d "/usr/local/opt/libomp" ]]; then
        fftw_include+=(-I"/usr/local/opt/libomp/include")
        fftw_lib+=(-L"/usr/local/opt/libomp/lib")
    fi
fi
read -r -a cppflags <<< "${CPPFLAGS:-}"
read -r -a ldflags <<< "${LDFLAGS:-}"
# The ${a[@]+"${a[@]}"} form keeps empty arrays valid under set -u in bash older than 4.4.
compile_flags=(${cppflags[@]+"${cppflags[@]}"} ${fftw_include[@]+"${fftw_include[@]}"})
link_flags=(${ldflags[@]+"${ldflags[@]}"} ${fftw_lib[@]+"${fftw_lib[@]}"})

"$cxx" -std=c++17 -fsyntax-only "$here/check-electrostatics-dispatch.cpp"

# Prepare the copy twice and verify that toggling the device hooks reproduces the same GPU sources.
mkdir "$work/mbx"
(cd "$source_dir" &&
    printf '%s\n' src/Makefile.am src/bblock/system.cpp src/potential/electrostatics/electrostatics.cpp \
        src/potential/electrostatics/fields.cpp src/potential/dispersion/dispersion.cpp &&
    find src \( -name '*.h' -o -name '*.hpp' -o -name '*.inc' \) -print) |
    tar -C "$source_dir" -cf - -T - | tar -C "$work/mbx" -xf -
if command -v sha256sum >/dev/null 2>&1; then
    list() { (cd "$1" && find . -type f -exec sha256sum {} + | sort -k2); }
else
    list() { (cd "$1" && find . -type f -exec shasum -a 256 {} + | sort -k2); }
fi
python3 "$tools/prepare.py" --without-device-hooks "$work/mbx"
python3 "$tools/prepare.py" "$work/mbx"
list "$work/mbx" > "$work/first.sha256"
python3 "$tools/prepare.py" "$work/mbx"
list "$work/mbx" > "$work/second.sha256"
cmp "$work/first.sha256" "$work/second.sha256"
python3 "$tools/prepare.py" --without-device-hooks "$work/mbx"
python3 "$tools/prepare.py" "$work/mbx"
list "$work/mbx" > "$work/third.sha256"
cmp "$work/first.sha256" "$work/third.sha256"

# The prepared MBX sources compile. libmbx is linked without the companion: each companion function must be
# a weak import (guest_pme_cuda.h), so that a CPU-only program does not need CUDA at link or load time.
mkdir "$work/generated"
echo '#define MBX_VERSION "1.4.0"' > "$work/generated/mbx_version.h"
for unit in potential/electrostatics/electrostatics potential/dispersion/dispersion; do
    "$cxx" -std=c++17 -O0 -fopenmp -include algorithm -DHAVE_FFTWD=1 -I"$work/mbx/src" -I"$work/generated" \
        ${compile_flags[@]+"${compile_flags[@]}"} -c "$work/mbx/src/$unit.cpp" -o "$work/${unit##*/}.o"
    if command -v nm > /dev/null; then
        if [[ $(uname) == Darwin ]]; then
            # (nm of Mach-O marks a weak import in its long form only)
            strong=$(nm -m "$work/${unit##*/}.o" |
                awk '/\(undefined\)/ && !/weak/ && $NF ~ /^_?(mbx_gpu_|mbx_full_|_ZN7mbx_gpu)/ { print $NF }')
        else
            strong=$(nm "$work/${unit##*/}.o" | awk '$1 == "U" && $2 ~ /^(mbx_gpu_|mbx_full_|_ZN7mbx_gpu)/')
        fi
        if [[ -n $strong ]]; then
            echo "check-cpu-standin.sh: strong references to the companion in $unit.cpp: $strong" >&2
            exit 1
        fi
    fi
done
echo "check-cpu-standin.sh: prepared electrostatics.cpp and dispersion.cpp compiled"

# kernel<<<blocks, threads>>>(arguments)  ->  shim_launch(kernel, blocks, threads, arguments)
sed -E 's/([A-Za-z_]+)<<<(.*), threads>>>\(/shim_launch(\1, \2, threads, /' "$tools/guest_pme_cuda.cu" \
    > "$work/guest_pme_host.cpp"
if grep -q '<<<' "$work/guest_pme_host.cpp"; then
    echo "check-cpu-standin.sh: a kernel launch was not translated" >&2
    exit 1
fi
if [[ $is_darwin -eq 1 ]]; then
    shared_output="$work/libmbx_guest_pme_cuda.dylib"
    shared_flags=(-Wl,-install_name,@rpath/libmbx_guest_pme_cuda.dylib)
    gc_flags=(-Wl,-dead_strip)
else
    shared_output="$work/libmbx_guest_pme_cuda.so"
    shared_flags=()
    gc_flags=(-Wl,--gc-sections)
fi
"$cxx" -std=c++17 -O2 -Wall -Wextra -fPIC -shared -pthread -I"$here/cpu-standin" -I"$tools" \
    ${compile_flags[@]+"${compile_flags[@]}"} ${shared_flags[@]+"${shared_flags[@]}"} "$work/guest_pme_host.cpp" \
    ${link_flags[@]+"${link_flags[@]}"} -lfftw3 -o "$shared_output"
for program in "$tools/check-reciprocal.cpp" "$here/check-standin-faults.cpp"; do
    "$cxx" -std=c++17 -O2 -fopenmp -pthread -DHAVE_FFTWD=1 -I"$work/mbx/src" \
        ${compile_flags[@]+"${compile_flags[@]}"} "$program" \
        -L"$work" -Wl,-rpath,"$work" ${link_flags[@]+"${link_flags[@]}"} -lmbx_guest_pme_cuda -lfftw3 \
        -o "$work/$(basename "$program" .cpp)"
done
export LD_LIBRARY_PATH="$work${FFTW_HOME:+:$FFTW_HOME/lib}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export DYLD_LIBRARY_PATH="$work${FFTW_HOME:+:$FFTW_HOME/lib}${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"

# cuFFT does not specify Z2D for input that is not Hermitian on the end planes. The stand-in completes these
# planes from the lower or from the upper member of each conjugate pair (cpu-standin/cufft.h). Use both.
# Many calls are small. Passive waiting keeps four OpenMP threads fast also on a busy computer.
OMP_NUM_THREADS=1 MBX_STANDIN_C2R=lower "$work/check-reciprocal"
OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive MBX_STANDIN_C2R=upper "$work/check-reciprocal"
OMP_NUM_THREADS=1 "$work/check-standin-faults"

"$cxx" -x c++ -std=c++17 -O2 -I"$here/cpu-standin" "$here/check-full-site-parameters.cu" -o "$work/check-full-parameters"
MBX_GPU_PME_REUSE_STATS=1 "$work/check-full-parameters"
"$cxx" -std=c++17 -O2 -ffunction-sections -fdata-sections "${gc_flags[@]}" -fopenmp -include algorithm -DHAVE_FFTWD=1 \
    -I"$work/mbx/src" -I"$work/generated" ${compile_flags[@]+"${compile_flags[@]}"} "$here/check-full-mesh.cpp" \
    ${link_flags[@]+"${link_flags[@]}"} -lfftw3 -o "$work/check-full-mesh"
for mode in default 0 1; do
    OMP_NUM_THREADS=1 MBX_GPU_PME_REUSE_STATS=1 "$work/check-full-mesh" "$mode" 2>"$work/mesh-$mode.log"
    if [[ $mode == 0 ]]; then expected="mesh_hits=0 mesh_builds=4"; else expected="mesh_hits=2 mesh_builds=2"; fi
    grep -F "MBX_GPU_FULL_SETUP_STATS $expected" "$work/mesh-$mode.log"
done
echo "check-cpu-standin.sh: all checks passed"
