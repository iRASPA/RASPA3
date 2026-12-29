#!/bin/sh
set -eu

script_directory=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_root=$(CDPATH= cd -- "$script_directory/../../.." 2>/dev/null && pwd || true)

if [ -n "${RASPA3_EXECUTABLE:-}" ]; then
  case $RASPA3_EXECUTABLE in
    /*) raspa3_executable=$RASPA3_EXECUTABLE ;;
    */*) raspa3_executable=$(CDPATH= cd -- "$(dirname -- "$RASPA3_EXECUTABLE")" && pwd)/$(basename -- "$RASPA3_EXECUTABLE") ;;
    *) raspa3_executable=$(command -v "$RASPA3_EXECUTABLE") || {
         echo "Cannot find RASPA3_EXECUTABLE on PATH: $RASPA3_EXECUTABLE" >&2
         exit 127
       } ;;
  esac
elif command -v raspa3 >/dev/null 2>&1; then
  raspa3_executable=$(command -v raspa3)
elif [ -n "$repo_root" ] && [ -f "$repo_root/build-mbx-app/app/raspa3" ] && [ -x "$repo_root/build-mbx-app/app/raspa3" ]; then
  raspa3_executable=$repo_root/build-mbx-app/app/raspa3
elif [ -n "$repo_root" ] && [ -f "$repo_root/build-mbx/app/raspa3" ] && [ -x "$repo_root/build-mbx/app/raspa3" ]; then
  raspa3_executable=$repo_root/build-mbx/app/raspa3
elif [ -n "$repo_root" ] && [ -f "$repo_root/build/app/raspa3" ] && [ -x "$repo_root/build/app/raspa3" ]; then
  raspa3_executable=$repo_root/build/app/raspa3
else
  echo "Load an MBX-enabled RASPA3 installation or set RASPA3_EXECUTABLE=/absolute/path/to/raspa3." >&2
  exit 127
fi

if [ ! -f "$raspa3_executable" ] || [ ! -x "$raspa3_executable" ]; then
  echo "RASPA3 executable is not a regular executable file: $raspa3_executable" >&2
  exit 126
fi

# Keep all input lookup inside this example, including after copying it elsewhere.
export RASPA_DIR=$script_directory
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export MBX_GPU_ELECTROSTATICS=${MBX_GPU_ELECTROSTATICS:-1}
export MBX_GPU_FRAMEWORK_FIELD=${MBX_GPU_FRAMEWORK_FIELD:-1}
export MBX_DISPERSION_ENERGY_ONLY=${MBX_DISPERSION_ENERGY_ONLY:-1}
cd "$script_directory"
exec "$raspa3_executable" "$@"
