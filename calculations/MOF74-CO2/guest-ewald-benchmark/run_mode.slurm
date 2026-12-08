#!/bin/bash
# One benchmark run. submit.sh gives the partition, the GPU request, the number of cores, the time limit and the
# run directory.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --export=ALL

set -uo pipefail

directory=${1:?Give the run directory}

if [ -n "${RASPA3_MODULE:-}" ]; then
  # If submit.sh runs in dash, the job does not get the exported bash function 'module'. Then the script reads the
  # set-up file of the module system. If 'module' fails, the job stops: it does not use another raspa3 on PATH.
  if ! type module > /dev/null 2>&1; then
    for init in "${MODULESHOME:-/nonexistent}/init/bash" /etc/profile.d/lmod.sh /etc/profile.d/modules.sh; do
      if [ -r "$init" ]; then
        set +u
        # shellcheck disable=SC1090
        . "$init"
        set -u
        break
      fi
    done
  fi
  set +u
  module purge && module add "$RASPA3_MODULE"
  loaded=$?
  set -u
  if [ "$loaded" != 0 ]; then
    echo "Cannot load the module $RASPA3_MODULE (status $loaded)." >&2
    exit 127
  fi
fi
if [ -n "${RASPA3_EXECUTABLE:-}" ]; then
  executable=$(command -v "$RASPA3_EXECUTABLE") || executable=
elif [ -n "${RASPA3_MODULE:-}" ]; then
  executable=$(command -v raspa3) || {
    echo "The module $RASPA3_MODULE gives no raspa3." >&2
    exit 127
  }
else
  executable=$(command -v raspa3) || executable=
fi
case $executable in
  '' | /*) ;;
  *) executable=$(CDPATH= cd -- "$(dirname -- "$executable")" && pwd)/$(basename -- "$executable") ;;
esac
if [ -z "$executable" ] || [ ! -f "$executable" ] || [ ! -x "$executable" ]; then
  echo "Cannot find the raspa3 executable${RASPA3_EXECUTABLE:+ $RASPA3_EXECUTABLE}." \
    "Set RASPA3_EXECUTABLE or RASPA3_MODULE." >&2
  exit 127
fi
cd "$directory" || exit 1
if [[ -e job_info.txt || -e stdout.txt || -e stderr.txt || -d output ]]; then
  echo "Run directory already contains results. Prepare a fresh RUNS directory." >&2
  exit 1
fi

# shellcheck disable=SC1091
. ./mode.env
export MBX_GPU_ELECTROSTATICS RASPA_MBX_STEPS_PER_CYCLE
export MBX_GPU_FRAMEWORK_FIELD=0 MBX_GPU_FULL_SETUP_REUSE=1
export RASPA_DIR=$PWD
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-32}}
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=false
# The same process settings in all modes.
export MBX_DISPERSION_ENERGY_ONLY=1
# Diagnostics for analyze.py.
export RASPA_MBX_TRACE_BLOCKS=1
export RASPA_MBX_CACHE_STATS=1
export RASPA_MBX_TERM_TIMING=${RASPA_MBX_TERM_TIMING:-0}
case $RASPA_MBX_TERM_TIMING in
  0|1) ;;
  *) echo "RASPA_MBX_TERM_TIMING must be 0 or 1." >&2; exit 1 ;;
esac

{
  echo "mode $BENCHMARK_MODE"
  echo "host $(hostname)"
  echo "job ${SLURM_JOB_ID:-none}"
  echo "threads $OMP_NUM_THREADS"
  echo "start $(date -Is)"
  echo "module ${RASPA3_MODULE:-none}"
  echo "executable $executable"
  echo "executable_sha256 $(sha256sum "$executable" | cut -d' ' -f1)"
  ldd "$executable" | grep -i -E 'mbx|cuda|fftw' | sed 's/^[[:space:]]*/library /'
  env | grep -E '^(MBX_|RASPA_MBX_|OMP_NUM_THREADS|CUDA_VISIBLE_DEVICES)' | sort | sed 's/^/env /'
  if [ "$BENCHMARK_USES_GPU" = 1 ]; then
    nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader | sed 's/^/gpu /'
  fi
  lscpu | grep -E '^(Model name|Socket|Core|Thread|CPU\(s\))' | sed 's/^/cpu /'
} > job_info.txt 2>&1

# Slurm sends SIGTERM at the time limit and on scancel. raspa3 then writes a binary restart file at the end of the
# cycle and stops. This shell gives the signal to raspa3 and waits for it, so that job_info.txt gets the exit
# status and the wall time.
signals=
forward() {
  signals="$signals $1"
  interrupted=1
  kill -s "$1" "$pid" 2> /dev/null
}
start=$(date +%s.%N)
"$executable" > stdout.txt 2> stderr.txt &
pid=$!
trap 'forward TERM' TERM
trap 'forward INT' INT
trap 'forward USR1' USR1
status=
while [ -z "$status" ]; do
  interrupted=
  wait "$pid"
  code=$?
  # A trapped signal stops wait with a status above 128 while raspa3 continues. Then wait again.
  if [ -z "$interrupted" ] || [ "$code" -le 128 ]; then
    status=$code
  fi
done
end=$(date +%s.%N)

{
  echo "end $(date -Is)"
  if [ -n "$signals" ]; then
    echo "signals$signals"
  fi
  echo "exit_status $status"
  awk -v a="$start" -v b="$end" 'BEGIN { printf "wall_seconds %.3f\n", b - a }'
} >> job_info.txt
exit "$status"
