#!/bin/sh
# Submit one job for each prepared run directory.
# Usage: sh submit.sh [mode ...]
# Environment:
#   PARTITION   Slurm partition with the GPU nodes (required). All modes use it, so that all modes use the same CPU.
#   GPU_GRES    GPU request of the GPU modes (default gpu:1).
#   NODELIST    Optional node name, to put all modes on the same node.
#   EXCLUSIVE   1 (default) requests the whole node, so that other jobs do not change the timing.
#   TIME_LIMIT  Optional time limit of each job (sbatch --time), for example 2-00:00:00.
#   THREADS     CPU cores and OpenMP threads of each job (default 32).
#   MODES       Modes to submit if no mode is given as an argument (default: each prepared directory in RUNS).
#   RUNS        Directory of the run directories, absolute or relative to this directory (default runs).
#   RASPA3_EXECUTABLE or RASPA3_MODULE  The same raspa3 for all modes. Without both, the raspa3 on PATH.
set -eu

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
: "${PARTITION:?Set PARTITION to the Slurm partition of the GPU nodes}"
gres=${GPU_GRES:-gpu:1}
exclusive=${EXCLUSIVE:-1}
threads=${THREADS:-32}
case $threads in
  '' | *[!0-9]* | 0)
    echo "THREADS must be a positive integer, not '$threads'." >&2
    exit 1
    ;;
esac
case ${RUNS:-runs} in
  /*) runs=$RUNS ;;
  *) runs=$here/${RUNS:-runs} ;;
esac
if [ $# -gt 0 ]; then
  MODES=$*
elif [ -z "${MODES:-}" ]; then
  MODES=
  for file in "$runs"/*/mode.env; do
    [ -f "$file" ] && MODES="$MODES $(basename "$(dirname "$file")")"
  done
fi
if [ -z "$(echo $MODES)" ]; then
  echo "No prepared run directory in $runs. Run prepare.sh first." >&2
  exit 1
fi

# Resolve the executable here, so that all jobs use one file, also with a relative path.
if [ -n "${RASPA3_EXECUTABLE:-}" ]; then
  executable=$(command -v "$RASPA3_EXECUTABLE") || {
    echo "Cannot find RASPA3_EXECUTABLE: $RASPA3_EXECUTABLE" >&2
    exit 127
  }
elif [ -z "${RASPA3_MODULE:-}" ]; then
  executable=$(command -v raspa3) || {
    echo "Set RASPA3_EXECUTABLE=/absolute/path/to/raspa3 or RASPA3_MODULE=<module>." >&2
    exit 127
  }
  echo "RASPA3_EXECUTABLE and RASPA3_MODULE are not set. All jobs use $executable."
else
  executable=
fi
if [ -n "$executable" ]; then
  case $executable in
    /*) ;;
    *) executable=$(CDPATH= cd -- "$(dirname -- "$executable")" && pwd)/$(basename -- "$executable") ;;
  esac
  if [ ! -f "$executable" ] || [ ! -x "$executable" ]; then
    echo "$executable is not an executable file." >&2
    exit 127
  fi
  RASPA3_EXECUTABLE=$executable
  export RASPA3_EXECUTABLE
fi

# Check all modes first. Thus an error does not stop the script after some jobs are submitted.
checked=
for mode in $MODES; do
  directory=$runs/$mode
  if [ ! -f "$directory/mode.env" ]; then
    echo "$directory is not prepared. Run prepare.sh first." >&2
    exit 1
  fi
  case " $checked " in
    *" $mode "*) echo "The mode $mode is given more than one time." >&2; exit 1 ;;
  esac
  checked="$checked $mode"
  for file in submitted.txt job_info.txt stdout.txt stderr.txt output; do
    if [ -e "$directory/$file" ]; then
      echo "$directory/$file exists. Prepare a fresh RUNS directory." >&2
      exit 1
    fi
  done
done

for mode in $MODES; do
  directory=$runs/$mode
  set -- --partition="$PARTITION" --job-name="ge-bench-$mode" --output="$directory/slurm-%j.out"
  set -- "$@" --cpus-per-task="$threads"
  if grep -q '^BENCHMARK_USES_GPU=1' "$directory/mode.env"; then
    set -- "$@" --gres="$gres"
  fi
  if [ -n "${NODELIST:-}" ]; then
    set -- "$@" --nodelist="$NODELIST"
  fi
  if [ "$exclusive" = 1 ]; then
    set -- "$@" --exclusive
  fi
  if [ -n "${TIME_LIMIT:-}" ]; then
    set -- "$@" --time="$TIME_LIMIT"
  fi
  job=$(sbatch "$@" "$here/run_mode.slurm" "$directory")
  echo "$mode: $job"
  echo "$job" > "$directory/submitted.txt"
done
