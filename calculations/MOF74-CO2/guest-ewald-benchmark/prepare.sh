#!/bin/sh
# Make one run directory for each benchmark mode from example 9.
# Environment: CYCLES (production cycles, default 4), MODES (default: all modes of set_mode.py),
# SEED (RandomSeed of all modes, default: the seed of example 9), RUNS (directory for the run directories,
# absolute or relative to this directory, default runs),
# EXAMPLE_DIR (default: examples/raspa3_mbx/9_gpu_co2_mg_mof74 of this repository).
set -eu

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
example=${EXAMPLE_DIR:-$here/../../../examples/raspa3_mbx/9_gpu_co2_mg_mof74}
cycles=${CYCLES:-4}
seed=${SEED:-}
modes=${MODES:-"cpu gpu-pme gpu-full ge-cpu ge-gpu-pme ge-gpu-full"}
case ${RUNS:-runs} in
  /*) runs=$RUNS ;;
  *) runs=$here/${RUNS:-runs} ;;
esac
inputs="Mg_MOF74_pacman.cif co2.json force_field.json mbx.json simulation.json start.json"

for file in $inputs; do
  if [ ! -f "$example/$file" ]; then
    echo "Cannot find $example/$file. Set EXAMPLE_DIR." >&2
    exit 1
  fi
done

# Check all modes first. Thus an error does not leave some of the modes prepared.
checked=
for mode in $modes; do
  python3 "$here/set_mode.py" --check "$mode" "$cycles" ${seed:+"$seed"}
  case " $checked " in
    *" $mode "*) echo "MODES has $mode more than one time." >&2; exit 1 ;;
  esac
  checked="$checked $mode"
  if [ -e "$runs/$mode" ]; then
    echo "$runs/$mode exists. Remove it first." >&2
    exit 1
  fi
done

for mode in $modes; do
  directory=$runs/$mode
  # Make the directory under a temporary name. Thus a failure leaves no directory that seems prepared.
  mkdir -p "$runs"
  temporary=$(mktemp -d "$runs/.$mode.XXXXXXXX")
  for file in $inputs; do
    cp "$example/$file" "$temporary/"
  done
  python3 "$here/set_mode.py" "$temporary" "$mode" "$cycles" ${seed:+"$seed"}
  mv -T "$temporary" "$directory"
  echo "prepared $directory"
done
