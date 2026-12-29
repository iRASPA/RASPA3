#!/bin/sh
set -eu

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 EXAMPLE_DIRECTORY [--opencl]" >&2
  exit 2
fi
script_directory=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
example_name=${1#./}
example_name=${example_name%/}
case $example_name in
  ""|*/*|.|..) echo "Choose a numbered example directory in $script_directory." >&2; exit 2 ;;
esac
example_directory=$script_directory/$example_name
shift
if [ ! -x "$example_directory/run.sh" ] || [ ! -f "$example_directory/simulation.json" ]; then
  echo "No runnable example found: $example_directory" >&2
  exit 2
fi
exec "$example_directory/run.sh" "$@"
