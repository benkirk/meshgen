#!/bin/bash
# The wall distance on the HEG cylinder, the made-up flare and double cone, three levels each, and the shell, and what along_columns says of
# it. The meshes are those that experiments/baseline.sh makes.
#
#   bin/dev experiments/baseline.sh out/meshes
#   bin/dev experiments/b4-wall-distance/shapes.sh out/meshes out/distances
#
# shapes.sh MESHES DIRECTORY: DIRECTORY must not be there; it gets a mesh with its fields and a table for each, and all the tables are printed.
set -euo pipefail
[ $# -eq 2 ] || { echo "usage: shapes.sh MESHES DIRECTORY" >&2; exit 2; }
[ ! -e "$2" ] || { echo "shapes.sh: $2 is there already" >&2; exit 2; }
export root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)" from="$(cd "$1" && pwd)"
mkdir -p "$2" && cd "$2"
one() {
  name=$1 file=$2; shift 2
  { echo "== $name"
    TIMEFORMAT='mesh_distance, reading, writing and reading back: %R s'
    time "$root/build/mesh_distance" "$from/$file" "$name.exo" 1
    "$root/build/experiments/along_columns" "$name.exo" 1 "$@"; } 2>&1 | grep -v "This code is untested" > "$name.txt" # libMesh's word on a call of its own
}
export -f one
{ for level in 0 1 2; do
    echo "one heg.L$level heg/heg.L$level.exo"
    echo "one flare.L$level flare/flare.L$level.exo 2 $root/experiments/flare/made-up.case"
    echo "one cone.L$level cone-block/cone.L$level.exo 2 $root/experiments/double-cone/made-up-block.case"
  done
  echo "one shell shell8/shell8.e"; } | tr '\n' '\0' | xargs -0 -P 4 -I{} bash -euo pipefail -c '{}'
cat heg.*.txt flare.*.txt cone.*.txt shell.txt
