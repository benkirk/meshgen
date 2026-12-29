#!/bin/bash
# Poisson's distance and direction beside the exact ones (finding P4), on five shapes and on two of our own meshes, and the windows that pictures.py
# draws. The meshes are those that experiments/baseline.sh makes.
#
#   bin/dev experiments/baseline.sh out/meshes
#   bin/dev experiments/b4-wall-distance/compare_poisson.sh out/meshes out/poisson
#   python experiments/b4-wall-distance/pictures.py out/poisson          # after source etc/config_env.sh
#
# compare_poisson.sh MESHES DIRECTORY: DIRECTORY must not be there. All the tables are printed.
set -euo pipefail
[ $# -eq 2 ] || { echo "usage: compare_poisson.sh MESHES DIRECTORY" >&2; exit 2; }
[ ! -e "$2" ] || { echo "compare_poisson.sh: $2 is there already" >&2; exit 2; }
program="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/compare_poisson" from="$(cd "$1" && pwd)"
mkdir -p "$2" && cd "$2"
run() { local name=$1; shift; "$program" "$@" -pc_type cholesky -pc_factor_mat_solver_type cholmod 2>&1 | grep -v "This code is" > "$name.table"; }
run 1-circle circle 512 & run 2-ellipse ellipse 512 & run 3-corner-coarse corner 96 & run 3-corner-fine corner 192 & run 4-sphere sphere 40 & run 5-box-coarse box 20 & wait
run 5-box-fine box 40 window 0 1 0 1 0.5 box.txt & run 7-cone "$from/cone-block/cone.L0.exo" 1 &
run 6-flare-L0 "$from/flare/flare.L0.exo" 1 window -1 1 -1 1 0 whole.txt & run 6-flare-L1 "$from/flare/flare.L1.exo" 1 window 0.085 0.122 0.03 0.062 0 flare.txt & wait
for name in 1-circle 2-ellipse 3-corner-coarse 3-corner-fine 4-sphere 5-box-coarse 5-box-fine 6-flare-L0 6-flare-L1 7-cone; do [ -s $name.table ] || { echo "$name FAILED" >&2; exit 1; }; cat $name.table; done
