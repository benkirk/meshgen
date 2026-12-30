#!/bin/bash
# Poisson's distance and direction beside the exact ones (finding P4), on five shapes and on two of our own meshes, and the windows that pictures.py
# draws. The meshes are those that experiments/baseline.sh makes.
#
#   bin/dev experiments/baseline.sh out/meshes
#   bin/dev experiments/b4-wall-distance/compare_poisson.sh out/meshes out/poisson
#   python experiments/b4-wall-distance/pictures.py out/poisson          # after source etc/config_env.sh
#
# compare_poisson.sh MESHES DIRECTORY [smoothed|growing|power]: DIRECTORY must not be there. All the tables are printed. With "smoothed" each has the smoothed eikonal's too, for eight lengths e, and the windows have
# it for two (docs/SPRINT-eikonal.md, step E3); pictures.py then draws the pictures of experiments/eikonal/figures instead.
#
#   bin/dev experiments/b4-wall-distance/compare_poisson.sh out/meshes out/smoothed smoothed > experiments/eikonal/data/compare.txt          # half a minute
#
# With "growing" it has the nonlinear form's, whose e grows with the distance (step E4): FLOOR:GROWTH, the floor in parts of the furthest distance.
#
#   bin/dev experiments/b4-wall-distance/compare_poisson.sh out/meshes out/growing growing > experiments/eikonal/data/compare-growing.txt    # a minute; the box and the sphere by multigrid
#
# With "power" it has the p form's for p = 2, 4 and 8 (step E5), and the windows have every arm that the choice of step E6 is between.
#
#   bin/dev experiments/b4-wall-distance/compare_poisson.sh out/meshes out/power power > experiments/eikonal/data/compare-power.txt    # a minute; the box and the sphere by multigrid
set -euo pipefail
[ $# -eq 2 ] || { [ $# -eq 3 ] && [[ "$3" =~ ^(smoothed|growing|power)$ ]]; } || { echo "usage: compare_poisson.sh MESHES DIRECTORY [smoothed|growing|power]" >&2; exit 2; }
[ ! -e "$2" ] || { echo "compare_poisson.sh: $2 is there already" >&2; exit 2; }
program="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/compare_poisson" from="$(cd "$1" && pwd)"
mkdir -p "$2" && cd "$2"
run() { local name=$1; shift; "$program" "$@" -pc_type cholesky -pc_factor_mat_solver_type cholmod 2>&1 | grep -v "This code is" > "$name.table"; }
flare="$from/flare/flare" cone="$from/cone-block/cone"
if [ "${3:-}" = power ]; then
  p=2,4,8 arms="smoothed 0.01 growing 0.001:0.05,0.001:0.2 power 2,8"
  run 6-flare-L2 "$flare.L2.exo" 1 power $p & run 7-cone-L1 "$cone.L1.exo" 1 power $p & run 6-flare-L1 "$flare.L1.exo" 1 power $p & run 5-box-a box 40 power $p --multigrid &
  (run 1-circle circle 512 power $p; run 2-ellipse ellipse 512 power $p; run 3-corner corner 192 power $p) & (run 4-sphere sphere 40 power $p --multigrid; run 6-flare-L0 "$flare.L0.exo" 1 power $p; run 7-cone-L0 "$cone.L0.exo" 1 power $p) &
  (run corner "$flare.L1.exo" 1 $arms window 0.085 0.122 0.03 0.062 0 flare.txt; run nose "$flare.L1.exo" 1 $arms window -0.0016 0.003 0.03 0.035 0 nose.txt; run whole "$flare.L0.exo" 1 $arms window -1 1 -1 1 0 whole.txt) & wait
  for name in 1-circle 2-ellipse 3-corner 4-sphere 5-box-a 6-flare-L0 6-flare-L1 6-flare-L2 7-cone-L0 7-cone-L1; do grep -q "most memory" $name.table || { echo "$name FAILED" >&2; exit 1; }; cat $name.table; done
  exit
fi
if [ "${3:-}" = growing ]; then
  g=0.01:0,0.001:1,0.001:0.5,0.001:0.2,0.001:0.1,0.001:0.05,0.001:0.03,0.001:0.01 two=0.001:0.05,0.001:0.2
  run 6-flare-L2 "$flare.L2.exo" 1 growing 0.001:0.2,0.001:0.05 & run 7-cone-L1 "$cone.L1.exo" 1 growing $g & run 6-flare-L1 "$flare.L1.exo" 1 growing $g & run 5-box-a box 40 growing 0.02:0.2,0.02:0.05,0.02:0.02 --multigrid &
  (run 1-circle circle 512 growing $g; run 2-ellipse ellipse 512 growing $g; run 3-corner corner 192 growing $g) & run 4-sphere sphere 40 growing 0.02:0,0.02:0.2,0.02:0.05 --multigrid &
  (run 6-flare-L1-floors "$flare.L1.exo" 1 growing 0.003:0.05,0.0003:0.05,0.0001:0.05; run 6-flare-L0 "$flare.L0.exo" 1 growing $g; run 7-cone-L0 "$cone.L0.exo" 1 growing $g) &
  (run corner "$flare.L1.exo" 1 smoothed 0.01 growing $two window 0.085 0.122 0.03 0.062 0 flare.txt; run nose "$flare.L1.exo" 1 smoothed 0.01 growing $two window -0.0016 0.003 0.03 0.035 0 nose.txt
   run whole "$flare.L0.exo" 1 smoothed 0.01 growing $two window -1 1 -1 1 0 whole.txt) & wait
  for name in 1-circle 2-ellipse 3-corner 4-sphere 5-box-a 6-flare-L0 6-flare-L1 6-flare-L1-floors 6-flare-L2 7-cone-L0 7-cone-L1; do grep -q "most memory" $name.table || { echo "$name FAILED" >&2; exit 1; }; cat $name.table; done
  exit
fi
if [ $# -eq 3 ]; then
  e=0.003,0.005,0.01,0.02,0.03,0.05,0.1,0.2 two=0.01,0.05
  run 6-flare-L2 "$flare.L2.exo" 1 smoothed 0.003,0.005,0.01,0.02 & run 7-cone-L1 "$from/cone-block/cone.L1.exo" 1 smoothed $e & run 6-flare-L1 "$flare.L1.exo" 1 smoothed $e &
  run 5-box-a box 40 smoothed 0.01,0.02,0.03,0.05 & run 5-box-b box 40 smoothed 0.1,0.2 & run 5-box-c box 40 smoothed 0.05,0.1 window 0 1 0 1 0.5 box.txt &
  (run 1-circle circle 512 smoothed $e; run 2-ellipse ellipse 512 smoothed $e; run 3-corner corner 192 smoothed $e) & run 4-sphere sphere 40 smoothed $e &
  (run 6-flare-L0 "$flare.L0.exo" 1 smoothed $e; run 7-cone-L0 "$from/cone-block/cone.L0.exo" 1 smoothed $e; run whole "$flare.L0.exo" 1 smoothed $two window -1 1 -1 1 0 whole.txt) &
  (run corner "$flare.L1.exo" 1 smoothed $two window 0.085 0.122 0.03 0.062 0 flare.txt; run nose "$flare.L1.exo" 1 smoothed $two window -0.0016 0.003 0.03 0.035 0 nose.txt) & wait
  for name in 1-circle 2-ellipse 3-corner 4-sphere 5-box-a 5-box-b 6-flare-L0 6-flare-L1 6-flare-L2 7-cone-L0 7-cone-L1; do grep -q "most memory" $name.table || { echo "$name FAILED" >&2; exit 1; }; cat $name.table; done
  exit
fi
run 1-circle circle 512 & run 2-ellipse ellipse 512 & run 3-corner-coarse corner 96 & run 3-corner-fine corner 192 & run 4-sphere sphere 40 & run 5-box-coarse box 20 & wait
run 5-box-fine box 40 window 0 1 0 1 0.5 box.txt & run 7-cone "$from/cone-block/cone.L0.exo" 1 &
run 6-flare-L0 "$from/flare/flare.L0.exo" 1 window -1 1 -1 1 0 whole.txt & run 6-flare-L1 "$from/flare/flare.L1.exo" 1 window 0.085 0.122 0.03 0.062 0 flare.txt & wait
for name in 1-circle 2-ellipse 3-corner-coarse 3-corner-fine 4-sphere 5-box-coarse 5-box-fine 6-flare-L0 6-flare-L1 7-cone; do [ -s $name.table ] || { echo "$name FAILED" >&2; exit 1; }; cat $name.table; done
