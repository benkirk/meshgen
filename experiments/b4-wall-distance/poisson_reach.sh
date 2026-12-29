#!/bin/bash
# How far a direct solver reaches on Poisson's field (bar P5): time_poisson on one size after another, stopping before one that should need more
# memory than is allowed, by how the memory grew over the last two.
#
#   bin/dev experiments/b4-wall-distance/poisson_reach.sh quad4|quad9|hex8|hex8-out FIRST GIGABYTES "SIZES" [PETSc's options]
set -euo pipefail
[ $# -ge 4 ] || { echo "usage: poisson_reach.sh CELLS FIRST GIGABYTES \"SIZES\" [PETSc's options]" >&2; exit 2; }
program="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/time_poisson"
cells=$1 first=$2 most=$3 sizes=$4; shift 4
echo "== $cells, first cell $first${*:+, $*}"
n0= m0= n1= m1= t0= t1=
for size in $sizes; do
  nodes=$(awk -v c="$cells" -v s="$size" 'BEGIN { print c ~ /hex8/ ? (s + 1) ^ 3 : (2 * s + 1) * (s + 1) }')
  if [ -n "$n0" ]; then
    want=$(awk -v n=$nodes -v a=$n0 -v b=$n1 -v x=$m0 -v y=$m1 'BEGIN { print y * (n / b) ^ (log(y / x) / log(b / a)) }')
    if awk -v w=$want -v m=$most 'BEGIN { exit !(w > m) }'; then echo "size $size, $nodes nodes: not run, $want GB expected"; break; fi
  fi
  line=$("$program" "$cells" "$size" "$first" "$@" 2>&1 | grep -v "Warning, This code is") || { echo "size $size, $nodes nodes: FAILED: $(grep -m1 -i error <<< "$line")"; break; }
  time=$(sed 's/.*: *\([0-9.]*\) s, .*/\1/' <<< "$line") memory=$(sed 's/.* s, *\([0-9.]*\) GB.*/\1/' <<< "$line")
  n0=$n1 m0=$m1 t0=$t1 n1=$nodes m1=$memory t1=$time
  [ -z "$n0" ] || line+=$(awk -v n=$n1 -v a=$n0 -v t=$t1 -v s=$t0 -v m=$m1 -v k=$m0 'BEGIN { g = log(n / a); if (s > 0) printf "; time as N^%.2f, memory as N^%.2f", log(t / s) / g, log(m / k) / g }')
  echo "$line"
done
