#!/bin/bash
# The solve shared out among ranks (K3 of docs/SPRINT-eikonal.md): Poisson's field on HEX8, a first cell of 1e-5, by multigrid, one run at a time:
#
#   bin/dev experiments/eikonal/ranks.sh [SIZE...]      cells each way, 96 and 126 if not given; RANKS="1 2 4 8" and FIRST=1e-5 may be set
#
# A line for each run: the iterations; the time of assembly and solve, and in it multigrid's setting up and the iterations by PETSc's own clock; the gigabytes summed over the ranks before the
# solve, which is the mesh and the program, and what the solve added to that; the field's error; and how much of /dev/shm was taken at its fullest, which is what MPI talks through.
set -euo pipefail
program="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/time_poisson"
[ $# -gt 0 ] || set -- 96 126
log="$(mktemp)"
trap 'rm -f "$log"' EXIT
printf '%5s %8s %5s %4s %8s %8s %8s %8s %8s %10s %8s\n' size nodes ranks its 'time, s' 'setup, s' 'iter., s' 'mesh, GB' 'more, GB' 'off by' 'shm, MB'
for size in "$@"; do
  for ranks in ${RANKS:-1 2 4 8}; do
    : > "$log.shm"
    while sleep 0.5; do df -k --output=used /dev/shm | tail -1; done >> "$log.shm" &
    watch=$!
    mpiexec -n "$ranks" "$program" hex8 "$size" "${FIRST:-1e-5}" --multigrid -ksp_converged_reason -log_view ":$log" > "$log.out" 2>&1 || { cat "$log.out"; kill $watch; exit 1; }
    kill $watch; wait $watch 2> /dev/null || true
    awk -v ranks="$ranks" -v shm="$(sort -n "$log.shm" | tail -1)" '
      FILENAME ~ /out$/ && / iterations / { its = $NF }
      FILENAME ~ /out$/ && / nodes, first cell / { size = $2; nodes = $3; split($0, part, ": +"); split(part[2], n, /[^0-9.]+/); time = n[1]; all = n[2]; before = n[3]; match($0, /at most [^,]+/); off = substr($0, RSTART + 8, RLENGTH - 8) }
      $1 == "PCSetUp" { setup = $4 }
      $1 == "KSPSolve" { solve = $4 }
      END { printf "%5d %8d %5d %4d %8.2f %8.2f %8.2f %8.2f %8.2f %10s %8.1f\n", size, nodes, ranks, its, time, setup, solve, before, all - before, off, shm / 1024 }' "$log.out" "$log"
    rm -f "$log.out" "$log.shm"
  done
done
