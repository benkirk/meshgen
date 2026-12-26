#!/bin/bash
# Every number of REPORT.md, then its figures. The scripts do not depend on each other and run side by side; each
# writes its tables to data/ and prints them. Under a minute.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
pids=()
for s in fem_circles panels_circles wall_and_spacing corner_law fem_corner split_circles split_corner slide_corner triangles triangles_quadratic closure_lean; do
  python "$s.py" >"${TMPDIR:-/tmp}/a1-$s.log" 2>&1 & pids+=("$!:$s")
done
status=0
for p in "${pids[@]}"; do
  wait "${p%%:*}" && echo "ok      ${p#*:}" || { echo "FAILED  ${p#*:}"; cat "${TMPDIR:-/tmp}/a1-${p#*:}.log"; status=1; }
done
[ "$status" = 0 ] && [ -f figures.py ] && python figures.py
exit "$status"
