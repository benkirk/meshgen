#!/bin/bash
# The runs of step E2 (docs/SPRINT-eikonal.md), by outer_side, ten at once: what to ask of the outer side, four ways, on a ring, a shell, a flat wall, an ellipse and a corner.
#
#   bin/dev experiments/eikonal/outer_side.sh > experiments/eikonal/data/outer_side.txt       # a minute and a half on 12 cores, the longest runs first
#
# PETSc's long message is left out where Cholesky is meant to fail: the program says "NO" there.
set -euo pipefail
export probe="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/outer_side"
kept="$(mktemp -d)"
trap 'rm -rf "$kept"' EXIT
export kept
one() {
  read -r number arguments <<< "$1"
  { echo "## outer_side $arguments"; $probe $arguments 2>&1 | grep -v -e "This code is deprecated" -e "PETSC ERROR" -e "CHOLMOD warning"; echo; } > "$kept/$number"
}
export -f one
grep -v '^ *$' <<LIST | nl -w3 -nrz -s' ' | tr '\n' '\0' | xargs -0 -P 10 -I{} bash -c 'one "$1"' one {}
shell:6 hex8 240 0.1
shell:6 hex8 240 0.3
shell:2x24 hex8 80 0.1
flat:60 quad9 256 0.1
corner:tilted quad9 160 0.1
shell:4 hex8 160 0.3,0.1
corner:even quad9 80 0.2,0.1
corner:even quad9 80 0.05,0.025
corner:tilted quad9 80 0.2,0.1
corner:tilted quad9 80 0.05,0.025
corner:tilted quad4 120 0.1,0.05
ellipse quad9 64 0.2,0.1,0.05
ellipse quad4 128 0.1
shell:2 hex8 160 0.1
shell:2 hex8 80 0.3,0.1
shell:2x6 hex8 80 0.1
shell:4x6 hex8 160 0.1
ring:2 quad9 128 0.3,0.1,0.03
ring:4 quad9 256 0.3,0.1
ring:6 quad9 384 0.3,0.1
flat:15 quad9 64 0.1
flat:30 quad9 64 0.1
flat:45 quad9 64 0.1
flat:45 quad9 128 0.1
flat:60 quad9 64 0.1
flat:60 quad9 128 0.1
flat:30 quad4 64 0.1
flat:30 quad4 128 0.1
ellipse quad4 64 0.1
lean:30 quad4 64 0.1
lean:60 quad4 64 0.1
lean:75 quad4 64 0.1
LIST
cat "$kept"/*
