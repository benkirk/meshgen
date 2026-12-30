#!/bin/bash
# The runs of step E1 (docs/SPRINT-eikonal.md), by linear_form, ten at once: how small e can be on a mesh, what tolerance multigrid needs, and the direction by four ways.
#
#   bin/dev experiments/eikonal/linear_form.sh > experiments/eikonal/data/linear_form.txt       # about a minute on 12 cores
#
# The runs that end in -ksp_atol have PETSc's floor of 1e-50 under the size of the miss taken away: a tolerance under that is not reached with it.
set -euo pipefail
export probe="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/build/experiments/linear_form"
kept="$(mktemp -d)"
trap 'rm -rf "$kept"' EXIT
export kept
one() {
  read -r number arguments <<< "$1"
  { echo "## linear_form $arguments"; $probe $arguments 2>&1 | grep -v "This code is deprecated"; echo; } > "$kept/$number"
}
export -f one
e=0.25,0.1,0.05,0.03,0.02,0.01,0.005
t=1e-10,1e-13,1e-20,1e-30,1e-40
grep -v '^ *$' <<LIST | nl -w3 -nrz -s' ' | tr '\n' '\0' | xargs -0 -P 10 -I{} bash -c 'one "$1"' one {}
inside quad4 1024 - 0.01,0.004 $t
inside quad4 384 1e-5 0.01 1e-40,1e-60,1e-80 -ksp_atol 1e-300
inside quad4 384 1e-5 0.02,0.015 $t
inside quad4 384 1e-5 0.01,0.007 $t
inside hex8 32 - 0.05 $t
inside hex8 32 - 0.03 $t
inside hex8 32 1e-5 0.15 $t
inside hex8 32 1e-5 0.1 $t
flat quad4 1024 - 0.01,0.005,0.003 $t,1e-60,1e-100 -ksp_atol 1e-300
inside quad9 256 1e-5 0.02,0.015 $t
inside quad9 256 1e-5 0.01 $t
inside quad9 512 - 0.01,0.007,0.005 $t
inside hex8 24 1e-5 0.25,0.1,0.05,0.01 $t
outside hex8 24 - 0.1,0.05,0.03 $t
inside quad4 128 1e-5 $e $t
inside quad9 128 1e-5 $e $t
inside quad4 128 - $e $t
inside quad9 128 - $e $t
inside hex8 16 - $e $t
flat quad4 128 - $e $t
flat quad4 256 - $e $t
flat quad9 256 - $e $t
flat hex8 24 - $e $t
LIST
cat "$kept"/*
