#!/bin/bash
# Run every job here and keep its table and meshes, to compare the code before a change with the code after it (same.sh):
#
#   bin/dev experiments/baseline.sh out/before
#   (change the code, build)
#   bin/dev experiments/baseline.sh out/after
#   bin/dev experiments/same.sh out/before out/after
#
# baseline.sh DIRECTORY [LIST]: each job gets DIRECTORY/its name, with what it prints in table.txt. LIST is a file of other jobs, one a
# line, as below. AT_ONCE jobs run side by side, 8 if not given.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export root jobs="$root/build/experiments" apps="$root/build" here="$root/experiments"
[ $# -ge 1 ] || { echo "usage: baseline.sh DIRECTORY [LIST]" >&2; exit 2; }
[ ! -e "$1" ] || { echo "baseline.sh: $1 is there already" >&2; exit 2; }
if [ $# -gt 1 ]; then list="$(cat "$2")"; else list='
cone-block        $jobs/double_cone $here/double-cone/made-up-block.case . 10
cone-block-uneven $jobs/double_cone $here/double-cone/made-up-block-uneven.case . 10
cone-point        $jobs/double_cone $here/double-cone/made-up-point.case . 10
cone-round        $jobs/double_cone $here/double-cone/made-up-round.case . 10
flare             $jobs/flare $here/flare/made-up.case . 10
ellipses-30-field    $jobs/ellipses 30 field ./
ellipses-40-field    $jobs/ellipses 40 field ./
heg               $jobs/heg .
heg-table         $jobs/heg . table
heg-relaxed       $jobs/heg . relaxed
cone-round-straight $jobs/double_cone $here/double-cone/made-up-round.case . straight
earlier           $jobs/earlier $root/test/data/cylinder.txt
tip               $jobs/tip
wall-flux         $jobs/wall_flux
ellipses-30-lines    $jobs/ellipses 30 lines ./
ellipses-40-lines    $jobs/ellipses 40 lines ./
ellipses-30-normals  $jobs/ellipses 30 normals ./
ellipses-40-normals  $jobs/ellipses 40 normals ./
ellipses-30-straight $jobs/ellipses 30 straight ./
ellipses-40-straight $jobs/ellipses 40 straight ./
annulus4          $apps/mesh_sample annulus4 annulus4.e 16 64 1e-4
annulus9          $apps/mesh_sample annulus9 annulus9.e 16 64 1e-4
shell8            $apps/mesh_sample shell8 shell8.e 16 64 1e-4
cone4             $apps/mesh_sample cone4 cone4.e 16 64 1e-4
cone9             $apps/mesh_sample cone9 cone9.e 16 64 1e-4
'; fi
mkdir -p "$1"
export out="$(cd "$1" && pwd)"
run() {
  read -r name command <<< "$1"
  mkdir "$out/$name" && cd "$out/$name"
  local start=$SECONDS
  if eval "$command" > table.txt 2> errors.txt; then rm errors.txt; echo "$name: $((SECONDS - start)) s"
  else echo "$name: FAILED: $(tail -1 errors.txt)"; return 1; fi
}
export -f run
grep -v '^ *\(#\|$\)' <<< "$list" | tr '\n' '\0' | xargs -0 -P "${AT_ONCE:-8}" -I{} bash -c 'run "$1"' run {}
