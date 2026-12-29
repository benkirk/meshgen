#!/bin/bash
# same.sh BEFORE AFTER: whether two directories that baseline.sh made hold the same: the tables to the character, apart from the seconds a
# mesh took and libMesh's own warnings of old calls, and the meshes bit for bit, by mesh_same. Exit code 0 if they do. What differs is shown.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[ $# -eq 2 ] && [ -d "$1" ] && [ -d "$2" ] || { echo "usage: same.sh BEFORE AFTER" >&2; exit 2; }
export before="$1" after="$2" same="$root/build/mesh_same"
files() { (cd "$1" && find . -type f | sort); }
if ! diff <(files "$before") <(files "$after"); then echo "DIFFERENT: not the same files"; exit 1; fi
one() {
  case "$1" in
    *.txt) plain() { sed -E '/^\*\*\* Warning, This code is deprecated/d; s/made in [0-9.]+ s/made in - s/' "$1"; }
           said="$(diff <(plain "$before/$1") <(plain "$after/$1"))" ;;
    *) said="$("$same" "$before/$1" "$after/$1" 2>&1)" ;;
  esac || { printf '%s\n%s\n' "$1" "$said"; return 1; }
}
export -f one
count="$(files "$before" | wc -l)"
[ "$count" -gt 0 ] || { echo "same.sh: nothing to compare" >&2; exit 2; }
if files "$before" | xargs -P "${AT_ONCE:-8}" -I{} bash -c 'one "$1"' one {}; then echo "the same: $count files"
else echo "DIFFERENT"; exit 1; fi
