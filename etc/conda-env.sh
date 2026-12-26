#!/bin/bash
# Build the Python environment, once for each version of etc/conda-env.yaml.
#
#   etc/conda-env.sh build    build it if it is missing; print its prefix
#   etc/conda-env.sh prefix   print the prefix this checkout's yaml maps to; build nothing
#
# The environment is <main checkout>/conda-env-<hash>, the hash taken of the yaml and the platform. Every worktree
# with the same yaml shares it; a worktree that edits the yaml gets its own. A build writes the versions it
# resolved to etc/conda-env.<platform>.lock.txt in this checkout: commit that file with the yaml.
# Only the prefix goes to stdout; everything else goes to stderr.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
common="$(git -C "$here" rev-parse --path-format=absolute --git-common-dir)"
spec="$here/conda-env.yaml"
sha256() { if command -v sha256sum >/dev/null; then sha256sum; else shasum -a 256; fi; }
hash="$( { cat "$spec"; uname -sm; } | sha256 | cut -c1-12)"
prefix="$(dirname "$common")/conda-env-$hash"
stamp="$prefix/.env-ready"

case "${1:-build}" in
  prefix) echo "$prefix"; exit 0 ;;
  build) ;;
  *) echo "usage: $0 [build|prefix]" >&2; exit 2 ;;
esac

if [ ! -f "$stamp" ]; then
  command -v conda >/dev/null || { echo "conda not found" >&2; exit 1; }
  echo ">>> building $prefix" >&2
  rm -rf "$prefix"   # what an interrupted build left
  conda env create --yes --quiet --file "$spec" --prefix "$prefix" >&2
  platform="$("$prefix/bin/python" -c 'import platform as p; print({"Darwin": "osx", "Linux": "linux"}[p.system()] + "-" + {"x86_64": "64"}.get(p.machine(), p.machine()))')"
  { echo "# The versions etc/conda-env.yaml resolved to on $platform. Written by etc/conda-env.sh."
    conda list --export --prefix "$prefix" | grep -v '^#'; } > "$here/conda-env.$platform.lock.txt"
  touch "$stamp"
fi
echo "$prefix"
