# shellcheck shell=bash
# Source me, from bash or zsh, in any checkout or worktree:  source etc/config_env.sh
#
# Builds the conda environment if it is missing (etc/conda-env.sh) and activates it, sets MESHGEN_ROOT to this
# checkout and puts its python/ first on PYTHONPATH. Source it again in another worktree to switch to that one.
# It is sourced, so errors 'return'.

if [ -n "${BASH_SOURCE[0]:-}" ]; then
  __mg_script="${BASH_SOURCE[0]}"
elif [ -n "${ZSH_VERSION:-}" ]; then
  # shellcheck disable=SC2296  # zsh only
  __mg_script="${(%):-%x}"
else
  echo "config_env.sh: source it from bash or zsh" >&2; return 1
fi
__mg_root="$(cd "$(dirname "$__mg_script")/.." >/dev/null 2>&1 && pwd)"

# 'conda activate' needs conda's shell function
case "$(type conda 2>/dev/null)" in
  *function*) ;;
  *)
    __mg_base="$(conda info --base 2>/dev/null)" || { echo "config_env.sh: conda not found" >&2; return 1; }
    # shellcheck source=/dev/null
    . "$__mg_base/etc/profile.d/conda.sh" ;;
esac

__mg_prefix="$("$__mg_root/etc/conda-env.sh" build)" || { echo "config_env.sh: the conda environment did not build" >&2; return 1; }
conda activate "$__mg_prefix" || return 1

# drop the checkout sourced before this one, then put this one first
__mg_path="${PYTHONPATH:-}"
if [ -n "${MESHGEN_ROOT:-}" ]; then
  case "$__mg_path" in
    "$MESHGEN_ROOT/python") __mg_path="" ;;
    "$MESHGEN_ROOT/python":*) __mg_path="${__mg_path#"$MESHGEN_ROOT/python:"}" ;;
  esac
fi
export MESHGEN_ROOT="$__mg_root"
export PYTHONPATH="$MESHGEN_ROOT/python${__mg_path:+:$__mg_path}"

unset __mg_script __mg_root __mg_base __mg_prefix __mg_path
