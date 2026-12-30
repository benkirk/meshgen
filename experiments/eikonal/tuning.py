"""A dozen settings of the three multigrid packages, beside their defaults, and the field of each less the direct solve's (step G2 of docs/SPRINT-eikonal.md).

    bin/dev python3 experiments/eikonal/tuning.py                                          every setting on the five meshes, several at once: times are loose
    bin/dev python3 experiments/eikonal/tuning.py --jobs 1 --mesh "hex8 96 1e-5" --setting ml      one at a time; both may be repeated, and a setting is its whole name
    ... --rtol 1e-6 --rtol 1e-8                                                            at these tolerances in place of the code's 1e-13

    ... --reach                                                                            HEX8 at 117,649, 912,673 and 2,048,383 nodes, no direct solve (step G3)

The lines are those of multigrid.py, with one more number, bar A1's: the largest difference between the field and CHOLMOD's on the same mesh, over the largest error of CHOLMOD's field against the
exact one. The bar is 0.001. CHOLMOD is run on every mesh asked for. A multigrid run may reserve twice the memory expected and 4 GB more; past that it fails, and
the line says so.
"""
import argparse
import resource
import sys
import tempfile
import time
from array import array
from pathlib import Path

from multigrid import DIRECT, HEAD, MULTIGRID, expected, side_by_side, solve

MESHES = [("hex8", 48, "1e-3"), ("hex8", 48, "1e-5"), ("hex8", 96, "1e-5"), ("quad4", 512, "1e-7"), ("quad9", 512, "1e-7")]
REACH = [("hex8", s, f) for f in ("1e-3", "1e-5", "1e-7") for s in (48, 96, 126)]
HMIS = ["-pc_hypre_boomeramg_coarsen_type", "HMIS", "-pc_hypre_boomeramg_interp_type", "ext+i", "-pc_hypre_boomeramg_P_max", "4"]
# The twelve, as written down in REPORT.md before any was run
SETTINGS = {
    "ml": [],
    "ml-0.08": ["-pc_ml_Threshold", "0.08"],
    "ml-0.15": ["-pc_ml_Threshold", "0.15"],
    "ml-mis": ["-pc_ml_CoarsenScheme", "MIS"],
    "ml-mis-0.08": ["-pc_ml_CoarsenScheme", "MIS", "-pc_ml_Threshold", "0.08"],
    "gamg": [],
    "gamg-0.08": ["-pc_gamg_threshold", "0.08"],
    "gamg-0.15": ["-pc_gamg_threshold", "0.15"],
    "gamg-slow": ["-pc_gamg_aggressive_coarsening", "0"],
    "gamg-slow-0.08": ["-pc_gamg_aggressive_coarsening", "0", "-pc_gamg_threshold", "0.08"],
    "hypre": [],
    "hypre-0.5": ["-pc_hypre_boomeramg_strong_threshold", "0.5"],
    "hypre-hmis": HMIS,
    "hypre-hmis-0.5": [*HMIS, "-pc_hypre_boomeramg_strong_threshold", "0.5"],
    "hypre-hmis-agg": [*HMIS, "-pc_hypre_boomeramg_agg_nl", "1"],
}


def field(name):
    values = array("d")
    values.frombytes(name.read_bytes())
    return values


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("--jobs", type=int, default=6)
    ask.add_argument("--gigabytes", type=float, default=22)
    ask.add_argument("--limit", type=float, default=400, help="seconds a run may take")
    ask.add_argument("--mesh", action="append", default=[], choices=["%s %d %s" % m for m in dict.fromkeys(MESHES + REACH)])
    ask.add_argument("--setting", action="append", default=[], choices=SETTINGS)
    ask.add_argument("--rtol", action="append", default=[])
    ask.add_argument("--reach", action="store_true")
    args = ask.parse_args()
    options = {} if args.reach else dict(DIRECT)
    for s in args.setting or SETTINGS:
        for r in args.rtol or [None]:
            options[s + (" " + r if r else "")] = MULTIGRID[s.split("-")[0]] + SETTINGS[s] + (["-ksp_rtol", r] if r else [])
    # LU in the plane, to show how far two direct solves are apart
    todo = [(*m, s) for m in (REACH if args.reach else MESHES) if not args.mesh or "%s %d %s" % m in args.mesh for s in options if s != "lu" or m[0] != "hex8"]

    def need(run):
        return expected(run[0], run[1], run[3] if run[3] in DIRECT else "ml")

    with tempfile.TemporaryDirectory() as at:
        def name(run):
            return Path(at) / "_".join(map(str, run)).replace(" ", "_")

        def work(run):
            most = resource.RLIM_INFINITY if run[3] in DIRECT else int((2 * need(run) + 4) * 1e9)
            return solve(run, args.limit, [*options[run[3]], "--field", str(name(run))], preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (most, most)))

        start = time.monotonic()
        lines = side_by_side(todo, need, work, args.jobs, args.gigabytes)
        taken = time.monotonic() - start
        direct, error = {}, {}
        for run in todo:
            if run[3] == "cholmod" and "FAILED" not in lines[run]:
                direct[run[:3]], error[run[:3]] = field(name(run)), float(lines[run].split()[8])
        for run in todo:
            if run[:3] in direct and "FAILED" not in lines[run]:
                other = field(name(run))
                assert len(other) == len(direct[run[:3]])
                lines[run] += " %10.1e" % (max(abs(a - b) for a, b in zip(other, direct[run[:3]])) / error[run[:3]])
    print("== %d runs, at most %d at once, %.0f s\n%s %10s" % (len(todo), args.jobs, taken, HEAD, "A1"))
    print("\n".join(lines[r] for r in todo))
    return 0


if __name__ == "__main__":
    sys.exit(main())
