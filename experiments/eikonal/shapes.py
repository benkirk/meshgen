"""ML and the tuned hypre on real shapes, beside CHOLMOD (step G3 of docs/SPRINT-eikonal.md).

    bin/dev experiments/baseline.sh out/meshes                                   once, if the meshes of the jobs are not there
    bin/dev python3 experiments/eikonal/shapes.py out/meshes [--jobs N]          with --jobs 1 the times are good

The made-up flare and the double cone behind a block on three meshes each, and in space the box of three walls and a shell; with Poisson's field and with the field the generator follows.
There is no exact field on most of them. The mesh's own error is what CHOLMOD's field changes by, at the mesh's nodes, when every cell is cut into 4, or 8 in space. That is less than the
true error: three quarters of it where the error falls as the square of the cell, less where it falls more slowly, and without what the outline is off by. So A1 is asked more strictly than it says. A1: the largest difference from
CHOLMOD's field, over that. The bar is 0.001. The tolerance is 1e-10.
"""
import argparse
import re
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from multigrid import DIRECT, MULTIGRID, side_by_side
from tuning import SETTINGS, field

PROGRAM = Path(__file__).resolve().parents[2] / "build/experiments/shape_solve"
# name, the file or shape, about how many nodes, in the plane or in space, the fields
SHAPES = [("flare %d" % k, "flare/flare.L%d.exo" % k, 43179 * 4 ** k, 2, ("poisson", "field")) for k in range(3)]
SHAPES += [("cone %d" % k, "cone-block/cone.L%d.exo" % k, 57276 * 4 ** k, 2, ("poisson", "field")) for k in range(3)]
SHAPES += [("box %d" % n, "box:%d" % n, (n + 1) ** 3, 3, ("poisson",)) for n in (20, 40)]
SHAPES += [("shell %d" % n, "shell:%d" % n, (n + 1) ** 3, 3, ("poisson", "field")) for n in (20, 40)]
TOLERANCE = ["-ksp_rtol", "1e-10"]
SOLVERS = {"cholmod": DIRECT["cholmod"], "refined": DIRECT["cholmod"] + ["--refined"], "ml": MULTIGRID["ml"] + TOLERANCE,
           "hypre": MULTIGRID["hypre"] + SETTINGS["hypre-hmis-0.5"] + TOLERANCE}


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("meshes", type=Path)
    ask.add_argument("--jobs", type=int, default=5)
    ask.add_argument("--gigabytes", type=float, default=20)
    ask.add_argument("--limit", type=float, default=300)
    args = ask.parse_args()
    todo = [(name, which, s) for name, _, _, _, fields in SHAPES for which in fields for s in SOLVERS]
    about = {name: (where, n, dim) for name, where, n, dim, _ in SHAPES}
    said = {}

    def need(run):
        _, n, dim = about[run[0]]
        n *= 2 ** dim if run[2] == "refined" else 1
        if dim == 3 and run[2] in ("cholmod", "refined"):
            return 0.1 + 12.5 * (n / 912673) ** 1.3
        return 0.1 + n * (5.5e-6 if dim == 3 else 1.8e-6)

    with tempfile.TemporaryDirectory() as at:
        def name(run):
            return Path(at) / "_".join(run).replace(" ", "_")

        def work(run):
            where = about[run[0]][0]
            what = where if ":" in where else str(args.meshes / where)
            most = int((2 * need(run) + 4) * 1e9)
            try:
                p = subprocess.run([PROGRAM, what, run[1], *SOLVERS[run[2]], "--out", str(name(run)), "-ksp_converged_reason"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                   timeout=args.limit, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (most, most)))
            except subprocess.TimeoutExpired:
                return "%s: FAILED: stopped after %g s" % (run, args.limit)
            its, rest = re.search(r"CONVERGED_\w+ iterations (\d+)", p.stdout), re.search(r": (\d+) nodes, ([\d.]+) s, ([\d.]+) GB", p.stdout)
            if p.returncode or not its or not rest:
                last = [s for s in p.stdout.splitlines() if s.strip()]
                return "%s: FAILED: exit %d; %s" % (run, p.returncode, last[-1] if last else "no output")
            said[run] = (int(rest[1]), int(its[1]), float(rest[2]), float(rest[3]))
            return "%s: %d nodes, %d iterations, %.2f s, %.3f GB" % (run, *said[run])

        start = time.monotonic()
        lines = side_by_side(todo, need, work, args.jobs, args.gigabytes)
        print("== %d runs, at most %d at once, %.0f s" % (len(todo), args.jobs, time.monotonic() - start))
        for line in lines.values():
            if "FAILED" in line:
                print(line)
        print("%-9s %-8s %8s %10s | %8s %6s | %4s %8s %6s %8s | %4s %8s %6s %8s" % ("shape", "field", "nodes", "own error", "CHOLMOD s", "GB", "ML", "s", "GB", "A1", "hypre", "s", "GB", "A1"))
        for shape, which in dict.fromkeys((r[0], r[1]) for r in todo):
            runs = {s: (shape, which, s) for s in SOLVERS}
            if not all(runs[s] in said for s in ("cholmod", "refined")):
                print("%-9s %-8s no direct solve to compare with" % (shape, which))
                continue
            direct = field(name(runs["cholmod"]))
            own = max(abs(a - b) for a, b in zip(direct, field(name(runs["refined"])), strict=True))
            row = "%-9s %-8s %8d %10.2e | %8.2f %6.2f" % (shape, which, said[runs["cholmod"]][0], own, *said[runs["cholmod"]][2:])
            for s in ("ml", "hypre"):
                if runs[s] in said:
                    row += " | %4d %8.2f %6.2f %8.1e" % (*said[runs[s]][1:], max(abs(a - b) for a, b in zip(field(name(runs[s])), direct, strict=True)) / own)
                else:
                    row += " | FAILED"
            print(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
