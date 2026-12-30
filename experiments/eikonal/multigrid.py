"""Three multigrid packages on their defaults, and a direct solve beside them, on Poisson's field over a wall (step G1 of docs/SPRINT-eikonal.md).

    bin/dev python3 experiments/eikonal/multigrid.py                       every mesh and solver, several runs at once: times are loose
    bin/dev python3 experiments/eikonal/multigrid.py --jobs 1 --only WORD  one run at a time, those whose name has WORD ("hex8 96 1e-5"); --only may be repeated
    ... --list                                                             the runs, and the memory each is expected to need

Each run is one time_poisson, a program of its own, so its memory is its own. A run starts when the memory expected of all those under way stays within --gigabytes.
A line for each: the iterations; the time of assembly and solve; the most memory the program had, the mesh included; the field's largest distance from the exact one and its root
mean square; and the size of the final residual b - A x, which can be compared between solvers on one mesh. A run that fails says how, and the others go on.
"""
import argparse
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Condition

PROGRAM = Path(__file__).resolve().parents[2] / "build/experiments/time_poisson"
SIZES = {"hex8": (24, 48, 96), "quad4": (128, 512, 1024), "quad9": (128, 512, 1024)}
FIRST = ("1e-3", "1e-5", "1e-7")
# The code's limit of 50 iterations is raised; nothing else is set. LU is what the code asks for by itself.
MULTIGRID = {p: ["-ksp_type", "cg", "-ksp_max_it", "2000", "-pc_type", p] for p in ("hypre", "ml", "gamg")}
DIRECT = {"cholmod": ["-pc_type", "cholesky", "-pc_factor_mat_solver_type", "cholmod"], "lu": []}
SOLVERS = MULTIGRID | DIRECT
SAY = ["-ksp_converged_reason", "-ksp_view_final_residual"]
HEAD = "%-6s %5s %8s %6s %-8s %5s %8s %8s %10s %10s %10s" % ("cells", "size", "nodes", "first", "solver", "its", "time, s", "GB", "off by", "rms", "residual")


def nodes(cells, size):
    return (size + 1) ** 3 if cells == "hex8" else (2 * size + 1) * (size + 1)


def expected(cells, size, solver):
    """Gigabytes, on the high side, from the runs of b4-wall-distance and the sprint's probe"""
    n = nodes(cells, size)
    if cells != "hex8":
        return 0.1 + n * (2.4e-6 if solver == "lu" else 1.7e-6)
    if solver in MULTIGRID:
        return 0.1 + n * 5.5e-6
    return 0.1 + (12.5 * (n / 912673) ** 1.3 if solver == "cholmod" else 2 * (n / 117649) ** 1.3)


def runs():
    for cells, sizes in SIZES.items():
        for size in sizes:
            for first in FIRST:
                for solver in SOLVERS:
                    # LU only to repeat the probe's table: one first cell, and not the 6 hours it would take on the largest HEX8 mesh
                    if solver != "lu" or (first == "1e-5" and (cells, size) != ("hex8", 96)):
                        yield cells, size, first, solver


def solve(run, limit, options=None, **how):
    """The run's line of the table. With `options` the solver is only a name for them; `how` goes to subprocess.run"""
    cells, size, first, solver = run
    line = "%-6s %5d %8d %6s %-8s" % (cells, size, nodes(cells, size), first, solver)
    try:
        p = subprocess.run([PROGRAM, cells, str(size), first, *(SOLVERS[solver] if options is None else options), *SAY], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=limit, **how)
    except subprocess.TimeoutExpired:
        return line + " FAILED: stopped after %g s" % limit
    its = re.search(r"(CONVERGED|DIVERGED)_(\w+) iterations (\d+)", p.stdout)
    residual = re.search(r"final norm of residual (\S+)", p.stdout)
    rest = re.search(r": +([\d.]+) s, +([\d.]+) GB in all.*off by at most (\S+), root mean square (\S+)", p.stdout)
    if p.returncode or not (its and residual and rest) or its[1] != "CONVERGED":
        said = [s for s in p.stdout.splitlines() if s.strip() and "Warning, This code is" not in s]
        return line + " FAILED: exit %d; %s; %s" % (p.returncode, its[0] if its else "no word from the solver", said[-1].strip() if said else "no output")
    return line + " %5s %8s %8s %10s %10s %10.2e" % (its[3], rest[1], rest[2], rest[3], rest[4], float(residual[1]))


def side_by_side(todo, need, work, jobs, gigabytes):
    """work(run) for every run, the largest first, at most `jobs` at once and within the memory that need(run) expects. Returns the lines by run"""
    most = max(map(need, todo))
    if most > gigabytes:
        sys.exit("one run needs %.1f GB, over the %g allowed" % (most, gigabytes))
    lines, free, room = {}, [gigabytes], Condition()

    def one(run):
        try:
            lines[run] = work(run)
        finally:
            with room:
                free[0] += need(run)
                room.notify_all()
        print(lines[run], file=sys.stderr, flush=True)

    with ThreadPoolExecutor(jobs) as pool:
        waiting, begun = sorted(todo, key=lambda r: -need(r)), []
        while waiting:
            with room:
                fits = next((r for r in waiting if need(r) <= free[0]), None) if sum(not f.done() for f in begun) < jobs else None
                if fits is None:
                    room.wait(1)
                    continue
                free[0] -= need(fits)
            waiting.remove(fits)
            begun.append(pool.submit(one, fits))
    for f in begun:
        f.result() # an error in the work is raised here
    return lines


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("--jobs", type=int, default=6)
    ask.add_argument("--gigabytes", type=float, default=22)
    ask.add_argument("--limit", type=float, default=900, help="seconds a run may take")
    ask.add_argument("--only", action="append", default=[])
    ask.add_argument("--list", action="store_true")
    args = ask.parse_args()
    todo = [r for r in runs() if not args.only or any(w in "%s %d %s %s" % r for w in args.only)]
    if args.list:
        for r in todo:
            print("%-28s %6.2f GB" % ("%s %d %s %s" % r, expected(r[0], r[1], r[3])))
        return 0
    if not todo:
        print("nothing to run", file=sys.stderr)
        return 2
    start = time.monotonic()
    lines = side_by_side(todo, lambda r: expected(r[0], r[1], r[3]), lambda r: solve(r, args.limit), args.jobs, args.gigabytes)
    print("== %d runs, at most %d at once, %.0f s\n%s" % (len(todo), args.jobs, time.monotonic() - start, HEAD))
    print("\n".join(lines[r] for r in todo))
    return 0


if __name__ == "__main__":
    sys.exit(main())
