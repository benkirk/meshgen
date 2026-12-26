"""Columns that slide along the levels at a compression corner, at a rate set by a largest tilt (meshgen.slide).

The wall is graded into the corner by 1.1 a node; lengths are in far spacings. One side of the corner is meshed out to
`reach`; the other is its mirror. "Evened to 3" is the height on the corner's column above which the widest gap on a
level stays under three times the narrowest.

    python slide_corner.py
"""
import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from common import DATA, table
from meshgen import exact, slide

H = np.concatenate([[0], np.geomspace(1e-2, 300, 241)])


def wall(grade, reach, grow=1.1):
    x = np.concatenate([[0], np.cumsum(np.minimum(grow ** np.arange(900) / grade, 1.0))])
    x = x[x < reach + 0.5]
    return x * reach / x[-1]


def gaps(c, U, j):
    return np.diff(c.along(H[j] ** c.lam, U[:, j]))


def cells(c, U):
    """largest departure of a cell's corner from square, and the number of cells turned over"""
    Z = c.z(U, np.broadcast_to(H ** c.lam, U.shape))[:, ::6]                  # layers that grow by 1.29
    a, b = np.diff(Z, axis=0), np.diff(Z, axis=1)
    worst, over = 0.0, 0
    for p, q in ((a[:, :-1], b[:-1]), (a[:, :-1], b[1:]), (a[:, 1:], b[:-1]), (a[:, 1:], b[1:])):
        t = np.degrees(np.angle(q / p))
        worst, over = max(worst, np.abs(np.abs(t) - 90).max()), over + int((t * np.median(t) <= 0).sum())
    return worst, over


def one(job):
    deg, grade, reach, tilt, start, ratio, band = job
    c = exact.Corner(np.radians(deg))
    v = H ** c.lam
    U = slide.slide(c.u_of(wall(grade, reach)), v, c.along, c.length, tilt, start, ratio, band)
    r = np.array([gaps(c, U, j).max() / gaps(c, U, j).min() for j in range(len(H))])
    above = lambda x: H[np.flatnonzero(r > x)[-1] + 1] if r[-1] <= x else np.inf
    jump = max(np.exp(np.abs(np.diff(np.log(gaps(c, U, j)))).max()) for j in range(1, len(H)))
    t = np.degrees(np.arctan(np.diff(U, axis=1) / np.diff(v)))
    bend = np.abs(t[:, 6:] - t[:, :-6]).max()                                # over a factor of 1.29 in height
    at = [r[np.argmin(np.abs(H - h))] for h in (1, 10, 100)]
    return (*job, np.abs(t).max(), bend, *at, above(10), above(3), jump, *cells(c, U)), r


def family(job):
    deg, ratio, n = job
    c = exact.Corner(np.radians(deg))
    x = 40 * np.expm1(4.6 * np.linspace(0, 1, n + 1)) / np.expm1(4.6)          # 1 to 100, one smooth law for all
    U = slide.slide(c.u_of(x), H ** c.lam, c.along, c.length, 20, 1.0, ratio)[::n // 16]
    return c.z(U, np.broadcast_to(H ** c.lam, U.shape))


if __name__ == "__main__":
    base = dict(grade=100, reach=40, tilt=20, start=1.0, ratio=1.5, band=4.0)
    vary = [dict(tilt=t) for t in (0, 5, 10, 20, 30, 45)] + [dict(start=s) for s in (0.1, 3.0, 10.0)] + [dict(ratio=3.0)]
    vary += [dict(reach=20), dict(reach=80), dict(grade=10)] + [dict(band=b) for b in (1.1, 2.0, 8.0)]
    jobs = [tuple({"deg": d, **base, **v}[k] for k in ("deg", "grade", "reach", "tilt", "start", "ratio", "band")) for d in (150, 70) for v in vary]
    kin = [(d, r, n) for d in (150, 70) for r in (1.5, 3.0) for n in (16, 32, 64, 128)]
    with ProcessPoolExecutor(4) as pool:
        a, b = pool.map(one, jobs), pool.map(family, kin)
        done, Z = list(a), dict(zip(kin, b))
    rows, curves = [d[0] for d in done], [d for d in done if d[0][1:3] == (100, 40) and d[0][4:7] == (1.0, 1.5, 4.0)]
    table("slide_corner", ("angle between walls", "wall far/near", "reach", "tilt cap (deg)", "start", "stop ratio", "band", "largest tilt (deg)", "largest bend (deg)", "gap ratio at 1", "at 10",
                           "at 100", "evened to 10", "evened to 3", "largest jump between gaps", "cell off square (deg)", "cells turned over"), rows, 3)
    rows = []
    for d in (150, 70):
        for r in (1.5, 3.0):
            move = [np.abs(Z[d, r, n] - Z[d, r, 2 * n]).max() for n in (16, 32, 64)]
            rows.append((d, r, *move))
    table("slide_nesting", ("angle between walls", "stop ratio", "columns move, 16 to 32", "32 to 64", "64 to 128"), rows, 3)
    with open(DATA / "slide_curves.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("angle between walls", "tilt cap (deg)", "height", "widest gap over narrowest"))
        out.writerows((d[0], d[3], "%.4g" % h, "%.4g" % q) for d, r in curves for h, q in zip(H[1::3], r[1::3]))
