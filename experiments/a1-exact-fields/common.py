"""What the scripts of this directory share: the test case, and tables written to data/ and printed."""
import csv
from pathlib import Path

import numpy as np

from meshgen import exact, measures

DATA = Path(__file__).resolve().parent / "data"


def table(name, columns, rows, digits=5):
    """write data/<name>.csv and print it"""
    DATA.mkdir(exist_ok=True)
    cell = lambda v: v if isinstance(v, str) else ("%d" % v if float(v).is_integer() and abs(v) < 1e9 else "%.*g" % (digits, v))
    text = [[cell(v) for v in r] for r in rows]
    with open(DATA / (name + ".csv"), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([columns] + text)
    width = [max(len(r[k]) for r in [list(columns)] + text) for k in range(len(columns))]
    print("\n== data/%s.csv" % name)
    for r in [list(columns)] + text:
        print("  " + "  ".join(v.rjust(w) for v, w in zip(r, width)))


def orders(err, ratio=2.0):
    """observed order between successive entries, '' for the first"""
    return [""] + [float(np.log(a / b) / np.log(ratio)) for a, b in zip(err[:-1], err[1:])]


def ray_mesh(field, ni, nj, first=1e-5, pairing="normal"):
    """Straight columns on the upper half between the circles, from the nose (z = -a) to the rear.
    pairing: "normal" along the wall's normal, "outer-equal" to equally spaced nodes on the outer circle."""
    ring = np.exp(1j * np.linspace(np.pi, 0, ni + 1))
    wall = field.a * ring
    if pairing == "normal":
        c = ((wall - field.e) * np.conj(ring)).real
        outer = wall + ring * (-c + np.sqrt(c * c - np.abs(wall - field.e) ** 2 + field.rho ** 2))
    else:
        outer = field.e + field.rho * ring
    wall.imag[[0, -1]] = outer.imag[[0, -1]] = 0
    f = measures.fractions(nj, first)
    return measures.straight_columns(wall, outer, f), f


def off_line(field, Z):
    """how far each point is off the exact line of its line's first point, as a length across the lines"""
    return (field.psi(Z) - field.psi(Z[:, :1])) / np.abs(field.grad(Z))


def angle(g, ref):
    return np.degrees(np.abs(np.angle(g / ref)))


CIRCLES = exact.Circles()      # wall radius 1; gaps 0.15 at the nose, 0.40 at 90 degrees, 0.70 at the rear
