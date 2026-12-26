"""The wall's own expansion against exact lines, and skew under two spacing laws on smooth walls.

    python wall_and_spacing.py
"""
import numpy as np

from common import CIRCLES as C, table
from meshgen import exact, lines, measures

# --- the expansion: a line has turned from the wall's normal by (s'/s) h - (k'/2) h^2 at height h
E = exact.Ellipses(2.0, 1.0)
nu = np.linspace(0, np.pi / 2, 200001)
size = np.abs(np.sinh(E.mu0 + 1j * nu)) * E.c                       # ds/dnu on the wall
slope = np.gradient(np.log(1 / size), nu) / size                    # s'/s along the wall
curv = 2.0 / (4 * np.sin(nu) ** 2 + np.cos(nu) ** 2) ** 1.5         # half axes 2 and 1
dcurv = np.gradient(curv, nu) / size
k = np.abs(slope).argmax()
normal, along = E.tangent(E.mu0, nu[k]), 1j * E.tangent(E.mu0, nu[k])
mu = np.linspace(E.mu0, E.mu0 + 1, 400001)
path = E.z(mu, nu[k])
s = np.concatenate([[0], np.cumsum(np.abs(np.diff(path)))])
rows, before = [], None
for h in (0.2, 0.1, 0.05, 0.025, 0.0125):
    g = E.tangent(np.interp(h, s, mu), nu[k])
    turned = np.arctan2((g * np.conj(along)).real, (g * np.conj(normal)).real)
    e = [abs(turned), abs(turned - slope[k] * h), abs(turned - slope[k] * h + 0.5 * dcurv[k] * h * h)]
    o = ["", "", ""] if before is None else [float(np.log2(a / b)) for a, b in zip(before, e)]
    rows.append((h, np.degrees(turned), *(v for p in zip(np.degrees(e), o) for v in p)))
    before = e
table("wall_expansion", ("h", "turned (deg)", "normal: error", "order", "one term: error", "order ", "two terms: error",
                         "order  "), rows, 4)

rows = []
th = np.linspace(np.pi, 0, 2001)[1:-1]
for n in (45, 90, 180, 360, 720):
    ds = 2 * np.pi / n
    wall = np.exp(1j * th)
    miss = np.abs(C.at_length(wall, np.full(len(wall), ds)) - wall * (1 + ds))
    rows.append((n, 100 * miss.max() / ds, 100 * 0.5 * np.abs(C.log_strength_slope(wall)).max() * ds))
table("straight_start", ("panels on the circle", "node misplaced after one panel up (% of a spacing)", "(s'/2s) ds (%)"), rows, 3)

# --- skew by spacing law
rows = []


def law_rows(name, Z, T):
    L = lines.Lines(Z, T)
    f = np.linspace(0, 1, 201)
    for law, s in (("equal arc length", np.outer(np.ones(len(Z)), f * L.length.min())), ("equal fraction", np.outer(L.length, f))):
        rows.append((name, len(Z) - 1, law, np.abs(measures.skew(L.at(s)))[2:-2, 1:-1].max()))


for n in (180, 360, 720):
    wall = np.exp(1j * np.linspace(np.pi, 0, n + 1))
    Z = C.along(wall[:, None], np.linspace(0, 1, 401)[None])
    law_rows("off-centre circles", Z, C.grad(Z))
nu = np.linspace(0, np.pi / 2, 361)
for gap in (0.15, 0.5):
    mu = np.linspace(E.mu0, np.arccosh((2 + gap) / E.c), 401)
    law_rows("ellipse 2:1, gap %g at the nose" % gap, E.z(mu[None], nu[:, None]), E.tangent(mu[None], nu[:, None]))
table("skew_by_law", ("case", "columns", "law", "largest skew (deg)"), rows, 4)
