"""Bilinear elements where a wall meets a no-flux side at an angle: a pointed tip with its inflow line, and a corner
with its bisector. The exact field is Im z^lam, lam = pi/(2 angle).

    python fem_corner.py
"""
import numpy as np

from common import angle, table
from meshgen import exact, fem, lines, measures

rows = []
for deg, name in ((155, "25 deg tip, inflow line"), (75, "30 deg compression, bisector"), (45, "90 deg compression, bisector"), (90, "smooth wall")):
    c = exact.Corner(np.radians(2 * deg))
    for n in (48, 96, 192):                              # wall 48 long, lines 24 tall at the corner
        r = np.arange(n + 1) * 48.0 / n
        V = 24.0 ** c.lam
        outer = c.z(c.u_of(r), np.full(n + 1, V))
        X = measures.straight_columns(r.astype(complex), outer, measures.fractions(n, 1e-5))
        want = np.zeros(X.shape)
        want[:, 1:] = (c.w(X[:, 1:])).imag / V
        want[0, 1:] = np.abs(X[0, 1:]) ** c.lam / V
        fixed = np.zeros(X.shape, bool)
        fixed[:, [0, -1]] = fixed[-1] = True
        G = fem.gradient_quads(X, fem.solve_quads(X, fixed, want))
        G[0] = np.exp(1j * np.radians(deg))              # the side is a line, by symmetry
        err = angle(G[1:, 1:-1], c.grad(X[1:, 1:-1]))
        L, _ = lines.trace_mesh(X, G)
        wall_step = np.gradient(c.u_of(r))[1:, None]
        off = np.abs(c.w(L.Z[1:, 1:]).real - c.u_of(r[1:])[:, None]) / wall_step      # in distances between lines
        five = n * 5 // 48
        rows.append((name, n, err[0].max(), err[1].max(), err[five - 1].max(), off[0].max(), off[1].max()))
table("fem_corner", ("case", "columns", "direction error, column 1 (deg)", "column 2", "column at r = 5",
                     "line 1 off (line distances)", "line 2 off"), rows, 3)
