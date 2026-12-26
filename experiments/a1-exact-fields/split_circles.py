"""A field split at a level: linear panels below the match, bilinear elements above it, on the off-centre circles.

"one field": both halves belong to the field between the two circles, joined at its level 0.25, so the exact lines are
that field's and any mark at the match is the numerics'. "free body": below the match the wall circle is alone in free
space, so its levels are circles about it; the match is the one at r = 1.05, and above it the field runs from that
circle to the outer one. Both halves are exact again, and the bend of a line jumps at the match by a known amount.

    python split_circles.py
"""
import numpy as np

from common import CIRCLES as C, angle, off_line, orders, table
from meshgen import exact, fem, lines, measures, panels

MATCH_R = 1.05
rows, marks = [], []
for kind in ("one field", "free body"):
    err, kink, bend = [], [], []
    for n in (24, 48, 96, 192):
        full = 4 * n                                     # wall vertices on the whole circle: two to a column
        ring = np.exp(1j * (np.pi - 2 * np.pi * np.arange(full) / full))
        wall = ring[:full // 2 + 1:2]
        if kind == "one field":
            m = int(round(C.rho * full))
            far = C.e + C.rho * np.exp(2j * np.pi * np.arange(m) / m)
            inner, level, upper = panels.Panels([ring, far], [0, 1]), 0.25, C
            foot = lambda z: C.along(z, 0.25)
        else:
            inner, level = panels.Panels([ring], [0], net=1.0), np.log(MATCH_R)
            upper = exact.Circles(C.e, C.rho, MATCH_R)
            foot = lambda z: MATCH_R * z
        low = lines.trace_field(inner.grad, wall * (1 + 1e-9), 0.0, level, n=8)
        match = low.Z[:, -1].copy()
        match.imag[[0, -1]] = 0
        ray = low.T[:, -1]
        c = ((match - C.e) * np.conj(ray)).real
        outer = match + ray * (-c + np.sqrt(c * c - np.abs(match - C.e) ** 2 + C.rho ** 2))
        outer.imag[[0, -1]] = 0
        X = measures.straight_columns(match, outer, measures.fractions(n, 0.2 / n))
        G = fem.gradient_quads(X, fem.solve_quads(X), (0, -1))
        high, _ = lines.trace_mesh(X, G)
        true = upper.along(foot(wall), 1.0)
        err.append(np.abs(high.Z[:, -1] - true).max())
        kink.append(angle(high.T[:, 0], low.T[:, -1]).max())
        seen = (np.angle(high.T[:, 1] / high.T[:, 0]) / np.diff(high.S[:, :2])[:, 0]
                - np.angle(low.T[:, -1] / low.T[:, -2]) / np.diff(low.S[:, -2:])[:, 0])
        below = 0.0 if kind == "free body" else C.log_strength_slope(foot(wall))
        jump = -(upper.log_strength_slope(foot(wall)) - below)
        bend.append((np.abs(seen).max(), np.abs(seen - jump).max(), np.abs(jump).max()))
    for i, n in enumerate((24, 48, 96, 192)):
        rows.append((kind, n, err[i], orders(err)[i], kink[i], orders(kink)[i], bend[i][0], bend[i][2], bend[i][1]))
table("split_circles", ("inner field", "columns", "line ends off (R)", "order", "direction jump at the match (deg)", "order ",
                        "bend jump seen (1/R)", "bend jump exact (1/R)", "largest difference (1/R)"), rows, 4)

wall = np.exp(1j * np.linspace(np.pi, 0, 97))
for mr in (1.02, 1.05, 1.1):
    up = exact.Circles(C.e, C.rho, mr)
    jump = np.abs(up.log_strength_slope(mr * wall)).max()
    own = np.abs(C.log_strength_slope(wall)).max()
    cell = 0.13 * (mr - 1)                               # the cell at the match where heights grow by 1.15 a layer
    ends = np.abs(up.along(mr * wall, 1.0) - C.along(wall, 1.0)).max()
    marks.append((mr, jump, own, np.degrees(jump * cell), ends, ends / (np.pi / 96)))
table("split_mark", ("match at r", "bend jump (1/R)", "bend of the single field's lines at the wall (1/R)",
                     "extra turn of a column at the match, growth 1.15 (deg)", "ends of split and single lines apart (R)",
                     "in spacings of 96 columns"), marks, 4)
