"""The split field as a corner rule at a 30 degree compression corner: skew and line distance at the corner's column.

Inner field: the corner's own, Im z^lam, followed to its level that passes the corner's column 1, 3 or 10 wall
spacings up. Outer field: 0 on that level, 1 on a far surface, by bilinear elements. The half between one wall and the
bisector is solved. Far surfaces: "level" is a level of the corner's field, so the exact answer is known; "offset" is
the walls moved out by a distance, with a corner of its own. For contrast "straight" leaves the field at the match and
joins the match points to the far surface by straight columns at even spacing.

    python split_corner.py
"""
import numpy as np

from common import table
from meshgen import exact, fem, lines, measures

C = exact.Corner(np.radians(150))
UP = np.exp(0.5j * C.alpha)
HEIGHTS = (0.3, 1, 3, 10, 30, 100, 300, 1000)


def wall_nodes(step, reach):
    r = list(np.arange(0, 14 + step / 2, step))
    grow = 1 + 0.4 * step
    while r[-1] < reach:
        r.append(r[-1] + (r[-1] - r[-2]) * grow)
    return np.array(r)


def columns(far, height, match, step=0.125, nj=256, points=False):
    """The two measures as a function of arc length, and the direction jump at the match; with `points`, the point at
    an arc length on the line of a node a whole number of wall spacings from the corner."""
    r = wall_nodes(step, 5 * height)
    one = int(round(1 / step))                           # the node one wall spacing from the corner
    u = C.u_of(r)
    V = 0.0 if match == 0 else float(match) ** C.lam
    foot = r.astype(complex) if match == 0 else C.z(u, np.full(len(u), V))
    if far == "level":
        top = C.z(u, np.full(len(u), height ** C.lam))
    else:
        edge = height / np.tan(0.5 * C.alpha)
        top = edge + r + 1j * height
    base = C.length(u, np.full(len(u), V))
    X = measures.straight_columns(foot, top, measures.fractions(nj, 0.01 / height))
    if far == "straight":
        high = lines.Lines(X, np.tile((top - foot)[:, None], (1, nj + 1)))
    else:
        fixed, want = np.zeros(X.shape, bool), np.zeros(X.shape)
        fixed[:, [0, -1]] = True
        want[:, -1] = 1.0
        if far == "level":                               # the last column is not a line: it gets the exact values
            fixed[-1] = True
            want[-1, 1:-1] = (C.w(X[-1, 1:-1]).imag - V) / (height ** C.lam - V)
        G = fem.gradient_quads(X, fem.solve_quads(X, fixed, want))
        G[0] = UP
        high, _ = lines.trace_mesh(X, G)

    def point(k, h):
        return C.at_length(r[k], h) if h <= base[k] else high.at(np.full((len(r), 1), h - base[k]))[k, 0]

    if points:
        return lambda k, h: point(k * one, h)
    kink = np.degrees(np.abs(np.angle(high.T[one, 0] / C.grad(foot[one])))) if match else 0.0
    return lambda h: measures.off_square(point(0, h), point(one, h), UP), kink


if __name__ == "__main__":
    rows = []
    for far in ("level", "offset", "straight"):
        for height in (100, 1000):
            for match in ((0, 1, 3, 10) if far != "straight" else (1, 3, 10)):
                at, kink = columns(far, height, match)
                for h in HEIGHTS:
                    if h < height:
                        true = measures.off_square(C.at_length(0.0, h), C.at_length(1.0, h), UP)
                        rows.append((far, height, "none" if match == 0 else str(match), h, *at(h), *true, kink))
    table("split_corner", ("above the match", "far surface at (ds)", "match at (ds)", "h/ds", "off square (deg)", "next line (ds)",
                           "corner alone, exact: deg", "corner alone, exact: ds", "direction jump at the match, column 1 (deg)"), rows, 4)
    rows = []
    for far in ("level", "offset"):
        for match in (0, 3):
            for step, nj in ((0.5, 64), (0.25, 128), (0.125, 256)):
                at, _ = columns(far, 100, match, step, nj)
                rows.append((far, "none" if match == 0 else str(match), step, nj, *at(30)))
    table("split_corner_refined", ("above the match", "match at (ds)", "field's wall spacing (ds)", "layers", "off square at h/ds = 30 (deg)",
                                   "next line (ds)"), rows, 5)
