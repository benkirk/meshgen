"""Skew and crowding at a corner's column on the exact field Im z^lam, against height over wall spacing.

Wall nodes one spacing apart, columns the exact lines. Three rules for the layers: equal arc length; equal fraction
of lines that end on a level; and levels of the field themselves.

    python corner_law.py
"""
import numpy as np

from common import table
from meshgen import exact, measures

HEIGHTS = np.array([0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000.0])
CASES = ((150, "30 deg compression"), (165, "15 deg compression"), (90, "90 deg compression"), (235, "55 deg convex"))
r = np.arange(-12.0, 13.0)
MID = 12

rows, growth, level = [], [], []
for deg, name in CASES:
    c = exact.Corner(np.radians(deg))
    u = c.u_of(r)
    up = np.exp(0.5j * c.alpha)
    for h in HEIGHTS:
        P = c.at_length(r, h)
        ang, gap = measures.off_square(P[MID], P[MID + 1], up)
        T = c.grad(P[MID + 1:-1])
        lay = P[MID + 2:] - P[MID:-2]
        sk = np.degrees(np.arcsin((lay * np.conj(T)).real / np.abs(lay) / np.abs(T)))
        law, near = c.law(h)
        rows.append((name, h, ang, law, gap, near, abs(P[MID + 1] - P[MID]), sk[0], sk[4], (np.abs(sk) > 17).sum()))
        v = h ** c.lam                                   # the level that passes the corner's column at height h
        Q = c.z(u, np.full(len(u), v))
        level.append((name, h, abs(Q[MID + 1] - Q[MID]), float(c.length(u[MID + 1], v)) / h, float(c.length(u[-1], v)) / h))
    a, b = c.law(1000.0), c.law(2000.0)
    growth.append((name, c.lam, c.lead(), 100 * (np.tan(np.radians(b[0])) / np.tan(np.radians(a[0])) - 1), 100 * (b[1] / a[1] - 1)))
table("corner_law", ("corner", "h/ds", "off square (deg)", "law", "next line (ds)", "law ", "chord to next node (ds)",
                     "skew col 1", "skew col 5", "columns a side over 17 deg (of 11)"), rows, 4)
table("corner_growth", ("corner", "lam", "I", "tangent, change a level (%)", "line distance, change a level (%)"), growth, 4)
table("corner_levels", ("corner", "h/ds", "spacing along the level at the corner (ds)", "height of node 1 over the corner's",
                        "height of node 12 over the corner's"), level, 4)

rows = []
for deg, name in (CASES[0], CASES[3]):
    c = exact.Corner(np.radians(deg))
    for H in (100.0, 300.0, 1000.0, 3000.0, 10000.0):    # the corner's line ends at H, the others on the same level
        full = c.length(c.u_of(r), H ** c.lam)
        f = np.concatenate([[1e-6], np.linspace(0.005, 1, 200)])
        ang = [abs(measures.off_square(*(c.at_length(r[k], q * full[k]) for k in (MID, MID + 1)), np.exp(0.5j * c.alpha))[0]) for q in f]
        rows.append((name, H, max(ang), f[int(np.argmax(ang))]))
tan = [np.tan(np.radians(q[2])) for q in rows]
power = ["" if i % 5 == 0 else float(np.log(tan[i] / tan[i - 1]) / np.log(q[1] / rows[i - 1][1])) for i, q in enumerate(rows)]
table("corner_fraction_law", ("corner", "column height (ds)", "largest angle off square (deg)", "at the fraction",
                              "growth of the tangent, power of height"), [(*q, w) for q, w in zip(rows, power)], 4)

# A wall graded into the corner: spacing 1 far away, 1/grade at the corner, growing by 1.1 a node. Heights are in
# far spacings. "along the level" is the spacing of the lines on the level of the field through the corner's column.
rows = []
for deg, name in (CASES[0], CASES[3]):
    c = exact.Corner(np.radians(deg))
    for grade in (1, 10, 100):
        step = np.minimum(1.1 ** np.arange(400) / grade, 1.0)
        x = np.concatenate([[0], np.cumsum(step)])
        far = int(np.argmax(step >= 1.0)) + 1            # the first node past the graded part
        for h in (0.1, 1, 10, 100):
            P = c.at_length(np.array([0.0, x[1]]), float(h))
            Q = c.z(c.u_of(x), np.full(len(x), float(h) ** c.lam))
            lev = np.abs(np.diff(Q))
            rows.append((name, grade, far, h, h / x[1], measures.off_square(P[0], P[1], np.exp(0.5j * c.alpha))[0], lev[0], lev[0] / x[1], lev[far], lev[far] / lev[0]))
table("corner_graded", ("corner", "far spacing over the corner's", "nodes in the graded part", "h", "h / corner spacing", "off square (deg)", "first gap along the level",
                        "over the wall's", "gap past the graded part", "ratio of the two gaps"), rows, 3)
