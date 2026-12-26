"""The exit column of a half cylinder closed by a straight extension and a round cap: its lean against height, for the
far surface's distance and the extension's length. Radius 1; the far surface is the closed body's offset; the column
starts where the half cylinder ends. Linear panels on both curves. Lean is from the wall's normal, upstream positive.

    python closure_lean.py
"""
import numpy as np

from common import DATA, table
from meshgen import lines, panels

HEIGHTS = (0.25, 0.5, 1.0, 2.0)


def stadium(L, r, h):
    """the curve at distance r from the segment from 0 to L, starting at (0, r) and going over the nose"""
    n, m = max(int(np.ceil(np.pi * r / h)), 32), int(np.ceil(L / h))
    turn, run = np.exp(1j * np.pi * np.arange(n) / n), np.arange(m) / max(m, 1)
    return np.concatenate([1j * r * turn, -1j * r + L * run, L - 1j * r * turn, 1j * r + L * (1 - run)])


def lean(L, gap, h, keep=None):
    p = panels.Panels([stadium(L, 1.0, h), stadium(L, 1.0 + gap, h * (1 + 0.5 * gap))], [0, 1])
    line = lines.trace_field(p.grad, np.array([1j * (1 + 1e-9)]), 0.0, 0.999, n=400)
    up, ang = line.Z[0].imag - 1, np.degrees(np.arctan2(-line.T[0].real, line.T[0].imag))
    if keep is not None:
        keep += [(gap, L, q, float(np.interp(q, up, ang))) for q in np.geomspace(0.02, 0.98 * up[-1], 60)]
    return [float(np.interp(q, up, ang)) if q < up[-1] else "" for q in HEIGHTS] + [float(up[-1]), float(-line.Z[0, -1].real)]


head = ("far surface off by (R)", "extension (R)", "panel (R)", *("lean at h = %g (deg)" % h for h in HEIGHTS), "end: height (R)", "end: upstream (R)")
curves = []
table("closure_lean", head, [(gap, L, 0.04, *lean(L, gap, 0.04, curves)) for gap in (0.5, 2.0, 5.0, 20.0) for L in (0.0, 2.0, 5.0, 20.0)], 4)
table("closure_lean_refined", head, [(gap, 5.0, h, *lean(5.0, gap, h)) for gap in (0.5, 5.0) for h in (0.08, 0.04, 0.02)], 6)
with open(DATA / "closure_lean_curves.csv", "w") as f:
    f.write("far surface off by (R),extension (R),height (R),lean (deg)\n")
    f.writelines("%g,%g,%.4g,%.4g\n" % c for c in curves)
