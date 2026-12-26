"""Columns that leave the field's lines by sliding along its levels, at a rate set by the tilt they may have.

In the field's own coordinates, phi up the lines and psi along the levels, the map to the plane keeps angles. A column
psi(phi) is therefore tilted from the lines by atan(d psi / d phi), whatever the shape. The columns of one side of a
corner relax toward even spacing along each level, all at one relative rate, so that they cannot cross:

    d psi_k / d phi = rate (even_k - psi_k),      rate = min over k of  tan(tilt) ramp(height_k / start) / |even_k - psi_k|

Three controls: `tilt`, the largest tilt; `start`, the height over which the tilt grows from nothing; `ratio`, the
widest gap over the narrowest on a level, below which the sliding stops. It slows down from `band` times that ratio, so
that the columns do not bend where it stops.
"""
import numpy as np


def ramp(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def slide(psi, phis, side, height, tilt, start, ratio=1.0, band=4.0, substeps=4):
    """psi: the columns' values at the wall, first and last held. phis: the levels to visit, from the wall up.
    side(phi, psi): arc length along the level, increasing in psi. height(psi, phi): distance from the wall.
    Returns psi[k, j] on every level.

    The rule looks at the columns it is given, so two meshes slid apart from each other do not share columns. Slide
    the finest of a family and take every second column for the next."""
    psi = np.array(psi, float)
    out, slope = [psi.copy()], np.tan(np.radians(tilt))
    even = np.linspace(0, 1, len(psi))

    def velocity(psi, phi):
        dense = _spread(psi)
        s = side(phi, dense)
        want = np.interp(s[0] + even * (s[-1] - s[0]), s, dense)
        gap = np.diff(np.interp(psi, dense, s))
        move = want - psi
        soft = ramp(np.log(gap.max() / gap.min() / ratio) / np.log(band))      # slow down from band * ratio
        room = slope * ramp(height(psi, phi)[1:-1] / start) / np.maximum(np.abs(move[1:-1]), 1e-12 * (psi[-1] - psi[0]))
        return room.min() * soft * move, want

    for a, b in zip(phis[:-1], phis[1:]):
        for m in range(substeps):
            h = (b - a) / substeps
            phi = a + m * h
            v1, _ = velocity(psi, phi)
            v2, want = velocity(psi + 0.5 * h * v1, phi + 0.5 * h)
            step, move = h * v2, want - psi
            over = np.max(np.abs(step[1:-1]) / np.maximum(np.abs(move[1:-1]), 1e-300))
            psi = psi + step / max(over, 1.0)                              # never past the even spacing
        out.append(psi.copy())
    return np.array(out).T


def _spread(psi, n=64):
    """each interval between columns cut into n"""
    t = np.arange(n) / n
    return np.append((psi[:-1, None] + np.diff(psi)[:, None] * t).ravel(), psi[-1])
