"""Columns that leave the field's lines by sliding along its levels, at a rate set by the tilt they may have.

In the field's own coordinates, phi up the lines and psi along the levels, the map to the plane keeps angles. A column
psi(phi) is therefore tilted from the lines by atan(d psi / d phi), whatever the shape. The columns of one side of a
corner relax toward even spacing along each level, all at one relative rate, so that they cannot cross:

    d psi_k / d phi = rate (even_k - psi_k),      rate = min over k of  tan(tilt) ramp(height_k / start) / |even_k - psi_k|

Three controls: `tilt`, the largest tilt; `start`, the height over which the tilt grows from nothing; `ratio`, the
widest gap over the narrowest on a level, below which the sliding stops. It slows down from `band` times that ratio, so
that the columns do not bend where it stops.

A fourth, `share`, says how much of the motion each column takes, 0 to 1. Columns with none stay on their lines. Without
it the one rate is set by the columns farthest from even spacing, such as a cluster at the far end of the side, and those
near the corner hardly move. A share that changes over several columns keeps the gaps smooth;
one that changes too fast can bring columns together, so check their order.
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

from . import lines


def ramp(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def slide(psi, phis, side, height, tilt, start, ratio=1.0, band=4.0, substeps=4, share=None):
    """psi: the columns' values at the wall, first and last held. phis: the levels to visit, from the wall up.
    side(phi, psi): arc length along the level, increasing in psi. height(psi, phi): distance from the wall.
    share: each column's part of the motion; None moves them all. Even spacing and `ratio` are then taken over the
    columns from the last one held at each end. Returns psi[k, j] on every level.

    The rule looks at the columns it is given, so two meshes slid apart from each other do not share columns. Slide
    the finest of a family and take every second column for the next."""
    psi = np.array(psi, float)
    out, slope = [psi.copy()], np.tan(np.radians(tilt))
    share = np.ones(len(psi)) if share is None else np.asarray(share, float)
    moving = np.flatnonzero(share[1:-1] > 0) + 1
    if not len(moving):
        return np.repeat(psi[:, None], len(phis), axis=1)
    free = slice(moving[0] - 1, moving[-1] + 2)
    even = np.linspace(0, 1, free.stop - free.start)

    def velocity(psi, phi):
        dense = _spread(psi)
        s = side(phi, dense)
        at, want = np.interp(psi, dense, s)[free], psi.copy()
        want[free] = np.interp(at[0] + even * (at[-1] - at[0]), s, dense)
        gap = np.diff(at)
        move = share * (want - psi)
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


def _steady(x, y):
    """a monotone cubic along the first axis; for complex values, of each part"""
    if not np.iscomplexobj(y):
        return PchipInterpolator(x, y, axis=0)
    a, b = PchipInterpolator(x, y.real, axis=0), PchipInterpolator(x, y.imag, axis=0)
    return lambda q: a(q) + 1j * b(q)


class Levels:
    """What `slide` asks of a field that is known only on traced lines: the lines of one side of a corner, in order.

    path: lines.Lines; phi[k, m]: the field at the lines' points, 0 at the wall; psi[k]: the conjugate function on each
    line, increasing, to phi's own scale (fem.conjugate); phis: the levels to keep, from 0 up. Between lines everything
    is a spline in the line's number, which stays smooth where psi is graded or the wall ends in a corner.
    """

    def __init__(self, path, phi, psi, phis):
        self.phis, self.psi = np.asarray(phis, float), np.asarray(psi, float)
        S = np.array([PchipInterpolator(p, s)(np.minimum(self.phis, p[-1])) for p, s in zip(phi, path.S)])
        Z = path.at(S)
        T = np.array([_steady(s, t)(q) for s, t, q in zip(path.S, path.T, S)])
        self.S, self.Z, self.T = (_steady(self.phis, a.T) for a in (S, Z, T))
        self.number = PchipInterpolator(self.psi, np.arange(len(self.psi)))
        self.hand = np.sign((np.conj(Z[1:, 0] - Z[:-1, 0]) * T[1:, 0]).imag.sum())     # +1: psi grows to the right
        self._phi = None

    def _level(self, phi):
        if phi != self._phi:
            k = np.arange(len(self.psi))
            self._z, self._s = CubicSpline(k, self.Z(phi)), CubicSpline(k, self.S(phi))
            fine = np.linspace(0, k[-1], 4 * k[-1] + 1)
            self._along = CubicSpline(fine, np.append(0, np.cumsum(np.abs(np.diff(self._z(fine))))))
            self._phi = phi
        return self

    def side(self, phi, psi):
        return self._level(phi)._along(self.number(psi))

    def height(self, psi, phi):
        return self._level(phi)._s(self.number(psi))

    def columns(self, psi):
        """the curves psi[k, j] on the kept levels, with their tangents"""
        slope = np.gradient(psi, self.phis, axis=1)
        slope[:, 0] = 0
        Z, T = np.empty(psi.shape, complex), np.empty(psi.shape, complex)
        for j, phi in enumerate(self.phis):
            k = self.number(psi[:, j])
            Z[:, j] = self._level(phi)._z(k)
            T[:, j] = CubicSpline(np.arange(len(self.psi)), self.T(phi))(k)
        return lines.Lines(Z, T / np.abs(T) * (1 - 1j * self.hand * slope))
