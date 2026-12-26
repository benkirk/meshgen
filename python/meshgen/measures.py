"""Measures of a structured mesh X[i, j] (column i, layer j), in degrees where they are angles."""
import numpy as np


def fractions(n, first):
    """n + 1 values from 0 to 1 whose steps grow by one ratio, the first being `first`"""
    lo, hi = 1 + 1e-12, min(100.0, 1e300 ** (1 / n))
    for _ in range(200):
        g = 0.5 * (lo + hi)
        lo, hi = (g, hi) if (g - 1) / (g ** n - 1) > first else (lo, g)
    return (g ** np.arange(n + 1) - 1) / (g ** n - 1)


def straight_columns(wall, outer, f):
    """columns that join wall nodes to outer points by straight lines, layers at the fractions f"""
    return wall[:, None] + (outer - wall)[:, None] * f[None, :]


def skew(X):
    """angle between a column and the normal of its layer, central differences"""
    c, t = np.gradient(X, axis=1), np.gradient(X, axis=0)
    return np.degrees(np.arcsin(np.clip((c * np.conj(t)).real / np.abs(c) / np.abs(t), -1, 1)))


def off_square(p, q, column):
    """The layer's chord from p on a column to q on the next one: its angle off square to the column's direction, and
    q's distance from the column's line."""
    rel = (q - p) * np.conj(column / np.abs(column))
    return np.degrees(np.arctan2(rel.real, np.abs(rel.imag))), np.abs(rel.imag)


def turn(X):
    """angle between a layer's two segments at each inner column"""
    d = np.diff(X, axis=0)
    return np.degrees(np.angle(d[1:] / d[:-1]))


def axis_angle(x0, x1, x2):
    """The angle at which a layer meets the x axis, off square: from the parabola x(y) through the node on the axis
    and the next two."""
    y1, y2 = x1.imag, x2.imag
    s1, s2 = (x1.real - x0.real) / y1, (x2.real - x0.real) / y2
    return np.degrees(np.arctan((s1 * y2 - s2 * y1) / (y2 - y1)))
