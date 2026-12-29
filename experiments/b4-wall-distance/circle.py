"""The Poisson distance's own error about a circle, which no mesh removes: from the exact field, with no solve.

    python experiments/b4-wall-distance/circle.py      # data/circle.txt

The wall is a circle of radius 1 where phi = 0; lap(phi) = -1; no flux through a circle of radius R2 around it, or inside it. Then
phi = (1 - r^2)/4 + (R2^2/2) ln r, and the distance made of it is d = -|grad phi| + sqrt(|grad phi|^2 + 2 phi).
Prints d over the true distance y = |r - 1|, minus 1. By a sphere, phi = (1 - r^2)/6 + (R2^3/3)(1 - 1/r).
"""
import numpy as np


def field(r, R2, sphere=False):
    """phi and |d phi / d r|"""
    if sphere:
        return (1 - r**2) / 6 + R2**3 / 3 * (1 - 1 / r), np.abs(R2**3 / (3 * r**2) - r / 3)
    return (1 - r**2) / 4 + R2**2 / 2 * np.log(r), np.abs(R2**2 / (2 * r) - r / 2)


def distance(phi, slope):
    return -slope + np.sqrt(slope**2 + 2 * phi)


def check(R2, sphere):
    """the formula against the equation: phi'' + (d - 1) phi' / r = -1, by differences; and the two conditions"""
    r, h = 1 + np.linspace(0.05, 0.95, 19) * (R2 - 1), 1e-4
    phi = lambda x: field(x, R2, sphere)[0]
    first, second = (phi(r + h) - phi(r - h)) / (2 * h), (phi(r + h) - 2 * phi(r) + phi(r - h)) / h**2
    assert np.max(np.abs(second + (2 if sphere else 1) * first / r + 1)) < 1e-4
    assert np.max(np.abs(np.abs(first) - field(r, R2, sphere)[1])) < 1e-5
    assert phi(1.0) == 0 and field(R2, R2, sphere)[1] < 1e-12


print("wall    other side at    y = 0.01    y = 0.1   y = 0.25      worst, at y")
for sphere in (False, True):
    for R2 in (2.0, 6.0, 0.5):
        check(R2, sphere)
        error = lambda y: distance(*field(1 + np.sign(R2 - 1) * y, R2, sphere)) / y - 1
        y = np.linspace(1e-4, abs(R2 - 1), 200001)
        worst = np.argmax(np.abs(error(y)))
        print("%-7s %-13g %+9.2f%% %+9.2f%% %+9.2f%% %+9.1f%%, %.2f" % (
            "sphere" if sphere else "circle", R2, *(100 * error(np.array([0.01, 0.1, 0.25]))), 100 * error(y)[worst], y[worst]))
