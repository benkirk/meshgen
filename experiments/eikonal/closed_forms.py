#!/usr/bin/env python3
"""What the linear form of the smoothed eikonal, e^2 lap(w) = w and d = -e ln w, makes of a distance where its solution is known in closed form: no mesh.

    conda-env-c9294c14e294/bin/python experiments/eikonal/closed_forms.py > experiments/eikonal/data/closed_forms.txt

Four parts: a wall that is flat, a circle or a sphere of radius 1, with nothing beyond it or a side with no flux at a height of 1 (step E1); the outer side four ways, round the wall
and tilted to it; and a compression corner of 30 degrees with nothing beyond it (step E2). d less the true distance y is given as a part of y, or in lengths e.
"""

import numpy as np
from scipy.special import i0e, i1e, k0e, k1e


def smoothed(dim, e, y, top=None):
    """d at heights y over the wall. Bessel's functions are scipy's scaled ones, so that no e is too small."""
    r, R = 1 + y, None if top is None else 1 + top
    if dim == 2:
        if top is None:
            return y - e * np.log(k0e(r / e) / k0e(1 / e))

        def u(r):  # over exp(-r/e)
            return k0e(r / e) * i1e(R / e) + i0e(r / e) * k1e(R / e) * np.exp(-2 * (R - r) / e)
        return y - e * np.log(u(r) / u(1.0))
    power = 1 if dim == 3 else 0
    c = 0 if dim == 1 or top is None else e / R

    def u(r):
        return (1 + 0 * r if top is None else (1 - c) + (1 + c) * np.exp(-2 * (R - r) / e)) / r**power
    return y - e * np.log(u(r) / u(1.0))


WAYS = ("no flux", "distance", "dd/dn = 1", "slope")


def round_wall(dim, R, e, way, r):
    """d and its slope at radii r, round a circle or a sphere of radius 1 in one of radius R, by what is asked of the outer side. There the exact slope is 1."""
    # two solutions: one that falls outwards, over exp(-(r - 1)/e), and one that grows, over exp((r - R)/e); each with e times its slope
    if dim == 2:
        falls, grows = (lambda r: (k0e(r / e), -k1e(r / e))), (lambda r: (i0e(r / e), i1e(r / e)))
    else:
        falls, grows = (lambda r: (1 / r, -(1 + e / r) / r)), (lambda r: (1 / r, (1 - e / r) / r))
    far = np.exp(-(R - 1) / e)
    (f1, _), (g1, _), (fR, dfR), (gR, dgR) = falls(1.0), grows(1.0), falls(R), grows(R)
    # w is A falls exp(-(r - 1)/e) + B far grows exp((r - R)/e), so that A and B are of one size
    if way == "distance":
        row, known = (fR, gR), 1.0
    else:
        s = 0.0 if way == "no flux" else 1.0
        row, known = (dfR + s * fR, dgR + s * gR), 0.0
    A, B = np.linalg.solve([[f1, g1 * far**2], row], [1.0, known])
    (f, df), (g, dg), E = falls(r), grows(r), np.exp(2 * (r - R) / e)
    return r - 1 - e * np.log(A * f + B * g * E), -(A * df + B * dg * E) / (A * f + B * g * E)


def tilted(degrees, way, depth=0.0, longer=1.0):
    """Near a straight outer side tilted to the wall, where the smoothed distance with nothing beyond would have a slope of 1 along a fixed direction: d less that one, in lengths e, the
    slope along the side's normal, and how far the direction is off in degrees, at a depth in lengths e. w is exp(-d/e) and its reflection, C times as large at the side.
    `longer`: for the distance given, exp of how much longer than the exact one the smoothed one would be, in lengths e."""
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    asked = {"no flux": 0.0, "dd/dn = 1": 1.0, "slope": c}
    C = longer - 1 if way == "distance" else (c - asked[way]) / (c + asked[way])
    back = C * np.exp(-2 * depth * c)
    slope = c * (1 - back) / (1 + back)
    return -np.log(1 + back), slope, np.degrees(np.arctan2(s, slope)) - degrees


def corner(x, theta, fluid=np.radians(150)):
    """w at a distance of x lengths e from a corner's point and an angle theta from one wall, both walls going on for ever and the fluid between them: a contour integral, by the trapezoidal
    rule. It is exp(-a/e) for each wall whose foot is nearer than square to the point's own ray, and an integral that stands for the corner's point."""
    q, lean = np.pi / fluid, fluid / 2 - theta
    others = (theta, fluid - theta)
    up = np.pi / 2 if min(abs(o - np.pi / 2) for o in others) > 0.15 else np.pi / 2 - 0.3  # the contour's height, clear of the poles at i theta and i (fluid - theta)
    t = np.linspace(-12, 12, 4801) + 1j * up
    with np.errstate(under="ignore", over="ignore"):
        P = 2 * q * np.cos(q * lean) * np.cosh(q * t) / (np.cos(2 * q * lean) + np.cosh(2 * q * t))
        rest = np.sum(np.exp(1j * x * np.sinh(t)) * P).real * (t[1] - t[0]).real / np.pi
    return rest + sum(np.exp(-x * np.sin(o)) for o in others if o < up)


def corner_direction(x, theta, h=1e-3):
    """the direction's angle from the first wall in degrees, and d in lengths e"""
    d = lambda x, t: -np.log(corner(x, t))
    along = (d(x + h * x, theta) - d(x - h * x, theta)) / (2 * h)
    turn = (d(x, theta + h) - d(x, theta - h)) / (2 * h)
    return np.degrees(np.arctan2(turn, along) + theta), d(x, theta)


def where(f, target, low, high):
    """the root of a rising or falling f(x) = target, by halving"""
    rising = f(high) > f(low)
    for _ in range(45):
        middle = (low + high) / 2
        low, high = (middle, high) if (f(middle) < target) == rising else (low, middle)
    return (low + high) / 2


def nothing_beyond():
    lengths = [0.1, 0.03, 0.01, 0.003]
    for top in (None, 1.0):
        print("\nnothing beyond" if top is None else "\nno flux through a side at height 1")
        for dim, name in ((1, "flat"), (2, "circle"), (3, "sphere")):
            for y in (1e-3, 0.1, 0.5, 1.0) + ((5.0,) if top is None else ()):
                off = [smoothed(dim, e, np.float64(y), top) / y - 1 for e in lengths]
                print(f"  {name:7s} y = {y:<6g}" + "".join(f"   e {e:g}: {100 * o:+7.3f}%" for e, o in zip(lengths, off)))


def outer_side():
    print("\nthe outer side round the wall, at R: d's slope there, where 1 is right; and d there less d with nothing beyond, in lengths e. dd/dn = 1 and the exact slope are the same here")
    for dim, name in ((2, "circle"), (3, "sphere")):
        for R in (2.0, 4.0, 6.0):
            for way in WAYS[:3]:
                line = f"  {name} R = {R:g}  {way:10s}"
                for e in (0.3, 0.1, 0.03, 0.01, 0.001):
                    d, slope = round_wall(dim, R, e, way, R)
                    line += f"   e {e:g}: {slope:+.3f}, {(d - smoothed(dim, e, R - 1)) / e:+.4f}"
                print(line + (f"   as e goes to 0: {2 / R**((dim - 1) / 2) - 1:+.3f}" if way == "distance" else ""))

    print("\na straight outer side tilted to the wall: d there less the right one, in lengths e; the slope along its normal; degrees the direction is off, there and at depths of 1 and 2 e")
    walls = [("a flat wall", 1.0)] + [(f"a circle, R = {R}", R**0.5) for R in (2, 4)] + [("a sphere, R = 2", 2.0)]
    for wall, longer in walls:
        for way in WAYS if wall == "a flat wall" else ("distance",):
            for t in (0, 15, 30, 45, 60, 75):
                d, slope, off = (round(float(x), 3) + 0.0 for x in tilted(t, way, 0, longer))  # + 0.0: no minus before a nought
                one, two = (round(float(tilted(t, way, depth, longer)[2]), 3) + 0.0 for depth in (1, 2))
                print(f"  {wall:16s} {way:10s} tilt {t:2d}: d {d:+.3f}   slope {slope:+.3f}, right {np.cos(np.radians(t)):.3f}   off {off:+7.2f}, {one:+7.2f}, {two:+6.2f}")


def at_a_corner():
    fluid = np.radians(150)
    print("\na compression corner of 30 degrees, nothing beyond. The formula: 1 on the wall, and its equation's miss over w, by differences")
    h = 1e-2
    for x in (0.3, 3.0, 30.0):
        walls = corner(x, 1e-9)
        t, s = 1.2, np.log(x)
        w = lambda s, t: corner(np.exp(s), t)
        lap = lambda f: (-f(2) + 16 * f(1) - 30 * f(0) + 16 * f(-1) - f(-2)) / (12 * h * h)
        miss = (lap(lambda k: w(s + k * h, t)) + lap(lambda k: w(s, t + k * h))) / x**2 / w(s, t) - 1
        print(f"  r = {x:g} e: at the wall 1 {walls - 1:+.1e}; inside {miss:+.1e}")
    print("nine tenths of the turn: the direction goes from 88.5 to 61.5 degrees from the first wall; and d on the bisector")
    for x in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
        # it is 90 degrees over the first wall and 60 over the second; by symmetry the half from the bisector's 75 to 61.5 is enough
        high = where(lambda t: corner_direction(x, t)[0], 61.5, fluid / 2, fluid - 2e-3)
        wide, d = 2 * (high - fluid / 2), corner_direction(x, fluid / 2)[1]
        true = x * np.sin(fluid / 2)
        print(f"  r = {x:<5g} e: the turn takes {np.degrees(wide):6.1f} degrees, {wide * x:6.2f} e; d {d:8.3f} e, short by {true - d:.3f} e, {100 * (1 - d / true):.1f}%")
    print("the soft minimum of the two walls' distances, far from the point: degrees turned from the bisector's direction, and the gradient's length, at so many e to the side of it")
    for s in (0, 1, 2, 4, 5.7, 8, 12):
        a = 1 / (1 + np.exp(-2 * s * np.sin(np.radians(15))))
        g = (1 - a) * np.exp(1j * np.radians(-15)) + a * np.exp(1j * np.radians(15))
        print(f"  {s:<4g} e: {np.degrees(np.angle(g)):5.1f}, {abs(g):.3f}")


if __name__ == "__main__":
    nothing_beyond()
    outer_side()
    at_a_corner()
