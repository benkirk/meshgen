"""The exact direction and Poisson's side by side, from what compare_poisson wrote of its windows.

    python experiments/b4-wall-distance/pictures.py DIRECTORY     # flare.txt, whole.txt and box.txt there; figures/ here

It prints on how much of the flare's area the two are how far apart.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

OUT = Path(__file__).resolve().parent / "figures"
INK, SOFT = "#191919", "#666666"
BLUE = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
ORANGE = LinearSegmentedColormap.from_list("orange", ["#f7f3f0", "#fbc9ac", "#f47230", "#b5440c", "#6b2503"])
TWO = LinearSegmentedColormap.from_list("two", ["#0e3d7e", "#338ced", "#efefef", "#dc3c3d", "#7c1516"])
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": "#cccccc",
                     "axes.titlesize": 10, "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False})


def read(name, scale):
    """cells' corners, and at their middles the exact direction and distance and Poisson's"""
    raw = np.loadtxt(name).reshape(-1, 4, 10)
    exact, poisson = raw[:, :, 2:5].mean(1), raw[:, :, 6:9].mean(1)
    return raw[:, :, :2] * scale, exact, raw[:, :, 5].mean(1), poisson, raw[:, :, 9].mean(1)


def between(a, b):
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a * b).sum(1)))


def draw(ax, corners, value, colours, low, high, title):
    cells = PolyCollection(corners, array=value, cmap=colours, edgecolors="face", linewidths=0.2, rasterized=True)
    cells.set_clim(low, high)
    ax.add_collection(cells)
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.set_title(title)
    return cells


def arrows(ax, corners, way, across):
    """one about every so far, at the nearest cell's middle"""
    middle = corners.mean(1)
    low, high = middle.min(0), middle.max(0)
    step = (high[0] - low[0]) / across
    chosen = set()
    for x in np.arange(low[0] + step / 2, high[0], step):
        for y in np.arange(low[1] + step / 2, high[1], step):
            off = np.hypot(*(middle - (x, y)).T)
            if off.min() < 0.3 * step:
                chosen.add(int(off.argmin()))
    k = sorted(chosen)
    ax.quiver(*middle[k].T, *way[k, :2].T, angles="xy", scale_units="xy", scale=1.5 / step, width=0.004, color=INK, zorder=3)


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / name, dpi=110, bbox_inches="tight")
    plt.close(fig)


def corner(folder):
    corners, exact, _, poisson, _ = read(folder / "flare.txt", 1e3)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), sharey=True, layout="constrained")
    for ax, way, title in ((axes[0], exact, "Exact: turns at once"), (axes[1], poisson, "Poisson: turns gradually")):
        cells = draw(ax, corners, np.degrees(np.arctan2(way[:, 1], way[:, 0])), BLUE, 90, 120, title)
        arrows(ax, corners, way, 11)
    fig.colorbar(cells, ax=axes[:2], label="direction, degrees up from x (90: the cylinder's normal, 120: the flare's)", shrink=0.75, location="bottom", aspect=40)
    cells = draw(axes[2], corners, between(exact, poisson), ORANGE, 0, 30, "Angle between the two")
    fig.colorbar(cells, ax=axes[2], label="degrees; darkest: 30 or more", shrink=0.9, location="bottom", extend="max")
    axes[0].set_ylabel("r, mm")
    for ax in axes:
        ax.set_xlabel("x, mm")
    save(fig, "flare-corner.png")


def whole(folder):
    corners, exact, d, poisson, p = read(folder / "whole.txt", 1e3)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4), sharey=True, layout="constrained")
    cells = draw(axes[0], corners, between(exact, poisson), ORANGE, 0, 90, "Angle between Poisson's direction and the exact one")
    fig.colorbar(cells, ax=axes[0], label="degrees", location="bottom", shrink=0.8, extend="max")
    cells = draw(axes[1], corners, 100 * (p / d - 1), TWO, -30, 30, "Poisson's distance against the exact one")
    fig.colorbar(cells, ax=axes[1], label="percent, blue: too short, red: too long", location="bottom", shrink=0.8, extend="both")
    axes[0].set_ylabel("r, mm")
    for ax in axes:
        ax.set_xlabel("x, mm")
    save(fig, "flare-whole.png")
    x, y = corners[:, :, 0], corners[:, :, 1]
    area = np.abs((x * np.roll(y, -1, 1) - np.roll(x, -1, 1) * y).sum(1)) / 2
    for angle in (5, 10, 20, 45):
        print("the directions are over %2d degrees apart on %4.1f%% of the area" % (angle, 100 * area[between(exact, poisson) > angle].sum() / area.sum()))
    for off in (5, 10):
        print("Poisson's distance is over %2d%% off on      %4.1f%% of the area" % (off, 100 * area[np.abs(p / d - 1) > off / 100].sum() / area.sum()))


def box(folder):
    corners, exact, _, poisson, _ = read(folder / "box.txt", 1)
    fig, axes = plt.subplots(1, 3, figsize=(13, 5), sharey=True, layout="constrained")
    for ax, way, title in ((axes[0], exact, "Exact: one wall or another"), (axes[1], poisson, "Poisson: a blend of the three")):
        cells = draw(ax, corners, way[:, 2], BLUE, 0, 1, title)
        arrows(ax, corners, way, 11)
    fig.colorbar(cells, ax=axes[:2], label="the direction's part out of the page, away from the third wall; arrows: its part in the page", shrink=0.75, location="bottom", aspect=40)
    cells = draw(axes[2], corners, between(exact, poisson), ORANGE, 0, 60, "Angle between the two")
    fig.colorbar(cells, ax=axes[2], label="degrees", shrink=0.9, location="bottom")
    axes[0].set_ylabel("y; the wall is at y = 0")
    for ax in axes:
        ax.set_xlabel("x; the wall is at x = 0")
    save(fig, "three-walls.png")


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    corner(folder), whole(folder), box(folder)
