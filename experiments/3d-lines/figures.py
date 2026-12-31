#!/usr/bin/env python3
"""The pictures of REPORT.md, from the meshes that volumes wrote and the tables that exact_lines printed.

  source etc/config_env.sh && python experiments/3d-lines/figures.py out/3d

The directory holds ellipsoids-lines-L.e, ellipsoids-straight-L.e and spheres-lines-L.e, L = 0, 1, 2. The pictures go to figures/, beside this file.
"""
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy.io import netcdf_file

HERE = Path(__file__).resolve().parent
INK, SOFT, SURFACE = "#191919", "#666666", "#ffffff"
BLUE, ORANGE = "#257de0", "#f47230"
SEQUENTIAL = LinearSegmentedColormap.from_list("blues", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
FACES = np.array([[0, 3, 2, 1], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7], [4, 5, 6, 7]])

plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": "#c3c2b7",
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})


def read(name):
    """Nodes, and the hexahedra's node numbers from 0"""
    with netcdf_file(name, "r", mmap=False) as f:
        v = f.variables
        x = np.array(v["coord"][:]).T if "coord" in v else np.stack([np.array(v["coord" + c][:]) for c in "xyz"], axis=1)
        return x.astype(float), np.array(v["connect1"][:]) - 1


def save(figure, name):
    figure.savefig(HERE / "figures" / name, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return name


def shade(quads, colour, light=np.array([0.45, -0.75, 0.6])):
    normal = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1])
    normal /= np.linalg.norm(normal, axis=1)[:, None] + 1e-300
    bright = 0.78 + 0.22 * np.clip(normal @ (light / np.linalg.norm(light)), -1, 1)
    return np.clip(np.array(matplotlib.colors.to_rgb(colour)) * bright[:, None], 0, 1)


def cutaway(axes, name):
    """The volume with the octant x > 0, y < 0, z > 0 taken out: each side of what is left that nothing covers"""
    x, cells = read(name)
    middle = x[cells].mean(axis=1)
    cells = cells[~((middle[:, 0] > 0) & (middle[:, 1] < 0) & (middle[:, 2] > 0))]
    sides = cells[:, FACES].reshape(-1, 4)
    _, first, count = np.unique(np.sort(sides, axis=1), axis=0, return_index=True, return_counts=True)
    first = first[count == 1]
    kind = np.tile(np.arange(6), len(cells))[first]
    quads = x[sides[first]]
    # what shows from (1, -1, 1): the wall in the opening, the cuts, and the outer surface on this side
    view = np.array([np.cos(np.radians(24)) * np.cos(np.radians(-48)), np.cos(np.radians(24)) * np.sin(np.radians(-48)), np.sin(np.radians(24))])
    normal = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1])
    shown = normal @ view > 0
    # the wall is a cell's first side, facing into it; so it is where the opening bares it that it shows
    wall, outer = kind == 0, kind == 5
    centre = quads.mean(axis=1)
    opening = (centre[:, 0] > -1e-9) & (centre[:, 1] < 1e-9) & (centre[:, 2] > -1e-9)
    # over the opening the wall's own cells are gone: draw the wall itself
    whole, all_cells = read(name)
    base = all_cells[: len(all_cells)]
    first_layer = base[np.arange(len(base)) < quads_of_wall(name)]
    body = whole[first_layer[:, :4]]
    c = body.mean(axis=1)
    body = body[(c[:, 0] > 0) & (c[:, 1] < 0) & (c[:, 2] > 0)]
    cuts = ~wall & ~outer & shown & opening
    drawn = np.concatenate([quads[outer & shown], quads[cuts], body])
    colours = np.concatenate([shade(quads[outer & shown], "#c9d8ea"), shade(quads[cuts], "#f4f2ea"), shade(body, ORANGE)])
    axes.add_collection3d(Poly3DCollection(drawn, facecolors=colours, edgecolors="#33333399", linewidths=0.25))
    top = np.abs(x).max(axis=0)
    axes.set(xlim=(-top[0], top[0]), ylim=(-top[1], top[1]), zlim=(-top[2], top[2]))
    axes.set_box_aspect(top, zoom=1.45)
    axes.view_init(24, -48)
    axes.set_axis_off()


def quads_of_wall(name):
    """How many cells a layer has: a wall's quads are 6 n^2, and there are n layers of them"""
    cells = len(read(name)[1])
    return 6 * round((cells / 6) ** (1 / 3)) ** 2


def picture_cutaway(where):
    figure = plt.figure(figsize=(13, 5.6))
    for k, (name, title) in enumerate([("ellipsoids-lines-0.e", "Between ellipsoids"), ("spheres-lines-0.e", "Between spheres")]):
        axes = figure.add_subplot(1, 2, k + 1, projection="3d")
        cutaway(axes, where / name)
        axes.set_title(title, color=INK)
    figure.suptitle("The coarsest of three levels, one eighth taken out: the body in orange, the outer surface in blue", color=INK, y=0.98)
    return save(figure, "cutaway.png")


def section(name, normal, axes_shown):
    """The mesh's edges in the plane where coordinate `normal` is 0, in the quarter where the two others are above 0"""
    x, cells = read(name)
    on = np.abs(x[:, normal]) < 1e-7
    sides = cells[:, FACES[1:5]].reshape(-1, 4)
    sides = sides[on[sides].all(axis=1)]
    quads = x[sides][:, :, axes_shown]
    quads = quads[(quads.mean(axis=1) > 0).all(axis=1)]
    return quads


def picture_sections(where):
    figure, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    for column, (arm, title) in enumerate([("lines", "columns along the field's lines"), ("straight", "straight columns along the body's normals")]):
        for row, (normal, shown) in enumerate([(2, (0, 1)), (1, (0, 2))]):
            a = axes[row, column]
            quads = section(where / f"ellipsoids-{arm}-1.e", normal, list(shown))
            a.add_collection(PolyCollection(quads, facecolors="none", edgecolors=BLUE if column == 0 else SOFT, linewidths=0.5))
            t = np.linspace(0, np.pi / 2, 200)
            inner, outer = np.array([2, 1, 0.7]), np.sqrt(np.array([4, 1, 0.49]) + 3.51)
            for s in (inner, outer):
                a.plot(s[shown[0]] * np.cos(t), s[shown[1]] * np.sin(t), color=INK, lw=1.3)
            a.set_aspect("equal")
            a.set(xlabel="xyz"[shown[0]], ylabel="xyz"[shown[1]], xlim=(-0.03, 2.85), ylim=(-0.03, 2.2))
            for side in ("top", "right"):
                a.spines[side].set_visible(False)
            if row == 0:
                a.set_title(title, color=INK)
    figure.suptitle("The middle level between ellipsoids, in two planes of symmetry", color=INK)
    figure.tight_layout()
    return save(figure, "sections.png")


def picture_outer(where):
    figure = plt.figure(figsize=(13, 5.2))
    sets = []
    for arm in ("lines", "straight"):
        name = where / f"ellipsoids-{arm}-1.e"
        x, cells = read(name)
        q = x[cells[-quads_of_wall(name):, 4:]]
        area = np.linalg.norm(np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]), axis=1) / 2
        sets.append((q, area / area.mean()))
    low, high = min(a.min() for _, a in sets), max(a.max() for _, a in sets)
    for k, ((q, area), title) in enumerate(zip(sets, ("columns along the field's lines", "straight columns"))):
        axes = figure.add_subplot(1, 2, k + 1, projection="3d")
        view = np.array([np.cos(np.radians(28)) * np.cos(np.radians(-50)), np.cos(np.radians(28)) * np.sin(np.radians(-50)), np.sin(np.radians(28))])
        shown = np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]) @ view > 0
        axes.add_collection3d(Poly3DCollection(q[shown], facecolors=SEQUENTIAL((area[shown] - low) / (high - low)), edgecolors="#ffffff", linewidths=0.35))
        axes.set(xlim=(-2.74, 2.74), ylim=(-2.12, 2.12), zlim=(-2, 2))
        axes.set_box_aspect((2.74, 2.12, 2), zoom=1.4)
        axes.view_init(28, -50)
        axes.set_axis_off()
        axes.set_title(f"{title}: from {area.min():.2f} to {area.max():.2f}", color=INK)
    bar = figure.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(low, high), SEQUENTIAL), ax=figure.axes, shrink=0.6, pad=0.02)
    bar.set_label("a quad's area over the mean", color=SOFT)
    bar.outline.set_visible(False)
    figure.suptitle("The outer surface between ellipsoids, the middle level", color=INK)
    return save(figure, "outer.png")


def picture_near_corner(where):
    """The three levels, a few quads about the cube's corner that has three quads: the lines' ends beside the wall's nodes, both seen from the middle"""
    figure, axes = plt.subplots(1, 3, figsize=(13, 5))
    corner = np.ones(3) / np.sqrt(3)
    a = np.cross(corner, [0, 0, 1.0])
    a /= np.linalg.norm(a)
    b = np.cross(corner, a)
    larger = 5
    for level, axis in enumerate(axes):
        name = where / f"spheres-lines-{level}.e"
        x, cells = read(name)
        n = quads_of_wall(name)
        across = 16 << level
        wall, end = x[cells[:n, :4]], x[cells[-n:, 4:]] / 2
        near = np.linalg.norm(wall.mean(axis=1) - corner, axis=1) < 5.6 / across * 1.2
        for q, colour, width in ((wall[near], ORANGE, 2.2), ((wall + larger * (end - wall))[near], BLUE, 1.2)):
            flat = np.stack([q @ a, q @ -b], axis=2) * across
            edges = np.concatenate([flat[:, [k, (k + 1) % 4]] for k in range(4)])
            axis.add_collection(LineCollection(edges, colors=colour, linewidths=width, label="the wall's nodes" if colour == ORANGE else f"the lines' ends, {larger} times as far off as they are"))
        axis.set(xlim=(-4.4, 4.4), ylim=(-4.4, 4.4), xticks=[], yticks=[])
        axis.set_title(f"{across} quads along a face", color=INK)
        axis.set_aspect("equal")
    figure.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncols=2, frameon=False)
    figure.suptitle("Between spheres, at a cube's corner, each level drawn to the size of its quads", color=INK)
    figure.tight_layout(rect=(0, 0.06, 1, 1))
    return save(figure, "corner.png")


def picture_orders(where):
    pattern = re.compile(r"(\w+) n (\d+) steps 4 .*direction, degrees: rms (\S+) most (\S+) \| line's end: rms (\S+) most (\S+), in spacings (\S+)")
    rows = [m.groups() for m in map(pattern.match, (HERE / "data" / "lines.txt").read_text().splitlines()) if m]
    figure, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    for axis, columns, label in ((axes[0], (2, 3), "the direction is off, degrees"), (axes[1], (4, 5), "a line's end is off")):
        for shape, colour in (("ellipsoids", BLUE), ("spheres", ORANGE)):
            these = sorted((int(r[1]), *(float(r[c]) for c in columns)) for r in rows if r[0] == shape)
            n, rms, most = map(np.array, zip(*these))
            for y, style, what in ((most, "-", "at most"), (rms, "--", "r.m.s.")):
                axis.loglog(n, y, style, color=colour, marker="o", ms=5, lw=2, label=f"{shape}, {what}")
        n = np.array([16, 48])
        for power, y in ((1, most[0] * 1.9), (2, rms[0] * 0.42)):
            axis.loglog(n, y * (16 / n) ** power, color="#898781", lw=1)
            axis.text(49.5, y * (16 / 48) ** power, f"order {power}", color=SOFT, va="center", fontsize=9)
        axis.set(xlabel="quads along a face, and layers", ylabel=label, xticks=[16, 32, 48], xlim=(15, 62))
        axis.xaxis.set_major_formatter("{x:.0f}")
        axis.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        axis.grid(color="#e1e0d9", lw=0.6)
        for side in ("top", "right"):
            axis.spines[side].set_visible(False)
    axes[1].legend(frameon=False, fontsize=9, loc="lower left", handlelength=4)
    figure.tight_layout()
    return save(figure, "orders.png")


if __name__ == "__main__":
    where = Path(sys.argv[1])
    with ProcessPoolExecutor(5) as pool:
        for done in [pool.submit(f, where) for f in (picture_cutaway, picture_sections, picture_outer, picture_near_corner, picture_orders)]:
            print(done.result())
