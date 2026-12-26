"""The report's figures, from the tables in data/ (run the other scripts first) and, for the meshes, from the fields.

    python figures.py
"""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import DATA
import split_corner_mesh

OUT = DATA.parent / "figures"
INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT,
                     "axes.edgecolor": GRID, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 2, "axes.titlesize": 10, "axes.titlelocation": "left",
                     "legend.frameon": False, "savefig.dpi": 150, "axes.axisbelow": True})


def read(name):
    with open(DATA / (name + ".csv")) as f:
        return list(csv.reader(f))[1:]


def num(rows, *cols):
    return np.array([[float(r[c]) for c in cols] for r in rows]).T


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / (name + ".png"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


# 1. the corner law
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
rows = read("corner_law")
for name, color, label in (("30 deg compression", BLUE, "30° compression"), ("15 deg compression", ORANGE, "15° compression"), ("55 deg convex", AQUA, "55° convex")):
    h, ang, law, gap, near = num([r for r in rows if r[0] == name], 1, 2, 3, 4, 5)
    far = h >= 1
    for a, y, f in ((ax[0], np.abs(ang), np.abs(law)), (ax[1], gap, near)):
        a.plot(h, y, color=color, label=label)
        a.plot(h[far], f[far], "o", color=color, ms=6, mec="white", mew=1.2)
    ax[0].annotate(label, (h[-1], abs(ang[-1])), xytext=(6, 0), textcoords="offset points", va="center", color=INK)
    ax[1].annotate(label, (h[-1], gap[-1]), xytext=(6, 0), textcoords="offset points", va="center", color=INK)
for a, t in zip(ax, ("Layer off square at the corner's column (degrees)", "Distance to the next line (wall spacings)")):
    a.set(xscale="log", title=t, xlabel="height / wall spacing", xlim=(0.01, 1e4))
ax[1].set_yscale("log")
ax[1].set_yticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
ax[0].set_ylim(0)
ax[0].plot([], [], "o", color=SOFT, ms=6, label="formula")
ax[0].plot([], [], color=SOFT, label="exact field")
ax[0].legend(*[x[3:] for x in ax[0].get_legend_handles_labels()], loc="upper left")
save(fig, "corner_law")

# 2. the split field as a corner rule
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
rows = [r for r in read("split_corner") if r[1] == "1000"]
for match, color in (("1", BLUE), ("3", ORANGE), ("10", AQUA)):
    for kind, mark in (("offset", "o"), ("straight", None)):
        h, ang, gap = num([r for r in rows if r[0] == kind and r[2] == match], 3, 4, 5)
        for a, y in zip(ax, (ang, gap)):
            size = {"1": 11, "3": 7.5, "10": 4}[match]
            a.plot(h, y, ls="none" if mark else "-", marker=mark, color=color, ms=size, mec="white", mew=0.8, zorder=3 if mark else 2)
        if not mark:
            for a, y in zip(ax, (ang, gap)):
                a.annotate("match %s" % match, (h[-1], y[-1]), xytext=(6, -4 if match == "1" and a is ax[0] else 3 if match == "3" and a is ax[0] else 0), textcoords="offset points", va="center", color=INK)
h, ang, gap = num([r for r in rows if r[0] == "offset" and r[2] == "none"], 3, 4, 5)
for a, y, t in zip(ax, (ang, gap), ("Layer off square at the corner's column (degrees)", "Distance to the next line (wall spacings)")):
    a.plot(h, y, color=SOFT, lw=1.2, zorder=1)
    a.set(xscale="log", title=t, xlabel="height / wall spacing", ylim=(0, None))
    a.margins(x=0.02)
ax[0].plot([], [], color=SOFT, lw=1.2, label="one field, no match")
ax[0].plot([], [], "o", color=SOFT, ms=6, label="split field, any match")
ax[0].plot([], [], color=SOFT, lw=2, label="straight columns above the match")
handles, labels = ax[0].get_legend_handles_labels()
handles[2] = plt.Line2D([], [], color=BLUE, lw=2)
ax[0].legend(handles, labels, loc="upper left")
save(fig, "split_corner")

# 3. the corner's meshes
fig, ax = plt.subplots(1, 3, figsize=(10, 3.6), layout="constrained", sharey=True)
for a, (title, X) in zip(ax, split_corner_mesh.meshes()):
    a.plot(X.real.T, X.imag.T, color=BLUE, lw=0.8)
    a.plot(X.real, X.imag, color=SOFT, lw=0.5)
    a.plot(X[:, 0].real, X[:, 0].imag, color=INK, lw=2)
    a.set(title=title, aspect="equal", xlim=(-14, 14), ylim=(-0.5, 24))
    a.grid(False)
ax[0].set_ylabel("wall spacings")
save(fig, "corner_meshes")

# 4. orders
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), layout="constrained", sharey=True)
n, good, bad = num(read("fem_line_ends"), 0, 2, 5)
rows = read("triangles")
fit, mean = (num([r for r in rows if r[0] == how], 1, 10) for how in ("patch", "average"))
panes = ((n, ((good, BLUE, "stages in\ntheir own cell"), (bad, ORANGE, "one stage\nacross cells")), 2.5e-4, "Bilinear elements: line ends off (R)", "columns on the half circle"),
         (1 / fit[0], ((fit[1], BLUE, "fitted\nquadratic"), (mean[1], ORANGE, "area\naverage")), 6e-5, "Triangles: line ends off (R)", "nodes per radius"))
for a, (x, series, y0, title, label) in zip(ax, panes):
    a.set(xscale="log", yscale="log", title=title, xlabel=label)
    a.set_xticks(x, ["%d" % round(v) for v in x])
    a.set_xticks([], minor=True)
    for y, color, name in series:
        a.plot(x, y, "-o", color=color, ms=6)
        a.annotate(name, (x[-1], y[-1]), xytext=(8, 0), textcoords="offset points", va="center", color=INK)
    a.plot(x, y0 * (x[0] / x) ** 2, color=SOFT, lw=1, ls=(0, (4, 3)))
    a.annotate("second\norder", (x[-1], y0 * (x[0] / x[-1]) ** 2), xytext=(8, -4), textcoords="offset points", va="center", color=SOFT)
ax[1].tick_params(labelleft=True)
save(fig, "orders")

# 5. the exit column's lean
fig, a = plt.subplots(figsize=(5.6, 3.6), layout="constrained")
rows = read("closure_lean_curves")
for gap, color in ((0.5, BLUE), (2, ORANGE), (5, AQUA), (20, YELLOW)):
    h, y = num([r for r in rows if float(r[0]) == gap and float(r[1]) == 5], 2, 3)
    a.plot(h, y, color=color)
    k = int(np.argmax(y)) if gap < 20 else len(y) - 1
    a.annotate("%g R off" % gap, (h[k], y[k]), xytext=(4, 5), textcoords="offset points", color=INK)
a.set(xscale="log", title="Exit column's lean upstream (degrees), by the far surface's distance", xlabel="height above the wall (R)", ylim=(0, 40), xlim=(0.02, 40))
a.set_xticks([0.03, 0.1, 0.3, 1, 3, 10], ["0.03", "0.1", "0.3", "1", "3", "10"])
save(fig, "closure_lean")
