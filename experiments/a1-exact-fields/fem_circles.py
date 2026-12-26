"""Bilinear elements on a straight-column mesh between the off-centre circles, against the exact field.

Direction of the gradient; where the traced lines end; the effect of one detail of the tracer; whether separate solves
nest; the angle at the axis; and the check that needs no exact answer, a second solve for the conjugate function.

    python fem_circles.py
"""
import numpy as np

from common import CIRCLES as C, angle, off_line, orders, ray_mesh, table
from meshgen import fem, lines, measures

SIZES = ((24, 32), (48, 64), (96, 128), (192, 256))


def march_across_cells(X, G, m=4):
    """The scouting's tracer: bilinear in index space, a step's last stage taken in the next cell, whose height is
    larger by the growth ratio. Kept to show what that costs."""
    ni, nj = X.shape[0] - 1, X.shape[1] - 1

    def cell(F, xi, eta):
        i, j = np.clip(xi.astype(int), 0, ni - 1), min(int(eta), nj - 1)
        s, t = xi - i, eta - j
        lo, hi = F[i, j] + s * (F[i + 1, j] - F[i, j]), F[i, j + 1] + s * (F[i + 1, j + 1] - F[i, j + 1])
        return (1 - t) * lo + t * hi, (1 - t) * (F[i + 1, j] - F[i, j]) + t * (F[i + 1, j + 1] - F[i, j + 1]), hi - lo

    def rate(xi, eta):
        xi = np.clip(xi, 0, ni)
        g = cell(G, xi, eta)[0]
        _, a, b = cell(X, xi, eta)
        return (np.conj(b) * g).imag / (np.conj(b) * a).imag / ((np.conj(a) * g).imag / (np.conj(a) * b).imag)

    xi, h = np.arange(ni + 1.0), 1.0 / m
    for k in range(nj * m):
        eta = k * h
        k1 = rate(xi, eta)
        k2 = rate(xi + 0.5 * h * k1, eta + 0.5 * h)
        k3 = rate(xi + 0.5 * h * k2, eta + 0.5 * h)
        k4 = rate(xi + h * k3, min(eta + h, nj - 1e-12))
        xi = np.clip(xi + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6, 0, ni)
    return cell(X, xi, nj - 1e-12)[0]


direction, ends, axis, conj, kept = [], [], [], [], {}
for ni, nj in SIZES:
    X, f = ray_mesh(C, ni, nj)
    phi = fem.solve_quads(X)
    G = fem.gradient_quads(X, phi, (0, -1))
    err = angle(G, C.grad(X))
    height = np.abs(X - X[:, :1]).max(axis=0) * ni / np.pi
    for lo, hi in ((0, 0), (0, 0.01), (0.01, 1), (1, 100)):
        band = (height >= lo) & (height <= hi)
        direction.append((ni, nj, lo, hi, err[1:-1, band].max()))
    L, index = lines.trace_mesh(X, G)
    now = np.abs(off_line(C, L.Z)).max()
    old = np.abs(off_line(C, np.stack([X[:, 0], march_across_cells(X, G)], axis=1))).max()
    ends.append([ni, nj, now, old])
    kept[ni] = L

    mesh = L.at(np.outer(L.length, f))
    true = C.at_length(X[:, :1], C.length(X[:, 0], C.along(X[:, 0], 1.0))[:, None] * f[None])
    row = [ni, nj]
    for M in (mesh, true, X):
        for k in ((0, 1, 2), (-1, -2, -3)):
            row.append(np.abs(measures.axis_angle(*(M[i, 1:] for i in k))).max())
    axis.append(row)

    fixed, value = np.zeros(X.shape, bool), np.zeros(X.shape)
    fixed[[0, -1]], value[-1] = True, 1.0
    psi = fem.solve_quads(X, fixed, value)
    layer = lines._Layer(X[:, -1], psi[:, -1].astype(complex), np.array([0, ni]))
    at_end = layer(index[:, -1], np.zeros(ni + 1, int))[2].real
    slope = np.gradient(psi[:, -1], np.abs(np.concatenate([[0], np.cumsum(np.abs(np.diff(X[:, -1])))])))
    seen = (at_end - psi[:, 0]) / np.abs(slope)
    conj.append([ni, nj, np.abs(seen[1:-1]).max(), np.abs(off_line(C, L.Z)[1:-1, -1]).max()])

table("fem_direction", ("columns", "layers", "from h/ds", "to h/ds", "direction error (deg)"), direction)
now, old = [r[2] for r in ends], [r[3] for r in ends]
sp = [np.pi / r[0] for r in ends]
table("fem_line_ends", ("columns", "layers", "off (R)", "order", "off (spacings)", "stage across cells: off (R)", "order ",
                        "off (spacings) "),
      [(r[0], r[1], a, o, a / s, b, q, b / s) for r, a, o, s, b, q in zip(ends, now, orders(now), sp, old, orders(old))])
table("axis_angle", ("columns", "layers", "traced, nose", "traced, rear", "exact lines, nose", "exact lines, rear",
                     "straight columns, nose", "straight columns, rear"), axis)
see, tru = [r[2] for r in conj], [r[3] for r in conj]
table("conjugate_check", ("columns", "layers", "off by the conjugate solve (R)", "order", "off by the exact field (R)",
                          "order "), [(r[0], r[1], a, p, b, q) for r, a, p, b, q in zip(conj, see, orders(see), tru, orders(tru))])
nest = [np.abs(kept[a].Z[:, -1] - kept[b].Z[::2, -1]).max() for a, b in ((24, 48), (48, 96), (96, 192))]
table("nesting", ("coarse columns", "fine columns", "ends of the same lines apart (R)", "order", "in fine spacings"),
      [(a, 2 * a, d, o, d * 2 * a / np.pi) for a, d, o in zip((24, 48, 96), nest, orders(nest))])

two = []
for ni, nj in SIZES[:3]:
    Z = []
    for pairing in ("normal", "outer-equal"):
        X, _ = ray_mesh(C, ni, nj, pairing=pairing)
        Z.append(lines.trace_mesh(X, fem.gradient_quads(X, fem.solve_quads(X), (0, -1)))[0].Z[:, -1])
    two.append((ni, nj, np.abs(Z[0] - Z[1]).max()))
table("two_throwaway_meshes", ("columns", "layers", "ends apart (R)", "order"),
      [(*r, o) for r, o in zip(two, orders([r[2] for r in two]))])
