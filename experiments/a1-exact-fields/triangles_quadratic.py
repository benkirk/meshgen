"""Quadratic elements on the triangulations of triangles.py, beside linear ones.

"curved" puts the middle nodes of the boundary's edges on the circles; "straight" leaves them on the chords. The
gradient comes from the elements' own, averaged at the nodes, or from a cubic fitted to a node's neighbours. It is
quadratic in each triangle when a line is traced. Every entry is the worst of three shakes.

    python triangles_quadratic.py
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from common import CIRCLES as C, angle, orders, table
from meshgen import fem
from triangles import SEEDS, ends_off, trace, triangulation

STEPS = (0.08, 0.04, 0.02, 0.01)


def on_circles(nw, no):
    def snap(mid, a, b):
        wall, outer = (a < nw) & (b < nw), (a >= nw) & (b >= nw) & (a < nw + no) & (b < nw + no)
        mid = np.where(wall, mid / np.abs(mid), mid)
        return np.where(outer, C.e + C.rho * (mid - C.e) / np.abs(mid - C.e), mid)
    return snap


class Quadratic:
    """nodal gradients as a function of place: the triangle found, its (curved) map inverted, the six values blended"""

    def __init__(self, Q, conn, D, nw, no, G):
        self.Q, self.conn, self.D, self.G, self.nw, self.no = Q, conn, D, G, nw, no
        self.row = np.full(len(D.simplices), -1)
        self.row[~np.all(D.simplices < nw, axis=1)] = np.arange(len(conn))
        self.beside = np.full(nw + no, -1)                      # the triangle on the boundary edge that starts at a node
        for i, j in ((0, 1), (1, 2), (2, 0)):
            a, b = conn[:, i], conn[:, j]
            for first, n in ((0, nw), (nw, no)):
                for lo, hi in ((a, b), (b, a)):
                    m = (lo >= first) & (lo < first + n) & (hi == first + (lo - first + 1) % n)
                    self.beside[lo[m]] = np.flatnonzero(m)

    def __call__(self, z):
        s = self.D.find_simplex(np.stack([z.real, z.imag], axis=1))
        t = np.where(s < 0, -1, self.row[s])
        lost = t < 0                                            # between a chord and its circle
        if lost.any():
            near = np.abs(z[lost]) < 0.5 * (1 + np.abs(C.along(z[lost], 1.0)))
            n = np.where(near, self.nw, self.no)
            turn = np.mod(np.angle(np.where(near, -z[lost], C.e - z[lost])), 2 * np.pi) * n / (2 * np.pi)
            t[lost] = self.beside[np.where(near, 0, self.nw) + np.floor(turn + 1e-9).astype(int) % n]
        X = self.Q[self.conn[t]]
        a, b = X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]
        det = (np.conj(a) * b).imag
        x, y = np.zeros(len(z)), np.zeros(len(z))
        for _ in range(8):
            N = fem.quadratic_shape(x, y)[0]
            r = z - (N * X).sum(axis=1)
            x, y = x + (np.conj(r) * b).imag / det, y + (np.conj(a) * r).imag / det
        return (fem.quadratic_shape(x, y)[0] * self.G[self.conn[t]]).sum(axis=1)


def one(h, seed):
    P, tri, nw, no, D = triangulation(h, seed)
    out = {}
    for shape in ("curved", "straight"):
        Q, conn = fem.quadratic_nodes(P, tri, on_circles(nw, no) if shape == "curved" else lambda mid, a, b: mid)
        k = np.arange(len(Q))
        uses = np.bincount(conn[:, 3:].ravel(), minlength=len(Q))
        rim = (k >= len(P)) & (uses == 1)
        far = np.where(k < len(P), (k >= nw) & (k < nw + no), rim & (C.phi(Q) > 0.5))
        fixed = (k < nw + no) | rim
        phi = fem.solve_quadratic(Q, conn, fixed, far.astype(float))
        inner = ~fixed
        for how in ("average", "patch"):
            if shape == "straight" and how == "average":
                continue
            G = fem.gradient_quadratic(Q, conn, phi) if how == "average" else fem.gradient_triangles(Q, conn, phi, degree=3)
            e = angle(G, C.grad(Q))
            ends = ends_off(P[:nw], trace(Quadratic(Q, conn, D, nw, no, G), P[:nw]))
            out[shape, how] = (len(Q), np.abs(phi - C.phi(Q))[inner].max(), e[:nw].max(), e[inner].max(), np.sqrt(np.mean(e[inner] ** 2)), ends.max())
    return out


if __name__ == "__main__":
    rows = {}
    with ProcessPoolExecutor(4) as pool:                            # the finest first: they take the longest
        jobs = {(h, seed): pool.submit(one, h, seed) for h in STEPS[::-1] for seed in SEEDS}
    for h in STEPS:
        runs = [jobs[h, seed].result() for seed in SEEDS]
        for key in runs[0]:
            rows.setdefault(key, []).append(np.max([r[key] for r in runs], axis=0))
    out = []
    for (shape, how), s in rows.items():
        s = np.array(s)
        o = [orders(s[:, k]) for k in range(1, s.shape[1])]
        out += [(shape, how, h, s[i, 0], *(v for k in range(1, s.shape[1]) for v in (s[i, k], o[k - 1][i]))) for i, h in enumerate(STEPS)]
    table("triangles_quadratic", ("boundary edges", "gradient by", "edge length (R)", "nodes", "phi", "order", "wall (deg)", "order ", "inside, largest",
                                  "order  ", "inside, rms", "order   ", "line ends off (R)", "order    "), out, 3)
