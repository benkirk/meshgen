"""Linear elements on a triangulation of the off-centre circles that no flow solver would be given: a shaken lattice
with nodes on both circles, triangulated by Delaunay. The gradient is recovered at the nodes two ways. Every entry
is the worst of three shakes; one lattice left unshaken shows what the shaking costs.

    python triangles.py
"""
import numpy as np
from scipy.spatial import Delaunay

from common import CIRCLES as C, angle, orders, table
from meshgen import fem

STEPS = (0.04, 0.02, 0.01, 0.005)
SEEDS = (1, 2, 3)


def triangulation(h, seed, shake=0.2):
    ring = lambda r: np.exp(2j * np.pi * np.arange(int(np.ceil(2 * np.pi * r / h))) / np.ceil(2 * np.pi * r / h))
    wall, outer = -ring(1.0), C.e - C.rho * ring(C.rho)
    i, j = np.meshgrid(np.arange(-int(3 / h), int(3 / h)), np.arange(-int(2 / h), int(2 / h)))
    inside = (h * (i + 0.5 * (j % 2)) + 1j * h * np.sqrt(0.75) * j).ravel()
    rng = np.random.default_rng(seed)
    inside = inside + shake * h * (rng.random(len(inside)) - 0.5 + 1j * (rng.random(len(inside)) - 0.5))
    inside = inside[(np.abs(inside) > 1 + 0.6 * h) & (np.abs(inside - C.e) < C.rho - 0.6 * h)]
    P = np.concatenate([wall, outer, inside])
    D = Delaunay(np.stack([P.real, P.imag], axis=1))
    tri = D.simplices[~np.all(D.simplices < len(wall), axis=1)]       # the hole's triangles have three wall nodes
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    held = {tuple(e) for e in edges[np.all(edges < len(wall), axis=1)]}
    assert len(held) == len(wall), "the wall's polygon is not in the triangulation"
    return P, tri, len(wall), len(outer), D


def linear(P, D, G):
    """the gradient as a function of place, linear in each triangle"""
    def g(z):
        q = np.stack([z.real, z.imag], axis=1)
        s = D.find_simplex(q)
        T = D.transform[s]
        b = np.einsum("kij,kj->ki", T[:, :2], q - T[:, 2])
        g = (G[D.simplices[s]] * np.column_stack([b, 1 - b.sum(axis=1)])).sum(axis=1)
        out = s < 0                                      # past the outer polygon by a sagitta: the nearest node's
        if out.any():
            g[out] = G[np.abs(P[None] - z[out][:, None]).argmin(axis=1)]
        return g
    return g


def trace(gradient, start, n=200):
    """Runge-Kutta in the potential, then along the line to the outer circle"""
    def rate(z):
        g = gradient(z)
        return g / np.abs(g) ** 2
    z, h = start.copy(), 1.0 / n
    for _ in range(n):
        k1 = rate(z)
        k2 = rate(z + 0.5 * h * k1)
        k3 = rate(z + 0.5 * h * k2)
        k4 = rate(z + h * k3)
        z = z + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    d = rate(z)
    d /= np.abs(d)
    c = ((z - C.e) * np.conj(d)).real
    return z + d * (-c + np.sqrt(c * c - np.abs(z - C.e) ** 2 + C.rho ** 2))


def ends_off(start, end):
    """how far the lines end from the exact ones; psi is cut on the axis"""
    d = np.abs(C.psi(end) - C.psi(start))
    return np.minimum(d, np.abs(d - 2 * np.pi / C.scale)) / np.abs(C.grad(end))


where = []


def one(h, seed, shake=0.2):
    P, tri, nw, no, D = triangulation(h, seed, shake)
    k = np.arange(len(P))
    phi = fem.solve_triangles(P, tri, k < nw + no, np.where(k < nw, 0.0, 1.0))
    out = {}
    for how in ("average", "patch"):
        G = fem.gradient_triangles(P, tri, phi, how)
        e = angle(G, C.grad(P))
        ends = ends_off(P[:nw], trace(linear(P, D, G), P[:nw]))
        inner = k >= nw + no
        if how == "patch":
            deep = np.minimum(np.abs(P) - 1, C.rho - np.abs(P - C.e)) / h                   # edges from a circle
            worst = np.argsort(-np.where(inner, e, 0))[:20]
            where.append((h, "yes" if shake else "no", seed, (deep[worst] < 2).sum(), e[inner & (deep <= 2)].max(), e[inner & (deep > 2)].max()))
        out[how] = (e[:nw].max(), e[inner].max(), np.sqrt(np.mean(e[inner] ** 2)), e[nw:nw + no].max(), ends.max())
    return (len(P), len(tri), np.abs(phi - C.phi(P)).max()), out


if __name__ == "__main__":
    stats, info = {"average": [], "patch": [], "patch, not shaken": []}, []
    for h in STEPS:
        runs = [one(h, seed) for seed in SEEDS]
        info.append((h, *np.max([r[0] for r in runs], axis=0)))
        stats["patch, not shaken"].append(one(h, 1, 0.0)[1]["patch"])
        for how in ("average", "patch"):
            stats[how].append(np.max([r[1][how] for r in runs], axis=0))
    rows = []
    for how, s in stats.items():
        s = np.array(s)
        o = np.array([orders(s[:, k]) for k in range(s.shape[1])], dtype=object).T
        rows += [(how, h, *(v for k in range(s.shape[1]) for v in (s[i, k], o[i, k]))) for i, h in enumerate(STEPS)]
    table("triangles_mesh", ("edge length (R)", "nodes", "triangles", "largest error of phi", "order"),
          [(*r, o) for r, o in zip(info, orders([r[3] for r in info]))], 4)
    table("triangles", ("gradient by", "edge length (R)", "wall (deg)", "order", "inside, largest", "order ", "inside, rms", "order  ",
                        "outer circle", "order   ", "line ends off (R)", "order    "), rows, 3)
    table("triangles_worst", ("edge length (R)", "shaken", "seed", "of the 20 worst inside, within 2 edges of a circle", "largest error there (deg)",
                              "largest error farther in (deg)"), where, 3)
