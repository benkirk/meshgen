"""Laplace's equation by linear finite elements on a throwaway mesh, and the gradient at its nodes.

A structured mesh is a complex array X[i, j]: column i, layer j, layer 0 on the wall. A triangulation is an array of
complex points and one of vertex triples.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def _solve(conn, Ke, n, fixed, value):
    k = conn.shape[1]
    A = sp.coo_matrix((Ke.ravel(), (np.repeat(conn, k, axis=1).ravel(), np.tile(conn, (1, k)).ravel())),
                      shape=(n, n)).tocsr()
    phi = np.where(fixed, value, 0.0)
    free = ~fixed
    phi[free] = spla.spsolve(A[free][:, free].tocsc(), -(A[free][:, fixed] @ phi[fixed]))
    return phi


def solve_quads(X, fixed=None, value=None):
    """Bilinear elements, 2 x 2 Gauss points. Without `fixed`: 0 on layer 0, 1 on the last, no flux on the sides."""
    if fixed is None:
        fixed, value = np.zeros(X.shape, bool), np.zeros(X.shape)
        fixed[:, [0, -1]] = True
        value[:, -1] = 1.0
    idx = np.arange(X.size).reshape(X.shape)
    conn = np.stack([idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]], axis=-1).reshape(-1, 4)
    Z = X.ravel()[conn]
    Ke = np.zeros((len(conn), 4, 4))
    g = 1 / np.sqrt(3)
    for s, t in ((-g, -g), (g, -g), (g, g), (-g, g)):
        ds = 0.25 * np.array([t - 1, 1 - t, 1 + t, -1 - t])
        dt = 0.25 * np.array([s - 1, -1 - s, 1 + s, 1 - s])
        a, b = Z @ ds, Z @ dt
        det = (np.conj(a) * b).imag
        if not np.all(np.abs(det) > 0) or np.ptp(np.sign(det)) > 0:
            raise ValueError("a cell is flat or turned over")
        grad = (np.outer(b, ds) - np.outer(a, dt)) * (-1j / det[:, None])      # d N / d x + i d N / d y
        Ke += (np.conj(grad)[:, :, None] * grad[:, None, :]).real * np.abs(det)[:, None, None]
    return _solve(conn, Ke, X.size, fixed.ravel(), value.ravel()).reshape(X.shape)


def _diff(F, axis):
    """central differences in index space, second order at the ends"""
    F = np.moveaxis(F, axis, 0)
    D = np.empty_like(F)
    D[1:-1] = 0.5 * (F[2:] - F[:-2])
    D[0] = -1.5 * F[0] + 2 * F[1] - 0.5 * F[2]
    D[-1] = 1.5 * F[-1] - 2 * F[-2] + 0.5 * F[-3]
    return np.moveaxis(D, 0, axis)


def gradient_quads(X, phi, mirror=()):
    """The gradient at the nodes by differences in index space. `mirror` lists the end columns (0, -1) that lie on
    the x axis and carry the mirror image beyond them."""
    a, b, pa, pb = _diff(X, 0), _diff(X, 1), _diff(phi, 0), _diff(phi, 1)
    for k in mirror:
        inner = X[1] if k == 0 else X[-2]
        a[k] = 1j * inner.imag * (1 if k == 0 else -1)
        pa[k] = 0.0
    det = (np.conj(a) * b).imag
    return (b * pa - a * pb) * (-1j) / det


def conjugate(X, phi, G=None):
    """The conjugate function on a structured mesh whose end columns are lines of phi: 0 on column 0, growing with the
    column's number, and scaled so that its gradient is as long as phi's. Returns it and the spread of that scale over
    the nodes (quartiles over median), which would be 0 for exact fields."""
    fixed, value = np.zeros(X.shape, bool), np.zeros(X.shape)
    fixed[[0, -1]] = True
    value[-1] = 1.0
    psi = solve_quads(X, fixed, value)
    G = gradient_quads(X, phi) if G is None else G
    inner = slice(1, -1), slice(1, -1)
    r = np.abs(G[inner]) / np.abs(gradient_quads(X, psi)[inner])
    low, mid, high = np.percentile(r, (25, 50, 75))
    return mid * psi, (high - low) / mid


def solve_triangles(P, tri, fixed, value):
    """Linear triangles."""
    Z = P[tri]
    edge = np.stack([Z[:, 2] - Z[:, 1], Z[:, 0] - Z[:, 2], Z[:, 1] - Z[:, 0]], axis=1)      # opposite each vertex
    area = 0.5 * np.abs((np.conj(edge[:, 0]) * edge[:, 1]).imag)
    Ke = (np.conj(edge)[:, :, None] * edge[:, None, :]).real / (4 * area)[:, None, None]
    return _solve(tri, Ke, len(P), fixed, value)


def quadratic_nodes(P, tri, snap=lambda mid, a, b: mid):
    """Six-node triangles from three-node ones: the old points, then one on each edge. snap(mid, a, b) may move an
    edge's middle, given its two ends' numbers, onto a curved boundary. Middles follow edges 01, 12, 20."""
    ends = np.sort(np.stack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]], axis=1).reshape(-1, 2), axis=1)
    edge, where = np.unique(ends, axis=0, return_inverse=True)
    mid = snap(0.5 * (P[edge[:, 0]] + P[edge[:, 1]]), edge[:, 0], edge[:, 1])
    return np.concatenate([P, mid]), np.concatenate([tri, len(P) + where.reshape(-1, 3)], axis=1)


def quadratic_shape(x, y):
    """the six shape functions at reference points x, y, and their slopes along each"""
    a = 1 - x - y
    o = np.zeros_like(x)
    N = np.stack([a * (2 * a - 1), x * (2 * x - 1), y * (2 * y - 1), 4 * a * x, 4 * x * y, 4 * y * a], axis=-1)
    Nx = np.stack([1 - 4 * a, 4 * x - 1, o, 4 * (a - x), 4 * y, -4 * y], axis=-1)
    Ny = np.stack([1 - 4 * a, o, 4 * y - 1, -4 * x, 4 * x, 4 * (a - y)], axis=-1)
    return N, Nx, Ny


def _quadratic_slopes(Z, x, y):
    """d N/dx + i d N/dy and the map's determinant at one reference point of every triangle"""
    _, Nx, Ny = quadratic_shape(np.float64(x), np.float64(y))
    a, b = Z @ Nx, Z @ Ny
    det = (np.conj(a) * b).imag
    return (np.outer(b, Nx) - np.outer(a, Ny)) * (-1j / det[:, None]), det


def solve_quadratic(P, conn, fixed, value):
    """Quadratic triangles, curved where their edge nodes are off the straight edge. Six points, exact to degree 4."""
    Ke = np.zeros((len(conn), 6, 6))
    for c, w in ((0.445948490915965, 0.223381589678011), (0.091576213509771, 0.109951743655322)):
        for x, y in ((c, c), (1 - 2 * c, c), (c, 1 - 2 * c)):
            g, det = _quadratic_slopes(P[conn], x, y)
            if np.ptp(np.sign(det)) > 0:
                raise ValueError("a triangle is turned over: an edge node lies too far off its edge")
            Ke += (np.conj(g)[:, :, None] * g[:, None, :]).real * (0.5 * w * np.abs(det))[:, None, None]
    return _solve(conn, Ke, len(P), fixed, value)


def gradient_quadratic(P, conn, phi):
    """The gradient at the nodes: the mean of the adjoining triangles' own, weighted by area."""
    total, weight = np.zeros(len(P), complex), np.zeros(len(P))
    for k, (x, y) in enumerate(((0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5))):
        g, det = _quadratic_slopes(P[conn], x, y)
        np.add.at(total, conn[:, k], (g * phi[conn]).sum(axis=1) * np.abs(det))
        np.add.at(weight, conn[:, k], np.abs(det))
    return total / weight


def gradient_triangles(P, tri, phi, method="patch", degree=2):
    """The gradient at the nodes of a triangulation.

    "average": the area-weighted mean of the triangles' gradients (three-node triangles only). "patch": the slope at
    the node of a polynomial of the given degree, fitted by least squares to phi at the nodes that share a triangle
    with it, and at those that share one with them where the first ring is short of 1.5 times the coefficients.
    Degree 2 suits linear elements, 3 quadratic ones.
    """
    n = len(P)
    if method == "average":
        Z, f = P[tri], phi[tri]
        two_area = (np.conj(Z[:, 1] - Z[:, 0]) * (Z[:, 2] - Z[:, 0])).imag
        num = 1j * (f[:, 0] * (Z[:, 2] - Z[:, 1]) + f[:, 1] * (Z[:, 0] - Z[:, 2]) + f[:, 2] * (Z[:, 1] - Z[:, 0]))
        num, w = num * np.sign(two_area), np.abs(two_area)
        total = np.zeros(n, complex)
        weight = np.zeros(n)
        for k in range(3):
            np.add.at(total, tri[:, k], num)
            np.add.at(weight, tri[:, k], w)
        return total / weight
    k = tri.shape[1]
    one = sp.coo_matrix((np.ones(k * k * len(tri)), (np.repeat(tri, k, axis=1).ravel(), np.tile(tri, (1, k)).ravel())),
                        shape=(n, n)).tocsr()
    powers = [(i - j, j) for i in range(degree + 1) for j in range(i + 1)]
    two = (one @ one).tocsr()
    count = np.diff(one.indptr)
    rows = [one, two]
    pick = (count < 1.5 * len(powers)).astype(int)
    G = np.zeros(n, complex)
    for which in (0, 1):
        A = rows[which]
        size = np.diff(A.indptr)
        for k in np.unique(size[pick == which]):
            nodes = np.flatnonzero((pick == which) & (size == k))
            nb = A.indices[A.indptr[nodes][:, None] + np.arange(k)]
            d = P[nb] - P[nodes][:, None]
            h = np.abs(d).max(axis=1)
            x, y = d.real / h[:, None], d.imag / h[:, None]
            M = np.stack([x ** i * y ** j for i, j in powers], axis=-1)
            c = np.einsum("eij,ej->ei", np.linalg.pinv(M), phi[nb])
            G[nodes] = (c[:, 1] + 1j * c[:, 2]) / h
    return G
