"""Field lines: traced through a field, kept as curves, sampled by arc length."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, CubicSpline


class Lines:
    """Curves Z[k, m] with unit tangents T[k, m]; S is arc length, each piece taken as a circle's arc"""

    def __init__(self, Z, T):
        self.Z, self.T = Z, T / np.abs(T)
        half = 0.5 * np.angle(self.T[:, 1:] / self.T[:, :-1])
        piece = np.abs(np.diff(Z, axis=1)) / np.sinc(half / np.pi)
        self.S = np.concatenate([np.zeros((len(Z), 1)), np.cumsum(piece, axis=1)], axis=1)

    @property
    def length(self):
        return self.S[:, -1]

    def at(self, s):
        """points at arc lengths s[k, :] of each line"""
        return np.array([CubicHermiteSpline(S, Z, T)(np.minimum(q, S[-1]))
                         for S, Z, T, q in zip(self.S, self.Z, self.T, s)])


class _Layer:
    """a layer's nodes and gradients as cubic splines in the column index, broken at the corners' columns"""

    def __init__(self, x, g, cuts):
        self.cuts = cuts
        self.parts = [(CubicSpline(np.arange(i, j + 1), x[i:j + 1]), CubicSpline(np.arange(i, j + 1), g[i:j + 1]))
                      for i, j in zip(cuts[:-1], cuts[1:])]

    def __call__(self, xi, part):
        x, dx, g = (np.empty(len(xi), complex) for _ in range(3))
        for k, (sx, sg) in enumerate(self.parts):
            m = part == k
            x[m], dx[m], g[m] = sx(xi[m]), sx(xi[m], 1), sg(xi[m])
        return x, dx, g


def trace_mesh(X, G, start=None, corners=(), substeps=2):
    """Lines from the wall of a structured mesh to its last layer, marched layer by layer in index space.

    G is the gradient at the nodes. start: column indices on the wall, fractions allowed (default: every node). A
    line that starts on a listed corner's column stays on it. Every stage of a step is evaluated in the step's own
    cell: the cell height jumps from one layer to the next, and a stage taken across the jump costs an order.
    Returns the lines and their column index at every layer.
    """
    ni, nj = X.shape[0] - 1, X.shape[1] - 1
    G = G / np.abs(G)               # a line needs the direction only; at a corner the size is zero or unbounded
    xi = np.arange(ni + 1.0) if start is None else np.asarray(start, float).copy()
    cuts = np.unique([0, *corners, ni])
    part = np.clip(np.searchsorted(cuts, xi, side="right") - 1, 0, len(cuts) - 2)
    held = np.isin(xi, list(corners))
    lo, hi = cuts[part].astype(float), cuts[part + 1].astype(float)
    low = _Layer(X[:, 0], G[:, 0], cuts)
    x, _, g = low(xi, part)
    Z, T, index = [x], [g], [xi.copy()]
    h = 1.0 / substeps
    for j in range(nj):
        high = _Layer(X[:, j + 1], G[:, j + 1], cuts)

        def rate(xi, t):
            xi = np.clip(xi, lo, hi)
            x0, a0, g0 = low(xi, part)
            x1, a1, g1 = high(xi, part)
            a, b, g = (1 - t) * a0 + t * a1, x1 - x0, (1 - t) * g0 + t * g1
            up = (np.conj(a) * g).imag / (np.conj(a) * b).imag
            return np.where(held, 0.0, (np.conj(b) * g).imag / (np.conj(b) * a).imag / up)

        for m in range(substeps):
            t = m * h
            k1 = rate(xi, t)
            k2 = rate(xi + 0.5 * h * k1, t + 0.5 * h)
            k3 = rate(xi + 0.5 * h * k2, t + 0.5 * h)
            k4 = rate(xi + h * k3, t + h)
            xi = np.clip(xi + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6, lo, hi)
        x, _, g = high(xi, part)
        Z.append(x)
        T.append(g)
        index.append(xi.copy())
        low = high
    Z, T = np.array(Z).T, np.array(T).T
    if held.any():
        T[held] = np.gradient(Z[held], axis=1)
    return Lines(Z, T), np.array(index).T


def along(F, index, corners=()):
    """values on the lines of a nodal field F[i, j], from the lines' column index at every layer (trace_mesh's)"""
    cuts = np.unique([0, *corners, len(F) - 1])
    out = np.empty(index.shape)
    for i, j in zip(cuts[:-1], cuts[1:]):
        mine = (index[:, 0] >= i) & (index[:, 0] <= j)
        for m in range(F.shape[1]):
            out[mine, m] = CubicSpline(np.arange(i, j + 1), F[i:j + 1, m])(index[mine, m])
    return out


def trace_field(grad, z0, phi0, phi1, n=200, rtol=1e-9, atol=1e-11):
    """Lines through a field given by a function: dz/dphi = grad/|grad|^2, from phi0 to phi1, kept at n + 1 values.
    The step is controlled by the error."""
    z0 = np.asarray(z0, complex)

    def rate(_, y):
        g = grad(y[:len(z0)] + 1j * y[len(z0):])
        d = g / np.abs(g) ** 2
        return np.concatenate([d.real, d.imag])

    r = solve_ivp(rate, (phi0, phi1), np.concatenate([z0.real, z0.imag]), method="DOP853", rtol=rtol, atol=atol,
                  t_eval=np.linspace(phi0, phi1, n + 1))
    if not r.success:
        raise RuntimeError("the trace stopped: " + r.message)
    Z = r.y[:len(z0)] + 1j * r.y[len(z0):]
    T = np.array([grad(Z[:, k]) for k in range(Z.shape[1])]).T
    return Lines(Z, T)
