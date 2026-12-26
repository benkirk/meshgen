"""Laplace's equation by source panels on closed polygons: straight panels, closed-form integrals, no volume mesh."""
import numpy as np


class Panels:
    """phi = c + Int q ln|z - t| dt, with the value of phi given on each closed polygon and the net charge.

    order 0: q constant on a panel, phi matched at the panels' middles. order 1: q continuous and linear, phi
    matched at the vertices. The free constant c keeps the system regular at every scale. Between two surfaces the
    net charge is 0; a body alone in free space takes a charge of its own (1 gives ln r far away).
    """

    def __init__(self, polygons, values, order=1, net=0.0):
        self.a = np.concatenate(polygons)
        self.b = np.concatenate([np.roll(p, -1) for p in polygons])
        first = np.cumsum([0] + [len(p) for p in polygons])
        self.next = np.concatenate([np.roll(np.arange(i, j), -1) for i, j in zip(first[:-1], first[1:])])
        self.len = np.abs(self.b - self.a)
        self.t = (self.b - self.a) / self.len
        self.order = order
        n = len(self.a)
        rhs = np.concatenate([np.full(len(p), float(v)) for p, v in zip(polygons, values)] + [[float(net)]])
        A = np.ones((n + 1, n + 1))
        A[:n, :n] = self._potential(self.a if order else 0.5 * (self.a + self.b))
        A[n, :n] = 0.5 * (self.len + self._to_end(self.len)) if order else self.len
        A[n, n] = 0.0
        sol = np.linalg.solve(A, rhs)
        self.q, self.c = sol[:n], sol[n]

    def _to_end(self, per_panel):
        """the part each panel gives to its end vertex, gathered by vertex"""
        out = np.empty_like(per_panel)
        out[..., self.next] = per_panel
        return out

    def _local(self, z):
        return (np.asarray(z)[:, None] - self.a) * np.conj(self.t)

    def _potential(self, z):
        s = self._local(z)
        e = s - self.len
        with np.errstate(all="ignore"):
            ls, le = np.where(s == 0, 0, np.log(s)), np.where(e == 0, 0, np.log(e))
        f0 = s * ls - e * le - self.len
        if not self.order:
            return f0.real
        f1 = s * f0 - (0.5 * s * s * ls - 0.25 * s * s - 0.5 * e * e * le + 0.25 * e * e)     # Int t ln(s - t) dt
        end = f1.real / self.len
        return f0.real - end + self._to_end(end)

    def _by_block(self, z, f):
        z = np.atleast_1d(np.asarray(z, complex))
        block = max(1, 4_000_000 // len(self.a))
        return np.concatenate([f(z[i:i + block]) for i in range(0, len(z), block)])

    def phi(self, z):
        return self._by_block(z, lambda p: self._potential(p) @ self.q + self.c)

    def grad(self, z):
        def f(p):
            s = self._local(p)
            g0 = np.log(s) - np.log(s - self.len)
            if self.order:
                slope = (self.q[self.next] - self.q) / self.len
                total = (g0 * self.q + (s * g0 - self.len) * slope) * np.conj(self.t)
            else:
                total = g0 * self.q * np.conj(self.t)
            return np.conj(total.sum(axis=1))
        return self._by_block(z, f)
