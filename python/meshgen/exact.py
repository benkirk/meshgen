"""Fields whose lines are known in closed form. Points are complex numbers x + iy; gradients are complex likewise.

Every field is 0 on the wall and grows away from it. `psi` is the conjugate function: constant along a line.
"""
import numpy as np
from scipy.special import gamma, hyp2f1


class Circles:
    """Between the circle |z| = a (field 0) and the circle |z - e| = rho around it (field 1), by a Moebius map.

    w = (z - p)/(z - q) makes both circles concentric; p and q are inverse points of both. e > 0 puts the narrow
    gap at z = -a, which the experiments call the nose.
    """

    def __init__(self, e=0.277, rho=1.427, a=1.0):
        self.e, self.rho, self.a = e, rho, a
        b = (a * a + e * e - rho * rho) / (2 * e)
        root = np.sqrt(b * b - a * a)
        self.p, self.q = (b + root, b - root) if b < 0 else (b - root, b + root)
        self.r1 = abs((a - self.p) / (a - self.q))
        self.scale = np.log(abs((e + rho - self.p) / (e + rho - self.q)) / self.r1)

    def w(self, z):
        return (z - self.p) / (z - self.q)

    def phi(self, z):
        return np.log(np.abs(self.w(z)) / self.r1) / self.scale

    def psi(self, z):
        return np.angle(self.w(z)) / self.scale

    def grad(self, z):
        return np.conj(1 / (z - self.p) - 1 / (z - self.q)) / self.scale

    def along(self, z0, phi):
        """the point where the line through z0 has the value phi"""
        w = self.w(z0) * np.exp(self.scale * (phi - self.phi(z0)))
        return (self.p - self.q * w) / (1 - w)

    def length(self, z0, z1):
        """arc length between two points of one line: the lines are circles, so chord and turn give it"""
        half = 0.5 * np.angle(self.grad(z1) / self.grad(z0))
        return np.abs(z1 - z0) / np.sinc(half / np.pi)

    def at_length(self, z0, s):
        """the point at arc length s along the line from z0"""
        z0, s = np.broadcast_arrays(z0, s)
        phi0 = self.phi(z0)
        phi = phi0 + s * np.abs(self.grad(z0))
        for _ in range(50):
            z = self.along(z0, phi)
            step = (self.length(z0, z) - s) * np.abs(self.grad(z))
            phi = phi - step
            if np.max(np.abs(step)) < 1e-15:
                break
        return self.along(z0, phi)

    def log_strength_slope(self, z):
        """d ln|grad phi| / ds along the level through z, to the right of the gradient: a line's curvature there"""
        g1 = 1 / (z - self.p) - 1 / (z - self.q)
        g2 = -1 / (z - self.p) ** 2 + 1 / (z - self.q) ** 2
        t = -1j * self.grad(z) / np.abs(self.grad(z))
        return (g2 / g1 * t).real


class Corner:
    """Im z^lam above a wall that turns at z = 0; alpha is the fluid's angle in radians, lam = pi/alpha.

    alpha < pi is a compression corner, alpha > pi a convex one. A wall node at signed distance r from the corner
    (r > 0 on the edge along the x axis) has the line Re w = u, u = sign(r)|r|^lam, w = z^lam = u + iv.
    """

    def __init__(self, alpha):
        self.alpha, self.lam = alpha, np.pi / alpha

    def u_of(self, r):
        return np.sign(r) * np.abs(r) ** self.lam

    def z(self, u, v):
        w = u + 1j * np.asarray(v)
        return np.abs(w) ** (1 / self.lam) * np.exp(1j * np.angle(w) / self.lam)

    def w(self, z):
        return np.exp(self.lam * np.log(z))

    def grad(self, z):
        """|z|^(lam-1) in size, valid for 0 <= arg z <= alpha < 2 pi"""
        ang = np.mod(np.angle(z), 2 * np.pi)
        return self.lam * np.abs(z) ** (self.lam - 1) * np.exp(1j * (np.pi / 2 - (self.lam - 1) * ang))

    def length(self, u, v):
        """arc length of the line Re w = u from the wall to Im w = v"""
        b, u, v = 1 / self.lam, np.abs(np.asarray(u, float)), np.asarray(v, float)
        with np.errstate(all="ignore"):
            off = b * v * u ** (b - 1) * hyp2f1(0.5, 0.5 * (1 - b), 1.5, -(v / u) ** 2)
        return np.where(u == 0, v ** b, off)

    def along(self, v, u):
        """arc length of the level Im w = v from the corner's column to Re w = u >= 0"""
        b, u = 1 / self.lam, np.asarray(u, float)
        if v == 0:
            return u ** b
        return b * u * v ** (b - 1) * hyp2f1(0.5, 0.5 * (1 - b), 1.5, -(u / v) ** 2)

    def v_at(self, u, s):
        """Im w at arc length s. Newton from the side on which it is monotone (length is concave in v for b < 1)"""
        b = 1 / self.lam
        u, s = np.broadcast_arrays(np.asarray(u, float), np.asarray(s, float))
        v = np.where(u == 0, s ** self.lam, 0.0 if b < 1 else s ** self.lam)
        off = (u != 0) & (s > 0)
        for _ in range(200):
            dv = (self.length(u[off], v[off]) - s[off]) / (b * np.hypot(u[off], v[off]) ** (b - 1))
            v[off] -= dv
            if np.all(np.abs(dv) <= 1e-14 * v[off]):
                break
        return v

    def at_length(self, r, s):
        u = self.u_of(np.asarray(r, float))
        return self.z(u, self.v_at(u, s))

    def lead(self):
        """I: at equal arc length far above the corner, the line from r is I |r| further along than the corner's"""
        b = 1 / self.lam
        return -b * np.sqrt(np.pi) * gamma(-0.5 * b) / (2 * gamma(0.5 * (1 - b)))

    def law(self, h):
        """for unit wall spacing: the layer's angle off square at the corner's column (degrees), and the distance to
        the next line, at height h well above 1"""
        return np.degrees(np.arctan(self.lam * self.lead() * h ** (self.lam - 1))), h ** (1 - self.lam) / self.lam


class Ellipses:
    """Outside the ellipse with half axes a > b: levels are confocal ellipses, z = c cosh(mu + i nu). phi = mu - mu0"""

    def __init__(self, a=2.0, b=1.0):
        self.c, self.mu0 = np.sqrt(a * a - b * b), np.arctanh(b / a)

    def z(self, mu, nu):
        return self.c * np.cosh(mu + 1j * nu)

    def tangent(self, mu, nu):
        """unit vector up the line"""
        d = np.sinh(mu + 1j * nu)
        return d / np.abs(d)

    def strength(self, mu, nu):
        return 1 / (self.c * np.abs(np.sinh(mu + 1j * nu)))
