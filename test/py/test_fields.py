"""The shared field code against theory: exact fields, symmetry, and the orders the methods should have."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

from meshgen import exact, fem, lines, measures, panels, slide


def angle(g, ref):
    return np.degrees(np.abs(np.angle(g / ref)))


def half_annulus(field, ni, nj, first=1e-3):
    """straight columns along the wall's normal, on the upper half"""
    wall = field.a * np.exp(1j * np.linspace(np.pi, 0, ni + 1))
    n = wall / np.abs(wall)
    c = ((wall - field.e) * np.conj(n)).real
    outer = wall + n * (-c + np.sqrt(c * c - np.abs(wall - field.e) ** 2 + field.rho ** 2))
    wall.imag[[0, -1]] = outer.imag[[0, -1]] = 0
    return measures.straight_columns(wall, outer, measures.fractions(nj, first))


def test_circles_field_is_harmonic_and_meets_its_values():
    f = exact.Circles()
    t = np.linspace(0, 2 * np.pi, 17)
    assert np.allclose(f.phi(np.exp(1j * t)), 0, atol=1e-13)
    assert np.allclose(f.phi(f.e + f.rho * np.exp(1j * t)), 1)
    z, h = 1.1 * np.exp(1j * t), 1e-6
    num = (f.phi(z + h) - f.phi(z - h) + 1j * (f.phi(z + 1j * h) - f.phi(z - 1j * h))) / (2 * h)
    assert np.allclose(num, f.grad(z), rtol=1e-8)


def test_circles_line_length_and_curvature():
    f = exact.Circles()
    z0 = np.exp(2.0j)
    n = 20000
    path = f.along(z0, np.linspace(0, 1, n + 1))
    assert f.length(z0, path[-1]) == pytest.approx(np.abs(np.diff(path)).sum(), rel=1e-8)
    assert np.allclose(f.phi(f.at_length(z0, f.length(z0, path[n // 3]))), 1 / 3, atol=1e-4)
    bend = np.angle(f.grad(path[1]) / f.grad(path[0])) / np.abs(path[1] - path[0])
    assert abs(bend) == pytest.approx(abs(f.log_strength_slope(z0)), rel=1e-3)


@pytest.mark.parametrize("degrees", [150, 235, 310])
def test_corner_length_against_quadrature(degrees):
    c = exact.Corner(np.radians(degrees))
    b = 1 / c.lam
    for u, v in ((1.0, 0.3), (1.0, 50.0), (7.0, 2000.0)):
        num = quad(lambda t: b * (u * u + np.exp(2 * t)) ** ((b - 1) / 2) * np.exp(t), -40, np.log(v), limit=400)[0]
        assert c.length(u, v) == pytest.approx(num, rel=1e-7)
        assert c.v_at(u, c.length(u, v)) == pytest.approx(v, rel=1e-10)
    z = c.z(np.array([1.0, -2.0]), np.array([0.7, 0.4]))
    h = 1e-6
    pot = lambda z: np.abs(z) ** c.lam * np.sin(c.lam * np.mod(np.angle(z), 2 * np.pi))
    num = (pot(z + h) - pot(z - h) + 1j * (pot(z + 1j * h) - pot(z - 1j * h))) / (2 * h)
    assert np.allclose(num, c.grad(z), rtol=1e-6)


def test_elements_reproduce_a_linear_field():
    X = half_annulus(exact.Circles(), 12, 10)
    want = 2 * X.real - 3 * X.imag
    edge = np.ones(X.shape, bool)
    edge[1:-1, 1:-1] = False
    phi = fem.solve_quads(X, edge, want)
    assert np.allclose(phi, want)
    assert np.allclose(fem.gradient_quads(X, phi), 2 - 3j)
    rng = np.random.default_rng(0)
    from scipy.spatial import Delaunay
    P = rng.random((60, 2)) @ [1, 1j]
    P = np.concatenate([P, [0, 1, 1j, 1 + 1j]])
    tri = Delaunay(np.stack([P.real, P.imag], 1))
    fixed = np.zeros(len(P), bool)
    fixed[np.unique(tri.convex_hull)] = True
    want = 2 * P.real - 3 * P.imag
    phi = fem.solve_triangles(P, tri.simplices, fixed, want)
    assert np.allclose(phi, want)
    for how in ("average", "patch"):
        assert np.allclose(fem.gradient_triangles(P, tri.simplices, phi, how), 2 - 3j)


def test_quadratic_triangles():
    """a linear field on curved triangles, x^2 - y^2 on straight ones, and a triangle turned over"""
    from scipy.spatial import Delaunay
    x, y = np.meshgrid(np.linspace(0, 1, 8), np.linspace(0, 1, 8))
    P = (x + 1j * y).ravel()
    free = (np.abs(P.real - 0.5) < 0.49) & (np.abs(P.imag - 0.5) < 0.49)
    rng = np.random.default_rng(0)
    P[free] += 0.03 * (rng.random(free.sum()) - 0.5 + 1j * (rng.random(free.sum()) - 0.5))
    tri = Delaunay(np.stack([P.real, P.imag], 1)).simplices
    shift = lambda size: lambda mid, a, b: mid + size * 1j * np.sin(9 * mid.real) * free[a] * free[b]
    for size, f, grad in ((0.01, lambda z: 2 * z.real - 3 * z.imag, lambda z: 2 - 3j + 0 * z),
                          (0.0, lambda z: (z * z).real, lambda z: 2 * np.conj(z))):
        Q, conn = fem.quadratic_nodes(P, tri, shift(size))
        rim = (np.abs(Q.real - 0.5) > 0.4999) | (np.abs(Q.imag - 0.5) > 0.4999)
        phi = fem.solve_quadratic(Q, conn, rim, f(Q))
        assert np.allclose(phi, f(Q))
        assert np.allclose(fem.gradient_quadratic(Q, conn, phi), grad(Q))
        assert np.allclose(fem.gradient_triangles(Q, conn, phi, degree=3), grad(Q))
    Q, conn = fem.quadratic_nodes(P, tri, shift(0.3))
    with pytest.raises(ValueError):
        fem.solve_quadratic(Q, conn, rim, Q.real)


def test_concentric_circles_give_straight_lines_and_mirror_symmetry():
    f = exact.Circles()
    X = half_annulus(f, 24, 24)
    G = fem.gradient_quads(X, fem.solve_quads(X), (0, -1))
    L, _ = lines.trace_mesh(X, G)
    assert np.all(np.abs(L.Z[[0, -1]].imag) < 1e-13)
    Y = -np.conj(X[::-1])                                    # the mirror image, numbered from the other end
    M, _ = lines.trace_mesh(Y, fem.gradient_quads(Y, fem.solve_quads(Y), (0, -1)))
    assert np.allclose(-np.conj(M.Z[::-1]), L.Z, atol=1e-11)
    polar = np.exp(1j * np.linspace(np.pi, 0, 25))[:, None] * np.linspace(1, 1.5, 13)[None]
    P, _ = lines.trace_mesh(polar, fem.gradient_quads(polar, fem.solve_quads(polar), (0, -1)))
    assert np.allclose(P.Z, polar, atol=1e-11)


def test_traced_lines_are_second_order():
    f, off = exact.Circles(), []
    for n in (24, 48, 96):
        X = half_annulus(f, n, n)
        L, _ = lines.trace_mesh(X, fem.gradient_quads(X, fem.solve_quads(X), (0, -1)))
        off.append(np.abs(L.Z[:, -1] - f.along(L.Z[:, 0], f.phi(L.Z[:, -1]))).max())
    assert np.log2(off[1] / off[2]) > 1.7, off


@pytest.mark.parametrize("order", [0, 1])
def test_panels_converge(order):
    f, err = exact.Circles(), []
    for n in (64, 128):
        ring = np.exp(2j * np.pi * np.arange(n) / n)
        p = panels.Panels([ring, f.e + f.rho * ring], [0, 1], order)
        err.append(angle(p.grad(1.07 * ring), f.grad(1.07 * ring)).max())
        assert np.abs(p.phi(1.07 * ring) - f.phi(1.07 * ring)).max() < 1e-2
    assert np.log2(err[0] / err[1]) > 1.7, err


def test_a_circle_alone_in_free_space():
    ring = np.exp(2j * np.pi * np.arange(96) / 96)
    p = panels.Panels([ring], [0], net=1.0)
    z = np.array([1.3, 2.0j, -5.0])
    assert np.allclose(p.phi(z), np.log(np.abs(z)), atol=2e-3)
    L = lines.trace_field(p.grad, ring[1:4] * 1.0001, 0.0, 0.7, n=4)
    assert np.allclose(np.angle(L.Z[:, -1] / ring[1:4]), 0, atol=1e-10)


@pytest.mark.parametrize("deg", (70, 150))
def test_corner_level_length(deg):
    c = exact.Corner(np.radians(deg))
    for v, u in ((0.3, 2.0), (5.0, 1.0), (2.0, 60.0)):
        num = quad(lambda t: np.hypot(t, v) ** (1 / c.lam - 1) / c.lam, 0, u, epsabs=1e-12)[0]
        assert np.isclose(c.along(v, u), num, rtol=1e-8)


@pytest.mark.parametrize("deg", (70, 150))
def test_sliding_keeps_its_promises(deg):
    """the wall and the ends are untouched, no columns cross, and the tilt, measured in the plane, obeys its cap"""
    c = exact.Corner(np.radians(deg))
    x = 20 * np.expm1(3 * np.linspace(0, 1, 25)) / np.expm1(3)
    v = np.concatenate([[0], np.geomspace(1e-2, 60, 300)]) ** c.lam
    run = lambda tilt: slide.slide(c.u_of(x), v, c.along, c.length, tilt, 1.0, 1.5)
    assert np.allclose(run(0), c.u_of(x)[:, None])
    U = run(20)
    assert np.allclose(c.z(U[:, 0], 0 * x), x)
    assert np.allclose(U[[0, -1]], U[[0, -1], :1])
    assert np.all(np.diff(U, axis=0) > 0)
    Z = c.z(U, np.broadcast_to(v, U.shape))
    step = Z[:, 2:] - Z[:, 1:-1]                               # against the field's direction midway
    tilt = angle(step, c.grad(0.5 * (Z[:, 2:] + Z[:, 1:-1])))
    assert 19 < tilt.max() < 20.5
    gap = np.diff(c.along(v[-1], U[:, -1]))
    assert gap.max() / gap.min() < 1.7


def test_columns_held_stay_on_their_lines():
    """Between two flat walls psi is x and phi is y, and the tilt is the column's own."""
    x = np.concatenate([0.01 * np.arange(11), 0.1 + 0.05 * np.arange(1, 9), 0.5 + np.cumsum(0.05 * 0.93 ** np.arange(1, 25))])
    y = np.linspace(0, 1, 101)
    run = lambda x, share=None: slide.slide(x, y, lambda phi, psi: psi, lambda psi, phi: phi + 0 * psi, 20, 0.05, 1.2, share=share)
    m = 10
    held = run(x, (np.arange(len(x)) > m) * 1.0)
    assert (held[:m + 1] == x[:m + 1, None]).all()
    np.testing.assert_allclose(held[m:], run(x[m:]), atol=1e-14)        # as if the rest had been slid alone
    assert (run(x, np.zeros(len(x))) == x[:, None]).all()
    assert (run(x, np.ones(len(x))) == run(x)).all()

    faded = run(x, slide.ramp((x - x[m]) / 0.3))
    assert (faded[:m + 1] == x[:m + 1, None]).all() and (np.diff(faded, axis=0) > 0).all()
    tilt = np.degrees(np.arctan(np.abs(np.diff(faded, axis=1)) / np.diff(y))).max()
    assert 15 < tilt < 20.01
    last = lambda P: np.diff(P[:, -1])[m:]
    assert last(faded).min() > 1.2 * np.diff(x)[m:].min()                 # and the far end is relieved


def test_levels_from_lines_match_the_corners_closed_form():
    """side and height taken from lines alone, against Im z^lam's own"""
    c = exact.Corner(np.radians(150))
    u = c.u_of(np.concatenate([[0], np.geomspace(0.05, 20, 60)]))
    v = np.concatenate([[0], np.geomspace(1e-3, 60, 120)])
    Z = c.z(u[:, None], v[None])
    path = lines.Lines(Z, np.where(Z == 0, np.exp(0.5j * c.alpha), c.grad(np.where(Z == 0, 1, Z))))
    f = slide.Levels(path, np.tile(v, (len(u), 1)), u, v)
    q = np.linspace(0, u[-1], 400)
    for phi in (v[40], v[80], 0.5 * (v[90] + v[91])):
        assert np.allclose(f.side(phi, q), c.along(phi, q), atol=2e-3 * c.along(phi, u[-1]))
        assert np.allclose(f.height(q, phi), c.length(q, phi), rtol=1e-2)
    a = slide.slide(u, v, f.side, f.height, 20, 1.0, 1.5)
    b = slide.slide(u, v, c.along, c.length, 20, 1.0, 1.5)
    assert np.abs(c.z(a, np.broadcast_to(v, a.shape)) - c.z(b, np.broadcast_to(v, b.shape))).max() < 0.02
    curve = f.columns(b)
    tilt = np.degrees(np.angle(curve.T[1:] / c.grad(np.where(curve.Z == 0, 1, curve.Z))[1:]))
    assert 19 < np.abs(tilt).max() < 20.5


def test_sliding_on_a_solved_field_is_second_order():
    """the same columns slid on three solved fields between two circles, and their tilt from the exact lines"""
    f, off = exact.Circles(), []
    t = np.concatenate([[0], np.cumsum(1.25 ** np.arange(16))])
    share = t / t[-1]                                                   # graded toward the nose
    v = np.concatenate([[0], np.geomspace(1e-3, 0.999, 60)])

    for n in (24, 48, 96):
        X = half_annulus(f, n, n)
        phi = fem.solve_quads(X)
        G = fem.gradient_quads(X, phi, (0, -1))
        psi, spread = fem.conjugate(X, phi, G)
        path, index = lines.trace_mesh(X, G)
        side = slide.Levels(path, lines.along(phi, index), psi[:, 0], v)
        start = CubicSpline(np.arange(n + 1), psi[:, 0])(share * n)
        curve = side.columns(slide.slide(start, v, side.side, side.height, 20, 0.02, 1.2))
        off.append((curve, spread))
    a, b, c = (o[0].Z for o in off)
    assert np.abs(a - b).max() / np.abs(b - c).max() > 3, (np.abs(a - b).max(), np.abs(b - c).max())
    assert off[-1][1] < off[0][1] < 0.02
    tilt = np.degrees(np.angle(off[-1][0].T / f.grad(c)))
    assert 19 < np.abs(tilt).max() < 20.5
