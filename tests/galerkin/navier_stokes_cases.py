# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact solutions, meshes and error norms for the galerkin.navier_stokes tests (fixed before results).

Kovasznay is written here from its closed form (not imported from refsol, for independence). Taylor–Couette
is exact on the polygonal annulus too (the exact field is a solution in the whole annulus region of the
plane), so prescribing it at the boundary degrees of freedom leaves no geometric error.
"""
import numpy as np

import stokes_cases as sc
from galerkin import _electrostatics_p2 as p2
from galerkin.mesh import Mesh, annulus_mesh

WALLS = ("left", "right", "bottom", "top")
KOVASZNAY_THRESHOLD = {10: (7.4112e-2, 3.7864e-2), 40: (1.0699e-1, 7.3243e-3)}     # n = 64: velocity H1, pressure L2


def shifted_box(lx, ly, n, origin):
    m = sc.box_mesh(lx, ly, n, n)
    return Mesh(m.nodes + np.asarray(origin, dtype=float), m.triangles, m.boundary, m.boundary_edges, m.regions,
                m.region_names)


def kovasznay(re):
    """(velocity, velocity gradient [component, derivative], pressure) callables, rho = 1, mu = 1/Re."""
    lam = re / 2 - np.sqrt(re ** 2 / 4 + 4 * np.pi ** 2)
    k = 2 * np.pi

    def u(x, y):
        e = np.exp(lam * x)
        return np.stack([1 - e * np.cos(k * y), lam / k * e * np.sin(k * y)], axis=-1)

    def grad(x, y):
        e = np.exp(lam * x)
        return np.stack([np.stack([-lam * e * np.cos(k * y), k * e * np.sin(k * y)], -1),
                         np.stack([lam ** 2 / k * e * np.sin(k * y), lam * e * np.cos(k * y)], -1)], -2)

    def p(x, y):
        return 0.5 * (1 - np.exp(2 * lam * x))
    return u, grad, p


def kovasznay_mesh(n):
    return shifted_box(1.5, 2.0, n, (-0.5, -0.5))


def taylor_couette(omega=1.0, rho=1.0, r_inner=1.0, r_outer=2.0):
    """Inner cylinder at rest, outer at angular velocity omega: u_theta = a r + b / r, p = rho int u_theta^2 / r dr."""
    a = omega * r_outer ** 2 / (r_outer ** 2 - r_inner ** 2)
    b = -a * r_inner ** 2

    def u(x, y):
        r2 = x * x + y * y
        ut_over_r = a + b / r2
        return np.stack([-ut_over_r * y, ut_over_r * x], axis=-1)

    def grad(x, y):
        r2 = x * x + y * y
        f = a + b / r2
        fx, fy = -2 * b * x / r2 ** 2, -2 * b * y / r2 ** 2
        return np.stack([np.stack([-fx * y, -fy * y - f], -1), np.stack([fx * x + f, fy * x], -1)], -2)

    def p(x, y):
        r2 = x * x + y * y
        return rho * (a * a * r2 / 2 + a * b * np.log(r2) - b * b / (2 * r2))
    return u, grad, p


def annulus(n_r, n_theta):
    return annulus_mesh(1.0, 2.0, n_r, n_theta)


def manufactured(mu=0.05, rho=1.0):
    """N4: a divergence-free velocity from a stream function, a pressure, and the body force f; returns
    (velocity, gradient, pressure, force, traction on x = 1) callables. Traction = sigma n with n = (1, 0)."""
    import sympy as s
    x, y = s.symbols("x y")
    psi = s.sin(x + 0.3) * s.cos(1.2 * y) + 0.2 * x * y ** 2
    ux, uy = s.diff(psi, y), -s.diff(psi, x)
    p = s.cos(0.7 * x) * s.sin(y + 0.4)
    grad = [[s.diff(ux, x), s.diff(ux, y)], [s.diff(uy, x), s.diff(uy, y)]]
    eps = [[grad[0][0], (grad[0][1] + grad[1][0]) / 2], [(grad[0][1] + grad[1][0]) / 2, grad[1][1]]]
    sigma = [[-p + 2 * mu * eps[0][0], 2 * mu * eps[0][1]], [2 * mu * eps[1][0], -p + 2 * mu * eps[1][1]]]
    conv = [rho * (ux * grad[c][0] + uy * grad[c][1]) for c in range(2)]
    f = [conv[c] - (s.diff(sigma[c][0], x) + s.diff(sigma[c][1], y)) for c in range(2)]
    lam = lambda e: s.lambdify((x, y), e, "numpy")                                    # noqa: E731

    def vec(exprs):
        fs = [lam(e) for e in exprs]
        return lambda X, Y: np.stack([np.broadcast_to(g(X, Y), np.shape(X)) for g in fs], axis=-1)
    g = [[lam(e) for e in row] for row in grad]
    return (vec([ux, uy]),
            lambda X, Y: np.stack([np.stack([np.broadcast_to(gg(X, Y), np.shape(X)) for gg in row], -1) for row in g], -2),
            lambda X, Y: np.broadcast_to(lam(p)(X, Y), np.shape(X)),
            vec(f), vec([sigma[0][0], sigma[1][0]]))


def _rule(k=10):
    g, w = np.polynomial.legendre.leggauss(k)
    g, w = (g + 1) / 2, w / 2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    xi, eta = (a * (1 - b)).ravel(), b.ravel()
    return np.stack([1 - xi - eta, xi, eta], axis=1), (2 * wa * wb * (1 - b)).ravel()


def errors(mesh, edges, velocity, pressure, u, grad_u, p, zero_mean):
    """(velocity L2, velocity H1 seminorm, pressure L2) of the discrete fields against the exact ones; with
    zero_mean both pressures are compared after removing their means."""
    space = p2.space(mesh)
    assert np.array_equal(space.edges, edges)
    tri = mesh.triangles
    q = mesh.nodes[tri]
    d1, d2 = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    inv = np.stack([np.stack([d2[:, 1], -d1[:, 1]], 1), np.stack([-d2[:, 0], d1[:, 0]], 1)], 1) / det[:, None, None]
    grad = np.stack([-inv[:, :, 0] - inv[:, :, 1], inv[:, :, 0], inv[:, :, 1]], axis=1)
    bary, weight = _rule()
    pts = np.einsum("qa,tad->tqd", bary, q)
    w = np.abs(det)[:, None] / 2 * weight[None, :]
    N, G = p2._basis(bary), p2._basis_gradients(grad, bary)
    X, Y = pts[..., 0], pts[..., 1]
    uh = np.einsum("qi,tic->tqc", N, velocity[space.cells])
    guh = np.einsum("tqid,tic->tqcd", G, velocity[space.cells])
    ph = np.einsum("qa,ta->tq", bary, pressure[tri])
    pe = p(X, Y)
    if zero_mean:
        ph = ph - np.sum(w * ph) / np.sum(w)
        pe = pe - np.sum(w * pe) / np.sum(w)
    return (float(np.sqrt(np.sum(w * np.sum((uh - u(X, Y)) ** 2, -1)))),
            float(np.sqrt(np.sum(w * np.sum((guh - grad_u(X, Y)) ** 2, (-1, -2))))),
            float(np.sqrt(np.sum(w * (ph - pe) ** 2))))


def interpolation_errors(mesh, u, grad_u, p, zero_mean):
    space = p2.space(mesh)
    pts = sc.p2_points(mesh, space.edges)
    return errors(mesh, space.edges, u(pts[:, 0], pts[:, 1]), p(mesh.nodes[:, 0], mesh.nodes[:, 1]), u, grad_u, p,
                  zero_mean)
