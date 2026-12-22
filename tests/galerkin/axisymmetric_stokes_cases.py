# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, exact solutions and r-weighted error norms for the axisymmetric Stokes and Navier–Stokes tests.

Coordinates are (r, z), r >= 0; velocities (u_r, u_z). Error norms carry the measure 2 pi r: velocity L2
sqrt(int |e|^2 2 pi r), velocity H1 seminorm sqrt(int (|grad e_r|^2 + |grad e_z|^2 + e_r^2 / r^2) 2 pi r) (the hoop
strain included), pressure L2 sqrt(int e_p^2 2 pi r) after removing the 2 pi r-weighted means when asked.
"""
import numpy as np

import stokes_cases as sc
from galerkin import _electrostatics_p2 as p2
from galerkin.mesh import Mesh


def grid(lx, ly, nx, ny, origin=(0.0, 0.0)):
    m = sc.box_mesh(lx, ly, nx, ny)
    return Mesh(m.nodes + np.asarray(origin, dtype=float), m.triangles, m.boundary, m.boundary_edges, m.regions,
                m.region_names)


def sphere_mesh(n_rho, n_phi, a=1.0, r_outer=5.0):
    """The registered A4 half annulus around a sphere (the rule of the registration's sphere_mesh.py)."""
    rho = a + (r_outer - a) * (np.arange(n_rho + 1) / n_rho)
    phi = np.pi * (np.arange(n_phi + 1) / n_phi)
    nodes = []
    for j in range(n_phi + 1):
        for i in range(n_rho + 1):
            if j == 0:
                nodes.append((0.0, rho[i]))
            elif j == n_phi:
                nodes.append((0.0, -rho[i]))
            elif 2 * j == n_phi:
                nodes.append((rho[i], 0.0))
            else:
                nodes.append((rho[i] * np.sin(phi[j]), rho[i] * np.cos(phi[j])))
    nodes = np.array(nodes, dtype=float)
    k = lambda i, j: j * (n_rho + 1) + i                                             # noqa: E731
    tri = []
    for j in range(n_phi):
        for i in range(n_rho):
            a_, b_, c_, d_ = k(i, j), k(i + 1, j), k(i, j + 1), k(i + 1, j + 1)
            tri += [[a_, b_, d_], [a_, d_, c_]] if (i + j) % 2 == 0 else [[a_, b_, c_], [b_, d_, c_]]
    edges = {"sphere": [[k(0, j), k(0, j + 1)] for j in range(n_phi)],
             "outer": [[k(n_rho, j), k(n_rho, j + 1)] for j in range(n_phi)],
             "axis": [[k(i, 0), k(i + 1, 0)] for i in range(n_rho)] + [[k(i, n_phi), k(i + 1, n_phi)] for i in range(n_rho)]}
    edges = {t: np.array(e, dtype=np.int64) for t, e in edges.items()}
    tri = np.array(tri, dtype=np.int64)
    return Mesh(nodes, tri, {t: np.unique(e) for t, e in edges.items()}, edges, np.zeros(len(tri), dtype=int), ["fluid"])


def stokes_sphere(mu=1.0, a=1.0, speed=1.0):
    """Uniform stream U (+z) past a sphere of radius a: (velocity, gradient, pressure) callables in (r, z)."""
    def polar(r, z):
        rho = np.hypot(r, z)
        return rho, r / rho, z / rho                       # rho, sin phi, cos phi

    def u(r, z):
        rho, s, c = polar(r, z)
        ur_ = speed * c * (1 - 1.5 * a / rho + 0.5 * a ** 3 / rho ** 3)
        up_ = -speed * s * (1 - 0.75 * a / rho - 0.25 * a ** 3 / rho ** 3)
        return np.stack([ur_ * s + up_ * c, ur_ * c - up_ * s], axis=-1)

    def grad(r, z, h=1e-6):
        # central differences of the closed form, used only in error norms (h^2 ~ 1e-12 relative)
        du_dr = (u(r + h, z) - u(r - h, z)) / (2 * h)
        du_dz = (u(r, z + h) - u(r, z - h)) / (2 * h)
        return np.stack([du_dr, du_dz], axis=-1)

    def p(r, z):
        rho = np.hypot(r, z)
        return -1.5 * mu * a * speed * z / rho ** 3
    return u, grad, p


def couette(r_inner=0.5, r_outer=1.0, speed=1.0):
    k = speed / np.log(r_outer / r_inner)
    u = lambda r, z: np.stack([0 * r, k * np.log(r / r_inner)], axis=-1)                   # noqa: E731
    g = lambda r, z: np.stack([np.stack([0 * r, 0 * r], -1), np.stack([k / r, 0 * r], -1)], -2)   # noqa: E731
    p = lambda r, z: 0 * r                                                                      # noqa: E731
    return u, g, p


def manufactured(rho=0.0, mu=0.05, pressure_in_traction=True, second=False):
    """A3: psi = r^2 (1 - r^2/2) sin(z + 0.3), or with second=True r^2 (1 - r^2) cos(2 z); (velocity, gradient, pressure, force, traction on z = 1) callables.
    The force is the sympy-simplified, division-free form (checked before results against a 40-digit evaluation
    of the raw one). The traction is sigma n = -p n + 2 mu eps(u) n with n = (0, 1):
    (mu (d_z u_r + d_r u_z), -p + 2 mu d_z u_z); pressure_in_traction=False drops -p n (injection test (iv))."""
    import sympy as s
    r, z = s.symbols("r z", positive=True)
    psi = r ** 2 * (1 - r ** 2 / 2) * s.sin(z + s.Rational(3, 10))
    if second:
        psi = r ** 2 * (1 - r ** 2) * s.cos(2 * z)
    ur, uz = s.simplify(-s.diff(psi, z) / r), s.simplify(s.diff(psi, r) / r)
    p = s.cos(r ** 2) * s.sin(z)
    lap_r = s.diff(r * s.diff(ur, r), r) / r + s.diff(ur, z, 2) - ur / r ** 2
    lap_z = s.diff(r * s.diff(uz, r), r) / r + s.diff(uz, z, 2)
    rho_, mu_ = s.nsimplify(rho), s.nsimplify(mu)
    fr = rho_ * (ur * s.diff(ur, r) + uz * s.diff(ur, z)) - mu_ * lap_r + s.diff(p, r)
    fz = rho_ * (ur * s.diff(uz, r) + uz * s.diff(uz, z)) - mu_ * lap_z + s.diff(p, z)
    fr, fz = s.simplify(s.cancel(s.expand(fr))), s.simplify(s.cancel(s.expand(fz)))
    lam = lambda e: s.lambdify((r, z), e, "numpy")                                    # noqa: E731

    def vec(exprs):
        fs = [lam(e) for e in exprs]
        return lambda R, Z: np.stack([np.broadcast_to(f(R, Z), np.shape(R)) for f in fs], axis=-1)
    g = [[lam(s.diff(ur, r)), lam(s.diff(ur, z))], [lam(s.diff(uz, r)), lam(s.diff(uz, z))]]
    grad = lambda R, Z: np.stack([np.stack([np.broadcast_to(f(R, Z), np.shape(R)) for f in row], -1)    # noqa: E731
                                  for row in g], -2)
    tz = -p * (1 if pressure_in_traction else 0) + 2 * mu_ * s.diff(uz, z)
    traction = vec([mu_ * (s.diff(ur, z) + s.diff(uz, r)), tz])
    return vec([ur, uz]), grad, (lambda R, Z: np.broadcast_to(lam(p)(R, Z), np.shape(R))), vec([fr, fz]), traction


def _rule(k=10):
    g, w = np.polynomial.legendre.leggauss(k)
    g, w = (g + 1) / 2, w / 2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    xi, eta = (a * (1 - b)).ravel(), b.ravel()
    return np.stack([1 - xi - eta, xi, eta], axis=1), (2 * wa * wb * (1 - b)).ravel()


def errors(mesh, edges, velocity, pressure, u, grad_u, p, zero_mean):
    """(velocity L2, velocity H1 seminorm with the hoop term, pressure L2), all with the measure 2 pi r."""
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
    R, Z = pts[..., 0], pts[..., 1]
    w = np.abs(det)[:, None] / 2 * weight[None, :] * 2 * np.pi * R
    N, G = p2.basis(bary), p2.basis_gradients(grad, bary)
    uh = np.einsum("qi,tic->tqc", N, velocity[space.cells])
    guh = np.einsum("tqid,tic->tqcd", G, velocity[space.cells])
    ph = np.einsum("qa,ta->tq", bary, pressure[tri])
    pe = p(R, Z)
    if zero_mean:
        ph = ph - np.sum(w * ph) / np.sum(w)
        pe = pe - np.sum(w * pe) / np.sum(w)
    e = uh - u(R, Z)
    return (float(np.sqrt(np.sum(w * np.sum(e ** 2, -1)))),
            float(np.sqrt(np.sum(w * (np.sum((guh - grad_u(R, Z)) ** 2, (-1, -2)) + e[..., 0] ** 2 / R ** 2)))),
            float(np.sqrt(np.sum(w * (ph - pe) ** 2))))
