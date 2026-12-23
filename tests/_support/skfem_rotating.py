# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A spinning solid assembled by scikit-fem: the independent check of rotating frequencies on a given mesh.

Everything but the mesh is scikit-fem's or written here: the static stress under the centrifugal force and end
tractions, K, K_sigma, the spin softening, the Coriolis matrix and the consistent mass, and a dense solution of the
first-order pencil. Unshipped test support; it imports no galerkin module.
"""
import numpy as np
from scipy import linalg
from scipy.sparse.linalg import spsolve

from crosscheck import require_tool


def rotating_omega(nodes, tets, *, order, young, poisson, density, held, axis, point, speed, count, traction=None):
    """The ``count`` omega (rad/s) of smallest size with Re >= 0, not decaying.

    ``nodes`` (N, 3) and ``tets`` (T, 4) are the corner mesh; E, nu and rho are arrays (T,). ``held(x)`` marks the
    clamped points of coordinates x (3, ...); ``traction`` is (marker of a face's midpoint, vector in Pa) or None.
    """
    sk = require_tool("scikit-fem")
    from skfem.helpers import ddot, dot, eye, grad, sym_grad, trace

    mesh = sk.MeshTet(np.asarray(nodes, float).T.copy(), np.asarray(tets).T.copy(), sort_t=False)
    element = sk.ElementVector(sk.ElementTetP2() if order == 2 else sk.ElementTetP1())
    basis = sk.Basis(mesh, element, intorder=4)
    ones = np.ones((1, basis.X.shape[-1]))
    e, nu, rho = (np.asarray(v, float)[:, None] * ones for v in (young, poisson, density))
    given = dict(mu=e / (2 * (1 + nu)), lam=e * nu / ((1 + nu) * (1 - 2 * nu)), rho=rho)
    w = speed * np.asarray(axis, float) / np.linalg.norm(axis)
    cross = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    outward = -cross @ cross                                                  # |W|^2 I - W W^T
    apply = lambda matrix, vector: np.einsum("ij,j...->i...", matrix, vector)
    arm = lambda x: x - np.asarray(point, float).reshape(3, *[1] * (x.ndim - 1))
    stress = lambda strain, d: 2 * d.mu * strain + eye(d.lam * trace(strain), 3)

    k = sk.BilinearForm(lambda u, v, d: ddot(stress(sym_grad(u), d), sym_grad(v))).assemble(basis, **given)
    m = sk.BilinearForm(lambda u, v, d: d.rho * dot(u, v)).assemble(basis, **given)
    softening = sk.BilinearForm(lambda u, v, d: d.rho * dot(apply(outward, u), v)).assemble(basis, **given)
    coriolis = sk.BilinearForm(lambda u, v, d: 2 * d.rho * dot(apply(cross, u), v)).assemble(basis, **given)
    load = sk.LinearForm(lambda v, d: d.rho * dot(apply(outward, arm(d.x)), v)).assemble(basis, **given)
    if traction is not None:
        where, vector = traction
        face = sk.FacetBasis(mesh, element, facets=mesh.facets_satisfying(where), intorder=4)
        load = load + sk.LinearForm(lambda v, d: sum(t * v[i] for i, t in enumerate(vector))).assemble(face)
    free = np.setdiff1d(np.arange(basis.N), basis.get_dofs(held).all())
    static = np.zeros(basis.N)
    static[free] = spsolve(k[free][:, free].tocsc(), load[free])
    geometric = sk.BilinearForm(lambda u, v, d: sum(
        dot(grad(v)[i], np.einsum("ab...,b...->a...", stress(sym_grad(d["static"]), d), grad(u)[i])) for i in range(3)))
    kg = geometric.assemble(basis, static=basis.interpolate(static), **given)

    tangent, c, m = (a[free][:, free].toarray() for a in (k + kg - softening, coriolis, m))
    scale = 1 / np.sqrt(np.diag(k[free][:, free].toarray()))
    tangent, c, m = (scale[:, None] * a * scale for a in (tangent, c, m))
    unit = 1 / np.sqrt(np.max(np.abs(linalg.eigvals(m, tangent))))
    inverse = linalg.eigvals(np.block([[-np.linalg.solve(tangent, c) * unit, -np.linalg.solve(tangent, m) * unit ** 2],
                                       [np.eye(len(free)), np.zeros_like(m)]]))
    rate = unit / inverse[np.abs(inverse) > 1e-10 * np.max(np.abs(inverse))]
    rate = rate[(rate.imag <= 0) & (rate.real >= -1e-6 * np.abs(rate))]
    return 1j * rate[np.argsort(np.abs(rate))][:count]
