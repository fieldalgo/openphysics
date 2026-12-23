# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.prestressed_modes3d against scikit-fem's own static solution, K, K_sigma and M on the same mesh.

A clamped block of two materials under an end traction with a shear part, so sigma0 varies in every
component. Criterion, fixed before the first run: six frequencies within 1e-8 and MAC >= 1 - 1e-8.
"""
import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.sparse.linalg import spsolve

from crosscheck import require_tool
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

YOUNG, POISSON, DENSITY, TRACTION = (120.0, 50.0), (0.24, 0.31), (3.0, 8.0), (4.0, 0.7, -0.4)


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_six_modes_of_a_two_material_block_under_load(quadratic):
    sk = require_tool("scikit-fem")
    from skfem.helpers import ddot, dot, eye, grad, sym_grad, trace

    block = box_mesh(1.0, 0.4, 0.25, 5, 2, 2)
    region = (block.nodes[block.tets, 0].mean(axis=1) > 0.4).astype(int)
    linear = Mesh3D(block.nodes, block.tets, regions=region, region_names=["base", "tip"], tagged_faces=block.tagged_faces)
    mesh = QuadraticMesh3D.from_mesh(linear) if quadratic else linear
    held = np.flatnonzero(mesh.nodes[:, 0] == 0)
    named = lambda values: dict(zip(linear.region_names, values))
    ours = solve_prestressed_modes_3d(
        mesh, youngs_modulus=named(YOUNG), poisson_ratio=named(POISSON), mass_density=named(DENSITY),
        prescribed_displacement={(int(i), c): 0.0 for i in held for c in range(3)}, traction={"x1": TRACTION}, mode_count=6)

    ref = sk.MeshTet(linear.nodes.T.copy(), linear.tets.T.copy(), sort_t=False)
    element = sk.ElementVector(sk.ElementTetP2() if quadratic else sk.ElementTetP1())
    basis = sk.Basis(ref, element, intorder=4)
    e, nu, rho = (np.array(v)[region][:, None] for v in (YOUNG, POISSON, DENSITY))
    mu, lam = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
    stress = lambda strain, w: 2 * w.mu * strain + eye(w.lam * trace(strain), 3)
    ones = np.ones((1, basis.X.shape[-1]))
    fields = dict(mu=mu * ones, lam=lam * ones, rho=rho * ones)
    k = sk.BilinearForm(lambda u, v, w: ddot(stress(sym_grad(u), w), sym_grad(v))).assemble(basis, **fields)
    m = sk.BilinearForm(lambda u, v, w: w.rho * dot(u, v)).assemble(basis, **fields)
    end = sk.FacetBasis(ref, element, facets=ref.facets_satisfying(lambda x: np.isclose(x[0], 1.0)), intorder=4)
    load = sk.LinearForm(lambda v, w: sum(t * v[i] for i, t in enumerate(TRACTION))).assemble(end)
    free = np.setdiff1d(np.arange(basis.N), basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all())
    static = np.zeros(basis.N)
    static[free] = spsolve(k[free][:, free].tocsc(), load[free])
    geometric = sk.BilinearForm(lambda u, v, w: sum(
        dot(grad(v)[i], np.einsum("ab...,b...->a...", stress(sym_grad(w["static"]), w), grad(u)[i])) for i in range(3)))
    kg = geometric.assemble(basis, static=basis.interpolate(static), **fields)
    values, reference = eigh((k + kg)[free][:, free].toarray(), m[free][:, free].toarray(), subset_by_index=(0, 5))
    unloaded = eigh(k[free][:, free].toarray(), m[free][:, free].toarray(), subset_by_index=(0, 0), eigvals_only=True)
    assert abs(values[0] / unloaded[0] - 1) > 0.05          # the load matters here

    np.testing.assert_allclose(ours.frequency, np.sqrt(values) / (2 * np.pi), rtol=1e-8)
    # nodes are matched by position; each reference component belongs to one node and one axis
    where = {tuple(p): i for i, p in enumerate(np.round(mesh.nodes, 9))}
    node = np.array([where[tuple(p)] for p in np.round(basis.doflocs.T, 9)])
    axis = np.empty(basis.N, dtype=int)
    for dofs in (basis.nodal_dofs, basis.edge_dofs):
        for c in range(len(dofs)):
            axis[dofs[c]] = c
    modes = ours.mass_normalized_displacement[:, node, axis].T[free]
    mac = np.einsum("ik,ik->k", reference, m[free][:, free] @ modes) ** 2
    assert np.min(mac) >= 1 - 1e-8, mac
