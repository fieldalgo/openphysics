# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""PM7 (registered 2026-12-23): ``mechanics.prestressed_modes3d`` against scikit-fem on the saved mesh.

The document of ``two_materials``: two layers, a steady heat with a source, a flux and a convection, an oblique
traction, a pressure and a body force, rollers for the static solve and a fixed base for the vibration. scikit-fem
12.0.2 (BSD-3-Clause, a test-only tool) solves its own heat, static stress, K, K_sigma and M from the document's SI
values and its own boundary selections. Element order 1 uses the thermal strain of the mean vertex temperature of a
tetrahedron, the engine's documented rule; order 2 the P2 temperature. Gates, fixed before the first run: six
frequencies within 1e-8, and every shape of either solver within 1 - 1e-8 of the space spanned by the other's six.
"""
import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.sparse.linalg import spsolve

import test_mechanics_prestressed_modes3d as P
from crosscheck import require_tool

YOUNG, POISSON, DENSITY = (200e9, 100e9), (0.3, 0.35), (7850.0, 8500.0)
CONDUCTIVITY, EXPANSION, SOURCE = (50.0, 110.0), (12e-6, 19e-6), (0.0, 1e7)
LENGTH, FREE = 0.04, 290.0


def matrices(nodes, tets, order):
    """scikit-fem's own ``basis``, faces by name, ``fields``, K, K_sigma, M and static displacement of the document."""
    sk = require_tool("scikit-fem")
    from skfem.helpers import ddot, dot, eye, grad, sym_grad, trace

    mesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
    upper = (nodes[tets, 2].mean(axis=1) > 0.015).astype(int)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    element = sk.ElementVector(scalar)
    side = {name: mesh.facets_satisfying(lambda x, a=a, v=v: np.isclose(x[a], v, atol=1e-10), boundaries_only=True)
            for name, a, v in (("base", 2, 0.0), ("end", 2, LENGTH), ("left", 0, 0.0), ("right", 0, 0.01),
                               ("bottom", 1, 0.0), ("top", 1, 0.01))}

    heat = sk.Basis(mesh, scalar, intorder=4)
    per = lambda values, basis: np.repeat(np.array(values)[upper][:, None], basis.X.shape[-1], axis=1)
    a = sk.BilinearForm(lambda u, v, w: w.k * dot(grad(u), grad(v))).assemble(heat, k=per(CONDUCTIVITY, heat))
    f = sk.LinearForm(lambda v, w: w.q * v).assemble(heat, q=per(SOURCE, heat))
    faces = {k: sk.FacetBasis(mesh, scalar, facets=side[k], intorder=4) for k in ("end", "top")}
    f = f + sk.LinearForm(lambda v, w: 5e4 * v).assemble(faces["end"])
    a = a + sk.BilinearForm(lambda u, v, w: 200.0 * u * v).assemble(faces["top"])
    f = f + sk.LinearForm(lambda v, w: 200.0 * 310.0 * v).assemble(faces["top"])
    cold = heat.get_dofs(side["base"]).all()
    start = np.zeros(heat.N)
    start[cold] = 300.0
    temperature = sk.solve(*sk.condense(a, f, x=start, D=cold))

    basis = sk.Basis(mesh, element, intorder=4)
    if order == 1:
        rise = np.repeat((temperature[tets].mean(axis=1) - FREE)[:, None], basis.X.shape[-1], axis=1)
    else:
        rise = np.asarray(basis.with_element(scalar).interpolate(temperature)) - FREE
    e, nu, rho, alpha = (per(v, basis) for v in (YOUNG, POISSON, DENSITY, EXPANSION))
    fields = dict(mu=e / (2 * (1 + nu)), lam=e * nu / ((1 + nu) * (1 - 2 * nu)), rho=rho, free=alpha * rise)
    stress = lambda strain, w: 2 * w.mu * strain + eye(w.lam * trace(strain), 3)
    k = sk.BilinearForm(lambda u, v, w: ddot(stress(sym_grad(u), w), sym_grad(v))).assemble(basis, **fields)
    m = sk.BilinearForm(lambda u, v, w: w.rho * dot(u, v)).assemble(basis, **fields)
    load = sk.LinearForm(lambda v, w: (3 * w.lam + 2 * w.mu) * w.free * trace(sym_grad(v))
                         + 2e8 * v[1] - 1e8 * v[2]).assemble(basis, **fields)
    for name, t in (("end", (20e6, -10e6, 50e6)), ("right", (-8e6, 0.0, 0.0))):
        face = sk.FacetBasis(mesh, element, facets=side[name], intorder=4)
        load = load + sk.LinearForm(lambda v, w, t=t: sum(t[i] * v[i] for i in range(3))).assemble(face)
    rollers = np.concatenate([basis.get_dofs(side[s]).all([f"u^{c}"])
                              for s, c in (("base", 3), ("left", 1), ("bottom", 2))])
    static = np.zeros(basis.N)
    loose = np.setdiff1d(np.arange(basis.N), rollers)
    static[loose] = spsolve(k[loose][:, loose].tocsc(), load[loose])

    def geometric(u, v, w):
        s = stress(sym_grad(w["static"]), w) - eye((3 * w.lam + 2 * w.mu) * w.free, 3)
        return sum(dot(grad(v)[i], np.einsum("ab...,b...->a...", s, grad(u)[i])) for i in range(3))
    kg = sk.BilinearForm(geometric).assemble(basis, static=basis.interpolate(static), **fields)
    return basis, side, fields, k, kg, m, static


def reference(nodes, tets, order):
    """(frequencies, shapes (mode, dof), dof positions, dof components, M, the static displacement)."""
    basis, side, _fields, k, kg, m, static = matrices(nodes, tets, order)
    free = np.setdiff1d(np.arange(basis.N), basis.get_dofs(side["base"]).all())
    small = lambda x: x[free][:, free].toarray()
    values, vectors = eigh(small(k + kg), small(m), subset_by_index=(0, 5))
    unloaded = eigh(small(k), small(m), subset_by_index=(0, 0), eigvals_only=True)
    assert abs(values[0] / unloaded[0] - 1) > 1e-3          # the loads matter: far above the gate
    shapes = np.zeros((6, basis.N))
    shapes[:, free] = vectors.T
    return np.sqrt(values) / (2 * np.pi), shapes, *places(basis), m, static


def places(basis):
    """(position, component) of every displacement unknown of scikit-fem."""
    component = np.empty(basis.N, dtype=int)
    for c in range(3):
        for dofs in (basis.nodal_dofs, basis.edge_dofs):
            if len(dofs):
                component[dofs[c]] = c
    return basis.doflocs.T, component


def numbering(result, where_dofs):
    """The document's node of each scikit-fem unknown."""
    known = {tuple(p): i for i, p in enumerate(np.round(result.arrays()["node_coordinates"] * 1e9).astype(int).tolist())}
    return [known[tuple(p)] for p in np.round(where_dofs * 1e9).astype(int).tolist()]


@pytest.mark.parametrize("order", [1, 2])
def test_pm7_six_modes_with_every_load_against_scikit_fem(order):
    require_tool("scikit-fem")
    result = P.solved(P.two_materials(order))
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    frequency, shapes, dofs, component, mass, static = reference(nodes, tets, order)
    error = np.abs(result.frequency / frequency - 1).max()
    index = numbering(result, dofs)
    ours = np.asarray(result.mass_normalized_displacement)[:, index, component]
    overlap = ours @ (mass @ shapes.T)                      # orthogonal when the two spaces agree
    lost = max(np.abs(1 - (overlap ** 2).sum(axis=0)).max(), np.abs(1 - (overlap ** 2).sum(axis=1)).max())
    print(f"PM7 order {order}: frequencies {error:.2e}, spaces {lost:.2e}")
    assert error <= 1e-8 and lost <= 1e-8
    moved = np.asarray(result.response.static_displacement)[index, component]            # added with the static solution
    assert np.abs(moved - static).max() <= 1e-8 * np.abs(static).max()
