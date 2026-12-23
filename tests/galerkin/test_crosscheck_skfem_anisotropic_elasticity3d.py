# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Anisotropic thermoelasticity of two materials against a scikit-fem weak form (criterion A11).

The reference contracts fourth-order tensors with its own P1 and P2 elements, quadrature and assembly on the
same tetrahedra. The temperature is nonlinear between the vertices only on ten-node tetrahedra."""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from anisotropic_elasticity3d_cases import (ALPHA, CARBON, SIX, TRICLINIC, halves, jittered, on_faces, ordered,
                                            prescribe, six, turn)
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from refsol import anisotropic_elasticity as ref

BODY, TRACTION, REFERENCE = np.array([1e6, -2e6, 3e6]), np.array([1e6, 2e6, -3e6]), 293.


def fourth(tensor):
    c = np.empty((3, 3, 3, 3))
    for a, (i, j) in enumerate(SIX):
        for b, (k, l) in enumerate(SIX):
            c[i, j, k, l] = c[j, i, k, l] = c[i, j, l, k] = c[j, i, l, k] = tensor[a, b]
    return c


@pytest.mark.parametrize("order", [1, 2])
def test_two_heated_anisotropic_materials(order):
    sk = pytest.importorskip("skfem")
    from skfem.helpers import grad
    mesh = ordered(halves(jittered(4)), order)
    turned = turn([1, -1, .4], .9)
    tensors = {"a": TRICLINIC, "b": ref.elasticity_tensor(**CARBON, orientation=turned)}
    alphas = {"a": ALPHA, "b": turned @ np.diag([-1e-6, 25e-6, 40e-6]) @ turned.T}
    x = mesh.nodes
    temperature = 300 + 40 * x[:, 0] - 30 * x[:, 1] * x[:, 2] + 20 * x[:, 0]**2
    held = prescribe(on_faces(mesh, "z0"), 1e-5 * x[:, [1, 2, 0]])
    ours = solve_thermoelasticity_3d(
        mesh, elasticity_tensor=tensors, linear_expansion_coefficient={k: six(a) for k, a in alphas.items()},
        temperature=temperature, stress_free_temperature=REFERENCE, prescribed_displacement=held,
        body_force_density=BODY, traction={"z1": TRACTION})

    linear = mesh if order == 1 else mesh.linear_mesh
    grid = sk.MeshTet(linear.nodes.T.copy(), linear.tets.T.copy(), sort_t=False)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    vector = sk.ElementVector(scalar)
    heat = sk.Basis(grid, scalar, intorder=4)
    basis = sk.Basis(grid, vector, quadrature=heat.quadrature)
    # both number their nodes; match them by position
    key = lambda p: np.lexsort(np.round(p, 9).T)
    split = np.asarray(basis.split_indices())
    ids = np.empty(mesh.num_nodes, int)
    ids[key(x)] = key(heat.doflocs.T)
    np.testing.assert_allclose(heat.doflocs[:, ids].T, x, atol=1e-14)
    dofs = split[:, ids].T                                       # (N, 3)

    c = np.array([fourth(tensors[n]) for n in ("a", "b")])[linear.regions]
    a = np.array([alphas[n] for n in ("a", "b")])[linear.regions]
    nodal = np.empty(mesh.num_nodes)
    nodal[ids] = temperature - REFERENCE
    rise = np.asarray(heat.interpolate(nodal))
    if order == 1:                                              # galerkin's constant strain per tetrahedron
        rise = np.broadcast_to((temperature[mesh.tets].mean(axis=1) - REFERENCE)[:, None], rise.shape)

    @sk.BilinearForm
    def stiffness(u, v, w):
        return np.einsum("eijkl,kleq,ijeq->eq", c, grad(u), grad(v), optimize=True)

    @sk.LinearForm
    def load(v, w):
        return (np.einsum("i,ieq->eq", BODY, v)
                + np.einsum("eijkl,ekl,eq,ijeq->eq", c, a, rise, grad(v), optimize=True))

    @sk.LinearForm
    def pull(v, w):
        return np.einsum("i,ieq->eq", TRACTION, v)
    top = sk.FacetBasis(grid, vector, facets=grid.facets_satisfying(lambda p: p[2] > 1 - 1e-9, boundaries_only=True))
    matrix, vector_load = stiffness.assemble(basis).tocsr(), load.assemble(basis) + pull.assemble(top)
    solution, fixed = np.zeros(matrix.shape[0]), np.zeros(matrix.shape[0], bool)
    for (node, k), value in held.items():
        solution[dofs[node, k]], fixed[dofs[node, k]] = value, True
    rows = matrix[~fixed]
    solution[~fixed] = spsolve(rows[:, ~fixed].tocsc(), vector_load[~fixed] - rows[:, fixed] @ solution[fixed])
    reaction = np.where(fixed, matrix @ solution - vector_load, 0)
    gradient = np.asarray(basis.interpolate(solution).grad)
    stress = np.einsum("eijkl,kleq->eijq", c, gradient) - np.einsum("eijkl,ekl,eq->eijq", c, a, rise)
    stress = np.einsum("eijq,eq->eij", stress, basis.dx) / basis.dx.sum(axis=1)[:, None, None]
    for got, want in ((ours.displacement, solution[dofs]), (ours.stress, stress),
                      (ours.reaction_force, reaction[dofs])):
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"A11 P{order}", error)
        assert error <= 1e-10
