# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""D9: a ``mechanics.thermoelastic3d`` document with a turned orthotropic layer against a scikit-fem weak form.

Registered 2026-12-23. The reference contracts refsol's fourth-order stiffness with scikit-fem's own P1 or P2
elements on the document's mesh, for the temperature the document solved. Gate 1e-9 on u, the mean stress of each
tetrahedron and the nodal reactions. The mesh is shared, so this is no evidence of convergence."""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

pytest.importorskip("skfem")

from refsol import anisotropic_elasticity as ref  # noqa: E402
from test_anisotropic3d_documents import ALPHA, AXES_30, CARBON, THERMO, solve, two_regions  # noqa: E402

PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def fourth(tensor):
    c = np.empty((3, 3, 3, 3))
    for a, (i, j) in enumerate(PAIRS):
        for b, (k, l) in enumerate(PAIRS):
            c[i, j, k, l] = c[j, i, k, l] = c[i, j, l, k] = c[j, i, l, k] = tensor[a, b]
    return c


@pytest.mark.parametrize("order", [1, 2])
def test_d9_a_heated_document(order):
    import skfem as sk
    from skfem.helpers import grad
    result = solve(two_regions(THERMO, element_order=order))
    mesh, x = result.mesh, result.node_coordinates * 1e3                # mm keeps the reference well scaled
    turned = np.column_stack([AXES_30["axis_1"], AXES_30["axis_2"], [0, 0, 1]])
    steel = ref.elasticity_tensor(youngs_modulus=(200e9,) * 3, poisson_ratio=(.3,) * 3, shear_modulus=(200e9 / 2.6,) * 3)
    tensors = {"base": steel, "ply": ref.elasticity_tensor(**CARBON, orientation=turned)}
    alphas = {"base": 12e-6 * np.eye(3), "ply": turned @ np.diag(ALPHA) @ turned.T}
    c = np.array([fourth(tensors[n]) for n in mesh.region_names])[mesh.regions]
    a = np.array([alphas[n] for n in mesh.region_names])[mesh.regions]

    grid = sk.MeshTet(1e3 * mesh.nodes.T, mesh.tets.T.copy(), sort_t=False)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    heat = sk.Basis(grid, scalar, intorder=4)
    basis = sk.Basis(grid, sk.ElementVector(scalar), quadrature=heat.quadrature)

    def key(p):
        return np.lexsort(np.round(p, 7).T)
    ids = np.empty(len(x), int)
    ids[key(x)] = key(heat.doflocs.T)
    np.testing.assert_allclose(heat.doflocs[:, ids].T, x, atol=1e-10)
    dofs = np.asarray(basis.split_indices())[:, ids].T
    nodal = np.empty(len(x))
    nodal[ids] = result.temperature - 300
    rise = np.asarray(heat.interpolate(nodal))
    if order == 1:                                              # constant strain: the tetrahedron's mean temperature
        rise = np.broadcast_to((result.temperature[mesh.tets].mean(axis=1) - 300)[:, None], rise.shape)

    @sk.BilinearForm
    def stiffness(u, v, w):
        return np.einsum("eijkl,kleq,ijeq->eq", c, grad(u), grad(v), optimize=True)

    @sk.LinearForm
    def load(v, w):
        return np.einsum("eijkl,ekl,eq,ijeq->eq", c, a, rise, grad(v), optimize=True)
    matrix, force = stiffness.assemble(basis).tocsr(), load.assemble(basis)
    fixed = np.zeros(matrix.shape[0], bool)
    fixed[dofs[x[:, 2] < 1e-9]] = True
    solution = np.zeros(matrix.shape[0])
    solution[~fixed] = spsolve(matrix[~fixed][:, ~fixed].tocsc(), force[~fixed])
    reaction = np.where(fixed, matrix @ solution - force, 0)
    stress = np.einsum("eijkl,kleq->eijq", c, np.asarray(basis.interpolate(solution).grad))
    stress = stress - np.einsum("eijkl,ekl,eq->eijq", c, a, rise)
    stress = np.einsum("eijq,eq->eij", stress, basis.dx) / basis.dx.sum(axis=1)[:, None, None]
    for name, got, want in (("u", 1e3 * result.displacement, solution[dofs]), ("stress", result.stress, stress),
                            ("reaction", 1e6 * result.reaction_force, reaction[dofs])):
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"D9 P{order} {name}", error)
        assert error <= 1e-9
