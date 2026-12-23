# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""D9: a ``mechanics.hygrothermal3d`` document (the package of D5) against scikit-fem weak forms.

Registered 2026-12-23. The reference assembles the diffusion of the permeable tetrahedra and the swelling and thermal
stress of all of them with its own elements on the document's mesh and time steps. Gate 1e-9 on w, on u and on the
mean stress of each tetrahedron. The mesh and the steps are shared, so this is no evidence of convergence."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu, spsolve

pytest.importorskip("skfem")

from refsol import anisotropic_elasticity as ref  # noqa: E402
from test_anisotropic3d_documents import ALPHA, AXES_30, CARBON  # noqa: E402
from test_crosscheck_skfem_anisotropic3d_documents import fourth  # noqa: E402
from test_moisture3d_documents import package, solve  # noqa: E402


def isotropic(e, nu):
    return ref.elasticity_tensor(youngs_modulus=(e,) * 3, poisson_ratio=(nu,) * 3, shear_modulus=(e / (2 + 2 * nu),) * 3)


@pytest.mark.parametrize("order", [1, 2])
def test_d9_a_package(order):
    import skfem as sk
    from skfem.helpers import grad
    result = solve(package(element_order=order))
    mesh, x = result.mesh, result.node_coordinates * 1e3                      # mm; D in mm^2/s
    names = mesh.region_names
    saturated = np.array([{"board": 10., "mould": 4., "die": 0.}[n] for n in names])[mesh.regions]
    diffusion = np.array([{"board": 3e-6, "mould": 1e-6, "die": 0.}[n] for n in names])[mesh.regions]
    grid = sk.MeshTet(1e3 * mesh.nodes.T, mesh.tets.T.copy(), sort_t=False)
    line = sk.Basis(grid, sk.ElementTetP1(), intorder=4)

    @sk.BilinearForm
    def conduct(u, v, w):
        return (diffusion * saturated)[:, None] * np.einsum("ieq,ieq->eq", grad(u), grad(v))

    @sk.BilinearForm
    def store(u, v, w):
        return saturated[:, None] * u * v
    stiffness, mass, vertex = conduct.assemble(line).tocsr(), store.assemble(line).tocsr(), line.nodal_dofs[0]
    top = vertex[np.flatnonzero(np.abs(grid.p[2] - 2) < 1e-9)]
    wet = np.zeros(line.N, bool)
    wet[vertex[np.unique(mesh.tets[saturated > 0])]] = True
    free = wet.copy()
    free[top] = False
    w = np.where(wet, .1, 0)
    w[top] = .85
    factor = splu((mass / 5e3 + stiffness)[free][:, free].tocsc())
    history = {}
    for k in range(1, 11):
        right = (mass @ w / 5e3)[free] - (mass / 5e3 + stiffness)[free][:, top] @ w[top]
        w[free] = factor.solve(right)
        history[k] = w.copy()
    error = max(np.abs(result.relative_humidity[i] - history[k][vertex]).max() for i, k in ((1, 4), (2, 10)))
    print(f"D9 P{order} w", error)
    assert error <= 1e-9

    turned = np.column_stack([AXES_30["axis_1"], AXES_30["axis_2"], [0, 0, 1]])
    tensors = {"board": ref.elasticity_tensor(**CARBON, orientation=turned), "mould": isotropic(24e9, .3),
               "die": isotropic(120e9, .34)}
    alphas = {"board": turned @ np.diag(ALPHA) @ turned.T, "mould": 10e-6 * np.eye(3), "die": 17e-6 * np.eye(3)}
    swelling = {"board": 1e-3, "mould": 8e-4, "die": 0.}                      # beta C_sat
    c = np.array([fourth(tensors[n]) for n in names])[mesh.regions]
    thermal = -90 * np.array([alphas[n] for n in names])[mesh.regions]
    swell = np.array([swelling[n] for n in names])[mesh.regions]
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    nodal = sk.Basis(grid, scalar, intorder=4)
    basis = sk.Basis(grid, sk.ElementVector(scalar), quadrature=nodal.quadrature)

    def key(p):
        return np.lexsort(np.round(p, 7).T)
    ids = np.empty(len(x), int)
    ids[key(x)] = key(nodal.doflocs.T)
    dofs = np.asarray(basis.split_indices())[:, ids].T
    if order == 1:                                                            # constant strain per tetrahedron
        change = np.broadcast_to(w[vertex][mesh.tets].mean(axis=1)[:, None], basis.dx.shape)
    else:
        change = np.asarray(sk.Basis(grid, sk.ElementTetP1(), quadrature=nodal.quadrature).interpolate(w))
    free_strain = thermal[..., None] + np.einsum("e,kl,eq->eklq", swell, np.eye(3), change)

    @sk.BilinearForm
    def elastic(u, v, _):
        return np.einsum("eijkl,kleq,ijeq->eq", c, grad(u), grad(v), optimize=True)

    @sk.LinearForm
    def load(v, _):
        return np.einsum("eijkl,eklq,ijeq->eq", c, free_strain, grad(v), optimize=True)
    matrix, force = elastic.assemble(basis).tocsr(), load.assemble(basis)
    loose = np.ones(matrix.shape[0], bool)
    loose[dofs[x[:, 2] < 1e-9]] = False
    solution = np.zeros(matrix.shape[0])
    solution[loose] = spsolve(matrix[loose][:, loose].tocsc(), force[loose])
    stress = np.einsum("eijkl,kleq->eijq", c, np.asarray(basis.interpolate(solution).grad))
    stress = stress - np.einsum("eijkl,eklq->eijq", c, free_strain)
    stress = np.einsum("eijq,eq->eij", stress, basis.dx) / basis.dx.sum(axis=1)[:, None, None]
    for name, got, want in (("u", 1e3 * result.displacement[-1], solution[dofs]), ("stress", result.stress[-1], stress)):
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"D9 P{order} {name}", error)
        assert error <= 1e-9
