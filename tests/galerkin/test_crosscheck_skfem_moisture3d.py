# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture diffusion and swelling of two materials against scikit-fem weak forms (criterion M9).

Both sides use the same tetrahedra and the same backward Euler intervals, so this compares the discrete equations:
it cannot see a discretization error. Convergence rests on test_moisture3d.py's M1 and M2 alone."""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve, splu

from anisotropic_elasticity3d_cases import (ALPHA, TRICLINIC, halves, jittered, on_faces, ordered, prescribe, six)
from galerkin.mesh3d import Mesh3D
from galerkin.moisture3d import solve_hygrothermal_elasticity_3d, solve_transient_moisture_3d
from test_crosscheck_skfem_anisotropic_elasticity3d import fourth


@pytest.mark.parametrize("order", [1, 2])
def test_uptake_and_swelling_of_two_materials(order):
    sk = pytest.importorskip("skfem")
    from skfem.helpers import grad
    unit = halves(jittered(4))
    mesh = Mesh3D(unit.nodes * 1e-3, unit.tets, tagged_faces=unit.tagged_faces, regions=unit.regions,
                  region_names=unit.region_names)
    times, start = np.array([0., 2e4, 5e4, 2e5]), .1 + .3 * unit.nodes[:, 1]
    held = {int(i): .9 for i in on_faces(mesh, "x1")}
    moisture = solve_transient_moisture_3d(
        mesh, diffusion_coefficient={"a": 1e-12, "b": 3e-12}, time=times, initial_relative_humidity=start,
        saturated_moisture_concentration={"a": 4., "b": 10.}, prescribed_relative_humidity=held)

    grid = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
    line = sk.Basis(grid, sk.ElementTetP1(), intorder=4)
    saturated, diffusion = np.array([4., 10.])[mesh.regions], np.array([1e-12, 3e-12])[mesh.regions]

    @sk.BilinearForm
    def conduct(u, v, w):
        return (diffusion * saturated)[:, None] * np.einsum("ieq,ieq->eq", grad(u), grad(v))

    @sk.BilinearForm
    def store(u, v, w):
        return saturated[:, None] * u * v
    stiffness, mass, vertex = conduct.assemble(line), store.assemble(line), line.nodal_dofs[0]
    fixed = np.zeros(len(start), bool)
    fixed[vertex[list(held)]] = True
    w = np.empty(len(start))
    w[vertex] = start
    w[fixed] = .9
    for k, dt in enumerate(np.diff(times)):
        operator = (mass / dt + stiffness).tocsr()
        rows = operator[~fixed]
        right = (mass @ w / dt)[~fixed] - rows[:, fixed] @ w[fixed]
        w[~fixed] = splu(rows[:, ~fixed].tocsc()).solve(right)
        assert np.abs(moisture.relative_humidity[k + 1] - w[vertex]).max() <= 1e-10

    solid = ordered(mesh, order)
    beta = {"a": ALPHA * 10, "b": np.diag([1e-4, 2e-4, 3e-4])}
    stiff = {"a": TRICLINIC, "b": np.diag([3e10, 2e10, 1e10, 5e9, 6e9, 7e9])}
    support = prescribe(on_faces(solid, "z0"), 0 * solid.nodes)
    ours = solve_hygrothermal_elasticity_3d(
        solid, relative_humidity=moisture.relative_humidity[-1], stress_free_relative_humidity=.2,
        saturated_moisture_concentration={"a": 4., "b": 10.}, elasticity_tensor=stiff,
        hygroscopic_expansion_coefficient={k: six(b) for k, b in beta.items()}, prescribed_displacement=support)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    nodal = sk.Basis(grid, scalar, intorder=4)
    basis = sk.Basis(grid, sk.ElementVector(scalar), quadrature=nodal.quadrature)
    key = lambda p: np.lexsort(np.round(p * 1e3, 9).T)
    ids = np.empty(solid.num_nodes, int)
    ids[key(solid.nodes)] = key(nodal.doflocs.T)
    dofs = np.asarray(basis.split_indices())[:, ids].T
    c = np.array([fourth(stiff[n]) for n in "ab"])[mesh.regions]
    strain = np.array([beta["a"] * 4, beta["b"] * 10])[mesh.regions]
    change = w - .2
    if order == 1:                                               # galerkin's constant strain per tetrahedron
        rise = np.broadcast_to(change[vertex][mesh.tets].mean(axis=1)[:, None], basis.dx.shape)
    else:
        rise = np.asarray(sk.Basis(grid, sk.ElementTetP1(), quadrature=nodal.quadrature).interpolate(change))

    @sk.BilinearForm
    def elastic(u, v, _):
        return np.einsum("eijkl,kleq,ijeq->eq", c, grad(u), grad(v), optimize=True)

    @sk.LinearForm
    def swell(v, _):
        return np.einsum("eijkl,ekl,eq,ijeq->eq", c, strain, rise, grad(v), optimize=True)
    matrix, load = elastic.assemble(basis).tocsr(), swell.assemble(basis)
    free = np.ones(matrix.shape[0], bool)
    free[[dofs[node, k] for node, k in support]] = False
    solution = np.zeros(matrix.shape[0])
    solution[free] = spsolve(matrix[free][:, free].tocsc(), load[free])
    stress = np.einsum("eijkl,kleq->eijq", c, np.asarray(basis.interpolate(solution).grad))
    stress -= np.einsum("eijkl,ekl,eq->eijq", c, strain, rise)
    stress = np.einsum("eijq,eq->eij", stress, basis.dx) / basis.dx.sum(axis=1)[:, None, None]
    for got, want in ((ours.displacement, solution[dofs]), (ours.stress, stress)):
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"M9 P{order}", error, np.abs(moisture.relative_humidity[-1] - w[vertex]).max())
        assert error <= 1e-10


def test_uptake_of_two_materials_with_turned_diffusion_tensors():
    """Criterion F6 (2026-12-23): the diffusion part above with a (3, 3) coefficient in both materials."""
    sk = pytest.importorskip("skfem")
    from skfem.helpers import grad
    from galerkin.anisotropic_material import principal_tensor
    from tensor_conductivity3d_cases import AXES, rotation
    unit = halves(jittered(5))
    mesh = Mesh3D(unit.nodes * 1e-3, unit.tets, tagged_faces=unit.tagged_faces, regions=unit.regions,
                  region_names=unit.region_names)
    d = {"a": principal_tensor(principal_values=(4e-12, 1e-12, 0.25e-12), orientation=AXES),
         "b": principal_tensor(principal_values=(0.5e-12, 6e-12, 2e-12), orientation=rotation(-70, 25))}
    times, held = np.array([0., 1e4, 3e4, 1e5]), {int(i): .9 for i in on_faces(mesh, "x1")}
    ours = solve_transient_moisture_3d(
        mesh, diffusion_coefficient=d, saturated_moisture_concentration={"a": 4., "b": 10.}, time=times,
        initial_relative_humidity=.1, prescribed_relative_humidity=held)
    basis = sk.Basis(sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False), sk.ElementTetP1(), intorder=4)
    saturated = np.array([4., 10.])[mesh.regions]
    tensors = np.array([d["a"], d["b"]])[mesh.regions] * saturated[:, None, None]
    stiffness = sk.BilinearForm(lambda u, v, w: np.einsum("eij,jeq,ieq->eq", tensors, grad(u), grad(v))).assemble(basis)
    mass = sk.BilinearForm(lambda u, v, w: saturated[:, None] * u * v).assemble(basis)
    vertex, fixed, w = basis.nodal_dofs[0], np.zeros(mesh.num_nodes, bool), np.full(mesh.num_nodes, .1)
    fixed[vertex[list(held)]] = True
    w[fixed] = .9
    for k, dt in enumerate(np.diff(times)):
        rows = (mass / dt + stiffness).tocsr()[~fixed]
        w[~fixed] = splu(rows[:, ~fixed].tocsc()).solve((mass @ w / dt)[~fixed] - rows[:, fixed] @ w[fixed])
        assert np.abs(ours.relative_humidity[k + 1] - w[vertex]).max() <= 1e-9
