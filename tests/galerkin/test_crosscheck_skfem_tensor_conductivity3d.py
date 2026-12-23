# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Heat conduction with rotated conductivity tensors against scikit-fem weak forms (criterion F6).

Both sides use the same tetrahedra and the same backward Euler intervals, so this compares the discrete equations: it
cannot see a discretization error. Convergence rests on test_tensor_conductivity3d.py's closed form."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from anisotropic_elasticity3d_cases import jittered
from galerkin.anisotropic_material import principal_tensor
from galerkin.mesh3d import Mesh3D
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d
from tensor_conductivity3d_cases import TENSOR, face, rotation


def test_two_materials_steady_and_transient():
    sk = pytest.importorskip("skfem")
    from skfem.helpers import grad
    unit = jittered(5)
    regions = (unit.nodes[unit.tets].mean(axis=1)[:, 1] > 0.5).astype(int)
    mesh = Mesh3D(unit.nodes, unit.tets, tagged_faces=unit.tagged_faces, regions=regions, region_names=["a", "b"])
    k = {"a": TENSOR, "b": principal_tensor(principal_values=(0.3, 20.0, 2.0), orientation=rotation(-70, 25))}
    source, capacity, h, ambient, flux = {"a": 40.0, "b": 5.0}, {"a": 3.0, "b": 8.0}, 6.0, 320.0, 15.0
    fixed = face(mesh, 0, 0.0, 300.0)
    data = dict(thermal_conductivity=k, prescribed_temperature=fixed, heat_source_density=source,
                convection={"z1": (h, ambient)}, inward_heat_flux={"y0": flux})

    grid = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
    basis = sk.Basis(grid, sk.ElementTetP1(), intorder=4)
    tensors, q, c = np.array([k["a"], k["b"]])[regions], np.array([40.0, 5.0])[regions], np.array([3.0, 8.0])[regions]
    stiffness = sk.BilinearForm(lambda u, v, w: np.einsum("eij,jeq,ieq->eq", tensors, grad(u), grad(v))).assemble(basis)
    mass = sk.BilinearForm(lambda u, v, w: c[:, None] * u * v).assemble(basis)
    load = sk.LinearForm(lambda v, w: q[:, None] * v).assemble(basis)
    top = sk.FacetBasis(grid, sk.ElementTetP1(), facets=grid.facets_satisfying(lambda x: np.isclose(x[2], 1.0)), intorder=4)
    side = sk.FacetBasis(grid, sk.ElementTetP1(), facets=grid.facets_satisfying(lambda x: np.isclose(x[1], 0.0)), intorder=4)
    robin = sk.BilinearForm(lambda u, v, w: h * u * v).assemble(top)
    load = load + sk.LinearForm(lambda v, w: h * ambient * v).assemble(top) + sk.LinearForm(lambda v, w: flux * v).assemble(side)
    vertex, held = basis.nodal_dofs[0], np.zeros(mesh.num_nodes, bool)
    held[basis.nodal_dofs[0][list(fixed)]] = True

    def solved(operator, right):
        operator, t = operator.tocsr(), np.full(mesh.num_nodes, 300.0)
        rows = operator[~held]
        t[~held] = splu(rows[:, ~held].tocsc()).solve(right[~held] - rows[:, held] @ t[held])
        return t

    ours = solve_steady_heat_3d(mesh, **data)
    want = solved(stiffness + robin, load)
    rise = np.abs(want - 300).max()
    assert np.abs(ours.temperature - want[vertex]).max() <= 1e-9 * rise
    gradient = np.asarray(basis.interpolate(want).grad)[:, :, 0].T
    flux_want = -np.einsum("eij,ej->ei", tensors, gradient)
    assert np.abs(ours.heat_flux - flux_want).max() <= 1e-9 * np.abs(flux_want).max()

    times = np.array([0.0, 0.01, 0.03, 0.1])
    ours = solve_transient_heat_3d(mesh, volumetric_heat_capacity=capacity, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 300.0), **data)
    t = np.full(mesh.num_nodes, 300.0)
    for i, dt in enumerate(np.diff(times)):
        t = solved(stiffness + robin + mass / dt, load + mass @ t / dt)
        assert np.abs(ours.temperature[i + 1] - t[vertex]).max() <= 1e-9 * np.abs(t - 300).max()
