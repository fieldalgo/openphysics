# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the faster paths of four solvers must not lose: a kept factor against a changed convection, the element an exception
names beyond the first chunk, the last cell around a vertex, and the way back from a poor factor of a plate."""
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.spatial import Delaunay

from galerkin import _plate_common, compressible_flow, explicit_dynamics3d
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.transient_heat import solve_transient_heat


def test_equal_steps_with_a_changing_convection_are_those_of_runs_of_one_step():
    """A run of one step has no factor to keep; the coefficient grows and falls 50 times between equal steps."""
    mesh = rectangle_mesh(0.02, 0.01, 8, 4)
    time = 10.0*np.arange(6)
    coefficient = dict(zip(time, (20.0, 1000.0, 1000.0, 20.0, 500.0, 20.0)))
    given = dict(thermal_conductivity=2.0, volumetric_heat_capacity=2e6, prescribed_temperature={int(n): 350.0 for n in mesh.boundary["left"]},
                 convection={"right": (lambda t: coefficient[t], 300.0)})
    whole = solve_transient_heat(mesh, time=time, initial_temperature=np.full(len(mesh.nodes), 350.0), **given).temperature
    for k in range(1, len(time)):
        step = solve_transient_heat(mesh, time=time[k - 1:k + 1], initial_temperature=whole[k - 1], **given).temperature[-1]
        np.testing.assert_allclose(whole[k], step, rtol=1e-12)
    assert np.abs(whole[2] - whole[3]).max() > 0.1


@pytest.mark.parametrize("model", [None, "mooney"])
def test_an_inverted_element_beyond_the_first_chunk_is_named(monkeypatch, model):
    from galerkin.hyperelasticity3d import MooneyRivlin
    monkeypatch.setattr(explicit_dynamics3d, "_CHUNK", 16)
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 4)
    body = explicit_dynamics3d._Body(mesh, 1e6, 0.3, 1000.0, None if model is None else MooneyRivlin(c01_fraction=0.2))
    corner = int(np.argmax(mesh.nodes.sum(axis=1)))
    moved = np.zeros((len(mesh.nodes), 3))
    moved[corner] = -0.9
    placed = (mesh.nodes + moved)[mesh.tets]
    inverted = np.flatnonzero(np.linalg.det(placed[:, 1:] - placed[:, :1]) <= 0)
    assert inverted[0] >= 16
    with pytest.raises(explicit_dynamics3d._Inverted) as found:
        body.internal(moved)
    assert found.value.element == inverted[0]


def test_the_limiter_sees_every_cell_around_a_vertex():
    """Barth and Jespersen's factors against the extremes over the cells that share a vertex, found one by one."""
    rng = np.random.default_rng(1)
    square = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])
    edge = np.linspace(0, 1, 5)[1:-1]
    sides = [np.column_stack(p) for p in ((edge, 0*edge), (edge, 0*edge + 1), (0*edge, edge), (0*edge + 1, edge))]
    nodes = np.concatenate([square, *sides, rng.uniform(0.08, 0.92, (25, 2))])
    triangles = Delaunay(nodes).simplices
    a, b, c = nodes[triangles].transpose(1, 0, 2)
    triangles = triangles[(b - a)[:, 0]*(c - a)[:, 1] - (b - a)[:, 1]*(c - a)[:, 0] > 1e-9]
    sides = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    sides, count = np.unique(sides, axis=0, return_counts=True)
    geo = compressible_flow._Geometry(Mesh(nodes, triangles, {}, {"wall": sides[count == 1]}), {"wall": compressible_flow.SlipWall()})
    scheme = SimpleNamespace(limiter="barth_jespersen", geo=geo, scales=np.ones((len(triangles), 4)), eps2=0.0)
    w, raw = rng.normal(size=(len(triangles), 4)), rng.normal(scale=2.0, size=(3, len(triangles), 4))
    found = compressible_flow._Scheme._limit(scheme, w, raw)
    for cell, corners in enumerate(triangles):
        around = w[np.isin(triangles, corners).any(axis=1)]
        bound = np.where(raw[:, cell] > 0, around.max(axis=0) - w[cell], around.min(axis=0) - w[cell])
        np.testing.assert_allclose(found[cell], np.clip(bound/raw[:, cell], 0, 1).min(axis=0), rtol=1e-12, atol=1e-15)


def test_a_plate_whose_factor_is_poor_is_solved_with_partial_pivoting(monkeypatch):
    rng = np.random.default_rng(2)
    a = sp.random(60, 60, 0.1, random_state=rng)
    matrix = (a @ a.T + sp.eye(60)).tocsc()
    exact = rng.normal(size=60)
    np.testing.assert_allclose(_plate_common.positive_solver(matrix)(matrix @ exact), exact, rtol=1e-10)
    pivoted, real = [], _plate_common.spla.splu

    def factor(m, **options):
        pivoted.append(not options)
        return real((m + 3*sp.eye(60)).tocsc() if options else m, **options)         # in the symmetric order that of another matrix
    monkeypatch.setattr(_plate_common.spla, "splu", factor)
    np.testing.assert_allclose(_plate_common.positive_solver(matrix)(matrix @ exact), exact, rtol=1e-10)
    assert pivoted == [False, True]
