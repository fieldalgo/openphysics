# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin.kernels.flow_inertia`` against integrals done by hand: u = (x, y[, z]), whose (u . grad) u is u itself."""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.kernels import flow_inertia, p2_space
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D


def square(n=3):
    at = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    a, b, c, d = at[:-1, :-1].ravel(), at[1:, :-1].ravel(), at[1:, 1:].ravel(), at[:-1, 1:].ravel()
    x = np.linspace(0, 1, n + 1)
    return Mesh(np.array([[u, v] for u in x for v in x]), np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])]), {})


def at_nodes(mesh):
    p = np.asarray(mesh.nodes)
    return np.concatenate([p, p[np.asarray(p2_space(mesh).edges)].mean(axis=1)])


def test_the_plane_and_the_revolved_square():
    mesh = square()
    u = at_nodes(mesh)
    assert flow_inertia(mesh, u) == pytest.approx((2 / 3, 2 / 3), rel=1e-12)                     # the integral of x^2 + y^2
    assert flow_inertia(mesh, -u) == pytest.approx((-2 / 3, 2 / 3), rel=1e-12)                   # odd in the velocity; its size is not
    assert flow_inertia(mesh, u, axisymmetric=True) == pytest.approx((2 * np.pi * (1 / 4 + 1 / 6),) * 2, rel=1e-12)
    seen = []

    def half(cells, points):
        seen.append(cells)
        return points[..., 0]
    assert flow_inertia(mesh, u, half)[0] == pytest.approx(1 / 4 + 1 / 6, rel=1e-12)             # x (x^2 + y^2)
    assert np.array_equal(np.concatenate(seen), np.arange(len(mesh.triangles)))


def test_a_parallel_flow_has_no_inertia():
    mesh = square()
    y = at_nodes(mesh)[:, 1]
    assert flow_inertia(mesh, np.column_stack([y * (1 - y), 0 * y])) == pytest.approx((0.0, 0.0), abs=1e-15)


def test_the_cube(monkeypatch):
    corners = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], dtype=float)
    tets = [[0, 4, 6, 7], [0, 4, 5, 7], [0, 2, 6, 7], [0, 2, 3, 7], [0, 1, 5, 7], [0, 1, 3, 7]]
    mesh = QuadraticMesh3D(Mesh3D(corners, np.array(tets)))
    u = np.asarray(mesh.nodes)
    assert flow_inertia(mesh, u) == pytest.approx((1.0, 1.0), rel=1e-12)
    from galerkin import _flow_inertia
    monkeypatch.setattr(_flow_inertia, "_CHUNK", 4)                                              # in two blocks
    assert flow_inertia(mesh, u, lambda cells, points: points[..., 2]) == pytest.approx((1 / 4 + 1 / 3,) * 2, rel=1e-12)


def test_the_p2_numbering_is_read_from_the_solves_edges_and_built_again_when_they_do_not_fit():
    """``_cells`` reads the dofs from the edges a solve gives (sorted, once each, as ``space`` makes them) instead of
    building them again: the same integers. Edges of another mesh, unsorted or missing ones fall back to ``space``."""
    import numpy as np

    from galerkin import _flow_inertia as fi
    from galerkin._p2_geometry import space
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(2.0, 1.0, 7, 5)
    reference = space(mesh).cells
    edges = space(mesh).edges
    assert np.array_equal(fi._cells(mesh, edges), reference)
    assert np.array_equal(fi._cells(mesh, None), reference)
    for wrong in (edges[::-1], edges[:-1], space(rectangle_mesh(2.0, 1.0, 6, 5)).edges):
        assert np.array_equal(fi._cells(mesh, wrong), reference)
