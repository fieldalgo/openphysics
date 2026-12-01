# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``Mesh3D`` face tables: sorting one integer key per face gives the arrays the row sort gave.

Registered before the change (2026-11-29). ``Mesh3D.faces`` and ``outward_boundary_faces``
sorted the (4T, 3) face rows with ``np.unique(axis=0)``; they now sort one int64 key per face,
``(a N + b) N + c`` for a sorted triple ``a <= b <= c`` of a mesh with ``N`` nodes, which orders
the faces the same way. The checks:

- on structured, shuffled, renumbered and degenerate meshes, ``faces()`` (both arrays),
  ``boundary_faces()``, ``boundary_nodes()`` and ``outward_boundary_faces()`` equal the row
  sort's arrays (``np.array_equal``) with the same dtype and shape;
- when ``N**3`` does not fit an int64 key, or a node index lies outside ``[0, N)``, the row
  sort itself runs (checked by lowering the limit, and on a mesh with an index out of range).
"""
import numpy as np
import pytest

import galerkin.mesh3d as mesh3d
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh


def _reference(mesh):
    """The arrays of the row sort (the implementation before this change)."""
    t = mesh.tets
    f = np.concatenate([t[:, [1, 2, 3]], t[:, [0, 2, 3]], t[:, [0, 1, 3]], t[:, [0, 1, 2]]])
    uniq, count = np.unique(np.sort(f, axis=1), axis=0, return_counts=True)
    boundary = uniq[count == 1]
    g = t[:, OUTWARD_FACES].reshape(-1, 3)
    _, first, n = np.unique(np.sort(g, axis=1), axis=0, return_index=True, return_counts=True)
    return {"faces": uniq, "counts": count, "boundary_faces": boundary,
            "boundary_nodes": np.unique(boundary), "outward_boundary_faces": g[first[n == 1]]}


def _current(mesh):
    uniq, count = mesh.faces()
    return {"faces": uniq, "counts": count, "boundary_faces": mesh.boundary_faces(),
            "boundary_nodes": mesh.boundary_nodes(), "outward_boundary_faces": mesh.outward_boundary_faces()}


def _same(mesh):
    expected, got = _reference(mesh), _current(mesh)
    for name, array in expected.items():
        assert got[name].dtype == array.dtype, name
        assert got[name].shape == array.shape, name
        assert np.array_equal(got[name], array), name


def _shuffled(mesh, seed):
    """The same solid with the nodes renumbered, the tetrahedra reordered and each one's vertices permuted."""
    rng = np.random.default_rng(seed)
    order = rng.permutation(mesh.num_nodes)
    new_index = np.empty(mesh.num_nodes, dtype=int)
    new_index[order] = np.arange(mesh.num_nodes)
    tets = new_index[mesh.tets][rng.permutation(mesh.num_tets)]
    tets = np.take_along_axis(tets, np.argsort(rng.random(tets.shape), axis=1), axis=1)
    return Mesh3D(mesh.nodes[order], tets)


MESHES = {
    "one tetrahedron": lambda: Mesh3D([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 2, 3]]),
    "two tetrahedra sharing a face": lambda: Mesh3D([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
                                                    [[0, 1, 2, 3], [1, 2, 3, 4]]),
    "two separate tetrahedra": lambda: Mesh3D([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                                               [5, 0, 0], [6, 0, 0], [5, 1, 0], [5, 0, 1]],
                                              [[0, 1, 2, 3], [4, 5, 6, 7]]),
    "unused nodes": lambda: Mesh3D([[9, 9, 9], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [8, 8, 8]], [[1, 2, 3, 4]]),
    "box 1x1x1": lambda: box_mesh(1.0, 1.0, 1.0, 1, 1, 1),
    "box 3x2x4": lambda: box_mesh(1.0, 2.0, 0.5, 3, 2, 4),
    "box 7x7x7": lambda: box_mesh(1.0, 1.0, 1.0, 7, 7, 7),
    "box 12x9x5": lambda: box_mesh(3.0, 1.0, 0.2, 12, 9, 5),
}


@pytest.mark.parametrize("name", MESHES)
def test_the_face_tables_equal_the_row_sort(name):
    _same(MESHES[name]())


@pytest.mark.parametrize("seed", range(6))
def test_the_face_tables_equal_the_row_sort_after_renumbering(seed):
    _same(_shuffled(box_mesh(1.0, 2.0, 3.0, 5, 4, 6), seed))


def test_a_mesh_without_tetrahedra_has_empty_tables():
    _same(Mesh3D(np.zeros((3, 3)), np.zeros((0, 4), dtype=int)))


def test_a_mesh_without_nodes_has_empty_tables():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _same(Mesh3D(np.zeros((0, 3)), np.zeros((0, 4), dtype=int)))


def test_the_row_sort_runs_when_the_key_does_not_fit(monkeypatch):
    mesh = _shuffled(box_mesh(1.0, 1.0, 1.0, 4, 4, 4), 3)
    assert mesh3d._face_keys(np.sort(mesh.tets[:, :3], axis=1), mesh.num_nodes) is not None
    monkeypatch.setattr(mesh3d, "_KEY_LIMIT", mesh.num_nodes ** 3)          # N**3 < limit fails
    assert mesh3d._face_keys(np.sort(mesh.tets[:, :3], axis=1), mesh.num_nodes) is None
    _same(mesh)


def test_the_largest_key_that_fits_is_exact():
    n = 2_097_151                                    # the largest N with N**3 < 2**63
    assert n ** 3 < mesh3d._KEY_LIMIT <= (n + 1) ** 3
    faces = np.array([[n - 3, n - 2, n - 1], [0, 0, n - 1], [n - 1, n - 1, n - 1], [0, 0, 0]])
    keys = mesh3d._face_keys(faces, n)
    assert keys.dtype == np.int64
    assert [int(k) for k in keys] == [(int(a) * n + int(b)) * n + int(c) for a, b, c in faces]
    assert np.array_equal(mesh3d._faces_of_keys(keys, n, faces.dtype), faces)
    assert mesh3d._face_keys(faces, n + 1) is None


def test_the_row_sort_runs_for_a_node_index_out_of_range():
    """An invalid mesh (``validate`` reports it) keeps the face tables it had."""
    mesh = Mesh3D([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 2, 3]])
    for bad in (7, -2):
        mesh.tets = np.array([[0, 1, 2, bad]])
        mesh._faces = None
        assert mesh3d._face_keys(np.sort(mesh.tets[:, 1:], axis=1), mesh.num_nodes) is None
        _same(mesh)
