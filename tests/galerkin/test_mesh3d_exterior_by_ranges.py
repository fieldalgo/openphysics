# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``Mesh3D``'s exterior faces by ranges of the smallest node, and its geometry by chunks, against the code before.

Written with the change (2026-12-18). ``boundary_faces()`` and ``outward_boundary_faces()`` no longer list
every face as (4T, 3) rows: they take the faces of a range of smallest nodes at a time and sort one int64
key per face, a range narrow enough for the key to fit at any node count. ``box_mesh`` fills its
tetrahedra in place, and the orientation, the volumes and ``core.tets.tet_gradients`` run a chunk of
tetrahedra at a time. The checks: on box meshes, a perturbed, renumbered and partly inverted box and a
geodesic shell, the oriented tetrahedra, every face table, the box's tags and node sets, the volumes and
the gradients equal those of the code before the change (written again below), value and dtype, with
the default chunks and with small chunks and many ranges; and a mesh above 2,097,151 nodes, where
``N**3`` overflows an int64, gives the faces of the row sort.
"""
from itertools import permutations

import numpy as np
import pytest

import galerkin.core.tets as tets_module
import galerkin.mesh3d as mesh3d
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh


def _box_before(lx, ly, lz, nx, ny, nz):
    """``box_mesh``'s nodes, tetrahedra and node sets before the change (oriented as Mesh3D does)."""
    x, y, z = np.linspace(0.0, lx, nx + 1), np.linspace(0.0, ly, ny + 1), np.linspace(0.0, lz, nz + 1)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    tets = []
    for order in permutations(range(3)):
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        tets.append(np.stack([nid(I + d[0], J + d[1], K + d[2]) for d in step], axis=1))
    i, j, k = np.arange(nx + 1), np.arange(ny + 1), np.arange(nz + 1)
    JJ, KK = (a.ravel() for a in np.meshgrid(j, k, indexing="ij"))
    II, KK2 = (a.ravel() for a in np.meshgrid(i, k, indexing="ij"))
    II2, JJ2 = (a.ravel() for a in np.meshgrid(i, j, indexing="ij"))
    sets = {"x0": nid(0, JJ, KK), "x1": nid(nx, JJ, KK), "y0": nid(II, 0, KK2), "y1": nid(II, ny, KK2),
            "z0": nid(II2, JJ2, 0), "z1": nid(II2, JJ2, nz)}
    return nodes, _oriented(nodes, np.concatenate(tets)), sets


def _edge_matrix(nodes, tets):
    p = nodes[tets]
    return np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]], axis=1)


def _oriented(nodes, tets):
    tets = np.array(tets, dtype=int)
    flipped = np.linalg.det(_edge_matrix(nodes, tets)) < 0.0
    tets[flipped] = tets[flipped][:, [0, 1, 3, 2]]
    return tets


def _faces_before(tets):
    """faces(), boundary_faces() and outward_boundary_faces() by the row sort of every face."""
    f = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 2, 3]], tets[:, [0, 1, 3]], tets[:, [0, 1, 2]]])
    uniq, count = np.unique(np.sort(f, axis=1), axis=0, return_counts=True)
    g = tets[:, OUTWARD_FACES].reshape(-1, 3)
    _, first, n = np.unique(np.sort(g, axis=1), axis=0, return_index=True, return_counts=True)
    return uniq, count, uniq[count == 1], g[first[n == 1]]


def _gradients_before(nodes, tets):
    E = _edge_matrix(nodes, tets)
    vol = np.abs(np.linalg.det(E)) / 6.0
    grads = np.empty((len(tets), 4, 3))
    grads[:, 1:, :] = np.transpose(np.linalg.inv(E), (0, 2, 1))
    grads[:, 0, :] = -grads[:, 1:, :].sum(axis=1)
    return grads, vol


def _perturbed():
    """A 6x5x4 box with jittered nodes, renumbered nodes, reordered tetrahedra and permuted vertices
    (half of them inverted)."""
    box = box_mesh(1.0, 1.3, 0.7, 6, 5, 4)
    rng = np.random.default_rng(7)
    nodes = box.nodes + rng.uniform(-0.03, 0.03, box.nodes.shape)
    order = rng.permutation(box.num_nodes)
    new = np.empty(box.num_nodes, dtype=int)
    new[order] = np.arange(box.num_nodes)
    tets = new[box.tets][rng.permutation(box.num_tets)]
    tets = np.take_along_axis(tets, np.argsort(rng.random(tets.shape), axis=1), axis=1)
    return nodes[order], tets


def _shell():
    from open3d_meshes import shell_mesh
    mesh = shell_mesh([1.0, 1.6, 2.4], 3, ["in", "out"])[0]
    return mesh.nodes, mesh.tets


MESHES = {"perturbed box": _perturbed, "geodesic shell": _shell}
BOXES = {"box 1x1x1": (1.0, 1.0, 1.0, 1, 1, 1), "box 5x4x3": (1.0, 2.0, 0.5, 5, 4, 3),
         "box 9x7x8": (3.0, 1.0, 0.2, 9, 7, 8)}


@pytest.fixture(params=["default", "small"])
def chunks(request, monkeypatch):
    if request.param == "small":
        monkeypatch.setattr(mesh3d, "_CHUNK", 61)
        monkeypatch.setattr(mesh3d, "_BUCKET_FACES", 700)
        monkeypatch.setattr(tets_module, "_CHUNK", 37)
    return request.param


def _same(got, expected):
    assert got.dtype == expected.dtype and got.shape == expected.shape
    assert np.array_equal(got, expected)


def _check(mesh, nodes, tets):
    _same(mesh.tets, tets)
    uniq, count, boundary, outward = _faces_before(tets)
    _same(mesh.boundary_faces(), boundary)
    _same(mesh.outward_boundary_faces(), outward)
    _same(mesh.boundary_nodes(), np.unique(boundary))
    got_uniq, got_count = mesh.faces()
    _same(got_uniq, uniq)
    _same(got_count, count)
    _same(mesh.boundary_faces(), boundary)               # after faces() as before it
    grads, vol = _gradients_before(nodes, tets)
    _same(mesh.volumes(), vol)
    got_grads, got_vol = tets_module.tet_gradients(mesh)
    _same(got_grads, grads)
    _same(got_vol, vol)


@pytest.mark.parametrize("name", MESHES)
def test_meshes_match_the_code_before(name, chunks):
    nodes, tets = MESHES[name]()
    _check(Mesh3D(nodes, tets.copy()), nodes, _oriented(nodes, tets))


@pytest.mark.parametrize("name", BOXES)
def test_boxes_match_the_code_before(name, chunks):
    nodes, tets, sets = _box_before(*BOXES[name])
    mesh = box_mesh(*BOXES[name])
    _same(mesh.nodes, nodes)
    _check(mesh, nodes, tets)
    assert set(mesh.boundary) == set(sets)
    _, _, _, outward = _faces_before(tets)
    for tag, members in sets.items():
        _same(mesh.boundary[tag], members)
        _same(mesh.tagged_faces[tag], outward[np.isin(outward, members).all(axis=1)])
    assert not mesh.validate()


def test_faces_above_the_int64_key_limit_match_the_row_sort():
    """Above 2,097,151 nodes N**3 overflows an int64; the ranges keep each key below 2**63."""
    n = 3_000_000
    tets = np.array([[0, 1, n - 2, n - 1], [1, n - 3, n - 2, n - 1], [n - 4, n - 3, n - 2, n - 1]])
    nodes = np.zeros((n, 3))
    mesh = Mesh3D.__new__(Mesh3D)            # the face passes only: no geometry for three million nodes
    mesh.nodes, mesh.tets, mesh._faces, mesh._boundary_faces = nodes, tets, None, None
    assert n ** 3 >= 2 ** 63
    _, _, boundary, outward = _faces_before(tets)
    _same(mesh.boundary_faces(), boundary)
    _same(mesh.outward_boundary_faces(), outward)


def test_public_index_arrays_stay_int64():
    """The chunked passes narrow nothing public: ``tets``, ``faces()``, ``boundary_faces()``,
    ``outward_boundary_faces()``, ``boundary_nodes()`` and ``box_mesh``'s ``tagged_faces`` and ``boundary``
    are int64 (int32 index arithmetic with a Python int wraps silently under NumPy 2's promotion)."""
    for mesh in (box_mesh(1.0, 1.0, 1.0, 3, 2, 2), Mesh3D(*_perturbed())):
        arrays = {"tets": mesh.tets, "faces": mesh.faces()[0], "boundary_faces": mesh.boundary_faces(),
                  "outward_boundary_faces": mesh.outward_boundary_faces(), "boundary_nodes": mesh.boundary_nodes()}
        arrays.update({f"tagged_faces[{k}]": v for k, v in mesh.tagged_faces.items()})
        arrays.update({f"boundary[{k}]": v for k, v in mesh.boundary.items()})
        for name, array in arrays.items():
            assert array.dtype == np.int64, name
