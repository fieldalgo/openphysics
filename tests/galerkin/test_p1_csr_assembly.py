# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P1 assembly straight into CSR against the COO route it replaces.

Written with the change (2026-12-18). The P1 scalar stiffness and mass (``assembly3d``) and the P1
elastic stiffness (``_elasticity3d.stiffness_matrix``) now build the CSR pattern from the tetrahedra's
edges and add the element matrices of one chunk of tetrahedra at a time into it (``core.p1csr``) above
``p1csr.COO_UP_TO`` tetrahedra (lowered to 0 here; up to it the COO route runs, bit for bit, as
``test_core_forms`` checks). The checks:

- each matrix has the pattern, index type and matrix type of the COO route it replaces (the code before
  the change, written again below) and its values within 1e-14 of that route's largest entry, with a
  scalar, a per-tetrahedron and a per-tetrahedron tensor coefficient, on box meshes, a perturbed and
  renumbered box and a geodesic shell mesh, with chunks of 97 tetrahedra so that several chunks run;
- the edge list of ``p1csr.edges`` has the connected components of the six edges of every tetrahedron.
"""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from galerkin import _elasticity3d
from galerkin.assembly3d import assemble_mass_3d, assemble_stiffness_3d
from galerkin.core import forms, kernels, p1csr
from galerkin.mesh3d import Mesh3D, box_mesh

RNG = np.random.default_rng(20261218)


def _perturbed():
    """A 6x5x4 box with jittered nodes, renumbered nodes, reordered tetrahedra and permuted vertices."""
    box = box_mesh(1.0, 1.3, 0.7, 6, 5, 4)
    rng = np.random.default_rng(7)
    nodes = box.nodes + rng.uniform(-0.03, 0.03, box.nodes.shape)
    order = rng.permutation(box.num_nodes)
    new = np.empty(box.num_nodes, dtype=int)
    new[order] = np.arange(box.num_nodes)
    tets = new[box.tets][rng.permutation(box.num_tets)]
    tets = np.take_along_axis(tets, np.argsort(rng.random(tets.shape), axis=1), axis=1)
    return Mesh3D(nodes[order], tets)


def _shell():
    from open3d_meshes import shell_mesh
    return shell_mesh([1.0, 1.6, 2.4], 3, ["in", "out"])[0]


MESHES = {
    "box 4": lambda: box_mesh(1.0, 1.0, 1.0, 4, 4, 4),
    "box 12x6x4": lambda: box_mesh(2.0, 1.0, 0.5, 12, 6, 4),
    "perturbed box": _perturbed,
    "geodesic shell": _shell,
}


@pytest.fixture(params=[97, None], ids=["chunk 97", "default chunk"])
def chunk(request, monkeypatch):
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)            # the chunked route at every size
    if request.param is not None:
        monkeypatch.setattr(p1csr, "CHUNK", request.param)
    return request.param


def _same_matrix(ours, theirs):
    assert type(ours) is type(theirs)
    assert ours.shape == theirs.shape
    assert ours.indices.dtype == theirs.indices.dtype and ours.indptr.dtype == theirs.indptr.dtype
    theirs.sort_indices()
    assert np.array_equal(ours.indptr, theirs.indptr) and np.array_equal(ours.indices, theirs.indices)
    assert ours.has_sorted_indices
    scale = np.max(np.abs(theirs.data))
    assert np.max(np.abs(ours.data - theirs.data)) <= 1e-14 * scale


def _coo_scalar(mesh, kernel, coefficient):
    """The route before the change: COO of every element entry, summed by SciPy."""
    t = mesh.tets
    return forms.matrix(t, t, kernel(mesh, coefficient), (mesh.num_nodes,) * 2).to_scipy()


def _coo_elastic(mesh, gradients, volumes, shear, lame):
    """``_elasticity3d.stiffness_matrix`` before the change."""
    direct = np.einsum("tai,tbj->taibj", gradients, gradients)
    swapped = direct.transpose(0, 1, 4, 3, 2)
    dot = np.einsum("tai,tbi->tab", gradients, gradients)
    identity = np.eye(3)
    blocks = ((lame * volumes)[:, None, None, None, None] * direct
              + (shear * volumes)[:, None, None, None, None]
              * (swapped + dot[:, :, None, :, None] * identity[None, :, None, :]))
    indices = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    return sp.coo_matrix((blocks.ravel(), (np.repeat(indices, 12, axis=1).ravel(),
                                           np.tile(indices, (1, 12)).ravel())),
                         shape=(3 * mesh.num_nodes, 3 * mesh.num_nodes)).tocsr()


def _coefficients(count):
    a = RNG.normal(size=(count, 3, 3))
    return {"scalar": 2.5, "per tetrahedron": RNG.uniform(0.5, 4.0, count),
            "tensor": np.einsum("tij,tkj->tik", a, a) + np.eye(3)}


@pytest.mark.parametrize("name", MESHES)
def test_scalar_stiffness_and_mass_match_the_coo_route(name, chunk):
    mesh = MESHES[name]()
    for label, value in _coefficients(mesh.num_tets).items():
        _same_matrix(assemble_stiffness_3d(mesh, value), _coo_scalar(mesh, kernels.tet_stiffness, value))
        if label != "tensor":
            _same_matrix(assemble_mass_3d(mesh, value), _coo_scalar(mesh, kernels.tet_mass, value))


@pytest.mark.parametrize("name", MESHES)
def test_elastic_stiffness_matches_the_coo_route(name, chunk):
    mesh = MESHES[name]()
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    shear = RNG.uniform(1e9, 3e9, mesh.num_tets)
    lame = RNG.uniform(0.5e9, 4e9, mesh.num_tets)
    _same_matrix(_elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame),
                 _coo_elastic(mesh, gradients, volumes, shear, lame))


def test_unused_nodes_have_empty_rows(monkeypatch):
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)
    mesh = Mesh3D([[9, 9, 9], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [8, 8, 8]], [[1, 2, 3, 4]])
    _same_matrix(assemble_stiffness_3d(mesh, 1.0), _coo_scalar(mesh, kernels.tet_stiffness, 1.0))
    g, v = _elasticity3d.element_geometry(mesh)
    _same_matrix(_elasticity3d.stiffness_matrix(mesh, g, v, np.ones(1), np.ones(1)),
                 _coo_elastic(mesh, g, v, np.ones(1), np.ones(1)))


def test_the_scalar_index_type_follows_the_coo_route_rule(monkeypatch):
    """64-bit indices when the COO list would not fit 32 bits (limit lowered here), as ``to_scipy`` decides.

    The elastic ``csr_matrix`` narrows its indices itself when their values fit, as the COO route's did."""
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)
    monkeypatch.setattr(p1csr, "_INT32_MAX", 16 * mesh.num_tets - 1)
    scalar = assemble_stiffness_3d(mesh, 1.0)
    assert scalar.indices.dtype == np.int64 and scalar.indptr.dtype == np.int64


def test_a_coefficient_of_the_wrong_length_is_refused(monkeypatch):
    monkeypatch.setattr(p1csr, "COO_UP_TO", 0)
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    with pytest.raises(ValueError):
        assemble_stiffness_3d(mesh, np.ones(mesh.num_tets - 1))


def test_the_coo_route_runs_up_to_the_threshold(monkeypatch):
    """At most ``COO_UP_TO`` tetrahedra: the matrices of before, bit for bit; one more: the chunked route."""
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    eps = RNG.uniform(1.0, 2.0, mesh.num_tets)
    expected = _coo_scalar(mesh, kernels.tet_stiffness, eps)
    calls = []

    def counting(*args, **kwargs):
        calls.append(1)
        return _scalar_csr(*args, **kwargs)
    monkeypatch.setattr(p1csr, "scalar_csr", counting)
    monkeypatch.setattr(p1csr, "COO_UP_TO", mesh.num_tets)
    got = assemble_stiffness_3d(mesh, eps)
    assert not calls and np.array_equal(got.data, expected.data)
    monkeypatch.setattr(p1csr, "COO_UP_TO", mesh.num_tets - 1)
    _same_matrix(assemble_stiffness_3d(mesh, eps), expected)
    assert calls


_scalar_csr = p1csr.scalar_csr


@pytest.mark.parametrize("name", MESHES)
def test_the_edge_list_has_the_components_of_the_tetrahedron_edges(name):
    mesh = MESHES[name]()
    n = mesh.num_nodes
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    full = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    edges = p1csr.edges(mesh.tets, n)
    short = sp.coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(n, n))
    a, b = connected_components(full, directed=False), connected_components(short, directed=False)
    assert a[0] == b[0] and np.array_equal(a[1], b[1])
    assert len(edges) == len(np.unique(np.sort(pairs, axis=1), axis=0))
