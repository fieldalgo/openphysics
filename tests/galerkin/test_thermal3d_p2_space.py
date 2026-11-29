# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2, 10-node) tetrahedra for 3D heat: the space and the element matrices (slice 1).

The space is ``galerkin.QuadraticMesh3D``, the one ten-node numbering in galerkin; heat uses its
public surface only (``.tets``, ``.edges``, ``.nodes``, ``.lift_faces``, ``.linear_mesh``,
``.num_nodes``). ``galerkin._thermal3d_p2`` (internal) holds the scalar element matrices. Nodes are
the mesh nodes (0..N-1) followed by one per mesh edge at its midpoint (N..N+E-1), the edges sorted
by their endpoint pair. A tetrahedron lists its four vertices, then its edges (0 1), (1 2), (2 0),
(0 3), (1 3), (2 3); a face lists its three vertices, then (0 1), (1 2), (2 0).

Pre-registered (coordinator decision 2026-11-29, before the implementation). No solver here.

- S1, the numbering heat relies on: E equals the number of distinct vertex pairs of the tetrahedra;
  the edges are sorted by endpoint pair (``edge_nodes`` looks pairs up by that order, in either node
  order); every tetrahedron's six edge nodes are the edges of exactly its vertex pairs in the stated
  order and sit at their midpoints; the first N nodes are the mesh's.
- S2, basis: the ten functions are 1 at their own node and 0 at the other nine (1e-14); they sum to
  1 and their gradients to 0 at random points (1e-13).
- S3, stiffness: for quadratic polynomials p and q, p^T K q equals the exact integral of
  grad p . grad q over the box, on a distorted mesh, within 1e-12 relative; K is symmetric and
  annihilates constants (1e-12 of its largest entry).
- S4, load: for a quadratic polynomial p, the load vector dotted with p's dof values equals the
  exact integral of p over the box within 1e-12 relative; the element load is V (-1/20 at each
  vertex, 1/5 at each edge).
- S5, faces: a lifted face lists the edge nodes of its three vertex pairs in the stated order and
  keeps its winding; a triple that holds a pair that is no mesh edge is refused, in
  ``QuadraticMesh3D.lift_faces``'s words.
- S6, the prescribed-temperature rule is not ``QuadraticMesh3D.boundary``: for a node-only boundary
  set on a line, that class promotes the mid-edge nodes between the line's nodes into the set, and
  heat's rule leaves them free (an edge node is fixed only as an edge of an exterior triangle with
  three prescribed vertices). Pinned so that the two are not merged later.
"""
import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin import _thermal3d_p2 as p2

LENGTHS = (1.0, 0.8, 0.6)
LOCAL_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def distorted(n=3, seed=0, amount=0.2):
    """A Kuhn box mesh whose interior nodes are moved by up to ``amount`` of a cell (the box is kept)."""
    base = box_mesh(*LENGTHS, n, n, n)
    nodes = base.nodes.copy()
    rng = np.random.default_rng(seed)
    interior = np.all((nodes > 1e-12) & (nodes < np.array(LENGTHS) - 1e-12), axis=1)
    nodes[interior] += amount * (rng.random((interior.sum(), 3)) - 0.5) * np.array(LENGTHS) / n
    mesh = Mesh3D(nodes, base.tets, base.boundary, regions=base.regions, region_names=base.region_names)
    mesh.tagged_faces = base.tagged_faces
    return mesh


def box_integral(coefficients):
    """The exact integral over the box of sum c x^a y^b z^c, from {(a, b, c): coefficient}."""
    return sum(c * np.prod([length ** (e + 1) / (e + 1) for length, e in zip(LENGTHS, powers)])
               for powers, c in coefficients.items())


def poly(coefficients):
    def value(points):
        return sum(c * np.prod(points ** np.array(powers), axis=1) for powers, c in coefficients.items())
    return value


def product(a, b):
    out = {}
    for pa, ca in a.items():
        for pb, cb in b.items():
            key = tuple(x + y for x, y in zip(pa, pb))
            out[key] = out.get(key, 0.0) + ca * cb
    return out


def derivative(a, axis):
    out = {}
    for powers, c in a.items():
        if powers[axis]:
            key = tuple(e - (i == axis) for i, e in enumerate(powers))
            out[key] = out.get(key, 0.0) + c * powers[axis]
    return out


P = {(2, 0, 0): 1.0, (0, 1, 1): -2.0, (1, 0, 0): 0.5, (0, 0, 0): 3.0, (0, 0, 2): 0.7}
Q = {(0, 2, 0): 1.5, (1, 0, 1): 1.0, (0, 1, 0): -1.0, (1, 1, 0): 0.4, (0, 0, 0): -2.0}


def assemble(mesh, space):
    import scipy.sparse as sp
    local = p2.unit_stiffness(mesh)
    rows = np.repeat(space.tets, 10, axis=1).ravel()
    cols = np.tile(space.tets, (1, 10)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(space.num_nodes, space.num_nodes)).tocsr()


def test_s1_numbering():
    mesh = distorted()
    space = QuadraticMesh3D(mesh)
    pairs = {tuple(sorted((int(t[i]), int(t[j])))) for t in mesh.tets for i, j in LOCAL_EDGES}
    assert space.linear_mesh.num_nodes == mesh.num_nodes and space.num_nodes == mesh.num_nodes + len(pairs)
    assert [tuple(e) for e in space.edges.tolist()] == sorted(pairs)           # sorted by endpoint pair
    assert space.tets.shape == (mesh.num_tets, 10) and np.array_equal(space.tets[:, :4], mesh.tets)
    for t, cell in zip(mesh.tets, space.tets):
        for k, (i, j) in enumerate(LOCAL_EDGES):
            edge = space.edges[cell[4 + k] - space.linear_mesh.num_nodes]
            assert tuple(edge) == tuple(sorted((int(t[i]), int(t[j]))))
    points = space.nodes
    assert np.array_equal(points[:space.linear_mesh.num_nodes], mesh.nodes)
    assert np.allclose(points[space.linear_mesh.num_nodes:], mesh.nodes[space.edges].mean(axis=1), rtol=0, atol=1e-15)
    # the pair lookup heat builds from the public edges, in either node order
    pairs = space.edges[::7]
    want = space.linear_mesh.num_nodes + np.arange(len(space.edges))[::7]
    assert np.array_equal(p2.edge_nodes(space, pairs), want)
    assert np.array_equal(p2.edge_nodes(space, pairs[:, ::-1]), want)
    with pytest.raises(ValueError, match="not an edge of the mesh"):
        p2.edge_nodes(space, [0, mesh.num_nodes - 1])


def test_s2_basis_is_nodal_and_a_partition_of_unity():
    nodes = np.vstack([np.eye(4), [[0.5 if k in pair else 0.0 for k in range(4)] for pair in LOCAL_EDGES]])
    assert np.abs(p2.basis(nodes) - np.eye(10)).max() <= 1e-14
    rng = np.random.default_rng(1)
    bary = rng.random((20, 4))
    bary /= bary.sum(axis=1, keepdims=True)
    assert np.abs(p2.basis(bary).sum(axis=1) - 1).max() <= 1e-13
    mesh = distorted()
    from galerkin.core.tets import tet_gradients
    gradients = p2.basis_gradients(tet_gradients(mesh)[0], bary)
    assert gradients.shape == (mesh.num_tets, 20, 10, 3)
    scale = np.abs(gradients).max()
    assert np.abs(gradients.sum(axis=2)).max() <= 1e-13 * scale


def test_s3_stiffness_is_exact_for_quadratics():
    mesh = distorted()
    space = QuadraticMesh3D(mesh)
    K = assemble(mesh, space)
    points = space.nodes
    p, q = poly(P)(points), poly(Q)(points)
    exact = sum(box_integral(product(derivative(P, a), derivative(Q, a))) for a in range(3))
    assert abs(p @ (K @ q) - exact) <= 1e-12 * abs(exact)
    exact_pp = sum(box_integral(product(derivative(P, a), derivative(P, a))) for a in range(3))
    assert abs(p @ (K @ p) - exact_pp) <= 1e-12 * exact_pp
    largest = abs(K).max()
    assert abs(K - K.T).max() <= 1e-12 * largest
    assert np.abs(K @ np.ones(space.num_nodes)).max() <= 1e-12 * largest


def test_s4_load_is_exact_for_quadratics():
    mesh = distorted()
    space = QuadraticMesh3D(mesh)
    local = p2.unit_load(mesh)
    assert local.shape == (mesh.num_tets, 10)
    assert np.allclose(local, mesh.volumes()[:, None] * np.repeat([-1 / 20, 1 / 5], [4, 6]), rtol=1e-13, atol=0)
    load = np.zeros(space.num_nodes)
    np.add.at(load, space.tets, local)
    points = space.nodes
    for coefficients in (P, Q, {(0, 0, 0): 1.0}):
        exact = box_integral(coefficients)
        assert abs(load @ poly(coefficients)(points) - exact) <= 1e-12 * abs(exact)


def test_s5_faces_are_lifted_with_their_edges():
    mesh = distorted()
    space = QuadraticMesh3D(mesh)
    faces = mesh.tagged_faces["z1"]
    lifted = space.lift_faces(faces)
    assert lifted.shape == (len(faces), 6) and np.array_equal(lifted[:, :3], faces)
    for face, row in zip(faces, lifted):
        for k, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
            edge = space.edges[row[3 + k] - space.linear_mesh.num_nodes]
            assert tuple(edge) == tuple(sorted((int(face[i]), int(face[j]))))
    far = np.array([[0, 1, mesh.num_nodes - 1]])        # opposite corners: no such edge
    with pytest.raises(ValueError, match="a face edge does not belong to the linear mesh"):
        space.lift_faces(far)


def test_s6_the_prescribed_rule_is_not_the_space_s_boundary_set():
    base = box_mesh(*LENGTHS, 3, 3, 3)
    line = np.flatnonzero((base.nodes[:, 0] == 0) & (base.nodes[:, 2] == 0))
    mesh = Mesh3D(base.nodes, base.tets, {"line": line}, regions=base.regions, region_names=base.region_names)
    space = QuadraticMesh3D(mesh)                       # a node-only boundary: no tagged faces
    n = mesh.num_nodes
    promoted = space.boundary["line"]
    assert np.array_equal(promoted[promoted < n], line) and (promoted >= n).sum() == len(line) - 1
    fixed = p2.prescribed_dofs(space, mesh.boundary_faces(), {int(i): 300.0 for i in line})
    assert sorted(fixed) == sorted(int(i) for i in line)            # heat fixes the line's nodes only
