# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Continuous Lagrange P1/P2 elements on straight-sided triangles and tetrahedra.

Package-private, consistent units: the reference bases, quadrature rules, DOF tables and
boundary facets behind ``galerkin.weak_form``. Everything here is NumPy and static (the mesh
geometry); coefficients are evaluated by the caller.

Numbering. P1 DOFs are the mesh nodes. P2 DOFs are the mesh nodes, then one per unique mesh
edge in the order of its sorted node pair (``np.unique`` of the sorted pairs), as
``galerkin._p2_geometry.space`` and ``galerkin.QuadraticMesh3D`` number them. Local edges:
(0, 1), (1, 2), (2, 0) on a triangle; (0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3) on a
tetrahedron. The P2 basis is ``l_i (2 l_i - 1)`` at a vertex and ``4 l_i l_j`` on an edge
(``l`` the barycentric coordinates).
"""
import numpy as np

from .core.kernels import triangle_gradients
from .core.quadrature import triangle_product_rule, triangle_symmetric_rule
from .core.tets import tet_gradients
from .mesh import Mesh
from .mesh3d import Mesh3D

TRI_EDGES = ((0, 1), (1, 2), (2, 0))
TET_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


# -- quadrature (barycentric points, weights summing to 1) -------------------------------------

def _tri_rule(degree):
    """The cheapest triangle rule here that is exact to ``degree`` (at most 6)."""
    if degree <= 1:
        return np.full((1, 3), 1.0 / 3.0), np.ones(1)
    if degree <= 2:
        a, b = 2.0 / 3.0, 1.0 / 6.0
        return np.array([[a, b, b], [b, a, b], [b, b, a]]), np.full(3, 1.0 / 3.0)
    if degree <= 4:
        return triangle_symmetric_rule(4)
    if degree <= 6:
        return triangle_symmetric_rule(6)
    raise ValueError("no triangle rule above degree 6 here")


def collapsed_tet_rule(n):
    """Gauss–Legendre product rule of ``n`` points per direction collapsed onto the tetrahedron.

    x = a (1 - b)(1 - c), y = b (1 - c), z = c with Jacobian (1 - b)(1 - c)^2; exact for
    polynomials of degree 2 n - 3. Barycentric points (n^3, 4), weights summing to 1.
    """
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    a, b, c = np.meshgrid(g, g, g, indexing="ij")
    wa, wb, wc = np.meshgrid(w, w, w, indexing="ij")
    x, y, z = a * (1 - b) * (1 - c), b * (1 - c), c
    weights = 6.0 * (wa * wb * wc * (1 - b) * (1 - c) ** 2).ravel()
    bary = np.stack([1 - x - y - z, x, y, z], axis=-1).reshape(-1, 4)
    return bary, weights


def _tet_rule(degree):
    """The cheapest tetrahedron rule here that is exact to ``degree`` (at most 5)."""
    if degree <= 1:
        return np.full((1, 4), 0.25), np.ones(1)
    if degree <= 2:
        a, b = 0.5854101966249685, 0.1381966011250105
        bary = np.full((4, 4), b)
        np.fill_diagonal(bary, a)
        return bary, np.full(4, 0.25)
    if degree <= 5:
        return collapsed_tet_rule(4)
    raise ValueError("no tetrahedron rule above degree 5 here")


#: the highest degree of the cell rules, used for coefficients that vary inside a cell
MAX_DEGREE = {2: 6, 3: 5}


def cell_rule(dim, degree):
    return _tri_rule(degree) if dim == 2 else _tet_rule(degree)


def error_rule(dim):
    """A rule of higher degree than every assembly rule, for error norms: the 6x6 Gauss–Duffy
    triangle rule (``core.quadrature.triangle_product_rule``) or the 5x5x5 collapsed tetrahedron rule."""
    return triangle_product_rule() if dim == 2 else collapsed_tet_rule(5)


def facet_rule(dim):
    """Rule on a boundary facet: 4-point Gauss–Legendre on an edge (2D, degree 7), the
    12-point Dunavant rule on a face (3D, degree 6). Barycentric points of the facet, weights summing to 1."""
    if dim == 2:
        g, w = np.polynomial.legendre.leggauss(4)
        s = (g + 1) / 2
        return np.stack([1 - s, s], axis=1), w / 2
    return triangle_symmetric_rule(6)


# -- reference bases ------------------------------------------------------------------------------

def _edges(dim):
    return TRI_EDGES if dim == 2 else TET_EDGES


def basis(order, bary, edges):
    """Values (Q, local) and barycentric derivatives (Q, local, vertices) of the basis on a simplex
    with barycentric points ``bary`` (Q, vertices) and local edges ``edges``."""
    q, nv = bary.shape
    if order == 1:
        return bary.copy(), np.broadcast_to(np.eye(nv), (q, nv, nv)).copy()
    values = np.empty((q, nv + len(edges)))
    derivs = np.zeros((q, nv + len(edges), nv))
    for i in range(nv):
        values[:, i] = bary[:, i] * (2 * bary[:, i] - 1)
        derivs[:, i, i] = 4 * bary[:, i] - 1
    for k, (i, j) in enumerate(edges):
        values[:, nv + k] = 4 * bary[:, i] * bary[:, j]
        derivs[:, nv + k, i] = 4 * bary[:, j]
        derivs[:, nv + k, j] = 4 * bary[:, i]
    return values, derivs


# -- the mesh side --------------------------------------------------------------------------------

class Geometry:
    """The cells of a triangle ``Mesh`` or tetrahedron ``Mesh3D``: dimension, vertex table, barycentric
    gradients (T, d+1, d), measures (T,), and the P1 or P2 scalar DOF table."""

    def __init__(self, mesh, order):
        if isinstance(mesh, Mesh):
            self.dim, self.vertices = 2, np.asarray(mesh.triangles)
            self.gradients, self.measures = triangle_gradients(mesh)
        elif isinstance(mesh, Mesh3D):
            self.dim, self.vertices = 3, np.asarray(mesh.tets)
            self.gradients, self.measures = tet_gradients(mesh)
        else:
            raise TypeError("mesh must be a galerkin.Mesh (triangles) or galerkin.Mesh3D (tetrahedra)")
        self.mesh, self.order = mesh, order
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        if not (np.all(np.isfinite(self.measures)) and np.all(self.measures > 0)):
            raise ValueError("mesh: every cell must have a positive, finite area or volume")
        n = len(self.nodes)
        self.edges_local = _edges(self.dim)
        if order == 1:
            self.cells, self.edges, self.size = self.vertices, np.zeros((0, 2), dtype=int), n
        else:
            local = np.sort(np.stack([self.vertices[:, list(e)] for e in self.edges_local], axis=1), axis=2)
            self.edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
            self.cells = np.concatenate([self.vertices, n + inverse.reshape(len(self.vertices), -1)], axis=1)
            self.size = n + len(self.edges)
        self._edge_keys = self.edges[:, 0].astype(np.int64) * n + self.edges[:, 1]

    @property
    def points(self):
        """Coordinates of the scalar DOFs: the nodes, then the edge midpoints (P2)."""
        if self.order == 1:
            return self.nodes.copy()
        return np.vstack([self.nodes, 0.5 * (self.nodes[self.edges[:, 0]] + self.nodes[self.edges[:, 1]])])

    def physical(self, bary):
        """Physical points (T, Q, d) of barycentric points (Q, d+1) in every cell."""
        return np.einsum("qv,tvd->tqd", bary, self.nodes[self.vertices])

    def tabulate(self, bary):
        """Basis values (Q, local) and physical gradients (T, Q, local, d) at ``bary``."""
        values, derivs = basis(self.order, bary, self.edges_local)
        return values, np.einsum("qiv,tvd->tqid", derivs, self.gradients)

    def edge_dofs(self, pairs):
        """P2 DOF of each node pair (P, 2); ValueError when a pair is not a mesh edge."""
        pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=1)
        keys = pairs[:, 0] * len(self.nodes) + pairs[:, 1]
        at = np.searchsorted(self._edge_keys, keys)
        at = np.minimum(at, max(len(self._edge_keys) - 1, 0))
        if len(keys) and (not len(self._edge_keys) or np.any(self._edge_keys[at] != keys)):
            raise ValueError("a boundary facet edge is not an edge of the mesh")
        return len(self.nodes) + at

    def facets(self, tags, name):
        """Vertex table (F, d) of the tagged boundary facets: ``mesh.boundary_edges`` (2D) or
        ``mesh.tagged_faces`` (3D)."""
        table = self.mesh.boundary_edges if self.dim == 2 else self.mesh.tagged_faces
        if isinstance(tags, str):
            tags = [tags]
        tags = list(tags)
        unknown = [t for t in tags if not isinstance(t, str) or t not in table]
        if unknown:
            kind = "boundary_edges" if self.dim == 2 else "tagged_faces"
            raise ValueError(f"{name}: unknown boundary tag(s) {unknown}; mesh.{kind} has {sorted(table)}")
        if not tags:
            return np.zeros((0, self.dim), dtype=int)
        return np.concatenate([np.asarray(table[t], dtype=int).reshape(-1, self.dim) for t in tags])

    def facet_cells(self, facets):
        """Scalar DOF table (F, local) of facets: vertices, then (P2) the facet's edges in local order."""
        if self.order == 1:
            return facets
        local = [(0, 1)] if self.dim == 2 else list(TRI_EDGES)
        extra = [self.edge_dofs(facets[:, list(e)]) for e in local]
        return np.column_stack([facets, *extra])

    def facet_measures(self, facets):
        p = self.nodes[facets]
        if self.dim == 2:
            return np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
        return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)

    def facet_tabulate(self, facets):
        """Facet basis values (Q, local), physical points (F, Q, d), weights (Q,), measures (F,)."""
        bary, weights = facet_rule(self.dim)
        values, _ = basis(self.order, bary, [(0, 1)] if self.dim == 2 else TRI_EDGES)
        points = np.einsum("qv,fvd->fqd", bary, self.nodes[facets])
        return values, points, weights, self.facet_measures(facets)


def check_order(value):
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value not in (1, 2):
        raise ValueError("element_order must be 1 (linear) or 2 (quadratic)")
    return int(value)

