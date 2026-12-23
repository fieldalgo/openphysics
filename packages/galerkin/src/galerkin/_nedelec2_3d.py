# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second-order first-kind Nedelec edge elements on tetrahedra (20 functions per tetrahedron).

Internal module, consistent units: not part of galerkin's public API.

The space is defined from global node ids alone, so no orientation signs are needed. With
W_ab = lambda_a grad lambda_b - lambda_b grad lambda_a for global ids a < b:

- each edge (a < b) carries lambda_a W_ab and lambda_b W_ab (global dofs 2e and 2e + 1, e the edge
  id of ``EdgeSpace3D``);
- each face (a < b < c, sorted global ids) carries lambda_c W_ab and lambda_b W_ac (global dofs
  2E + 2f and 2E + 2f + 1, f the face id of ``Nedelec2Space3D.faces``); lambda_a W_bc is dependent.

A face function has zero tangential trace on the three edges of its face, and an edge function's
tangential trace on a face depends only on that face's vertices, so the space is conforming. The
line integral of the field along an edge (a to b) is (c_2e + c_2e+1) / 2.

Element matrices use the Grundmann-Moeller degree-5 rule, exact for coefficients constant per
tetrahedron (the mass integrand has degree 4, the curl-curl integrand degree 2). Face matrices use
the collapsed 6 x 6 Gauss-Legendre rule, exact to degree 10.
"""
from itertools import product
from math import factorial

import numpy as np
import scipy.sparse as sp

from .core.spaces import EdgeSpace3D, edge_ids
from .core.tets import tet_gradients

#: local edges (i < j) of a tetrahedron whose vertices are sorted by global id
TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
#: local faces (i < j < k) of such a tetrahedron
TET_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
#: local edges of a triangle whose vertices are sorted by global id
TRI_EDGES = ((0, 1), (0, 2), (1, 2))


def _grundmann_moeller(s=2, n=3):
    """Barycentric points (Q, n+1) and weights (Q,) summing to 1, exact to degree 2 s + 1."""
    d = 2 * s + 1
    points, weights = [], []
    for i in range(s + 1):
        den = d + n - 2 * i
        w = (-1) ** i * 2.0 ** (-2 * s) * den ** d / (factorial(i) * factorial(d + n - i)) * factorial(n)
        for beta in product(range(s - i + 1), repeat=n + 1):
            if sum(beta) == s - i:
                points.append([(2 * b + 1) / den for b in beta])
                weights.append(w)
    return np.array(points), np.array(weights)


VOLUME_POINTS, VOLUME_WEIGHTS = _grundmann_moeller()


def _collapsed_triangle_rule(n=6):
    """Barycentric (lambda0, lambda1, lambda2) points (n^2, 3) and weights summing to 1, exact to degree 2n - 2."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = 0.5 * (x + 1.0), 0.5 * w
    u, v = np.meshgrid(x, x, indexing="ij")
    wu, wv = np.meshgrid(w, w, indexing="ij")
    l1 = u.ravel()
    l2 = (v * (1.0 - u)).ravel()
    weights = (2.0 * wu * wv * (1.0 - u)).ravel()
    return np.column_stack([1.0 - l1 - l2, l1, l2]), weights


FACE_POINTS, FACE_WEIGHTS = _collapsed_triangle_rule()


def _functions(lam, grads, pairs, faces):
    """Values and curls of the local functions.

    lam: (..., V) barycentric coordinates at the points; grads: (..., V, 3) their gradients (constant over
    the cell, broadcast against the points); pairs: local edges (i < j); faces: local faces (i < j < k).
    Returns values (..., N, 3) and curls (..., N, 3) in the order: per edge lambda_i W_ij, lambda_j W_ij;
    per face lambda_k W_ij, lambda_j W_ik.
    """
    vals, curls = [], []

    def term(m, i, j):
        w = lam[..., i, None] * grads[..., j, :] - lam[..., j, None] * grads[..., i, :]
        curl_w = 2.0 * np.cross(grads[..., i, :], grads[..., j, :])
        vals.append(lam[..., m, None] * w)
        curls.append(np.cross(grads[..., m, :], w) + lam[..., m, None] * curl_w)

    for i, j in pairs:
        term(i, i, j)
        term(j, i, j)
    for i, j, k in faces:
        term(k, i, j)
        term(j, i, k)
    return np.stack(vals, axis=-2), np.stack(curls, axis=-2)


def _gram(functions, scale):
    """(T, N, N) sum_q w_q scale_t f_a . f_b of the (T, Q, N, 3) ``functions``: the volume rule's local matrices."""
    count, points, size, _ = functions.shape
    rows = np.moveaxis(functions, 2, 1).reshape(count, size, 3 * points)
    weights = scale[:, None] * np.repeat(VOLUME_WEIGHTS, 3)[None, :]
    return np.matmul(rows * weights[:, None, :], np.swapaxes(rows, 1, 2))


#: public name of the local values and curls, for assemblies of other forms (the perfectly matched layer)
local_functions = _functions


class Nedelec2Space3D:
    """Global numbering of the 2 E + 2 F second-order dofs of a tetrahedral mesh."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.edge_space = EdgeSpace3D(mesh)
        self.num_edges = self.edge_space.num_edges
        n = mesh.num_nodes
        self.sorted_tets = np.sort(mesh.tets, axis=1)
        tri = np.concatenate([self.sorted_tets[:, list(f)] for f in TET_FACES])
        keys = (tri[:, 0].astype(np.int64) * n + tri[:, 1]) * n + tri[:, 2]
        uniq, inv = np.unique(keys, return_inverse=True)
        self._face_keys = uniq
        self.faces = np.stack([uniq // (n * n), (uniq // n) % n, uniq % n], axis=1)
        self.num_faces = len(uniq)
        tet_face_ids = inv.reshape(len(TET_FACES), -1).T                     # (T, 4)
        e_pairs = np.concatenate([self.sorted_tets[:, list(e)] for e in TET_EDGES])
        tet_edge_ids = edge_ids(self.edge_space, e_pairs).reshape(len(TET_EDGES), -1).T   # (T, 6)
        self.tet_dofs = np.concatenate([np.stack([2 * tet_edge_ids, 2 * tet_edge_ids + 1], axis=2).reshape(-1, 12),
                                        np.stack([2 * self.num_edges + 2 * tet_face_ids,
                                                  2 * self.num_edges + 2 * tet_face_ids + 1],
                                                 axis=2).reshape(-1, 8)], axis=1)   # (T, 20)

    @property
    def num_dofs(self):
        return 2 * self.num_edges + 2 * self.num_faces

    def dof_points(self):
        """(num_dofs, 3) the edge midpoint or the face centroid of each dof; dofs 2k and 2k + 1 share theirs."""
        nodes = self.mesh.nodes
        points = np.concatenate([nodes[self.edge_space.edges].mean(axis=1), nodes[self.faces].mean(axis=1)])
        return np.repeat(points, 2, axis=0)

    def face_ids(self, triangles):
        n = self.mesh.num_nodes
        t = np.sort(np.asarray(triangles, dtype=np.int64), axis=1)
        return np.searchsorted(self._face_keys, (t[:, 0] * n + t[:, 1]) * n + t[:, 2])

    def face_dofs(self, triangles):
        """(F, 8) global dofs of the tangential trace on each triangle, in ``face_functions`` order."""
        t = np.sort(np.asarray(triangles, dtype=int), axis=1)
        e = np.stack([edge_ids(self.edge_space, t[:, list(p)]) for p in TRI_EDGES], axis=1)     # (F, 3)
        f = self.face_ids(t)
        return np.concatenate([np.stack([2 * e, 2 * e + 1], axis=2).reshape(-1, 6),
                               np.stack([2 * self.num_edges + 2 * f, 2 * self.num_edges + 2 * f + 1], axis=1)],
                              axis=1)

    def _tet_tables(self):
        grads, volume = tet_gradients(self.mesh)                      # rows follow mesh.tets
        order = np.argsort(self.mesh.tets, axis=1)                    # sorted local -> original local
        g = np.take_along_axis(grads, order[:, :, None], axis=1)      # (T, 4, 3) in sorted-vertex order
        vals, curls = _functions(VOLUME_POINTS[None, :, :], g[:, None, :, :], TET_EDGES, TET_FACES)
        return vals, curls, volume                                    # (T, Q, 20, 3) x2, (T,)

    def _assemble(self, local):
        rows = np.repeat(self.tet_dofs, 20, axis=1).ravel()
        cols = np.tile(self.tet_dofs, (1, 20)).ravel()
        return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(self.num_dofs,) * 2).tocsr()

    def curlcurl(self):
        _, curls, volume = self._tet_tables()
        return self._assemble(_gram(curls, volume))

    def mass(self, coeff):
        vals, _, volume = self._tet_tables()
        return self._assemble(_gram(vals, volume * np.asarray(coeff, dtype=float)))

    def curlcurl_and_masses(self, *coefficients):
        """``curlcurl()`` and ``mass`` of each coefficient, from one table of the local functions."""
        vals, curls, volume = self._tet_tables()
        return (self._assemble(_gram(curls, volume)),
                *(self._assemble(_gram(vals, volume * np.asarray(c, dtype=float))) for c in coefficients))

    def face_functions(self, triangles):
        """Tangential traces at the face rule's points: values (F, Q, 8, 3), physical points (F, Q, 3), area x weight (F, Q).

        The rule's points are placed with the face vertices in lexicographic (x, y, z) order; the functions
        are defined with the vertices in global-id order.
        """
        t = np.sort(np.asarray(triangles, dtype=int), axis=1)
        p = self.mesh.nodes[t]                                         # (F, 3, 3) in global-id order
        first, second = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        surface = np.linalg.pinv(np.stack([first, second], axis=2))    # (F, 2, 3)
        grads = np.stack([-surface[:, 0] - surface[:, 1], surface[:, 0], surface[:, 1]], axis=1)   # (F, 3, 3)
        area = 0.5 * np.linalg.norm(np.cross(first, second), axis=1)
        # rule points: vertices in lexicographic coordinate order, then mapped back to global-id order
        lex = np.lexsort((p[:, :, 2], p[:, :, 1], p[:, :, 0]), axis=1)  # (F, 3): lex position -> global-order index
        lam = np.zeros((len(t), len(FACE_WEIGHTS), 3))
        rows, cols = np.arange(len(t))[:, None], np.arange(len(FACE_WEIGHTS))[None, :]
        for slot in range(3):
            lam[rows, cols, lex[:, slot][:, None]] = FACE_POINTS[None, :, slot]
        vals, _ = _functions(lam, grads[:, None, :, :], TRI_EDGES, ((0, 1, 2),))
        xq = np.einsum("fqa,fad->fqd", lam, p)
        return vals, xq, area[:, None] * FACE_WEIGHTS[None, :]

    def face_mass(self, triangles):
        """int_face F_t . G_t dS over the triangles, (num_dofs, num_dofs)."""
        vals, _, aw = self.face_functions(triangles)
        local = np.einsum("fq,fqad,fqbd->fab", aw, vals, vals)
        dofs = self.face_dofs(triangles)
        rows = np.repeat(dofs, 8, axis=1).ravel()
        cols = np.tile(dofs, (1, 8)).ravel()
        return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(self.num_dofs,) * 2).tocsr()

    def centroid_field(self, coefficients):
        """The field at tetrahedron centroids, (T, 3)."""
        grads, _ = tet_gradients(self.mesh)
        order = np.argsort(self.mesh.tets, axis=1)
        g = np.take_along_axis(grads, order[:, :, None], axis=1)
        vals, _ = _functions(np.full((1, 4), 0.25), g, TET_EDGES, TET_FACES)       # (T, 20, 3)
        return np.einsum("ta,tad->td", coefficients[self.tet_dofs], vals)

    def edge_line_integrals(self, coefficients):
        return 0.5 * (coefficients[0:2 * self.num_edges:2] + coefficients[1:2 * self.num_edges:2])
