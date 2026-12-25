# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The temperature bound check of the heat solves and the heat warning of their convective faces.

A post-solve reading: it changes no number. After a steady or transient heat solve it

- (W1) checks, with constant prescribed and ambient temperatures and a constant or regional conductivity, that every
  nodal temperature at every stored time lies on the side of the prescribed, ambient and (transient) start
  temperatures that holds: both sides without a heat source or an inward flux, the lower side where heat is only
  added, the upper where it is only removed. An excursion beyond tau = max(1e-6 (hi - lo), 1e-9 max(|lo|, |hi|)) is
  recorded; the warning speaks above ``WARNING_SHARE`` of the range;
- (W2) where heat is both added and removed no bound holds: the record notes that the solve may overshoot where the
  convection or radiation cause applies (nothing is warned);
- (W3) on P1 faces, measures how much the surface temperature bends within each convective face element,
  E = sum h |A| d J / 12 over sum h integral |T - T_a|, J the largest jump of the surface gradient to a neighbouring
  boundary element whose normal is within 30 degrees, and warns above ``BENDING_THRESHOLD``; a face whose mean
  |T - T_a| over its nodes is within tau (the bound tolerance, or the same formula over the solved range when no
  bound applies) carries no heat to judge, and its E is recorded as None with the reason;
- always records, per convective (radiating) tag, the largest h dx/k (4 eps sigma T^3 dx/k).

The known causes of an excursion are named in the vocabulary of the 3D phase-change solve's bound warning:
"obtuse" (a positive off-diagonal entry of the P1 stiffness of the elements' corner nodes), "convection"
(h dx/k > 1, the consistent face mass), "radiation" (4 eps sigma T^3 dx/k > 1) and "consistent mass" (a transient
solve's consistent mass matrix). See docs/packages/galerkin/thermal_flux_robin.md, "Strong convection on coarse
meshes".
"""
from collections.abc import Mapping
from numbers import Real
import functools
import threading
import warnings

import numpy as np
from scipy import sparse
from scipy.constants import Stefan_Boltzmann as _SIGMA

__all__ = ["TemperatureBoundWarning"]


class TemperatureBoundWarning(UserWarning):
    """A heat solve's warning about its convective or radiating faces, issued after the solve; the result is
    unchanged. ``kind`` "bounds": a nodal temperature left the range of the prescribed, ambient and start
    temperatures (W1), or no bound applies and the solve may overshoot (W2); ``kind`` "heat": the surface temperature
    bends within the face elements, so the heat through that face is probably not mesh-converged (W3). The text names
    the causes that apply; ``temperature_bounds`` on the result holds the numbers."""

    def __init__(self, message, kind="bounds"):
        super().__init__(message)
        self.kind = kind


#: the measured finding every warning text and the docs section begin with
HEAT_FINDING = ("On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or "
                "radiating face is the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine "
                "measured, with or without a temperature out of bounds.")
#: what to do, and what the bound check does not judge
ADVICE = ("Near an edge where the surface temperature jumps (a held side, the end of a convective face), use h dx/k "
          "of about 1 or less along the face. Above that, the heat through the face can be wrong by a multiple, even "
          "where no temperature leaves its bounds. The bound check judges extreme temperatures only, not the total "
          "heat.")
#: the bending indicator's threshold (W3), fixed from a calibration set of 61 2D runs before any held-out case
BENDING_THRESHOLD = 0.0243
#: an off-diagonal stiffness entry counts as positive (an obtuse angle) above this fraction of the largest
OBTUSE_FRACTION = 1e-12
#: the bound tolerance's two parts: of the data range and of the temperature magnitude
RANGE_TOLERANCE, MAGNITUDE_TOLERANCE = 1e-6, 1e-9
#: a bound warning speaks only for an excursion above this share of the range (amendment 7); the record keeps every
#: excursion above tau
WARNING_SHARE = 1e-4
#: temperatures or cell numbers above this (the square root of the largest double) are inputs at the ends of a double:
#: the check's own products can overflow there, and it says nothing (as simcase's corner check), the solver's checks speak
DOUBLE_END = float(np.sqrt(np.finfo(float).max))
ENDS_OF_A_DOUBLE = "temperatures or cell numbers at the ends of a double: the solver's own checks speak"
#: a neighbouring boundary element counts for the bending indicator when the normals are within this angle
NEIGHBOUR_DEGREES = 30.0

OBTUSE_DETAIL_3D = ("obtuse: {count} positive off-diagonal stiffness entries (dihedral angles above 90 degrees); "
                    "refine or regularise the mesh")
OBTUSE_DETAIL_2D = ("obtuse: {count} positive off-diagonal stiffness entries (opposite angles above 180 degrees in "
                    "sum); refine or regularise the mesh")
CONVECTION_DETAIL = "convection: h dx/k = {value:.3g} > 1 on {tag!r} (the consistent face mass); refine at that face"
RADIATION_DETAIL = ("radiation: 4 eps sigma T^3 dx/k = {value:.3g} > 1 on {tag!r} (the face rule); refine at the "
                    "radiating faces")
CONSISTENT_MASS_DETAIL = ("consistent mass: the transient solve uses the consistent mass matrix, which can overshoot "
                          "at small time steps; take larger first steps or refine")


def cell_sentence(tag, value, quadratic):
    """The sentence the record carries for each convective or radiating tag, whatever warns. At most 1 it says so
    instead of the warning words (amended 2026-12-25: carried at any value, they read as a warning at 0.09)."""
    if not value > 1.0:
        return (f"h dx/k on {tag!r} reaches {value:.3g}: about 1 or less, as advised near an edge where the surface "
                "temperature jumps")
    text = (f"h dx/k on {tag!r} reaches {value:.3g}: above about 1 near an edge where the surface temperature jumps, "
            "the heat through this face is not mesh-converged")
    if quadratic:
        text += ("; the heat through this face can be wrong by a factor of two or more with every temperature inside "
                 "its bounds")
    return text


def _is_number(value):
    return isinstance(value, Real) and not isinstance(value, bool)


def _numeric_array(value):
    return isinstance(value, np.ndarray) and value.dtype.kind in "fiu"


class _Geometry:
    """Cells, faces per tag and the linear (corner) element of a mesh kind: "2d", "axisymmetric", "3d", "hex"."""

    def __init__(self, kind, mesh, order):
        self.kind, self.mesh, self.order = kind, mesh, order
        if kind == "hex":
            linear = getattr(mesh, "linear_mesh", None)
            self.quadratic = linear is not None
            self.linear = linear if linear is not None else mesh
            self.cells = np.asarray(self.linear.hexes)
        else:
            self.quadratic = order == 2
            self.linear = mesh
            self.cells = np.asarray(mesh.triangles if kind in ("2d", "axisymmetric") else mesh.tets)
        self.nodes = np.asarray(self.linear.nodes, dtype=float)
        self.dim = 2 if kind in ("2d", "axisymmetric") else 3

    def faces(self, tag):
        if self.dim == 2:
            return np.asarray(self.mesh.boundary_edges[tag], dtype=int)
        faces = np.asarray(self.mesh.tagged_faces[tag], dtype=int)
        return faces[:, :4] if self.kind == "hex" else faces

    def regions(self):
        r = getattr(self.linear, "regions", None)
        return None if r is None else np.asarray(r)

    _LOCAL = {"2d": [(0, 1), (1, 2), (2, 0)], "axisymmetric": [(0, 1), (1, 2), (2, 0)],
              "3d": [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)],
              "hex": [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]}

    def cell_faces(self):
        """Every cell's faces with sorted node rows (C * f, m) and their cells (C * f,)."""
        local = self._LOCAL[self.kind]
        rows = np.concatenate([self.cells[:, list(f)] for f in local])
        owner = np.tile(np.arange(len(self.cells)), len(local))
        return np.sort(rows, axis=1), owner

    def cell_of_faces(self, faces):
        """The cell each face belongs to (-1 when none)."""
        rows, owner = self.cell_faces()
        return _match(rows, owner, np.sort(np.asarray(faces, dtype=int), axis=1))

    def longest_edges(self, faces):
        p = self.nodes[faces]
        return np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1)

    def obtuse_count(self):
        """The positive off-diagonal entries of the assembled corner (P1, 8-node) stiffness. A sum of non-positive
        element entries is non-positive, so the assembly is made only when some element entry is positive."""
        if self.kind == "3d":
            # g_m . g_n has the sign of the dot product of the outward normals of the faces opposite m and n
            x, y, z = (self.nodes[:, d][self.cells] for d in range(3))     # (T, 4) each
            e = [(x[:, k] - x[:, 0], y[:, k] - y[:, 0], z[:, k] - z[:, 0]) for k in (1, 2, 3)]

            def cross(u, v):
                return u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]

            def minus(u, v):
                return u[0] - v[0], u[1] - v[1], u[2] - v[2]
            # outward normals (up to one common sign) of the faces opposite vertices 0, 1, 2, 3
            faces = [cross(minus(e[1], e[0]), minus(e[2], e[0])), cross(e[2], e[1]), cross(e[0], e[2]),
                     cross(e[1], e[0])]
            sizes = [np.sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]) for f in faces]
            largest = max(float(np.max((faces[m][0] * faces[n][0] + faces[m][1] * faces[n][1]
                                        + faces[m][2] * faces[n][2]) / (sizes[m] * sizes[n])))
                          for m in range(4) for n in range(m + 1, 4))
            if largest <= OBTUSE_FRACTION:
                return 0
            return positive_off_diagonals(self._assemble(self.element_blocks()))
        blocks = self.element_blocks()
        size = blocks.shape[1]
        off = blocks[:, ~np.eye(size, dtype=bool)]
        if float(np.max(off)) <= OBTUSE_FRACTION * float(np.max(np.abs(blocks))) / 1e3:
            return 0
        return positive_off_diagonals(self._assemble(blocks))

    def _assemble(self, blocks):
        n = len(self.nodes)
        size = self.cells.shape[1]
        rows = np.repeat(self.cells, size, axis=1).ravel()
        cols = np.tile(self.cells, (1, size)).ravel()
        return sparse.coo_matrix((blocks.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    def linear_stiffness(self, conductivity=None):
        """The assembled P1 (8-node) stiffness of the corner nodes, k per cell (1 when None), CSR."""
        return self._assemble(self.element_blocks(conductivity))

    def element_blocks(self, conductivity=None):
        """The element stiffness blocks (C, m, m) of the corner element, k per cell (1 when None)."""
        n = len(self.nodes)
        k = np.ones(len(self.cells)) if conductivity is None else np.asarray(conductivity, dtype=float)
        if self.kind in ("2d", "axisymmetric"):
            p = self.nodes[self.cells]
            x, y = p[:, :, 0], p[:, :, 1]
            b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)
            c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)
            area = 0.5 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
            w = k / (4 * np.abs(area))
            if self.kind == "axisymmetric":
                w = w * 2 * np.pi * p[:, :, 0].mean(axis=1)
            blocks = w[:, None, None] * (b[:, :, None] * b[:, None, :] + c[:, :, None] * c[:, None, :])
        elif self.kind == "3d":
            p = self.nodes[self.cells]
            e = p[:, 1:] - p[:, :1]
            inv = np.linalg.inv(e)
            g = np.concatenate([-inv.sum(axis=2, keepdims=True), inv], axis=2).transpose(0, 2, 1)
            vol = np.abs(np.linalg.det(e)) / 6
            blocks = np.einsum("tmd,tnd->tmn", g, g) * (k * vol)[:, None, None]
        else:
            from ._hex_elements import CORNERS, gauss, lagrange
            points, weights = gauss(2, 3)
            _, slope = lagrange(points, CORNERS, 1)                         # (Q, 8, 3)
            corners = self.nodes[self.cells]
            jac = np.einsum("qak,eac->eqkc", slope, corners)               # (E, Q, 3, 3) [k, c]
            grad = np.einsum("eqck,qak->eqac", np.linalg.inv(jac), slope)  # (E, Q, 8, 3) physical
            det = np.abs(np.linalg.det(jac))
            blocks = np.einsum("eqad,eqbd,eq,q->eab", grad, grad, det, weights) * k[:, None, None]
        return blocks

    def face_mass(self, faces, h):
        """The assembled consistent face mass h integral phi_i phi_j of the corner element, CSR."""
        n = len(self.nodes)
        p = self.nodes[faces]
        if self.dim == 2:
            length = np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
            w = h * length
            if self.kind == "axisymmetric":
                w = w * 2 * np.pi * p[:, :, 0].mean(axis=1)
            local = np.array([[2.0, 1.0], [1.0, 2.0]]) / 6
        elif self.kind == "3d":
            w = h * 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
            local = (np.ones((3, 3)) + np.eye(3)) / 12
        else:
            w = h * 0.5 * (np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 3] - p[:, 0]), axis=1)
                           + np.linalg.norm(np.cross(p[:, 1] - p[:, 2], p[:, 3] - p[:, 2]), axis=1))
            local = np.array([[4, 2, 1, 2], [2, 4, 2, 1], [1, 2, 4, 2], [2, 1, 2, 4]], dtype=float) / 36
        size = faces.shape[1]
        blocks = w[:, None, None] * local[None]
        rows = np.repeat(faces, size, axis=1).ravel()
        cols = np.tile(faces, (1, size)).ravel()
        return sparse.coo_matrix((blocks.ravel(), (rows, cols)), shape=(n, n)).tocsr()


def _rows_key(rows):
    rows = np.ascontiguousarray(rows, dtype=np.int64)
    return rows.view(np.dtype((np.void, rows.dtype.itemsize * rows.shape[1]))).ravel()


def _match(rows, values, queries):
    """values[i] of the first row equal to each query row, -1 when none (rows and queries sorted within a row)."""
    keys, first = np.unique(_rows_key(rows), return_index=True)
    q = _rows_key(queries)
    at = np.searchsorted(keys, q)
    at = np.minimum(at, len(keys) - 1)
    found = keys[at] == q
    return np.where(found, values[first[at]], -1)


def positive_off_diagonals(matrix, nodes=None):
    """The count of unordered node pairs whose assembled off-diagonal entry exceeds OBTUSE_FRACTION times the largest
    entry; with ``nodes``, only pairs whose two nodes are both in it."""
    upper = sparse.triu(matrix, k=1).tocoo()
    if upper.nnz == 0:
        return 0
    largest = float(np.max(np.abs(matrix.data))) if matrix.nnz else 0.0
    keep = upper.data > OBTUSE_FRACTION * largest
    if nodes is not None:
        inside = np.zeros(matrix.shape[0], dtype=bool)
        inside[np.asarray(list(nodes), dtype=int)] = True
        keep &= inside[upper.row] & inside[upper.col]
    return int(np.count_nonzero(keep))


def _boundary_elements(geometry):
    """Every boundary edge of a 2D corner mesh with its outward unit normal: (edges (B, 2), normals (B, 2))."""
    if geometry.dim == 2:
        edges = np.concatenate([np.asarray(v, dtype=int) for v in geometry.mesh.boundary_edges.values()]) \
            if geometry.mesh.boundary_edges else np.zeros((0, 2), int)
        edges = np.unique(np.sort(edges, axis=1), axis=0)
        p = geometry.nodes
        t = p[edges[:, 1]] - p[edges[:, 0]]
        normal = np.column_stack([t[:, 1], -t[:, 0]]) / np.linalg.norm(t, axis=1)[:, None]
        cells = geometry.cell_of_faces(edges)
        centroid = p[geometry.cells[cells]].mean(axis=1)
        mid = p[edges].mean(axis=1)
        normal *= np.sign(np.sum(normal * (mid - centroid), axis=1))[:, None]
        return edges, normal
    raise ValueError("3D boundary elements come from the mesh's boundary faces (_bending_3d)")


def bending(geometry, faces, h, ambient, temperature):
    """E (amendment 2 and 3) of one convective tag on P1 elements, and the face element of the largest term."""
    p, T = geometry.nodes, temperature
    if geometry.dim == 3:
        return _bending_3d(geometry, faces, h, ambient, T)
    elements, normals = _boundary_elements(geometry)
    cos_limit = np.cos(np.radians(NEIGHBOUR_DEGREES))
    key = {tuple(sorted(e)): i for i, e in enumerate(elements)}
    index = np.array([key[tuple(sorted(f))] for f in faces])
    num = den = 0.0
    worst, where = 0.0, None
    at = {}
    for i, (a, b) in enumerate(elements):
        at.setdefault(int(a), []).append(i)
        at.setdefault(int(b), []).append(i)

    def slope(e, frm):
        a, b = elements[e]
        o = b if a == frm else a
        return (T[o] - T[frm]) / np.linalg.norm(p[o] - p[frm])

    def jump(e, node):
        others = [g for g in at[node] if g != e and float(np.dot(normals[g], normals[e])) >= cos_limit]
        return None if not others else abs(slope(e, node) + slope(others[0], node))
    for f, e in zip(faces, index):
        a, b = int(f[0]), int(f[1])
        d = float(np.linalg.norm(p[b] - p[a]))
        ja, jb = jump(e, a), jump(e, b)
        J = 0.0 if ja is None and jb is None else max(x for x in (ja, jb) if x is not None)
        weight = 2 * np.pi * float(p[[a, b], 0].mean()) if geometry.kind == "axisymmetric" else 1.0
        term = h * d * weight * d * J / 12
        ua, ub = T[a] - ambient, T[b] - ambient
        mean_abs = (abs(ua) + abs(ub)) / 2 if ua * ub >= 0 else (ua * ua + ub * ub) / (2 * (abs(ua) + abs(ub)))
        num += term
        den += h * d * weight * mean_abs
        if term > worst:
            worst, where = term, (a, b)
    return (num / den if den else 0.0), where


def _bending_3d(geometry, faces, h, ambient, T):
    """E of one convective tag on P1 triangle faces, vectorized over the tag's faces and their three edges."""
    p = geometry.nodes
    # the exterior faces (sorted node triples, cached by the mesh); their windings are arbitrary, so the normals of
    # two faces sharing an edge are made consistent below from the direction each walks that edge
    tris = np.asarray(geometry.mesh.boundary_faces(), dtype=int)
    q = p[tris]
    normals = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    e1, e2 = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    gram = np.stack([np.stack([np.sum(e1 * e1, 1), np.sum(e1 * e2, 1)], 1),
                     np.stack([np.sum(e1 * e2, 1), np.sum(e2 * e2, 1)], 1)], 1)
    rhs = np.stack([T[tris[:, 1]] - T[tris[:, 0]], T[tris[:, 2]] - T[tris[:, 0]]], 1)
    a = np.linalg.solve(gram, rhs[..., None])[..., 0]
    grad = a[:, :1] * e1 + a[:, 1:] * e2                              # surface gradients (B, 3)
    local = np.array([(0, 1), (1, 2), (2, 0)])
    directed = tris[:, local].reshape(-1, 2)                         # (3B, 2), row 3t + e, as the face walks it
    edges = np.sort(directed, axis=1)
    keys, inverse, counts = np.unique(_rows_key(edges), return_inverse=True, return_counts=True)
    order = np.argsort(inverse, kind="stable")
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    first = order[starts]
    second = np.where(counts[inverse[order[starts]]] > 1, order[np.minimum(starts + 1, len(order) - 1)], -1)
    pair_first, pair_second = first[inverse], second[inverse]
    other = np.where(pair_first == np.arange(len(edges)), pair_second, pair_first)   # the edge's other row, or -1
    index = _match(np.sort(tris, axis=1), np.arange(len(tris)), np.sort(np.asarray(faces, dtype=int), axis=1))
    rows = (3 * index[:, None] + np.arange(3)[None, :]).ravel()      # the tag's edge rows (3F,)
    mine = rows // 3
    them_row = other[rows]
    them = np.where(them_row >= 0, them_row // 3, -1)
    ok = them >= 0
    # consistently oriented neighbours walk their shared edge in opposite directions
    same_way = np.zeros(len(rows), dtype=bool)
    same_way[ok] = directed[rows[ok], 0] == directed[them_row[ok], 0]
    sign = np.where(same_way, -1.0, 1.0)
    ok[ok] = sign[ok] * np.sum(normals[mine[ok]] * normals[them[ok]], axis=1) >= np.cos(np.radians(NEIGHBOUR_DEGREES))
    u, v = p[edges[rows, 0]], p[edges[rows, 1]]
    t = (v - u) / np.linalg.norm(v - u, axis=1)[:, None]

    def into(cells, tt, uu):
        m = np.cross(normals[cells], tt)
        centre = p[tris[cells]].mean(axis=1)
        return m * np.sign(np.sum(m * (centre - uu), axis=1))[:, None]
    jump = np.zeros(len(rows))
    if np.any(ok):
        tt, uu = t[ok], u[ok]
        jump[ok] = np.abs(np.sum(grad[mine[ok]] * into(mine[ok], tt, uu), 1)
                          + np.sum(grad[them[ok]] * into(them[ok], tt, uu), 1))
    J = np.where(ok, jump, -1.0).reshape(-1, 3).max(axis=1)
    J = np.maximum(J, 0.0)                                           # no neighbour within 30 degrees: J = 0
    qf = p[np.asarray(faces, dtype=int)]
    area = 0.5 * np.linalg.norm(np.cross(qf[:, 1] - qf[:, 0], qf[:, 2] - qf[:, 0]), axis=1)
    d = np.max(np.linalg.norm(qf - np.roll(qf, 1, axis=1), axis=2), axis=1)
    terms = h * area * d * J / 12
    den = float(np.sum(h * area * np.mean(np.abs(T[np.asarray(faces, dtype=int)] - ambient), axis=1)))
    if not den:
        return 0.0, None
    w = int(np.argmax(terms))
    return float(np.sum(terms) / den), tuple(int(x) for x in np.asarray(faces)[w])


def _skip(reason):
    return {"applied": False, "reason": reason, "lower": None, "upper": None, "lower_checked": False,
            "upper_checked": False, "minimum": None, "maximum": None, "minimum_at": None, "maximum_at": None,
            "causes": (), "cell_numbers": {}, "bending": {}, "warnings": (), "excess": 0.0, "tolerance": None}


def _constant_pairs(mapping, times=None):
    """{tag: (coefficient, ambient)} with constant coefficients; an ambient may also be a callback of time when the
    solve is transient (``times`` given), evaluated at the stored times: then (coefficient, (values...)). None when a
    value is any other callback."""
    if not mapping:
        return {}
    if not isinstance(mapping, Mapping):
        return None
    out = {}
    for tag, pair in mapping.items():
        try:
            a, b = pair[0], pair[1]
        except (TypeError, IndexError, KeyError):
            return None
        if not _is_number(a):
            return None
        if _is_number(b):
            out[tag] = (float(a), float(b))
        elif callable(b) and times is not None:
            try:
                values = tuple(float(b(float(t))) for t in np.asarray(times, dtype=float))
            except Exception:                                    # not a callback of time alone
                return None
            if not all(np.isfinite(values)):
                return None
            out[tag] = (float(a), values if len(set(values)) > 1 else values[0])
        else:
            return None
    return out


def _ambients(value):
    return list(value) if isinstance(value, tuple) else [value]


def _zero(value):
    if value is None:
        return True
    if _is_number(value):
        return float(value) == 0.0
    if isinstance(value, Mapping):
        return all(_is_number(v) and float(v) == 0.0 for v in value.values())
    return False


def _sign(value):
    """0 for no heat, +1 for heat that is nowhere negative (some positive), -1 for nowhere positive, None otherwise
    (mixed signs, a callback, anything not numeric)."""
    if value is None:
        return 0
    if isinstance(value, Mapping):
        values = list(value.values())
    elif _is_number(value):
        values = [value]
    elif _numeric_array(value):
        values = np.asarray(value, dtype=float).ravel().tolist()
    else:
        return None
    if not all(_is_number(v) for v in values):
        return None
    values = [float(v) for v in values]
    if not all(np.isfinite(values)):
        return None
    positive, negative = any(v > 0 for v in values), any(v < 0 for v in values)
    return None if positive and negative else (1 if positive else (-1 if negative else 0))


def _number(value):
    """A temperature as the warnings print it."""
    return f"{value:.6g}"


def evaluate(*, kind, order, mesh, temperature, prescribed, convection, radiation, conductivity, source, flux,
             start=None, transient=False, unsupported=None, times=None):
    """The record ``temperature_bounds`` and the warnings to issue [(kind, text)]."""
    if unsupported:
        return _skip(unsupported), []
    T = temperature
    if not _numeric_array(T):
        return _skip("the temperature is not a NumPy array (JAX or PyTorch values are not checked)"), []
    conv = _constant_pairs(convection, times)
    rad = _constant_pairs(radiation, times)
    if conv is None or rad is None:
        return _skip("a convection or radiation value is a callback"), []
    if not (conv or rad):
        conv, rad = {}, {}
    geometry = _Geometry(kind, mesh, order)
    regions = geometry.regions()
    if _is_number(conductivity):
        k_cells = np.full(len(geometry.cells), float(conductivity))
    elif isinstance(conductivity, Mapping) and all(_is_number(v) for v in conductivity.values()) \
            and regions is not None:
        names = list(geometry.linear.region_names)
        k_cells = np.array([float(conductivity[names[r]]) for r in regions])
    elif _numeric_array(conductivity) and np.ndim(conductivity) == 1 and len(conductivity) == len(geometry.cells):
        k_cells = np.asarray(conductivity, dtype=float)
    else:
        return _skip("the conductivity is a model, a tensor or a callback"), []
    T2 = _history(np.atleast_2d(np.asarray(T, dtype=float)))
    corners = len(geometry.nodes) if geometry.kind != "hex" else T2.shape[1]
    T2 = T2[:, :corners]
    last = T2[-1]
    if not (np.all(np.isfinite(T2)) and float(np.max(np.abs(T2), initial=0.0)) <= DOUBLE_END):
        return _skip(ENDS_OF_A_DOUBLE), []
    linear_count = len(geometry.nodes)
    causes, detail = [], []
    scalar_k = float(conductivity) if _is_number(conductivity) else None

    def face_k(faces):
        return scalar_k if scalar_k is not None else k_cells[geometry.cell_of_faces(faces)]
    cell_numbers, worst_conv, worst_rad = {}, (0.0, None), (0.0, None)
    face_sets = {}
    for tag, (h, _) in conv.items():
        faces = geometry.faces(tag)
        face_sets[tag] = faces
        if not len(faces) or h == 0:
            continue
        values = h * geometry.longest_edges(faces) / face_k(faces)
        i = int(np.argmax(values))
        cell_numbers[tag] = {"kind": "convection", "value": float(values[i]), "face": int(i),
                             "sentence": cell_sentence(tag, float(values[i]), geometry.quadratic)}
        if values[i] > worst_conv[0]:
            worst_conv = (float(values[i]), tag)
    for tag, (eps, _) in rad.items():
        faces = geometry.faces(tag)
        face_sets.setdefault(tag, faces)
        if not len(faces) or eps == 0:
            continue
        hottest = np.max(T2[:, :linear_count][:, faces], axis=(0, 2)) if T2.shape[1] >= linear_count else \
            np.max(T2[:, faces], axis=(0, 2))
        k_faces = face_k(faces)
        values = 4 * eps * _SIGMA * hottest ** 3 * geometry.longest_edges(faces) / k_faces
        i = int(np.argmax(values))
        entry = {"kind": "radiation", "value": float(values[i]), "face": int(i),
                 "sentence": cell_sentence(tag, float(values[i]), geometry.quadratic)}
        cell_numbers[tag if tag not in cell_numbers else f"{tag} (radiation)"] = entry
        if values[i] > worst_rad[0]:
            worst_rad = (float(values[i]), tag)
    if not max(worst_conv[0], worst_rad[0]) <= DOUBLE_END:
        return _skip(ENDS_OF_A_DOUBLE), []
    if worst_conv[0] > 1.0:
        causes.append("convection")
        detail.append(CONVECTION_DETAIL.format(value=worst_conv[0], tag=worst_conv[1]))
    if worst_rad[0] > 1.0:
        causes.append("radiation")
        detail.append(RADIATION_DETAIL.format(value=worst_rad[0], tag=worst_rad[1]))
    if transient:
        causes.append("consistent mass")
        detail.append(CONSISTENT_MASS_DETAIL)
    record = _skip(None)
    record.update(applied=True, reason=None, causes=tuple(causes), cell_numbers=cell_numbers, obtuse_checked=False)
    issued = []

    def reasons():
        """The causes' sentences; the obtuse count (a stiffness assembly) is made only when a bound warning is due."""
        if not record["obtuse_checked"]:
            obtuse = geometry.obtuse_count()
            record["obtuse_checked"] = True
            if obtuse:
                causes.insert(0, "obtuse")
                detail.insert(0, (OBTUSE_DETAIL_2D if geometry.dim == 2 else OBTUSE_DETAIL_3D).format(count=obtuse))
                record["causes"] = tuple(causes)
        return "; ".join(detail) if detail else "none of the known causes applies"
    held = _held_values(prescribed)
    data_constant = held is not None
    signs = (_sign(source), _sign(flux))
    sides = None
    if data_constant and None not in signs:
        if signs == (0, 0):
            sides = ("lower", "upper")                   # nothing added or removed: both bounds hold
        elif min(signs) >= 0:
            sides = ("lower",)                           # heat only added: no temperature below the coldest given
        elif max(signs) <= 0:
            sides = ("upper",)                           # heat only removed: none above the hottest given
    given = _given(held, conv, rad, start) if sides else None
    if sides and given:
        lo, hi = float(min(given)), float(max(given))
        tau = max(RANGE_TOLERANCE * (hi - lo), MAGNITUDE_TOLERANCE * max(abs(lo), abs(hi)))
        flat = int(np.argmin(T2)), int(np.argmax(T2))
        tmin = np.unravel_index(flat[0], T2.shape)
        tmax = np.unravel_index(flat[1], T2.shape)
        record.update(lower=lo if "lower" in sides else None, upper=hi if "upper" in sides else None,
                      lower_checked="lower" in sides, upper_checked="upper" in sides, tolerance=tau,
                      minimum=float(T2[tmin]), maximum=float(T2[tmax]),
                      minimum_at=(int(tmin[1]), int(tmin[0])), maximum_at=(int(tmax[1]), int(tmax[0])))
        record["excess"] = 0.0
        why = {("lower", "upper"): "no heat is added or removed", ("lower",): "heat is only added",
               ("upper",): "heat is only removed"}[sides]
        # the range the warning's share is of: the given one, or the solved one where it is larger (a single given
        # temperature, one ambient and no held side, gives no range of its own; review, amendment 7)
        span = max(hi - lo, float(np.ptp(T2)))
        for side, value, bound, at in (("lower", record["minimum"], lo, record["minimum_at"]),
                                       ("upper", record["maximum"], hi, record["maximum_at"])):
            if side not in sides:
                continue
            excess = _excess(side, value, bound)
            if not excess > tau:
                continue
            record["excess"] = max(record["excess"], excess)
            record["excess_node"], record["excess_time_index"] = at
            # the warning speaks above WARNING_SHARE of the range (the record keeps every excursion above tau)
            if span > 0 and not excess > WARNING_SHARE * span:
                continue
            when = f" at time index {at[1]}" if transient else ""
            share = f" ({excess / span:.3g} of the range)" if span > 0 else ""
            shown = _number(value) if _number(value) != _number(bound) else f"{value:.12g}"
            issued.append(("bounds", f"Temperature outside its bound: {side} side, {shown} K at node "
                           f"{at[0]}{when}, {excess:.3g} K{share} beyond the {side} bound {_number(bound)} K of the "
                           f"prescribed, ambient and start temperatures ({why}). Causes that apply: {reasons()}. "
                           f"{ADVICE} {HEAT_FINDING}"))
    elif data_constant:
        record["reason"] = ("heat added and removed (a source or an inward flux of both signs, or a callback): no "
                            "bound to check")
        if _w2_needed(causes):
            record["may_overshoot"] = ("No temperature bound applies to this solve, and it may overshoot where the "
                                       "convection or radiation cause applies.")
    else:
        record["reason"] = "a prescribed temperature is a callback: no bound to check"
    if geometry.order == 1 and not geometry.quadratic and geometry.kind != "hex":
        for tag, (h, ambient) in conv.items():
            ambient = _ambients(ambient)[-1]                     # the last stored time
            faces = face_sets[tag]
            if not h or not len(faces):
                continue
            size = record["tolerance"]
            if size is None:
                size = max(RANGE_TOLERANCE * float(np.ptp(last)), MAGNITUDE_TOLERANCE * float(np.max(np.abs(last))))
            nodes = np.unique(np.asarray(faces, dtype=int))
            if float(np.mean(np.abs(last[nodes] - ambient))) <= size:
                record["bending"][tag] = {"E": None, "element": None,
                                          "reason": "the face is at its ambient within the tolerance: no heat to judge"}
                continue
            E, where = bending(geometry, faces, h, ambient, last)
            record["bending"][tag] = {"E": float(E), "element": where}
            if E > BENDING_THRESHOLD:
                place = ", ".join(f"({', '.join(f'{c:.6g}' for c in geometry.nodes[n])})" for n in where)
                issued.append(("heat", f"The surface temperature on {tag!r} bends within elements (E = {E:.3g} > "
                               f"{BENDING_THRESHOLD}): the surface temperature along this face, and the heat through it "
                               f"where heat can also leave elsewhere, are probably not mesh-converged. Refine along "
                               f"this face, beginning at the element with nodes {list(where)} at {place}. "
                               f"{HEAT_FINDING}"))
    record["warnings"] = tuple(k for k, _ in issued)
    return record, issued


def _given(held, conv, rad, start):
    """The temperatures the bound is the range of: prescribed, ambient and (transient) start."""
    # a convection or radiation of zero strength moves no heat: its ambient bounds nothing (and the solve with every
    # emissivity 0 is the solve without radiation, record included)
    given = [*held, *(v for h, a in conv.values() if _strength(h) for v in _ambients(a)),
             *(v for e, a in rad.values() if _strength(e) for v in _ambients(a))]
    if start is not None:
        s = np.asarray(start, dtype=float)
        given += [float(s.min()), float(s.max())]
    return given


def _strength(value):
    """Whether a heat transfer coefficient or an emissivity is not zero (one that is not a number counts)."""
    return not (_is_number(value) and float(value) == 0.0)


def _excess(side, value, bound):
    """How far a temperature lies beyond its bound (K, positive)."""
    return float(bound - value) if side == "lower" else float(value - bound)


def _w2_needed(causes):
    """W2 is considered only when the convection or radiation cause applies."""
    return "convection" in causes or "radiation" in causes


def _history(T2):
    """The stored temperatures the bound check reads: every stored time."""
    return T2


def _held_values(prescribed):
    """The prescribed values when all are constants (scalars), else None; [] without any."""
    if prescribed is None:
        return []
    if not isinstance(prescribed, Mapping):
        return None
    values = []
    for v in prescribed.values():
        if not _is_number(v):
            return None
        values.append(float(v))
    return values


def attach(result, record, issued, stacklevel=3):
    """Set ``temperature_bounds`` on the result and issue the warnings."""
    if hasattr(result, "temperature_bounds"):
        object.__setattr__(result, "temperature_bounds", record)
    for kind, text in issued:
        warnings.warn(TemperatureBoundWarning(text, kind), stacklevel=stacklevel)
    return result


def checked(adapter):
    """A decorator: after the solve, ``adapter(result, arguments)`` gives evaluate()'s keywords (or None to skip)."""
    def wrap(solve):
        @functools.wraps(solve)
        def inner(*args, **kwargs):
            _STATE.depth += 1
            try:
                result = solve(*args, **kwargs)
            finally:
                _STATE.depth -= 1
            if _STATE.depth:
                return result
            options = adapter(result, args, kwargs)
            if options is None:
                return result
            record, issued = evaluate(**options)
            return attach(result, record, issued)
        return inner
    return wrap


class _State(threading.local):
    """The nesting depth of checked solves, per thread: a solve in another thread is not an inner call."""
    depth = 0


_STATE = _State()



def _mesh(args, kwargs):
    return args[0] if args else kwargs["mesh"]


def _unsupported(kwargs, names):
    used = [n for n in names if kwargs.get(n) not in (None, {}, ())]
    return f"not checked with {', '.join(used)}" if used else None


def _inward(outward):
    """An outward flux (the 2D solves' form) as the inward flux evaluate reads; a callback stays as it is."""
    if isinstance(outward, Mapping):
        return {k: (-float(v) if _is_number(v) else v) for k, v in outward.items()}
    return -float(outward) if _is_number(outward) else outward


def steady_2d(result, args, kwargs):
    """solve_steady_heat_outward's keywords (solve_steady_heat delegates to it)."""
    return dict(kind="axisymmetric" if kwargs.get("coordinate_system", "cartesian") == "axisymmetric" else "2d",
                order=int(kwargs.get("element_order", 1)), mesh=_mesh(args, kwargs),
                temperature=getattr(result, "temperature", None), prescribed=kwargs.get("dirichlet"),
                convection=kwargs.get("convection"), radiation=kwargs.get("radiation"),
                conductivity=kwargs.get("conductivity"), source=kwargs.get("heat_source", 0.0),
                flux=_inward(kwargs.get("outward_flux")),
                unsupported=_unsupported(kwargs, ("motion", "natural_convection", "enclosure_radiation")))


def transient_2d(result, args, kwargs):
    """solve_transient_heat_outward's keywords (solve_transient_heat delegates to it)."""
    return dict(kind="axisymmetric" if kwargs.get("coordinate_system", "cartesian") == "axisymmetric" else "2d",
                order=1, mesh=_mesh(args, kwargs), temperature=getattr(result, "temperature", None),
                prescribed=kwargs.get("dirichlet"), convection=kwargs.get("convection"),
                radiation=kwargs.get("radiation"), conductivity=kwargs.get("conductivity"),
                source=kwargs.get("heat_source", 0.0), flux=_inward(kwargs.get("outward_flux")),
                start=kwargs.get("initial_temperature_k"), transient=True, times=kwargs.get("time_s"),
                unsupported=_unsupported(kwargs, ("motion",)))


def steady_3d(result, args, kwargs):
    return dict(kind="3d", order=int(kwargs.get("element_order", 1)), mesh=_mesh(args, kwargs),
                temperature=getattr(result, "temperature", None), prescribed=kwargs.get("prescribed_temperature"),
                convection=kwargs.get("convection"), radiation=kwargs.get("radiation"),
                conductivity=kwargs.get("thermal_conductivity"), source=kwargs.get("heat_source_density"),
                flux=kwargs.get("inward_heat_flux"),
                unsupported=_unsupported(kwargs, ("motion", "natural_convection", "enclosure_radiation",
                                                  "thermal_contact_conductance")))


def transient_3d(result, args, kwargs):
    return dict(kind="3d", order=1, mesh=_mesh(args, kwargs), temperature=getattr(result, "temperature", None),
                prescribed=kwargs.get("prescribed_temperature"), convection=kwargs.get("convection"),
                radiation=kwargs.get("radiation"), conductivity=kwargs.get("thermal_conductivity"),
                source=kwargs.get("heat_source_density"), flux=kwargs.get("inward_heat_flux"),
                start=kwargs.get("initial_temperature"), transient=True, times=kwargs.get("time"),
                unsupported=_unsupported(kwargs, ("thermal_contact_conductance", "interval_iteration")))


def steady_hex(result, args, kwargs):
    mesh = _mesh(args, kwargs)
    return dict(kind="hex", order=2 if getattr(mesh, "linear_mesh", None) is not None else 1, mesh=mesh,
                temperature=getattr(result, "temperature", None), prescribed=kwargs.get("prescribed_temperature"),
                convection=kwargs.get("convection"), radiation=None,
                conductivity=kwargs.get("thermal_conductivity"), source=kwargs.get("heat_source_density"),
                flux=kwargs.get("inward_heat_flux"))
