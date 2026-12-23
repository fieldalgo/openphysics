# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Adaptive refinement for 3D steady heat conduction on P1 tetrahedra: residual estimate, Doerfler
marking and newest-vertex bisection.

``solve_steady_heat_adaptive_3d`` solves -div(k grad T) = Q, estimates each tetrahedron's error with
the residual estimator, marks the tetrahedra that carry a fixed share of the estimate (Doerfler
marking) and bisects them by newest-vertex bisection (Maubach's rule) with a conforming closure,
until the estimate is small enough or a node or iteration limit is reached. Each iteration solves
afresh on the refined mesh. See docs/packages/galerkin/adaptive3d.md.

Newest-vertex bisection needs a consistently ordered initial mesh. This module accepts the Kuhn
subdivision of a union of cells of one axis-aligned grid (``galerkin.box_mesh`` or ``kuhn_mesh``) and
refuses any other mesh with ``MeshNotKuhnError``: each tetrahedron's bisection order is its vertices
sorted by x + y + z, which for a Kuhn tetrahedron is the path from the cell's low corner to its high
corner, one axis step at a time. A tetrahedron with order (x0, x1, x2, x3) and tag d is bisected at
the midpoint z of x0-xd into (x0, ..., x_{d-1}, z, x_{d+1}, ..., x3) and (x1, ..., xd, z, x_{d+1},
..., x3), both with tag d - 1 (3 after 1); every initial tetrahedron has tag 3.

Estimator, for a tetrahedron K with diameter h_K (its longest edge) and faces F with longest edge h_F::

    eta_K^2 = h_K^2/k_K ||Q||_K^2
            + 1/2 sum_{F interior} h_F/k_F ||[[k grad T_h . n]]||_F^2      (k_F the larger k)
            +     sum_{F insulated} h_F/k_K ||k_K grad T_h . n||_F^2

Volume integrals of a callback source use a 64-point collapsed Gauss-Jacobi rule (exact to degree 7).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import permutations
from types import MappingProxyType
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import roots_jacobi

from . import _spd_solve
from .adaptive import STOP_REASONS, AdaptiveIteration
from .core.checks import positive_integer, positive_real
from .core.materials import is_per_region
from .mesh3d import Mesh3D, face_owners
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property

__all__ = ["AdaptiveSteadyHeat3DResult", "MeshNotKuhnError", "kuhn_mesh", "solve_steady_heat_adaptive_3d"]

#: the six edges and four faces of a tetrahedron by local vertex
_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
_FACES = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))          # face i omits vertex i
_ITERATIVE_ABOVE = _spd_solve.ITERATIVE_ABOVE
_CORRECTION_LIMIT = 1e-10
_CLOSURE_PASSES = 200
_CHUNK = 50_000


class MeshNotKuhnError(ValueError):
    """The initial mesh is not a Kuhn subdivision of cells of one axis-aligned grid; the message names the
    first tetrahedron that is not."""


@dataclass(frozen=True)
class AdaptiveSteadyHeat3DResult(ResultSurface):
    """The last iteration of ``solve_steady_heat_adaptive_3d`` and the history of all of them.

    mesh: the last mesh (galerkin.Mesh3D, exterior faces tagged as the initial mesh's). temperature
    (N,) K at its nodes; heat_flux (T, 3) W/m^2, -k grad T on each tetrahedron;
    error_indicator_share (T,): eta_K^2 over the sum; relative_error_estimate: eta / ||k^1/2 grad T_h||
    of the last solve; history: one galerkin.adaptive.AdaptiveIteration per solve (mesh_wall_time is
    the refinement time, 0 for the first solve); reason: why the loop stopped, one of
    ``galerkin.adaptive.STOP_REASONS`` (None in the results given to ``on_iteration`` before the last).
    """
    mesh: Mesh3D
    temperature: np.ndarray
    heat_flux: np.ndarray
    error_indicator_share: np.ndarray
    relative_error_estimate: float
    history: tuple
    reason: str | None

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "error_indicator_share": "1",
                              "relative_error_estimate": "1"})


# -- Kuhn meshes -----------------------------------------------------------------------------------

def kuhn_mesh(cells, *, element_size, position=None) -> Mesh3D:
    """The Kuhn subdivision of a union of cubes of one grid, every exterior face tagged "outer".

    cells: (C, 3) integer indices (i, j, k) of the grid cubes [position + element_size (i, j, k),
    position + element_size (i + 1, j + 1, k + 1)]; element_size: the cube edge in m; position: the
    grid origin (3,) in m, None for (0, 0, 0). Each cube is split into the 6 tetrahedra of the paths from its low corner to
    its high corner, one per order of the axes, as ``galerkin.box_mesh`` does.
    """
    refuse_text("element_size", element_size)
    refuse_text("position", position)
    h = positive_real(element_size, "element_size")
    origin = np.zeros(3) if position is None else np.asarray(position, dtype=float)
    if origin.shape != (3,) or not np.all(np.isfinite(origin)):
        raise ValueError("position must be three finite coordinates")
    c = np.asarray(cells)
    if c.ndim != 2 or c.shape[1] != 3 or c.dtype.kind not in "iu" or len(c) == 0:
        raise ValueError("cells must be a non-empty (C, 3) array of integer cube indices")
    c = np.unique(c.astype(np.int64), axis=0)
    paths = []
    for order in permutations(range(3)):
        step = np.zeros((4, 3), dtype=np.int64)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=np.int64)[axis]
        paths.append(c[:, None, :] + step[None, :, :])               # (C, 4, 3) grid points
    corners = np.concatenate(paths)                                   # (6C, 4, 3)
    points, inverse = np.unique(corners.reshape(-1, 3), axis=0, return_inverse=True)
    tets = inverse.reshape(-1, 4)
    nodes = origin + h * points.astype(float)
    mesh = Mesh3D(nodes, tets, {}, regions=np.zeros(len(tets), dtype=int), region_names=["domain"])
    faces = mesh.outward_boundary_faces()
    mesh.boundary = {"outer": np.unique(faces)}
    mesh.tagged_faces = {"outer": faces}
    return mesh


def _bisection_order(mesh):
    """(ordered (T, 4) vertex tuples, per-axis step) of a Kuhn mesh, or MeshNotKuhnError."""
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    key = nodes[tets].sum(axis=2)
    order = np.argsort(key, axis=1, kind="stable")
    ordered = np.take_along_axis(tets, order, axis=1)
    steps = np.diff(nodes[ordered], axis=1)                           # (T, 3, 3): three steps of the path
    nonzero = steps != 0.0
    single = nonzero.sum(axis=2) == 1
    positive = np.all((steps > 0.0) | ~nonzero, axis=2)
    axes = np.argmax(nonzero, axis=2)
    distinct = np.sort(axes, axis=1)
    ok = np.all(single & positive, axis=1) & np.all(distinct == np.arange(3), axis=1)
    if not np.all(ok):
        bad = int(np.flatnonzero(~ok)[0])
        raise MeshNotKuhnError(f"tetrahedron {bad} (nodes {tets[bad].tolist()}) is not a Kuhn path: newest-vertex "
                               f"bisection here needs the Kuhn subdivision of cells of one axis-aligned grid "
                               f"(galerkin.box_mesh or galerkin.adaptive3d.kuhn_mesh)")
    length = steps.max(axis=2)                                        # (T, 3) step lengths
    per_axis = np.empty((len(tets), 3))
    np.put_along_axis(per_axis, axes, length, axis=1)
    step = per_axis[0]
    same = np.all(np.abs(per_axis - step) <= 1e-12 * step, axis=1)
    if not np.all(same):
        bad = int(np.flatnonzero(~same)[0])
        raise MeshNotKuhnError(f"tetrahedron {bad} has cell steps {per_axis[bad].tolist()}, tetrahedron 0 "
                               f"{step.tolist()}: the cells must belong to one grid")
    return ordered, step


# -- refinement ------------------------------------------------------------------------------------

class _Bisection:
    """Ordered tetrahedra with tags, tagged exterior faces and the midpoints of bisected edges."""

    def __init__(self, mesh):
        ordered, _ = _bisection_order(mesh)
        self.nodes = [np.asarray(mesh.nodes, dtype=float)]
        self.count = len(mesh.nodes)
        self.tets = ordered
        self.tags = np.full(len(ordered), 3, dtype=np.int8)
        self.regions = None if mesh.regions is None else np.asarray(mesh.regions, dtype=int).copy()
        self.region_names = mesh.region_names
        self.tag_names = list(mesh.tagged_faces)
        self.interior_names = list(mesh.interior_faces)
        self.facetag = self._initial_facetags(mesh)
        self.mid_keys = np.zeros(0, dtype=np.int64)
        self.mid_nodes = np.zeros(0, dtype=np.int64)
        self.base = np.int64(2 ** 31)

    def _initial_facetags(self, mesh):
        """(T, 4) index into tag_names, then interior_names, of the face opposite each local vertex of the ordered
        tetrahedra, -1 if the face is not tagged. An interior face is marked in its side 1 only, so that ``mesh``
        lists it once, wound as it was given."""
        facetag = -np.ones((len(self.tets), 4), dtype=np.int64)
        n = np.int64(len(mesh.nodes))
        for local in range(4):
            others = np.sort(np.delete(self.tets, local, axis=1), axis=1)
            keys = (others[:, 0] * n + others[:, 1]) * n + others[:, 2]
            for index, name in enumerate(self.tag_names):
                F = np.sort(np.asarray(mesh.tagged_faces[name], dtype=np.int64).reshape(-1, 3), axis=1)
                tagged = np.sort((F[:, 0] * n + F[:, 1]) * n + F[:, 2])
                pos = np.minimum(np.searchsorted(tagged, keys), max(len(tagged) - 1, 0))
                hit = (tagged[pos] == keys) if len(tagged) else np.zeros(len(keys), dtype=bool)
                facetag[hit, local] = index
        for index, name in enumerate(self.interior_names, len(self.tag_names)):
            slots, _count = face_owners(mesh.tets, n, mesh.interior_faces[name])
            t, k = slots[:, 0] // 4, slots[:, 0] % 4
            local = np.argmax(self.tets[t] == np.asarray(mesh.tets)[t, k][:, None], axis=1)
            facetag[t, local] = index
        return facetag

    def coordinates(self):
        if len(self.nodes) > 1:
            self.nodes = [np.vstack(self.nodes)]
        return self.nodes[0]

    def _keys(self, a, b):
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        return lo * self.base + hi

    def _lookup(self, keys):
        """(found mask, position in mid_keys) of edge keys of any shape."""
        if not len(self.mid_keys):
            return np.zeros(np.shape(keys), dtype=bool), np.zeros(np.shape(keys), dtype=np.int64)
        pos = np.searchsorted(self.mid_keys, keys)
        clipped = np.minimum(pos, len(self.mid_keys) - 1)
        return (pos < len(self.mid_keys)) & (self.mid_keys[clipped] == keys), clipped

    def _midpoints(self, a, b):
        """Node ids of the midpoints of edges (a, b), created where missing."""
        keys = self._keys(a, b)
        unique, inverse = np.unique(keys, return_inverse=True)
        found, pos = self._lookup(unique)
        ids = np.empty(len(unique), dtype=np.int64)
        ids[found] = self.mid_nodes[pos[found]]
        new = unique[~found]
        if len(new):
            p = self.coordinates()
            lo, hi = new // self.base, new % self.base
            ids[~found] = self.count + np.arange(len(new))
            self.nodes.append(0.5 * (p[lo] + p[hi]))
            self.count += len(new)
            keys_all = np.concatenate([self.mid_keys, new])
            nodes_all = np.concatenate([self.mid_nodes, ids[~found]])
            order = np.argsort(keys_all, kind="stable")
            self.mid_keys, self.mid_nodes = keys_all[order], nodes_all[order]
        return ids[inverse]

    def _bisect(self, which):
        """Bisect the tetrahedra ``which`` (indices) at their refinement edges."""
        if not len(which):
            return
        which = np.unique(which)
        V, d = self.tets[which], self.tags[which].astype(np.int64)
        z = self._midpoints(V[:, 0], V[np.arange(len(V)), d])
        first, second = V.copy(), np.empty_like(V)
        first[np.arange(len(V)), d] = z
        for tag in (1, 2, 3):
            rows = d == tag
            # second child: (x1, ..., x_tag, z, x_{tag+1}, ..., x3)
            second[rows] = np.column_stack([V[rows][:, 1:tag + 1], z[rows], V[rows][:, tag + 1:]])
        new_tag = np.where(d == 1, 3, d - 1).astype(np.int8)
        # faces opposite each local vertex: the first child keeps the parent's except the new interior face
        # (opposite x0); the second child's face opposite position q is the parent's opposite q + 1 below d
        # (none when q + 1 = d, the interior face), the parent's opposite x0 at q = d, and the parent's at q > d
        ftag = self.facetag[which]
        first_tag = ftag.copy()
        first_tag[:, 0] = -1
        second_tag = np.empty_like(ftag)
        for tag in (1, 2, 3):
            rows = d == tag
            parent = ftag[rows]
            child = np.empty_like(parent)
            for q in range(4):
                if q < tag:
                    child[:, q] = -1 if q + 1 == tag else parent[:, q + 1]
                elif q == tag:
                    child[:, q] = parent[:, 0]
                else:
                    child[:, q] = parent[:, q]
            second_tag[rows] = child
        self.facetag[which] = first_tag
        self.facetag = np.vstack([self.facetag, second_tag])
        self.tets[which] = first
        self.tags[which] = new_tag
        self.tets = np.vstack([self.tets, second])
        self.tags = np.concatenate([self.tags, new_tag])
        if self.regions is not None:
            self.regions = np.concatenate([self.regions, self.regions[which]])

    def _hanging_tets(self):
        V = self.tets
        keys = np.stack([self._keys(V[:, a], V[:, b]) for a, b in _EDGES], axis=1)
        hit, _ = self._lookup(keys)
        return np.flatnonzero(hit.any(axis=1))

    def refine(self, marked):
        """Bisect the marked tetrahedra once, then close until no edge has a midpoint (conforming)."""
        self._bisect(np.asarray(marked, dtype=np.int64))
        for _ in range(_CLOSURE_PASSES):
            hanging = self._hanging_tets()
            if not len(hanging):
                break
            self._bisect(hanging)
        else:
            raise RuntimeError("newest-vertex bisection closure did not finish")

    def mesh(self):
        p = self.coordinates()
        used = np.zeros(len(p), dtype=bool)
        used[self.tets.ravel()] = True
        if not used.all():                                            # cannot happen: midpoints are vertices
            raise RuntimeError("refinement left an unused node")
        faces = [[] for _ in self.tag_names + self.interior_names]
        for local in range(4):
            rows = np.flatnonzero(self.facetag[:, local] >= 0)
            tri = np.delete(self.tets[rows], local, axis=1)
            opposite = p[self.tets[rows, local]]
            a, b, c = p[tri[:, 0]], p[tri[:, 1]], p[tri[:, 2]]
            inward = np.einsum("ij,ij->i", np.cross(b - a, c - a), opposite - a) > 0
            tri[inward] = tri[inward][:, [0, 2, 1]]                      # wind outward
            for index, found in enumerate(faces):
                found.append(tri[self.facetag[rows, local] == index])
        faces = [np.vstack(found) for found in faces]
        interior = dict(zip(self.interior_names, faces[len(self.tag_names):]))
        faces = dict(zip(self.tag_names, faces))
        mesh = Mesh3D(p, self.tets.copy(), {k: np.unique(v) for k, v in faces.items()},
                      regions=self.regions, region_names=self.region_names, interior_faces=interior)
        mesh.tagged_faces = faces
        return mesh


# -- discretization --------------------------------------------------------------------------------

def _stroud_rule(n):
    """Collapsed Gauss-Jacobi rule on the reference tetrahedron: barycentric (n^3, 4), weights summing to 1."""
    xu, wu = roots_jacobi(n, 2.0, 0.0)
    xv, wv = roots_jacobi(n, 1.0, 0.0)
    xw, ww = np.polynomial.legendre.leggauss(n)
    u, v, w = (xu + 1) / 2, (xv + 1) / 2, (xw + 1) / 2
    U, Vv, W = np.meshgrid(u, v, w, indexing="ij")
    weights = (wu[:, None, None] * wv[None, :, None] * ww[None, None, :]).ravel()
    x = U.ravel()
    y = (Vv * (1 - U)).ravel()
    z = (W * (1 - U) * (1 - Vv)).ravel()
    bary = np.column_stack([1 - x - y - z, x, y, z])
    return bary, weights / weights.sum()


def _gradients(nodes, tets):
    p = nodes[tets]
    E = p[:, 1:] - p[:, :1]                                           # (T, 3, 3) rows p_i - p_0
    det = np.linalg.det(E)
    grads = np.empty((len(tets), 4, 3))
    grads[:, 1:, :] = np.transpose(np.linalg.inv(E), (0, 2, 1))
    grads[:, 0, :] = -grads[:, 1:, :].sum(axis=1)
    return grads, np.abs(det) / 6.0


def _conductivity(mesh, value):
    return region_property(mesh, value, "thermal_conductivity", positive=True)


def _source(mesh, source, points, part=slice(None)):
    t, q = points.shape[:2]
    if source is None:
        return np.zeros((t, q))
    if callable(source):
        values = np.asarray(source(points.reshape(-1, 3)), dtype=float)
        if values.shape != (t * q,) or not np.all(np.isfinite(values)):
            raise ValueError("heat_source_density callback must return finite values of shape (Q,)")
        return values.reshape(t, q)
    if is_per_region(source):
        values = region_property(mesh, source, "heat_source_density", positive=False)[part]
        return np.broadcast_to(values[:, None], (t, q)).copy()
    if isinstance(source, (bool, np.bool_)) or not isinstance(source, (int, float, np.integer, np.floating)) \
            or not np.isfinite(float(source)):
        raise ValueError("heat_source_density must be a finite number, {region name: number} or a callback")
    return np.full((t, q), float(source))


def _prescribed(mesh, prescribed):
    nodes_of, values_of = [], []
    for tag, value in prescribed.items():
        if tag not in mesh.tagged_faces:
            raise ValueError(f"prescribed_temperature: no exterior face tag {tag!r} on the mesh; "
                             f"tags: {sorted(mesh.tagged_faces)}")
        nodes = np.unique(np.asarray(mesh.tagged_faces[tag]))
        if callable(value):
            v = np.asarray(value(mesh.nodes[nodes]), dtype=float)
            if v.shape != (len(nodes),) or not np.all(np.isfinite(v)):
                raise ValueError(f"prescribed_temperature[{tag!r}] callback must return finite values of shape (Q,)")
        else:
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
                    or not np.isfinite(float(value)):
                raise ValueError(f"prescribed_temperature[{tag!r}] must be a finite number or a callback")
            v = np.full(len(nodes), float(value))
        nodes_of.append(nodes)
        values_of.append(v)
    nodes, values = np.concatenate(nodes_of), np.concatenate(values_of)
    order = np.argsort(nodes, kind="stable")                          # a shared node: the first tag given wins
    nodes, values = nodes[order], values[order]
    first = np.concatenate([[True], nodes[1:] != nodes[:-1]])
    return nodes[first], values[first]


def _solve(mesh, k, source, prescribed, preconditioner):
    nodes, tets = mesh.nodes, mesh.tets
    grads, volume = _gradients(nodes, tets)
    stiffness = np.einsum("tid,tjd->tij", grads, grads) * (k * volume)[:, None, None]
    bary, weights = _stroud_rule(4)
    load = np.empty((len(tets), 4))
    q2 = np.empty(len(tets))                                          # integral of Q^2 over each tetrahedron
    for start in range(0, len(tets), _CHUNK):                         # chunks bound the (T, 64, 3) arrays
        part = slice(start, start + _CHUNK)
        points = np.einsum("qa,tad->tqd", bary, nodes[tets[part]])
        q_values = _source(mesh, source, points, part)
        load[part] = np.einsum("q,qi,tq->ti", weights, bary, q_values) * volume[part, None]
        q2[part] = np.einsum("q,tq->t", weights, q_values ** 2) * volume[part]
    rows = np.repeat(tets, 4, axis=1).ravel()
    cols = np.tile(tets, (1, 4)).ravel()
    n = len(nodes)
    K = sp.csr_array((stiffness.ravel(), (rows, cols)), shape=(n, n))
    f = np.zeros(n)
    np.add.at(f, tets.ravel(), load.ravel())
    fixed, values = _prescribed(mesh, prescribed)
    free = np.setdiff1d(np.arange(n), fixed)
    T = None
    if len(free) > _ITERATIVE_ABOVE:
        extra = {} if preconditioner == "diagonal" else {"preconditioner": preconditioner}
        T = _spd_solve.iterate_dirichlet(sp.csr_matrix(K), f, dict(zip(fixed.tolist(), values.tolist())),
                                         correction_limit=_CORRECTION_LIMIT, **extra)
    if T is None:
        T = np.zeros(n)
        T[fixed] = values
        if len(free):
            Kff = sp.csc_array(K[free][:, free])
            T[free] = splu(Kff).solve(f[free] - K[free][:, fixed] @ values)
    return T, grads, volume, q2


def _faces(mesh):
    """Faces of the mesh: (sorted node triples (F, 3), occurrences (F, 2) of 4*tet+local, -1 if one)."""
    tets = np.asarray(mesh.tets, dtype=np.int64)
    n = np.int64(len(mesh.nodes))
    if n > 2_000_000:
        raise ValueError("more than 2,000,000 nodes: the face keys would overflow")
    tri = np.stack([np.sort(tets[:, f], axis=1) for f in _FACES], axis=1).reshape(-1, 3)   # (4T, 3)
    keys = (tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2]
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    start = np.flatnonzero(np.concatenate([[True], sorted_keys[1:] != sorted_keys[:-1]]))
    counts = np.diff(np.concatenate([start, [len(keys)]]))
    if np.any(counts > 2):
        raise ValueError("a face is shared by more than two tetrahedra")
    occ = -np.ones((len(start), 2), dtype=np.int64)
    occ[:, 0] = order[start]
    two = counts == 2
    occ[two, 1] = order[start[two] + 1]
    return tri[order[start]], occ


def _face_geometry(nodes, faces):
    p = nodes[faces]
    cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    norm = np.linalg.norm(cross, axis=1)
    lengths = np.stack([np.linalg.norm(p[:, (i + 1) % 3] - p[:, i], axis=1) for i in range(3)], axis=1)
    return cross / norm[:, None], 0.5 * norm, lengths.max(axis=1)


def _estimate(mesh, k, T, grads, volume, q2, prescribed_tags):
    """(element part (T,), edge-face part (T,), per-face jump integral ||[[k grad T . n]]||_F^2 (F,), faces,
    energy ||k^1/2 grad T||^2, element gradients (T, 3))."""
    tets = mesh.tets
    gradT = np.einsum("tid,ti->td", grads, T[tets])
    energy = float(np.sum(k * volume * np.sum(gradT ** 2, axis=1)))
    p = mesh.nodes[tets]
    diameter = np.max(np.stack([np.linalg.norm(p[:, a] - p[:, b], axis=1) for a, b in _EDGES], axis=1), axis=1)
    element_part = diameter ** 2 / k * q2
    faces, occ = _faces(mesh)
    normal, area, hF = _face_geometry(mesh.nodes, faces)
    t0 = occ[:, 0] // 4
    flux0 = np.einsum("fd,fd->f", k[t0, None] * gradT[t0], normal)
    interior = occ[:, 1] >= 0
    t1 = np.where(interior, occ[:, 1] // 4, t0)
    flux1 = np.einsum("fd,fd->f", k[t1, None] * gradT[t1], normal)
    jump2 = np.where(interior, (flux0 - flux1) ** 2, flux0 ** 2) * area
    edge_part = np.zeros(len(tets))
    k_face = np.maximum(k[t0], k[t1])
    term = 0.5 * hF[interior] / k_face[interior] * jump2[interior]
    np.add.at(edge_part, t0[interior], term)
    np.add.at(edge_part, t1[interior], term)
    dirichlet = np.zeros(len(faces), dtype=bool)
    if prescribed_tags:
        tagged = np.vstack([np.sort(np.asarray(mesh.tagged_faces[t]), axis=1) for t in prescribed_tags])
        view = lambda a: np.ascontiguousarray(a, dtype=np.int64).view([("", np.int64)] * 3).ravel()
        dirichlet = np.isin(view(faces), view(tagged))
    insulated = ~interior & ~dirichlet
    np.add.at(edge_part, t0[insulated], hF[insulated] / k[t0[insulated]] * jump2[insulated])
    return element_part, edge_part, jump2, faces, energy, gradT


def _doerfler(eta2, fraction):
    order = np.argsort(-eta2, kind="stable")
    cumulative = np.cumsum(eta2[order])
    count = int(np.searchsorted(cumulative, fraction * cumulative[-1], side="left")) + 1
    return np.sort(order[:min(count, len(eta2))])


def solve_steady_heat_adaptive_3d(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                                  relative_tolerance=1e-2, node_count_limit=200_000, iteration_limit=60,
                                  marking_fraction=0.5, preconditioner="diagonal", on_iteration=None):
    """Solve -div(k grad T) = Q on adaptively bisected P1 tetrahedra, in SI.

    mesh: the Kuhn subdivision of cells of one axis-aligned grid (``galerkin.box_mesh`` or
    ``kuhn_mesh``); any other mesh raises MeshNotKuhnError. thermal_conductivity: k > 0 in W/(m K),
    scalar or {region name: k}. prescribed_temperature maps exterior face tags (``mesh.tagged_faces``)
    to temperatures in K, a number or a callback(positions (Q, 3) m) -> (Q,); where two tags meet, the
    first given wins; untagged exterior faces are insulated. heat_source_density: Q in W/m^3, a
    number, {region name: Q} or a callback(positions) -> (Q,); None is no source.

    The loop stops after the first solve whose relative estimate is at most relative_tolerance, or
    whose mesh has at least node_count_limit nodes, or after iteration_limit solves. Between solves,
    Doerfler marking with marking_fraction (0 < theta <= 1) picks tetrahedra, which are bisected once
    with a conforming closure. preconditioner ("diagonal" or "amg") is that of the conjugate gradients
    used above 10,000 free nodes, as in galerkin.thermal3d. on_iteration, if given, is called after
    every solve with that solve's result. Returns an AdaptiveSteadyHeat3DResult. A str for a quantity
    raises TypeError.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity), ("heat_source_density", heat_source_density),
                        ("relative_tolerance", relative_tolerance), ("node_count_limit", node_count_limit),
                        ("iteration_limit", iteration_limit), ("marking_fraction", marking_fraction)):
        refuse_text(name, value)
    if isinstance(prescribed_temperature, Mapping):
        for tag, value in prescribed_temperature.items():
            refuse_text(f"prescribed_temperature[{tag!r}]", value)
    else:
        refuse_text("prescribed_temperature", prescribed_temperature)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D (galerkin.box_mesh or galerkin.adaptive3d.kuhn_mesh)")
    if not isinstance(prescribed_temperature, Mapping) or not prescribed_temperature:
        raise ValueError("prescribed_temperature must map at least one exterior face tag to a temperature")
    if preconditioner not in ("diagonal", "amg"):
        raise ValueError('preconditioner must be "diagonal" or "amg"')
    if on_iteration is not None and not callable(on_iteration):
        raise ValueError("on_iteration must be None or a callable on_iteration(result)")
    tolerance = positive_real(relative_tolerance, "relative_tolerance")
    node_limit = positive_integer(node_count_limit, "node_count_limit")
    iterations = positive_integer(iteration_limit, "iteration_limit")
    fraction = positive_real(marking_fraction, "marking_fraction")
    if fraction > 1.0:
        raise ValueError("marking_fraction must be in (0, 1]")

    state = _Bisection(mesh)
    history, refine_time = [], 0.0
    while True:
        current = state.mesh()
        t1 = time.perf_counter()
        k = _conductivity(current, thermal_conductivity)
        T, grads, volume, q2 = _solve(current, k, heat_source_density, prescribed_temperature, preconditioner)
        t2 = time.perf_counter()
        element_part, edge_part, _, _, energy, gradT = _estimate(current, k, T, grads, volume, q2,
                                                                 list(prescribed_temperature))
        eta2 = element_part + edge_part
        total = float(np.sum(eta2))
        relative = float(np.sqrt(total / energy)) if energy > 0 else (0.0 if total == 0 else float("inf"))
        reason = None
        if relative <= tolerance:
            reason = STOP_REASONS[0]
        elif len(current.nodes) >= node_limit:
            reason = STOP_REASONS[1]
        elif len(history) + 1 >= iterations:
            reason = STOP_REASONS[2]
        marked = None if reason else _doerfler(eta2, fraction)
        t3 = time.perf_counter()
        history.append(AdaptiveIteration(len(current.nodes), len(current.nodes), relative,
                                          0 if marked is None else len(marked), refine_time, t2 - t1, t3 - t2))
        result = AdaptiveSteadyHeat3DResult(mesh=current, temperature=T, heat_flux=-k[:, None] * gradT,
                                            error_indicator_share=eta2 / total if total > 0 else np.zeros_like(eta2),
                                            relative_error_estimate=relative, history=tuple(history), reason=reason)
        if on_iteration is not None:
            on_iteration(result)
        if reason:
            return result
        t4 = time.perf_counter()
        state.refine(marked)
        refine_time = time.perf_counter() - t4
