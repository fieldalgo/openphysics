# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes of the same bodies (cad_document_v15.md section 9).

Public API: :func:`interpolate_p1`, :func:`transfer_conservative`, :class:`TransferRefused` and the
results :class:`Interpolated` and :class:`Conserved` (docs/packages/galerkin/coupling.md). The other
names here are internal. Lengths are those of the meshes (metres in galerkin). A mesh's bodies are its
tetrahedron regions (``Mesh3D.regions``; one body 0 without them), in the order of their indices.

- :func:`locate` finds, for each point, the source tetrahedron that holds it and the point's
  barycentric coordinates there, through a uniform grid of tetrahedron bounding boxes. A point on a
  shared face or edge lies in several tetrahedra; the one whose smallest barycentric coordinate is
  largest is taken, depths within ``eps`` counting as equal (on a shared face each is 0 up to
  rounding), and among equal ones the lowest tetrahedron index, so the answer depends neither on the
  order candidates are visited nor on the rounding of the coordinates.
- :func:`boundary_distance` gives each point's exact distance to the source boundary (the faces of
  one tetrahedron only) and the nearest boundary point.
- :func:`interpolate_p1` (section 9.2) evaluates a nodal P1 source field at the target nodes, each
  node located among the source tetrahedra of its own body (a node of several bodies takes the first).
  It reproduces any linear field to rounding.
- :func:`transfer_conservative` (section 9.3) moves a density that is constant on each source
  tetrahedron: on each target tetrahedron a degree-2 four-point rule, each point located among the
  source tetrahedra of the target tetrahedron's body, gives the raw density; body by body it is then
  multiplied by S_b / R_b (the source and raw totals), so that each body's total is kept to rounding.
  Both densities and the totals are returned.

Points of the target outside the source tetrahedra of their body (section 9.4) are refused
(:class:`TransferRefused`, naming them with their bodies, distances and limits) unless they lie within
the body's limit of that body's source boundary; such a point is evaluated at its nearest point of it.
The limit (``outside_distance_limit``) is given per body ({body index: length}, 0 for a body missing
from it) or for all (a number); 0 refuses every point outside.
"""
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from ..mesh3d import Mesh3D

__all__ = ["Conserved", "Interpolated", "TransferPlan", "TransferRefused", "interpolate_p1", "plan_transfer",
           "transfer_conservative"]

#: a point is inside a tetrahedron when its smallest barycentric coordinate is at least -EPS
EPS = 1e-12
#: points located per block (bounds the candidate pairs held at once)
BLOCK = 65536


class TransferRefused(ValueError):
    """Target points outside the source tetrahedra of their body beyond its limit (section 9.4):
    ``nodes`` (their indices among the points of the call), ``bodies``, ``distances`` to the body's
    source boundary, ``limits`` and ``points`` (coordinates), in increasing node order."""

    def __init__(self, nodes, bodies, distances, limits, points):
        self.nodes = np.asarray(nodes, dtype=int)
        self.bodies = np.asarray(bodies, dtype=int)
        self.distances = np.asarray(distances, dtype=float)
        self.limits = np.asarray(limits, dtype=float)
        self.points = np.asarray(points, dtype=float).reshape(-1, 3)
        worst = float(self.distances.max()) if self.distances.size else 0.0
        super().__init__(f"{self.nodes.size} point(s) lie outside the source mesh of their body, up to {worst:.6g} "
                         f"from its boundary, beyond the limit")


@dataclass(frozen=True)
class Location:
    """Where points lie in a source mesh: ``tet`` (N,) the holding tetrahedron or -1 outside,
    ``bary`` (N, 4) the barycentric coordinates in it (NaN outside)."""
    tet: np.ndarray
    bary: np.ndarray


class SourceIndex:
    """A uniform grid over the source mesh's bounding box; each cell lists the tetrahedra whose
    bounding boxes meet it. Built once per source mesh and reused for every query."""

    def __init__(self, mesh: Mesh3D):
        x, t = mesh.nodes, mesh.tets
        self.mesh = mesh
        corners = x[t]                                         # (T, 4, 3)
        self.x0 = corners[:, 0, :]
        edges = corners[:, 1:, :] - corners[:, :1, :]          # (T, 3, 3): rows are edges
        # p - x0 = E^T lam  ->  lam = inv(E^T) (p - x0)
        self.inv = np.linalg.inv(np.transpose(edges, (0, 2, 1)))
        lo, hi = corners.min(axis=1), corners.max(axis=1)
        self.lo = x.min(axis=0)
        extent = np.maximum(x.max(axis=0) - self.lo, 1e-300)
        # about one tetrahedron per cell: cell size from the mean tetrahedron volume, cells at most 4 T
        mean = float(np.abs(np.linalg.det(edges)).mean()) / 6.0
        size = max(mean ** (1.0 / 3.0), float(extent.max()) / 1024.0)
        dims = np.maximum(1, np.ceil(extent / size).astype(np.int64))
        while dims.prod() > 4 * len(t) and dims.max() > 1:
            dims = np.maximum(1, dims // 2 + dims % 2)
        self.dims = dims
        self.size = extent / dims
        a = self._cells(lo)
        b = self._cells(hi)
        span = b - a + 1                                       # (T, 3)
        count = span.prod(axis=1)
        owner = np.repeat(np.arange(len(t)), count)
        start = np.repeat(np.cumsum(count) - count, count)
        k = np.arange(owner.size) - start                     # the k-th cell of a tetrahedron's range
        sx, sy = span[owner, 0], span[owner, 1]
        ix = a[owner, 0] + k % sx
        iy = a[owner, 1] + (k // sx) % sy
        iz = a[owner, 2] + k // (sx * sy)
        cell = (iz * dims[1] + iy) * dims[0] + ix
        order = np.lexsort((owner, cell))
        self.cell_tets = owner[order]
        self.cell_start = np.searchsorted(cell[order], np.arange(dims.prod() + 1))

    def _cells(self, p):
        return np.clip(np.floor((p - self.lo) / self.size).astype(np.int64), 0, self.dims - 1)

    def locate(self, points, eps=EPS):
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        tet = np.full(len(points), -1, dtype=np.int64)
        bary = np.full((len(points), 4), np.nan)
        for s in range(0, len(points), BLOCK):
            p = points[s:s + BLOCK]
            # points beyond the grid cannot be inside; clipping only keeps them addressable
            c = self._cells(p)
            cell = (c[:, 2] * self.dims[1] + c[:, 1]) * self.dims[0] + c[:, 0]
            first, last = self.cell_start[cell], self.cell_start[cell + 1]
            n = last - first
            point = np.repeat(np.arange(len(p)), n)
            k = np.arange(point.size) - np.repeat(np.cumsum(n) - n, n)
            cand = self.cell_tets[np.repeat(first, n) + k]
            lam = np.einsum("pij,pj->pi", self.inv[cand], p[point] - self.x0[cand])
            lam = np.column_stack([1.0 - lam.sum(axis=1), lam])
            least = lam.min(axis=1)
            # the deepest candidate, where depths within eps count as equal (a point on a shared face
            # is at depth 0 in each tetrahedron up to rounding), then the lowest tetrahedron index
            best = np.full(len(p), -np.inf)
            np.maximum.at(best, point, least)
            keep = (least >= best[point] - eps) & (least >= -eps)
            point, cand, lam = point[keep], cand[keep], lam[keep]
            order = np.lexsort((cand, point))
            point, cand, lam = point[order], cand[order], lam[order]
            head = np.ones(point.size, dtype=bool)
            head[1:] = point[1:] != point[:-1]
            tet[s + point[head]] = cand[head]
            bary[s + point[head]] = lam[head]
        return Location(tet, bary)


def locate(source: Mesh3D, points, *, eps=EPS, index: SourceIndex | None = None) -> Location:
    """The source tetrahedron holding each point and its barycentric coordinates (see the module)."""
    return (index or SourceIndex(source)).locate(points, eps)


# ---- the source boundary ------------------------------------------------------------------------------

FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])


def boundary_faces(mesh: Mesh3D):
    """The faces that belong to one tetrahedron only: (F, 3) node indices and (F,) owning tetrahedra."""
    faces = mesh.tets[:, FACES].reshape(-1, 3)
    owner = np.repeat(np.arange(len(mesh.tets)), 4)
    key = np.sort(faces, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    once = counts[inverse.ravel()] == 1
    return faces[once], owner[once]


def _closest_on_triangles(p, a, b, c):
    """The closest point to each p on triangle (a, b, c) (rows matched), by its Voronoi regions
    (C. Ericson, Real-Time Collision Detection, section 5.1.5)."""
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = p - b
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = p - c
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    out = np.empty_like(p)
    done = np.zeros(len(p), dtype=bool)

    def take(mask, value):
        m = mask & ~done
        out[m] = value[m] if value.ndim == 2 else value
        done[m] = True

    take((d1 <= 0) & (d2 <= 0), a)
    take((d3 >= 0) & (d4 <= d3), b)
    with np.errstate(divide="ignore", invalid="ignore"):
        take((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + (d1 / (d1 - d3))[:, None] * ab)
        take((d6 >= 0) & (d5 <= d6), c)
        take((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + (d2 / (d2 - d6))[:, None] * ac)
        take((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0),
             b + ((d4 - d3) / ((d4 - d3) + (d5 - d6)))[:, None] * (c - b))
        denom = 1.0 / (va + vb + vc)
        take(np.ones(len(p), dtype=bool), a + (vb * denom)[:, None] * ab + (vc * denom)[:, None] * ac)
    return out


class Boundary:
    """The source boundary's triangles with a KD-tree of their centroids, for exact distances."""

    def __init__(self, mesh: Mesh3D):
        self.faces, self.owner = boundary_faces(mesh)
        tri = mesh.nodes[self.faces]                            # (F, 3, 3)
        self.tri = tri
        centroid = tri.mean(axis=1)
        self.radius = float(np.linalg.norm(tri - centroid[:, None, :], axis=2).max())
        self.tree = cKDTree(centroid)

    def nearest(self, points):
        """Exact distance from each point to the boundary, the nearest boundary point and its face.
        The k nearest centroids give an upper bound d; every face closer than d has its centroid within
        d + the largest centroid-to-vertex distance, and those are all checked. Ties: the nearest, then
        the lowest face index."""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        dist = np.empty(len(points))
        near = np.empty_like(points)
        face = np.empty(len(points), dtype=np.int64)
        k = min(8, len(self.faces))
        for s in range(0, len(points), 8192):
            p = points[s:s + 8192]
            _, idx = self.tree.query(p, k=k)
            idx = idx.reshape(len(p), -1)
            rep = np.repeat(np.arange(len(p)), idx.shape[1])
            q = _closest_on_triangles(p[rep], *self.tri[idx.ravel()].transpose(1, 0, 2))
            bound = np.linalg.norm(q - p[rep], axis=1).reshape(len(p), -1).min(axis=1)
            lists = self.tree.query_ball_point(p, bound + self.radius)
            n = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(p))
            cand = np.fromiter((j for x in lists for j in x), dtype=np.int64, count=int(n.sum()))
            rep = np.repeat(np.arange(len(p)), n)
            q = _closest_on_triangles(p[rep], *self.tri[cand].transpose(1, 0, 2))
            d = np.linalg.norm(q - p[rep], axis=1)
            order = np.lexsort((cand, d, rep))
            head = np.ones(order.size, dtype=bool)
            head[1:] = rep[order][1:] != rep[order][:-1]
            pick = order[head]
            dist[s:s + len(p)], near[s:s + len(p)], face[s:s + len(p)] = d[pick], q[pick], cand[pick]
        return dist, near, face


def boundary_distance(source: Mesh3D, points):
    """Each point's distance to the source mesh's boundary (exact, point to triangle)."""
    return Boundary(source).nearest(points)[0]


def _bary_in(index: SourceIndex, tet, points):
    lam = np.einsum("pij,pj->pi", index.inv[tet], points - index.x0[tet])
    return np.column_stack([1.0 - lam.sum(axis=1), lam])


# ---- bodies --------------------------------------------------------------------------------------------

def tet_bodies(mesh: Mesh3D):
    """Each tetrahedron's body: its region index, or 0 for a mesh without regions."""
    return np.zeros(len(mesh.tets), dtype=np.int64) if mesh.regions is None else np.asarray(mesh.regions, dtype=np.int64)


def node_bodies(mesh: Mesh3D):
    """Each node's body: the first (lowest) body among the tetrahedra that hold it (section 9.2, a node
    on an interface between bodies)."""
    out = np.full(mesh.num_nodes, np.iinfo(np.int64).max)
    np.minimum.at(out, mesh.tets.ravel(), np.repeat(tet_bodies(mesh), 4))
    return out


class Source:
    """A source mesh split by body: per body a :class:`SourceIndex` and, when first needed, a
    :class:`Boundary` of that body's tetrahedra (an interface with another body is part of it). Tetrahedron
    indices are those of the whole mesh."""

    def __init__(self, mesh: Mesh3D):
        self.mesh = mesh
        self.body = tet_bodies(mesh)
        self._index, self._boundary, self._tets = {}, {}, {}

    def bodies(self):
        return sorted(set(self.body.tolist()))

    def tets(self, b):
        if b not in self._tets:
            self._tets[b] = np.flatnonzero(self.body == b)
        return self._tets[b]

    def index(self, b):
        if b not in self._index:
            self._index[b] = SourceIndex(Mesh3D(self.mesh.nodes, self.mesh.tets[self.tets(b)]))
        return self._index[b]

    def boundary(self, b):
        if b not in self._boundary:
            self._boundary[b] = Boundary(Mesh3D(self.mesh.nodes, self.mesh.tets[self.tets(b)]))
        return self._boundary[b]


def _checked_limit(limit):
    """``outside_distance_limit`` as given (a number, or {body index: number}), refused as TypeError when it
    is text or not numeric and as ValueError when negative."""
    def one(x):
        if isinstance(x, (str, bytes)) or not isinstance(x, (int, float, np.integer, np.floating)) or isinstance(x, bool):
            raise TypeError(f"outside_distance_limit takes a number or a dict of numbers per body index, got {x!r}")
        if not x >= 0.0:
            raise ValueError(f"outside_distance_limit must be at least 0, got {x!r}")
        return float(x)
    if isinstance(limit, dict):
        return {int(b): one(v) for b, v in limit.items()}
    return one(limit)


def _limit_of(limit, b):
    if isinstance(limit, dict):
        return float(limit.get(b, 0.0))
    return float(limit)


def evaluate_at(source: Source, points, bodies, *, limit=0.0):
    """Each point located among the source tetrahedra of its body (``bodies``, one per point); a point
    outside within the body's limit is placed at its nearest point of that body's source boundary.
    Returns (tet, bary, distance), tet in the whole source mesh, distance 0 for points inside. Points
    beyond the limit raise :class:`TransferRefused` (all of them, every body)."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    bodies = np.asarray(bodies, dtype=np.int64)
    tet = np.full(len(points), -1, dtype=np.int64)
    bary = np.full((len(points), 4), np.nan)
    distance = np.zeros(len(points))
    known = set(source.bodies())
    refused = []
    for b in np.unique(bodies).tolist():
        sel = np.flatnonzero(bodies == b)
        if b not in known:
            raise ValueError(f"the source mesh has no body {b}")
        index, local = source.index(b), source.tets(b)
        found = index.locate(points[sel])
        t, lam = found.tet, found.bary
        out = np.flatnonzero(t < 0)
        if out.size:
            boundary = source.boundary(b)
            d, near, face = boundary.nearest(points[sel[out]])
            distance[sel[out]] = d
            lim = _limit_of(limit, b)
            far = d > lim
            if far.any():
                refused.append((sel[out[far]], np.full(int(far.sum()), b), d[far], np.full(int(far.sum()), lim)))
            owner = boundary.owner[face]                       # local to the body's sub-mesh
            t = t.copy()
            t[out] = owner
            lam = lam.copy()
            lam[out] = np.clip(_bary_in(index, owner, near), 0.0, None)
            lam[out] /= lam[out].sum(axis=1, keepdims=True)
        tet[sel] = local[t]
        bary[sel] = lam
    if refused:
        nodes, bs, ds, ls = (np.concatenate(x) for x in zip(*refused))
        order = np.argsort(nodes, kind="stable")
        raise TransferRefused(nodes[order], bs[order], ds[order], ls[order], points[nodes[order]])
    return tet, bary, distance


@dataclass(frozen=True)
class Interpolated:
    """A nodal field at the target nodes (section 9.2), with the count of nodes that took the rule of
    section 9.4 and their largest distance (0 when none)."""
    values: np.ndarray
    nodes_outside: int
    max_outside: float


def interpolate_p1(source_mesh: Mesh3D, values, target_mesh: Mesh3D, *, outside_distance_limit,
                   prepared: Source | None = None) -> Interpolated:
    """The nodal P1 source field ``values`` ((Ns,) or (Ns, k)) at the target's nodes, each node located
    among the source tetrahedra of its body (see the module). ``outside_distance_limit``, in the meshes'
    length unit (metres for galerkin meshes), is a number for every body or {body index: number}; a body
    missing from the dict has limit 0. A node outside its body's source mesh within the limit takes the
    value at its nearest boundary point; beyond it the call raises :class:`TransferRefused`. A one-shot
    :meth:`TransferPlan.interpolate`."""
    plan = TransferPlan(source_mesh, target_mesh, _checked_limit(outside_distance_limit), prepared,
                        moves="interpolate")
    return plan.interpolate(values)


def interpolate_points(source: Mesh3D, values, points, *, bodies=None, limit=0.0,
                       prepared: Source | None = None) -> Interpolated:
    """The nodal P1 source field at given points, each in its body (``bodies``; all body 0 when None)."""
    values = np.asarray(values, dtype=float)
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    bodies = np.zeros(len(points), dtype=np.int64) if bodies is None else np.asarray(bodies, dtype=np.int64)
    src = prepared or Source(source)
    tet, bary, dist = evaluate_at(src, points, bodies, limit=limit)
    return _interpolated(source, values, tet, bary, dist)


def _interpolated(source: Mesh3D, values, tet, bary, dist) -> Interpolated:
    values = np.asarray(values, dtype=float)
    corner = values[source.tets[tet]]
    # v0 + sum_i l_i (v_i - v0), i = 1..3: the P1 interpolant (sum l_i = 1) in a form that returns a
    # uniform field exactly (each difference is 0), where sum_i l_i v_i can be an ulp off it
    out = corner[:, 0] + np.einsum("na,na...->n...", bary[:, 1:], corner[:, 1:] - corner[:, :1])
    outside = dist > 0
    return Interpolated(out, int(outside.sum()), float(dist.max()) if len(dist) else 0.0)


# degree-2 rule on the reference tetrahedron in barycentric coordinates (weights sum to 1)
_A, _B = 0.5854101966249685, 0.1381966011250105
RULE2 = (np.array([[_A, _B, _B, _B], [_B, _A, _B, _B], [_B, _B, _A, _B], [_B, _B, _B, _A]]), np.full(4, 0.25))


def volumes(mesh: Mesh3D):
    x = mesh.nodes[mesh.tets]
    return np.abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6.0


@dataclass(frozen=True)
class Conserved:
    """A density per target tetrahedron (section 9.3): ``raw`` (the quadrature's), ``density`` (rescaled
    per body), ``bodies`` {body: {total_source, total_raw, total_target}}, the totals over all bodies and
    both relative errors against the source total, and the points (quadrature points) that took the
    rule of section 9.4 with their largest distance."""
    raw: np.ndarray
    density: np.ndarray
    bodies: dict
    total_source: float
    total_raw: float
    total_target: float
    relative_error_raw: float
    relative_error: float
    points_outside: int
    max_outside: float


def transfer_conservative(source_mesh: Mesh3D, density, target_mesh: Mesh3D, *, outside_distance_limit,
                          prepared: Source | None = None) -> Conserved:
    """The density ``density`` (one value per source tetrahedron) moved onto the target's tetrahedra
    (see the module): the raw quadrature density, then each body rescaled by S_b / R_b.
    ``outside_distance_limit`` as in :func:`interpolate_p1`, applied to the quadrature points. A one-shot
    :meth:`TransferPlan.conserve`."""
    plan = TransferPlan(source_mesh, target_mesh, _checked_limit(outside_distance_limit), prepared,
                        moves="conserve")
    return plan.conserve(density)


class TransferPlan:
    """The location of one target mesh's nodes and quadrature points in one source mesh (sections 9.2
    to 9.4), made once and reused: :meth:`interpolate` and :meth:`conserve` then move any number of fields
    without searching again, with results bit-identical to :func:`interpolate_p1` and
    :func:`transfer_conservative`. Build it with :func:`plan_transfer`.

    ``nodes_outside`` and ``max_outside`` count the target nodes that took the rule of section 9.4 and
    their largest distance (a plan that interpolates); ``points_outside`` and ``max_outside_points`` the
    same for the quadrature points (a plan that conserves). ``moves`` is what the plan was made for."""

    def __init__(self, source_mesh: Mesh3D, target_mesh: Mesh3D, limit, prepared: Source | None = None, *,
                 moves="both", locate=False):
        if moves not in MOVES:
            raise ValueError(f"moves is one of {MOVES}, got {moves!r}")
        self.source_mesh, self.target_mesh = source_mesh, target_mesh
        self.moves = moves
        self._limit = limit
        self._source = prepared or Source(source_mesh)
        self._nodes = None
        self._points = None
        if locate:                  # plan_transfer: what it moves now, the nodes' refusal first
            if moves in ("interpolate", "both"):
                self._located_nodes()
            if moves in ("conserve", "both"):
                self._located_points()

    def _allows(self, kind):
        if self.moves not in (kind, "both"):
            raise ValueError(f"this plan was made with moves={self.moves!r}; it does not {kind} "
                             f"(plan_transfer(..., moves={kind!r} or 'both'))")

    def _located_nodes(self):
        self._allows("interpolate")
        if self._nodes is None:
            self._nodes = evaluate_at(self._source, self.target_mesh.nodes, node_bodies(self.target_mesh),
                                      limit=self._limit)
        return self._nodes

    def _located_points(self):
        """The source tetrahedron of each quadrature point ((T, 4)) and the points' distances outside;
        every point beyond its body's limit in one refusal, indexed among all quadrature points."""
        self._allows("conserve")
        if self._points is None:
            pts, _ = RULE2
            body = tet_bodies(self.target_mesh)
            corner = self.target_mesh.nodes[self.target_mesh.tets]
            tets = np.empty((len(self.target_mesh.tets), len(pts)), dtype=np.int64)
            dist = np.zeros(tets.size)
            refused = []
            chunk = max(1, BLOCK // len(pts))
            for s in range(0, len(self.target_mesh.tets), chunk):
                x = np.einsum("qa,tab->tqb", pts, corner[s:s + chunk]).reshape(-1, 3)
                try:
                    tet, _, d = evaluate_at(self._source, x, np.repeat(body[s:s + chunk], len(pts)), limit=self._limit)
                except TransferRefused as e:
                    refused.append((s * len(pts) + e.nodes, e.bodies, e.distances, e.limits, e.points))
                    continue
                tets[s:s + chunk] = tet.reshape(-1, len(pts))
                dist[s * len(pts):s * len(pts) + len(d)] = d
            if refused:
                raise TransferRefused(*(np.concatenate([r[i] for r in refused]) for i in range(5)))
            self._points = (tets, dist)
        return self._points

    @property
    def nodes_outside(self) -> int:
        return int((self._located_nodes()[2] > 0).sum())

    @property
    def max_outside(self) -> float:
        d = self._located_nodes()[2]
        return float(d.max()) if len(d) else 0.0

    @property
    def points_outside(self) -> int:
        return int((self._located_points()[1] > 0).sum())

    @property
    def max_outside_points(self) -> float:
        d = self._located_points()[1]
        return float(d.max()) if len(d) else 0.0

    def interpolate(self, values) -> Interpolated:
        """The nodal P1 source field ``values`` ((Ns,) or (Ns, k)) at the target's nodes (section 9.2)."""
        tet, bary, dist = self._located_nodes()
        return _interpolated(self.source_mesh, values, tet, bary, dist)

    def conserve(self, density) -> Conserved:
        """The density ``density`` (one value per source tetrahedron) on the target's tetrahedra
        (section 9.3): the raw quadrature density, then each body rescaled by S_b / R_b."""
        source, target = self.source_mesh, self.target_mesh
        density = np.asarray(density, dtype=float)
        if density.shape != (len(source.tets),):
            raise ValueError(f"a density has one value per source tetrahedron ({len(source.tets)}), got {density.shape}")
        tets, dist = self._located_points()
        _, wts = RULE2
        raw = (density[tets] * wts).sum(axis=1)
        vs, vt = volumes(source), volumes(target)
        body, sbody = tet_bodies(target), tet_bodies(source)
        out = np.empty_like(raw)
        per = {}
        for b in sorted(set(body.tolist())):
            sb = float(vs[sbody == b] @ density[sbody == b])
            mask = body == b
            rb = float(vt[mask] @ raw[mask])
            scale = sb / rb if rb != 0.0 else (1.0 if sb == 0.0 else np.nan)
            out[mask] = raw[mask] * scale
            per[b] = {"total_source": sb, "total_raw": rb, "total_target": float(vt[mask] @ out[mask])}
        ts = sum(v["total_source"] for v in per.values())
        tr = sum(v["total_raw"] for v in per.values())
        tt = sum(v["total_target"] for v in per.values())
        rel = (lambda x: (x - ts) / ts if ts != 0.0 else 0.0)
        return Conserved(raw, out, per, ts, tr, tt, rel(tr), rel(tt), int((dist > 0).sum()),
                         float(dist.max()) if len(dist) else 0.0)


#: what a TransferPlan moves: nodal fields, densities, or both
MOVES = ("interpolate", "conserve", "both")


def plan_transfer(source_mesh: Mesh3D, target_mesh: Mesh3D, *, outside_distance_limit, moves="both",
                  prepared: Source | None = None) -> TransferPlan:
    """Locate in the source, once, what the plan moves (``outside_distance_limit`` as in
    :func:`interpolate_p1`): ``moves="interpolate"`` the target's nodes, for nodal fields
    (:meth:`TransferPlan.interpolate`); ``"conserve"`` its quadrature points, for densities
    (:meth:`TransferPlan.conserve`); ``"both"`` (the default) both. Each method then moves any number of
    fields without searching again; the other method of a one-kind plan raises ValueError. Raises
    :class:`TransferRefused` here, as the one-shot function of the same kind would: every target node beyond
    its body's limit (indices among the nodes), or every quadrature point beyond it (indices among the 4 T
    quadrature points, tetrahedron t's being 4 t to 4 t + 3); with ``"both"`` the nodes' refusal first."""
    return TransferPlan(source_mesh, target_mesh, _checked_limit(outside_distance_limit), prepared, moves=moves,
                        locate=True)
