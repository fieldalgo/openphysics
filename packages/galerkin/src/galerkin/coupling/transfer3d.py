# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes (stage 7d prototype).

Internal module, consistent units: not part of galerkin's public API (the ``__all__`` of its
public modules). Lengths are those of the meshes (metres in galerkin).

- :func:`locate` finds, for each point, the source tetrahedron that holds it and the point's
  barycentric coordinates there, through a uniform grid of tetrahedron bounding boxes. A point on a
  shared face or edge lies in several tetrahedra; the one whose smallest barycentric coordinate is
  largest is taken, depths within ``eps`` counting as equal (on a shared face each is 0 up to
  rounding), and among equal ones the lowest tetrahedron index, so the answer depends neither on the
  order candidates are visited nor on the rounding of the coordinates.
- :func:`boundary_distance` gives each point's exact distance to the source boundary (the faces of
  one tetrahedron only) and the nearest boundary point.
- :func:`interpolate_p1` evaluates a nodal P1 source field at the target nodes. It reproduces any
  linear field to rounding.
- :func:`project_l2` is the conservative L2 projection of a nodal (P1) or element (P0) source field
  onto the target P1 space: ``M u = b`` with ``b_i = integral of phi_i f``. Because the target basis
  sums to one, the projection keeps the integral of ``f`` over the target, as exactly as ``b`` is
  integrated. ``b`` is integrated on the target mesh with a degree-2 rule on each tetrahedron
  refined ``refine`` times (8 sub-tetrahedra per level); the source field is piecewise polynomial on
  the source mesh, so the rule is not exact across source faces, and the integral error this leaves is
  reported by :func:`projection_report`.

Points of the target outside the source mesh are refused (:class:`TransferRefused`, naming them
with their distances) unless they lie within ``max_distance`` of the source boundary; such a point is
evaluated at its nearest boundary point.
"""
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from ..mesh3d import Mesh3D

#: a point is inside a tetrahedron when its smallest barycentric coordinate is at least -EPS
EPS = 1e-12
#: points located per block (bounds the candidate pairs held at once)
BLOCK = 65536


class TransferRefused(ValueError):
    """Target points outside the source mesh beyond ``max_distance``: ``nodes`` (their indices in
    the points given) and ``distances`` to the source boundary."""

    def __init__(self, nodes, distances, max_distance):
        self.nodes = np.asarray(nodes, dtype=int)
        self.distances = np.asarray(distances, dtype=float)
        self.max_distance = float(max_distance)
        worst = float(self.distances.max()) if self.distances.size else 0.0
        super().__init__(f"{self.nodes.size} point(s) lie outside the source mesh, up to {worst:.6g} from its "
                         f"boundary, beyond max_distance = {self.max_distance:.6g}")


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
        d + the largest centroid-to-vertex distance, and those are all checked."""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        dist = np.empty(len(points))
        near = np.empty_like(points)
        face = np.empty(len(points), dtype=np.int64)
        k = min(8, len(self.faces))
        _, idx = self.tree.query(points, k=k)
        idx = idx.reshape(len(points), -1)
        for i, p in enumerate(points):
            cand = idx[i]
            q = _closest_on_triangles(np.repeat(p[None], len(cand), 0), *self.tri[cand].transpose(1, 0, 2))
            d = np.linalg.norm(q - p, axis=1)
            bound = float(d.min())
            more = np.array(self.tree.query_ball_point(p, bound + self.radius), dtype=np.int64)
            q = _closest_on_triangles(np.repeat(p[None], len(more), 0), *self.tri[more].transpose(1, 0, 2))
            d = np.linalg.norm(q - p, axis=1)
            j = int(np.lexsort((more, d))[0])                    # the nearest, then the lowest face index
            dist[i], near[i], face[i] = d[j], q[j], more[j]
        return dist, near, face


def boundary_distance(source: Mesh3D, points):
    """Each point's distance to the source mesh's boundary (exact, point to triangle)."""
    return Boundary(source).nearest(points)[0]


# ---- evaluation ----------------------------------------------------------------------------------------

def _bary_in(index: SourceIndex, tet, points):
    lam = np.einsum("pij,pj->pi", index.inv[tet], points - index.x0[tet])
    lam = np.column_stack([1.0 - lam.sum(axis=1), lam])
    return lam


def evaluate_at(source: Mesh3D, points, *, max_distance=0.0, index=None, boundary=None):
    """Locate points, and place each point outside within ``max_distance`` at its nearest boundary
    point (in the tetrahedron owning that face). Returns (tet, bary, distance): ``distance`` is 0 for
    points inside. Points beyond ``max_distance`` raise :class:`TransferRefused`."""
    index = index or SourceIndex(source)
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    found = index.locate(points)
    tet, bary = found.tet.copy(), found.bary.copy()
    distance = np.zeros(len(points))
    out = np.flatnonzero(tet < 0)
    if out.size:
        boundary = boundary or Boundary(source)
        d, near, face = boundary.nearest(points[out])
        distance[out] = d
        far = d > max_distance
        if far.any():
            raise TransferRefused(out[far], d[far], max_distance)
        owner = boundary.owner[face]
        tet[out] = owner
        bary[out] = np.clip(_bary_in(index, owner, near), 0.0, None)
        bary[out] /= bary[out].sum(axis=1, keepdims=True)
    return tet, bary, distance


def interpolate_p1(source: Mesh3D, values, target: Mesh3D | np.ndarray, *, max_distance=0.0, index=None):
    """The nodal P1 source field ``values`` ((Ns,) or (Ns, k)) at the target's nodes (or at the
    points given)."""
    values = np.asarray(values, dtype=float)
    points = target.nodes if isinstance(target, Mesh3D) else np.asarray(target, dtype=float)
    tet, bary, _ = evaluate_at(source, points, max_distance=max_distance, index=index)
    corner = values[source.tets[tet]]                          # (N, 4) or (N, 4, k)
    return np.einsum("na,na...->n...", bary, corner)


# ---- conservative projection ---------------------------------------------------------------------------

# degree-2 rule on the reference tetrahedron in barycentric coordinates (weights sum to 1)
_A, _B = 0.5854101966249685, 0.1381966011250105
RULE2 = (np.array([[_A, _B, _B, _B], [_B, _A, _B, _B], [_B, _B, _A, _B], [_B, _B, _B, _A]]), np.full(4, 0.25))


def _subdivide(tets):
    """Each tetrahedron given by its 4 vertices in barycentric coordinates ((S, 4, 4)) split into 8
    by its edge midpoints (Bey's regular refinement, equal volumes)."""
    v = tets
    m = lambda i, j: 0.5 * (v[:, i] + v[:, j])
    m01, m02, m03, m12, m13, m23 = m(0, 1), m(0, 2), m(0, 3), m(1, 2), m(1, 3), m(2, 3)
    kids = [(v[:, 0], m01, m02, m03), (m01, v[:, 1], m12, m13), (m02, m12, v[:, 2], m23), (m03, m13, m23, v[:, 3]),
            (m01, m02, m03, m13), (m01, m02, m12, m13), (m02, m03, m13, m23), (m02, m12, m13, m23)]
    return np.concatenate([np.stack(k, axis=1) for k in kids])


def target_rule(refine=0):
    """A rule on the reference tetrahedron: the degree-2 rule on each of 8**refine equal sub-tetrahedra.
    Points (Q, 4) barycentric, weights (Q,) summing to 1."""
    sub = np.eye(4)[None]
    for _ in range(refine):
        sub = _subdivide(sub)
    pts = np.einsum("qa,sab->sqb", RULE2[0], sub).reshape(-1, 4)
    wts = np.tile(RULE2[1], len(sub)) / len(sub)
    return pts, wts


def source_integral(source: Mesh3D, field, kind="nodal"):
    """The exact integral of the source field: P1 nodal (the mean of the corner values times the
    volume) or P0 element values."""
    field = np.asarray(field, dtype=float)
    vol = np.abs(np.linalg.det(source.nodes[source.tets[:, 1:]] - source.nodes[source.tets[:, :1]])) / 6.0
    per = field[source.tets].mean(axis=1) if kind == "nodal" else field
    return np.einsum("t,t...->...", vol, per)


def _volumes(mesh):
    x = mesh.nodes[mesh.tets]
    return np.abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6.0


def _mass(mesh):
    from ..assembly3d import assemble_mass_3d
    return sp.csr_array(assemble_mass_3d(mesh))


def load_vector(source: Mesh3D, field, target: Mesh3D, *, kind="nodal", refine=1, max_distance=0.0):
    """b_i = integral over the target of phi_i f, by the rule of :func:`target_rule`; also the
    largest distance a quadrature point was moved onto the source boundary."""
    field = np.asarray(field, dtype=float)
    if kind not in ("nodal", "element"):
        raise ValueError(f"kind is 'nodal' or 'element', not {kind!r}")
    pts, wts = target_rule(refine)
    index = SourceIndex(source)
    boundary = None
    vol = _volumes(target)
    shape = field.shape[1:]
    b = np.zeros((target.num_nodes, *shape))
    worst = 0.0
    chunk = max(1, BLOCK // len(pts))
    corner = target.nodes[target.tets]                        # (T, 4, 3)
    for s in range(0, len(target.tets), chunk):
        c = corner[s:s + chunk]
        x = np.einsum("qa,tab->tqb", pts, c).reshape(-1, 3)
        try:
            tet, bary, dist = evaluate_at(source, x, max_distance=max_distance, index=index, boundary=boundary)
        except TransferRefused as e:
            q = len(pts)
            raise TransferRefused(np.unique((s * q + e.nodes) // q), e.distances, max_distance) from None
        worst = max(worst, float(dist.max()))
        if kind == "nodal":
            f = np.einsum("na,na...->n...", bary, field[source.tets[tet]])
        else:
            f = field[tet]
        f = f.reshape(len(c), len(pts), *shape)
        w = vol[s:s + chunk, None] * wts[None, :]               # (t, q)
        contrib = np.einsum("tq,qa,tq...->ta...", w, pts, f)    # (t, 4, ...)
        np.add.at(b, target.tets[s:s + chunk].ravel(), contrib.reshape(-1, *shape))
    return b, worst


def project_l2(source: Mesh3D, field, target: Mesh3D, *, kind="nodal", refine=1, max_distance=0.0, rtol=1e-13):
    """The conservative L2 projection onto the target's P1 space (see the module). Returns the target
    nodal values. The mass system is solved by conjugate gradients with Jacobi scaling (the P1 mass
    matrix is spectrally equivalent to its diagonal)."""
    b, _ = load_vector(source, field, target, kind=kind, refine=refine, max_distance=max_distance)
    m = _mass(target)
    d = m.diagonal()
    pre = spla.LinearOperator(m.shape, matvec=lambda v: v / d)
    cols = b.reshape(len(b), -1)
    out = np.empty_like(cols)
    for j in range(cols.shape[1]):
        u, info = spla.cg(m, cols[:, j], x0=cols[:, j] / d, rtol=rtol, atol=0.0, M=pre, maxiter=10000)
        if info:
            raise RuntimeError(f"the mass system did not converge ({info})")
        out[:, j] = u
    return out.reshape(b.shape)


def projection_report(source: Mesh3D, field, target: Mesh3D, u, *, kind="nodal", refine=1, reference_refine=4,
                      max_distance=0.0):
    """How conservative a projection is: the integral of the source field over the source mesh
    (exact), over the target mesh by the projection's own rule and by a finer reference rule, and the
    integral of the projection ``u`` (exact for P1)."""
    exact = float(source_integral(source, field, kind))
    own, _ = load_vector(source, field, target, kind=kind, refine=refine, max_distance=max_distance)
    ref, _ = load_vector(source, field, target, kind=kind, refine=reference_refine, max_distance=max_distance)
    vol = _volumes(target)
    projected = float((vol * np.asarray(u)[target.tets].mean(axis=1)).sum())
    return {"source": exact, "target_rule": float(own.sum()), "target_reference": float(ref.sum()), "projected": projected}
