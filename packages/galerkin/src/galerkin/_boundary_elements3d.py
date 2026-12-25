# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P1 Galerkin boundary elements of the exterior Helmholtz problem on closed triangulated surfaces.

Private numerical core of galerkin.acoustics3d_boundary. Time dependence exp(-i omega t), kernel
G = exp(i k r) / (4 pi r), n the unit normal of a triangle pointing from the body into the fluid. With p in the
continuous P1 space and q = dp/dn constant per triangle, the Burton-Miller equation tested with the P1 functions is

    (M/2 - K + alpha W) p = (p_inc + alpha dp_inc/dn, .) - V q - alpha (M'/2 + K') q,

V, K and K' the single, double and adjoint double layers, M and M' the P1-P1 and P1-P0 mass matrices and W minus the
hypersingular operator, integrated by parts on the closed surface (Maue):

    W_ij = int int G (curl phi_i . curl phi_j - k^2 n_x . n_y phi_i phi_j).

Only weakly singular integrals remain. Pairs of triangles that share a vertex, an edge or all three vertices use the
Sauter-Schwab coordinates, which cancel the singularity, with Gauss points per direction; pairs whose centroids are
closer than ``near`` longest edges use a tensor rule; all others use a symmetric rule per triangle.

The blocks run on worker threads (core.threads), so their code calls no BLAS: its own threads would compete.
"""
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.linalg import LinAlgWarning, lu_factor, lu_solve
from scipy.spatial import cKDTree
from scipy.special import spherical_jn
import warnings

from .core.threads import ordered_stream, thread_count


@dataclass(frozen=True)
class Quadrature:
    """far: points per triangle of separated pairs (3 or 6); singular: Gauss points per direction of touching pairs;
    near: centroid distance, in longest edges, below which a pair is near; near_points: points per direction there."""
    far: int = 3
    singular: int = 4
    near: float = 2.5
    near_points: int = 3


DEFAULT = Quadrature()
REFINED = Quadrature(far=6, singular=7, near=4.0, near_points=6)

_BLOCK_ENTRIES = 2 ** 18         # kernel evaluations of one far block (2 MiB per array: near the caches)
_CHUNK = 20_000                 # kernel evaluations of one near chunk
_PAIR_STEP = 20_000             # near or touching pairs corrected per result (bounds the pending results)
_FIXED_BYTES = 192 * 2 ** 20    # libraries' own buffers (BLAS packing), small arrays and the allocator's slack


def _six_points():
    points, weights = [], []
    for t, w in ((0.445948490915965, 0.223381589678011), (0.091576213509771, 0.109951743655322)):
        for i in range(3):
            row = [t, t, t]
            row[i] = 1.0 - 2.0 * t
            points.append(row)
            weights.append(w)
    weights = np.array(weights)
    return np.array(points), weights / weights.sum()


FAR_RULES = {3: (np.array([[4.0, 1.0, 1.0], [1.0, 4.0, 1.0], [1.0, 1.0, 4.0]]) / 6.0, np.full(3, 1.0 / 3.0)),
              6: _six_points()}


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def triangle_rule(n):
    """Barycentric points (n^2, 3) and weights summing to 1 of the collapsed tensor Gauss rule."""
    x, w = _gauss(n)
    x1 = np.repeat(x, n)
    x2 = x1 * np.tile(x, n)
    return np.stack([1.0 - x1, x1 - x2, x2], axis=1), 2.0 * x1 * np.repeat(w, n) * np.tile(w, n)


def singular_rule(kind, n):
    """Sauter-Schwab rule of a pair of triangles: barycentric points on each and weights summing to 1.

    ``kind`` is "same", "edge" (vertices 0 and 1 shared, in this order) or "vertex" (vertex 0 shared).
    S. Sauter, C. Schwab, Boundary Element Methods, Springer 2011, section 5.2.
    """
    g, w = _gauss(n)
    xi, a, b, c = (v.ravel() for v in np.meshgrid(g, g, g, g, indexing="ij"))
    weight = np.einsum("i,j,k,l->ijkl", w, w, w, w).ravel()
    if kind == "same":
        jacobian = xi ** 3 * a ** 2 * b
        half = [(xi, xi * (1 - a + a * b), xi * (1 - a * b * c), xi * (1 - a)),
                (xi, xi * a * (1 - b + b * c), xi * (1 - a * b), xi * a * (1 - b)),
                (xi * (1 - a * b * c), xi * a * (1 - b * c), xi, xi * a * (1 - b))]
        regions = [(*r, jacobian) for r in half] + [(r[2], r[3], r[0], r[1], jacobian) for r in half]
    elif kind == "edge":
        first = xi ** 3 * a ** 2
        other = first * b
        regions = [(xi, xi * a * c, xi * (1 - a * b), xi * a * (1 - b), first),
                   (xi, xi * a, xi * (1 - a * b * c), xi * a * b * (1 - c), other),
                   (xi * (1 - a * b), xi * a * (1 - b), xi, xi * a * b * c, other),
                   (xi * (1 - a * b * c), xi * a * b * (1 - c), xi, xi * a, other),
                   (xi * (1 - a * b * c), xi * a * (1 - b * c), xi, xi * a * b, other)]
    elif kind == "vertex":
        jacobian = xi ** 3 * b
        regions = [(xi, xi * a, xi * b, xi * b * c, jacobian), (xi * b, xi * b * c, xi, xi * a, jacobian)]
    else:
        raise ValueError(kind)
    x1, x2, y1, y2 = (np.concatenate([r[i] for r in regions]) for i in range(4))
    weights = 4.0 * np.concatenate([r[4] * weight for r in regions])
    return np.stack([1 - x1, x1 - x2, x2], axis=1), np.stack([1 - y1, y1 - y2, y2], axis=1), weights


class SurfaceGeometry:
    """Areas, normals, longest edges and surface curls of the P1 functions of an oriented triangulation."""

    def __init__(self, nodes, triangles):
        self.triangles = triangles
        self.num_nodes = len(nodes)
        self.origin = nodes.mean(axis=0)            # local coordinates keep the digits of a surface far from 0
        self.nodes = nodes - self.origin
        corners = self.corners = self.nodes[triangles]
        cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        twice = np.sqrt(np.sum(cross ** 2, axis=1))
        self.area = 0.5 * twice
        self.normal = cross / np.where(twice > 0, twice, 1.0)[:, None]
        self.centroid = corners.mean(axis=1)
        self.longest = np.sqrt(np.sum((corners - np.roll(corners, 1, axis=1)) ** 2, axis=2)).max(axis=1)
        opposite = np.stack([corners[:, (i + 2) % 3] - corners[:, (i + 1) % 3] for i in range(3)], axis=1)
        self.curl = opposite / np.where(twice > 0, twice, 1.0)[:, None, None]

    @property
    def equivalent_radius(self):
        return float(np.sqrt(self.area.sum() / (4.0 * np.pi)))

    def points(self, rule):
        """(T, Q, 3) physical points of a barycentric rule, relative to ``origin``."""
        return np.einsum("qa,tai->tqi", rule, self.corners)

    def lumped_mass(self):
        return np.bincount(self.triangles.ravel(), np.repeat(self.area / 3.0, 3), minlength=self.num_nodes)

    def mass(self):
        """The dense-free P1 mass matrix (sparse)."""
        local = self.area[:, None, None] * (np.ones((3, 3)) + np.eye(3)) / 12.0
        rows = np.repeat(self.triangles, 3, axis=1).ravel()
        cols = np.tile(self.triangles, (1, 3)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(self.num_nodes, self.num_nodes))


def coupling(k, radius):
    """alpha = i / max(k, 1/radius): i/k where the surface is large, bounded at low frequency, where i/k would
    multiply the discretization error of K' by 1/(k radius)."""
    return 1j / max(k, 1.0 / radius)


def touching_pairs(triangles, num_nodes):
    """{"same" | "edge" | "vertex": (I, J, PI, PJ)}: ordered pairs that share vertices, with the local vertex orders
    that put the shared vertices first and in the same order."""
    count = len(triangles)
    incidence = sp.csr_matrix((np.ones(3 * count, dtype=np.int64), (np.repeat(np.arange(count), 3), triangles.ravel())),
                              shape=(count, num_nodes))
    shared = (incidence @ incidence.T).tocsr()
    shared.sort_indices()
    shared = shared.tocoo()
    out = {}
    for number, name in ((3, "same"), (2, "edge"), (1, "vertex")):
        pick = shared.data == number
        i, j = shared.row[pick].astype(np.int64), shared.col[pick].astype(np.int64)
        equal = triangles[i][:, :, None] == triangles[j][:, None, :]
        order_i = np.argsort(~equal.any(axis=2), axis=1, kind="stable")
        order_j = np.argsort(~equal.any(axis=1), axis=1, kind="stable")
        if name == "same":
            order_i = order_j = np.tile(np.arange(3), (len(i), 1))
        elif name == "edge":
            swapped = triangles[i, order_i[:, 0]] != triangles[j, order_j[:, 0]]
            order_j[swapped] = order_j[swapped][:, [1, 0, 2]]
        out[name] = (i, j, order_i, order_j)
    return out


def near_pairs(geometry, ratio, touching):
    """Ordered pairs (I, J) that share no vertex and whose centroids are closer than ratio * longest edge."""
    count = len(geometry.triangles)
    tree = cKDTree(geometry.centroid)
    lists = tree.query_ball_point(geometry.centroid, ratio * geometry.longest)
    i = np.repeat(np.arange(count), [len(v) for v in lists])
    j = np.concatenate([np.asarray(v, dtype=np.int64) for v in lists])
    key = np.unique(np.concatenate([i * count + j, j * count + i]))         # near for either triangle
    known = np.concatenate([p[0] * count + p[1] for p in touching.values()])
    key = key[~np.isin(key, known)]
    return key // count, key % count


def _distance(ax, ay, az):
    return np.sqrt(ax * ax + ay * ay + az * az)


def _block_triangles(count, q):
    return max(4, _BLOCK_ENTRIES // (count * q * q))


class _FarOperator:
    """The separated pairs, a block of test triangles at a time."""

    def __init__(self, geometry, k, beta, rule, excluded, velocity):
        g = self.geometry = geometry
        self.k, self.beta = k, beta
        points, weights = rule
        self.q = q = len(weights)
        count = len(g.triangles)
        self.points = np.ascontiguousarray(g.points(points).reshape(-1, 3))
        self.normal = np.repeat(g.normal, q, axis=0)
        self.offset = np.sum(self.points * self.normal, axis=1)
        w = (g.area[:, None] * weights).ravel()
        rows = np.arange(count * q)
        self.shape = sp.csr_matrix(((w[:, None] * np.tile(points, (count, 1))).ravel(),
                                    (np.repeat(rows, 3), np.repeat(g.triangles, q, axis=0).ravel())),
                                   shape=(count * q, g.num_nodes))
        self.gather = self.shape.T.tocsr()                       # (N, points): trial functions
        self.sum = sp.csr_matrix((w, (rows // q, rows)), shape=(count, count * q))
        self.curl = [sp.csr_matrix((g.curl[:, :, c].ravel(), (np.repeat(np.arange(count), 3), g.triangles.ravel())),
                                   shape=(count, g.num_nodes)) for c in range(3)]
        self.curl_gather = [c.T.tocsr() for c in self.curl]
        order = np.argsort(excluded[0], kind="stable")
        self.excluded = excluded[0][order], excluded[1][order]
        self.velocity = velocity
        self.step = _block_triangles(count, q)

    def blocks(self):
        return range(0, len(self.geometry.triangles), self.step)

    def __call__(self, start):
        g, q, k, beta = self.geometry, self.q, self.k, self.beta
        stop = min(start + self.step, len(g.triangles))
        a, b = start * q, stop * q
        x, nx = self.points[a:b], self.normal[a:b]
        y, ny = self.points, self.normal
        r = _distance(*(y[None, :, c] - x[:, c, None] for c in range(3)))
        low, high = np.searchsorted(self.excluded[0], [start, stop])
        local, trial = self.excluded[0][low:high] - start, self.excluded[1][low:high]
        rows = (local[:, None, None] * q + np.arange(q)[None, :, None]).repeat(q, axis=2)
        cols = (trial[:, None, None] * q + np.arange(q)[None, None, :]).repeat(q, axis=1)
        r[rows, cols] = 1.0
        inverse = 1.0 / r
        g0 = inverse / (4.0 * np.pi)
        g0[rows, cols] = 0.0
        phase = k * r
        real, imag = g0 * np.cos(phase), g0 * np.sin(phase)
        dn = self.offset[None, :] - sum(x[:, c, None] * ny[None, :, c] for c in range(3))        # (y - x) . n_y
        dot = sum(nx[:, c, None] * ny[None, :, c] for c in range(3))
        # -dG/dn_y - alpha k^2 n.n' G = G (u + i v)
        u = dn * inverse
        v = -k * u - beta * k * k * dot
        u = u * inverse
        shape = self.shape[a:b]
        nodes = np.unique(g.triangles[start:stop])
        test = shape[:, nodes].T.tocsr()
        curls = [c[start:stop][:, nodes].T.tocsr() for c in self.curl]
        total = self.sum[start:stop, a:b]
        out = np.empty((len(nodes), g.num_nodes), dtype=complex)
        out.real = self._project(test, real * u - imag * v)
        out.imag = self._project(test, imag * u + real * v)
        curl_real, curl_imag = (np.zeros((len(nodes), g.num_nodes)) for _ in range(2))
        for part, kernel in ((curl_real, real), (curl_imag, imag)):
            summed = (self.sum @ (total @ kernel).T).T                                             # triangle pairs
            for c in range(3):
                part += curls[c] @ (self.curl_gather[c] @ summed.T).T
        out.real -= beta * curl_imag                                                       # alpha = i beta
        out.imag += beta * curl_real
        load = None
        if self.velocity is not None:
            dx = self.offset[a:b, None] - sum(nx[:, c, None] * y[None, :, c] for c in range(3))        # (x - y) . n_x
            # -(G + alpha dG/dn_x) = G (u + i v)
            v = beta * dx * inverse
            u = k * v - 1.0
            v = v * inverse
            summed = (self.sum @ (test @ (real * u - imag * v)).T).T \
                + 1j * (self.sum @ (test @ (imag * u + real * v)).T).T
            load = summed if isinstance(self.velocity, str) else np.einsum("nt,tl->nl", summed, self.velocity)
        return nodes, out, load

    def _project(self, test, kernel):
        return test @ (self.gather @ kernel.T).T


def _pair_correction(geometry, k, beta, i, j, order_i, order_j, rule, velocity):
    """(nodes_i, nodes_j, matrices, loads) of listed triangle pairs with one rule per pair."""
    g = geometry
    bx, by, weights = rule
    alpha = 1j * beta
    ti = np.take_along_axis(g.triangles[i], order_i, axis=1)
    tj = np.take_along_axis(g.triangles[j], order_j, axis=1)
    matrices = np.empty((len(i), 3, 3), dtype=complex)
    loads = None if velocity is None else np.empty((len(i), 3), dtype=complex)
    products = (bx[:, :, None] * by[:, None, :]).reshape(-1, 9)
    step = max(1, _CHUNK // len(weights))
    for s in range(0, len(i), step):
        part = slice(s, s + step)
        a, b = i[part], j[part]
        xs, ys = g.nodes[ti[part]], g.nodes[tj[part]]
        d = [np.einsum("qv,pv->qp", by, ys[:, :, c]) - np.einsum("qv,pv->qp", bx, xs[:, :, c]) for c in range(3)]
        nx, ny = g.normal[a], g.normal[b]
        r = _distance(*d)
        area = g.area[a] * g.area[b]
        green = np.exp(1j * k * r) / (4.0 * np.pi * r) * weights[:, None] * area
        radial = green * (1j * k * r - 1.0) / (r * r)
        dn = d[0] * ny[:, 0] + d[1] * ny[:, 1] + d[2] * ny[:, 2]
        dot = np.sum(nx * ny, axis=1)
        kernel = -radial * dn - alpha * k * k * dot * green
        curl_i = np.take_along_axis(g.curl[a], order_i[part][:, :, None], axis=1)
        curl_j = np.take_along_axis(g.curl[b], order_j[part][:, :, None], axis=1)
        matrices[part] = np.einsum("qp,qm->pm", kernel, products).reshape(-1, 3, 3) \
            + alpha * green.sum(axis=0)[:, None, None] * np.einsum("tai,tbi->tab", curl_i, curl_j)
        if loads is not None:
            dx = d[0] * nx[:, 0] + d[1] * nx[:, 1] + d[2] * nx[:, 2]
            loads[part] = -np.einsum("qp,qv->pv", green - alpha * radial * dx, bx)
    return ti, tj, matrices, loads


def workspace_bytes(num_triangles, num_nodes, threads=None):
    """Estimated peak bytes of ``solve``: the matrix (factored in place) plus the integration's temporary arrays."""
    threads = thread_count() if threads is None else threads
    q = len(FAR_RULES[DEFAULT.far][1])
    tested = _block_triangles(num_triangles, q) * q                                  # test points of one far block
    block = 13 * 8 * tested * q * num_triangles + 6 * 16 * tested * num_nodes
    pairs = 80 * num_triangles * 8 * 8 + 2 * _PAIR_STEP * 16 * 24                     # pair lists and pending results
    return int(16 * num_nodes ** 2 + (threads + 1) * block + pairs + _FIXED_BYTES)


def _rows(num_nodes):
    return np.zeros((num_nodes, num_nodes), dtype=complex)


#: ``velocity=EACH`` of ``assemble``: the load operator itself, one column per triangle
EACH = "each"


def assemble(geometry, k, alpha, velocity=None, quadrature=DEFAULT):
    """(A, B): the Burton-Miller matrix (N, N) and the loads -(V + alpha (M'/2 + K')) q (N, L) of the columns q of
    ``velocity`` (T, L), the normal derivatives dp/dn per triangle (None without them). With ``velocity=EACH``, B is the
    (N, T) matrix of that operator, as for the identity, without an array of T by T."""
    g, beta = geometry, alpha.imag
    touching = touching_pairs(g.triangles, g.num_nodes)
    near = near_pairs(g, quadrature.near, touching)
    excluded = tuple(np.concatenate([touching[n][c] for n in touching] + [near[c]]) for c in (0, 1))
    matrix = _rows(g.num_nodes)
    each = isinstance(velocity, str) and velocity == EACH
    columns = 0 if velocity is None else len(g.triangles) if each else velocity.shape[1]
    loads = None if velocity is None else np.zeros((g.num_nodes, columns), dtype=complex)
    far = _FarOperator(g, k, beta, FAR_RULES[quadrature.far], excluded, velocity)
    for nodes, block, load in ordered_stream(far, far.blocks()):
        matrix[nodes] += block
        if loads is not None:
            loads[nodes] += load
    del far
    work = [(touching[name][0], touching[name][1], touching[name][2], touching[name][3],
             singular_rule(name, quadrature.singular)) for name in touching]
    points, weights = triangle_rule(quadrature.near_points)
    q = len(weights)
    plain = np.tile(np.arange(3), (len(near[0]), 1))
    work.append((*near, plain, plain, (np.repeat(points, q, axis=0), np.tile(points, (q, 1)),
                                       np.repeat(weights, q) * np.tile(weights, q))))
    items = [(n, s) for n, w in enumerate(work) for s in range(0, len(w[0]), _PAIR_STEP)]

    def correct(item):
        i, j, order_i, order_j, rule = work[item[0]]
        part = slice(item[1], item[1] + _PAIR_STEP)
        return j[part], _pair_correction(g, k, beta, i[part], j[part], order_i[part], order_j[part], rule, velocity)

    for j, (ti, tj, matrices, vectors) in ordered_stream(correct, items):
        np.add.at(matrix, (ti[:, :, None], tj[:, None, :]), matrices)
        if each:
            np.add.at(loads, (ti, j[:, None]), vectors)
        elif loads is not None:
            for column in range(loads.shape[1]):
                np.add.at(loads[:, column], ti, vectors * velocity[j, column][:, None])
    mass = g.mass().tocoo()
    np.add.at(matrix, (mass.row, mass.col), 0.5 * mass.data)
    if each:
        np.add.at(loads, (g.triangles, np.arange(len(g.triangles))[:, None]), -0.5 * alpha * g.area[:, None] / 3.0)
    elif loads is not None:
        moment = g.area[:, None] / 3.0 * velocity
        for column in range(loads.shape[1]):
            loads[:, column] -= 0.5 * alpha * np.bincount(g.triangles.ravel(), np.repeat(moment[:, column].real, 3),
                                                          minlength=g.num_nodes)
            loads[:, column] -= 0.5j * alpha * np.bincount(g.triangles.ravel(), np.repeat(moment[:, column].imag, 3),
                                                           minlength=g.num_nodes)
    return matrix, loads


def surface_load(geometry, function, points_per_direction=4):
    """(N,) integrals of ``function(points, normals)`` against the P1 functions; points are relative to ``origin``."""
    g = geometry
    rule, weights = triangle_rule(points_per_direction)
    x = g.points(rule)
    values = function(x.reshape(-1, 3), np.repeat(g.normal, len(weights), axis=0)).reshape(len(g.triangles), -1)
    local = (values * weights * g.area[:, None]) @ rule
    out = np.zeros(g.num_nodes, dtype=complex)
    np.add.at(out, g.triangles, local)
    return out


def solve(matrix, loads):
    """The solution of ``matrix x = loads``; ``matrix`` is overwritten by its LU factors."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        try:
            factor = lu_factor(matrix.T, overwrite_a=True, check_finite=False)      # .T is Fortran-ordered: no copy
        except LinAlgWarning:
            raise ValueError("singular boundary-element system") from None
    solution = lu_solve(factor, loads, trans=1, check_finite=False)
    if not np.all(np.isfinite(solution)):
        raise ValueError("singular boundary-element system")
    return solution


def closest_distance(point, corners):
    """(T,) distances from ``point``, one (3,) or one per triangle (T, 3), to the triangles ``corners`` (T, 3, 3)."""
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    normal = np.cross(b - a, c - a)
    square = np.sum(normal ** 2, axis=1)
    offset = np.sum((point - a) * normal, axis=1)
    foot = point - (offset / square)[:, None] * normal
    inside = np.ones(len(corners), dtype=bool)
    best = np.full(len(corners), np.inf)
    for p, q in ((a, b), (b, c), (c, a)):
        edge = q - p
        inside &= np.sum(np.cross(edge, foot - p) * normal, axis=1) >= 0.0
        t = np.clip(np.sum((point - p) * edge, axis=1) / np.sum(edge ** 2, axis=1), 0.0, 1.0)
        best = np.minimum(best, np.sqrt(np.sum((point - p - t[:, None] * edge) ** 2, axis=1)))
    return np.where(inside, np.abs(offset) / np.sqrt(square), best)


def pair_gaps(geometry, i, j):
    """((P,) gaps, (P,) longest edges) of the triangle pairs (i, j): the smallest distance from the corners and the
    centroid of either triangle to the other one."""
    g = geometry
    gap = np.full(len(i), np.inf)
    for a, b in ((i, j), (j, i)):
        for point in (*(g.corners[a, c] for c in range(3)), g.centroid[a]):
            gap = np.minimum(gap, closest_distance(point, g.corners[b]))
    longest = np.maximum(g.longest[i], g.longest[j])
    return gap, longest


def facing_distance(geometry, i, j, degrees=30.0):
    """(P,) distance from the centroid of triangle i, along its normal to either side, to where the line meets
    triangle j (inf where it does not): the local thickness of a body, or the width of a slit in it. Only triangles
    whose normals are opposite within ``degrees`` face each other, so that the sides of an ordinary edge do not."""
    g = geometry
    a, b, c = (g.corners[j, n] for n in range(3))
    normal = g.normal[i]
    along = np.sum(normal * g.normal[j], axis=1)
    offset = np.sum((a - g.centroid[i]) * g.normal[j], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        distance = np.where(along < -np.cos(np.radians(degrees)), offset / along, np.inf)
    hit = g.centroid[i] + np.where(np.isfinite(distance), distance, 0.0)[:, None] * normal
    inside = np.isfinite(distance)
    for p, q in ((a, b), (b, c), (c, a)):
        inside &= np.sum(np.cross(q - p, hit - p) * g.normal[j], axis=1) >= 0.0
    return np.where(inside, np.abs(distance), np.inf)


def one_across(geometry, owner):
    """The largest part of a body's area in triangles all of whose corners lie on sharp edges, where the normal turns by
    more than 75 degrees: sides with one element across. ``owner`` (T,) the body of each triangle."""
    g = geometry
    t = g.triangles
    pairs = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    order = np.lexsort((pairs[:, 1], pairs[:, 0])).reshape(-1, 2)                  # closed: two triangles to an edge
    side = np.tile(np.arange(len(t)), 3)[order]
    sharp = np.sum(g.normal[side[:, 0]] * g.normal[side[:, 1]], axis=1) < np.cos(np.radians(75.0))
    on = np.zeros(g.num_nodes, dtype=bool)
    on[pairs[order[sharp, 0]]] = True
    across = on[t].all(axis=1)
    return float(np.max(np.bincount(owner, g.area * across) / np.bincount(owner, g.area)))


def lacking_volume(geometry, owner, volume):
    """(B,) the part of each body's ``volume`` (B,) that its flat faces leave out (negative where they add to it) if edges
    turning by less than 55 degrees draw a smooth surface; ``owner`` (T,) the body of each triangle.

    Triangles that meet at less than one degree are one face, unless together they turn by more, so that splitting them changes nothing. Over a face the smooth surface
    stands h = c - x.K x/2 high: at the middle of every edge that it rounds its slope is the tangent of half the turn, outwards, which
    gives K by least squares (nothing across a pair of sharp edges), and h is zero on average at the ends of those edges."""
    g, t = geometry, geometry.triangles
    count = len(t)
    pairs = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    order = np.lexsort((pairs[:, 1], pairs[:, 0])).reshape(-1, 2)                  # closed: two triangles to an edge
    side = np.tile(np.arange(count), 3)[order]
    cosine = np.sum(g.normal[side[:, 0]] * g.normal[side[:, 1]], axis=1)

    def joined(flat):
        faces, face = connected_components(sp.coo_matrix((np.ones(np.count_nonzero(flat)), side[flat].T), shape=(count, count)), directed=False)
        normal = np.stack([np.bincount(face, g.area * g.normal[:, c], minlength=faces) for c in range(3)], axis=1)
        normal /= np.maximum(np.sqrt(np.sum(normal ** 2, axis=1)), 1e-300)[:, None]
        bent = np.bincount(face, np.sum(normal[face] * g.normal, axis=1) < np.cos(np.radians(1.0)), minlength=faces) > 0
        return faces, face, normal, bent
    flat = cosine > np.cos(np.radians(1.0))
    faces, face, normal, bent = joined(flat)
    if np.any(bent):                                                               # a chain of small turns is not one plane
        flat &= ~bent[face[side[:, 0]]] | (cosine > np.cos(np.radians(0.01)))
        faces, face, normal, bent = joined(flat)
    round_ = ~flat & (cosine > np.cos(np.radians(55.0))) & (face[side[:, 0]] != face[side[:, 1]])
    if not np.any(round_):
        return np.zeros(len(volume))

    def gathered(values, index):
        return np.stack([np.bincount(index, v, minlength=faces) for v in values.reshape(len(values), -1).T], axis=1)
    area = np.bincount(face, g.area, minlength=faces)
    helper = np.eye(3)[np.argmin(np.abs(normal), axis=1)]
    first = np.cross(normal, helper)
    first /= np.sqrt(np.sum(first ** 2, axis=1))[:, None]
    basis = np.stack([first, np.cross(normal, first)], axis=1)                     # (faces, 2, 3)
    # each whole line on which two faces meet at a rounded turn, as either of the two sees it, however it is split: where it is, how
    # long, and the slope of the smooth surface there
    one, other = side[round_].T
    ends = g.nodes[pairs[order[round_, 0]]]
    along = ends[:, 1] - ends[:, 0]
    part = np.sqrt(np.sum(along ** 2, axis=1))
    low, high = np.sort(face[side[round_]], axis=1).T
    _, line = np.unique(low.astype(np.int64) * faces + high, return_inverse=True)
    lines = int(line.max()) + 1
    length = np.bincount(line, part, minlength=lines)
    middle = np.stack([np.bincount(line, part * v, minlength=lines) for v in ends.mean(axis=1).T], axis=1) / length[:, None]
    some = np.zeros(lines, dtype=np.int64)
    some[line] = np.arange(len(line))                                              # one of its edges tells the direction
    along = along[some] / part[some, None]
    own = np.concatenate([one[some], other[some]])
    opposite = np.concatenate([other[some], one[some]])
    along, middle, length = np.tile(along, (2, 1)), np.tile(middle, (2, 1)), np.tile(length, 2)
    ends = np.stack([middle - 0.5 * length[:, None] * along, middle + 0.5 * length[:, None] * along], axis=1)
    outward = np.cross(along, g.normal[own])
    outward *= np.sign(np.sum(outward * (np.tile(g.nodes[pairs[order[round_, 0]]][some, 0], (2, 1)) - g.corners[own].mean(axis=1)), axis=1))[:, None]
    turn = np.arccos(np.clip(np.sum(g.normal[own] * g.normal[opposite], axis=1), -1.0, 1.0))
    turn *= np.sign(np.sum(outward * g.normal[opposite], axis=1))                  # positive over a ridge
    f = face[own]
    total = np.maximum(np.bincount(f, length, minlength=faces), 1e-300)
    centre = gathered(length[:, None] * middle, f) / total[:, None]
    size = np.sqrt(area)
    x = np.einsum("eij,ej->ei", basis[f], middle - centre[f]) / size[f, None]
    # a line bends the surface no further than the narrower of its two faces is wide, or a small chamfer would round a whole side
    middles_of = gathered(g.area[:, None] * g.corners.mean(axis=1), face) / area[:, None]
    wide = np.maximum(np.sum(outward * (middle - middles_of[f]), axis=1), 0.0)
    ratio = np.divide(np.roll(wide, len(wide) // 2), wide, out=np.ones_like(wide), where=wide > 0.0)
    slope = np.einsum("eij,ej->ei", basis[f], outward) * (np.tan(turn / 2.0) * np.minimum(1.25 * ratio, 1.0) ** 2)[:, None]
    slope -= (gathered(length[:, None] * slope, f) / total[:, None])[f]
    rows = np.zeros((len(f), 2, 3))                                                # K = [[a, b], [b, c]] times the size
    rows[:, 0, 0], rows[:, 0, 1], rows[:, 1, 1], rows[:, 1, 2] = x[:, 0], x[:, 1], x[:, 0], x[:, 1]
    left = gathered(length[:, None, None] * np.einsum("eki,ekj->eij", rows, rows), f).reshape(-1, 3, 3) / total[:, None, None]
    right = gathered(length[:, None] * np.einsum("eki,ek->ei", rows, slope), f) / total[:, None]
    a, b, c = np.einsum("fij,fj->fi", np.linalg.pinv(left, rcond=1e-3, hermitian=True), right).T
    # a face with ridges only does not bend inwards in any direction, nor one with valleys only outwards
    ridge, valley = (np.bincount(f, sign * turn > 0.0, minlength=faces) > 0 for sign in (1.0, -1.0))
    value, vector = np.linalg.eigh(np.stack([a, b, b, c], axis=1).reshape(-1, 2, 2))
    value = np.clip(value, np.where(valley, -np.inf, 0.0)[:, None], np.where(ridge, np.inf, 0.0)[:, None])
    bend = np.einsum("fik,fk,fjk->fij", vector, value, vector)

    def square(points, index):                                                     # x.K x of points (n, 3)
        y = np.einsum("nij,nj->ni", basis[index], points - centre[index]) / size[index, None]
        return np.einsum("ni,nij,nj->n", y, bend[index], y)
    edge = 0.5 * (square(ends[:, 0], f) + square(ends[:, 1], f))
    height = np.bincount(f, length * edge, minlength=faces) / total                # twice c
    middles = 0.5 * (g.corners + np.roll(g.corners, -1, axis=1)).reshape(-1, 3)    # they integrate a quadratic exactly
    inside = square(middles, np.repeat(face, 3)).reshape(-1, 3).mean(axis=1)
    lack = 0.5 * size[face] * (height[face] - inside) * g.area
    return np.bincount(owner, np.where(total[face] > 1e-300, lack, 0.0)) / volume


def winding_number(point, corners):
    """Signed number of turns of the closed surface about ``point`` (1 inside a body, 0 outside): solid angles."""
    a, b, c = (corners[:, i] - point for i in range(3))
    la, lb, lc = (np.sqrt(np.sum(v ** 2, axis=1)) for v in (a, b, c))
    top = np.sum(a * np.cross(b, c), axis=1)
    bottom = la * lb * lc + np.sum(a * b, axis=1) * lc + np.sum(b * c, axis=1) * la + np.sum(c * a, axis=1) * lb
    return float(np.sum(2.0 * np.arctan2(top, bottom)) / (4.0 * np.pi))


def _split(corners):
    """Every triangle (T, 3, 3) cut into four by its edges' midpoints."""
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    ab, bc, ca = 0.5 * (a + b), 0.5 * (b + c), 0.5 * (c + a)
    return np.concatenate([np.stack(t, axis=1) for t in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])


def _graded_pieces(corners, point):
    """(pieces (S, 3, 3), owner (S,)): the triangles cut into pieces no longer than their distance to ``point``."""
    owner = np.arange(len(corners))
    pieces, owners = [np.empty((0, 3, 3))], [np.empty(0, dtype=np.int64)]
    while len(corners):
        longest = np.sqrt(np.max(np.sum((corners - np.roll(corners, 1, axis=1)) ** 2, axis=2), axis=1))
        done = closest_distance(point, corners) >= longest
        pieces.append(corners[done])
        owners.append(owner[done])
        corners, owner = _split(corners[~done]), np.tile(owner[~done], 4)
    return np.concatenate(pieces), np.concatenate(owners)


def layer_potential(geometry, k, pressure, derivative, point, points_per_direction=7):
    """int p dG/dn_y - q G dS at an exterior ``point`` (relative to ``origin``). Triangles within three longest edges are
    cut into pieces no longer than their distance to the point, so that the rule holds however close the point is."""
    g = geometry
    distance = np.sqrt(np.sum((g.centroid - point) ** 2, axis=1)) / g.longest
    close = np.flatnonzero(distance < 3.0)
    pieces, owner = _graded_pieces(g.corners[close], point)
    work = [(g.corners[pick], pick, n) for pick, n in ((np.flatnonzero(distance >= 8.0), 3),
                                                       (np.flatnonzero((distance >= 3.0) & (distance < 8.0)), 5))]
    work.append((pieces, close[owner], points_per_direction))
    total = 0.0 + 0.0j
    for corners, pick, n in work:
        if len(pick) == 0:
            continue
        rule, weights = triangle_rule(n)
        y = np.einsum("qa,tai->tqi", rule, corners)
        # barycentric coordinates in the whole triangle
        edge = y - g.corners[pick, 0][:, None, :]
        first, second = g.corners[pick, 1] - g.corners[pick, 0], g.corners[pick, 2] - g.corners[pick, 0]
        twice = 2.0 * g.area[pick][:, None]
        normal = g.normal[pick]
        one = np.einsum("tqi,ti->tq", edge, np.cross(second, normal)) / twice
        two = np.einsum("tqi,ti->tq", edge, np.cross(normal, first)) / twice
        nodal = pressure[g.triangles[pick]]
        p = nodal[:, :1] * (1.0 - one - two) + nodal[:, 1:2] * one + nodal[:, 2:] * two
        area = 0.5 * np.sqrt(np.sum(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]) ** 2, axis=1))
        d = y - point
        dn = np.sum((g.corners[pick, 0] - point) * normal, axis=1)[:, None]                  # one value per triangle
        r = np.sqrt(np.sum(d ** 2, axis=2))
        green = np.exp(1j * k * r) / (4.0 * np.pi * r)
        value = green * ((1j * k * r - 1.0) / (r * r) * dn * p - derivative[pick][:, None])
        total += np.sum(value * weights * area[:, None])
    return total


def far_amplitude(geometry, k, pressure, derivative, directions, rule=None, pick=slice(None), centre=0.0):
    """F with p ~ F exp(i k r)/r, r measured from ``centre`` (relative to ``origin``), for unit ``directions`` (D, 3);
    ``pick`` limits the surface to some triangles."""
    g = geometry
    points, weights = triangle_rule(4) if rule is None else rule
    x = np.einsum("qa,tai->tqi", points, g.corners[pick]).reshape(-1, 3) - centre
    w = (g.area[pick][:, None] * weights).ravel()
    p = (pressure[g.triangles[pick]] @ points.T).ravel() * w
    q = np.repeat(derivative[pick], len(weights)) * w
    moment = p[:, None] * np.repeat(g.normal[pick], len(weights), axis=0)
    out = np.empty(len(directions), dtype=complex)
    for start in range(0, len(directions), 8):
        part = directions[start:start + 8].T
        out[start:start + 8] = np.sum(np.exp(-1j * k * (x @ part)) * (-1j * k * (moment @ part) - q[:, None]), axis=0)
    return out / (4.0 * np.pi)


def far_degree(size):
    """Harmonic degree beyond which the far field of a body of k * radius = ``size`` has no content."""
    return int(np.ceil(size + 6.0 * np.cbrt(size) + 4.0))


def sphere_rule(count):
    """Directions (D, 3) and weights summing to 4 pi, ``count`` Gauss points in cos(theta) by twice as many in phi:
    exact to degree 2 count - 1."""
    z, w = np.polynomial.legendre.leggauss(count)
    phi = np.pi * np.arange(2 * count) / count
    s = np.sqrt(1.0 - z * z)
    directions = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.repeat(z[:, None], len(phi), axis=1)],
                          axis=2).reshape(-1, 3)
    return directions, np.repeat(w * np.pi / count, len(phi))


def finer_directions(values, count):
    """``values`` on sphere_rule(n), of a function without harmonics above degree n - 1, on sphere_rule(count): exact.

    Its Fourier coefficient of order m in phi is a polynomial of cos(theta) of degree below n, times sin(theta) for odd
    m: Lagrange interpolation in cos(theta), order by order."""
    coarse = int(round(np.sqrt(len(values) / 2)))
    if coarse == count:
        return values
    z, w = np.polynomial.legendre.leggauss(coarse)
    fine = np.polynomial.legendre.leggauss(count)[0]
    barycentric = (-1.0) ** np.arange(coarse) * np.sqrt((1.0 - z * z) * w)
    gap = fine[:, None] - z[None, :]
    exact = gap == 0.0                                                                # both rules hold z = 0
    ratio = barycentric / np.where(exact, 1.0, gap)
    matrix = np.where(exact.any(axis=1)[:, None], exact, ratio / ratio.sum(axis=1)[:, None])
    order = np.rint(np.fft.fftfreq(2 * coarse) * 2 * coarse).astype(int)
    odd = order % 2 != 0
    modes = np.fft.fft(values.reshape(coarse, 2 * coarse), axis=1) / (2 * coarse)
    modes[:, odd] /= np.sqrt(1.0 - z * z)[:, None]
    modes = matrix @ modes
    modes[:, odd] *= np.sqrt(1.0 - fine * fine)[:, None]
    padded = np.zeros((count, 2 * count), dtype=complex)
    inside = np.abs(order) < coarse                                            # order n itself is empty
    padded[:, order[inside]] = modes[:, inside]
    return (np.fft.ifft(padded, axis=1) * (2 * count)).ravel()


_MOST_DIRECTIONS = 100_000
_MOST_AMPLITUDES = 4_000_000    # 64 MiB: bodies times directions kept at once


def _body_degrees(geometry, k, body):
    """((M, 3) centres of the bodies' boxes, (M,) degrees of their far fields about them)."""
    corners = geometry.corners.reshape(-1, 3)
    owner = np.repeat(body, 3)
    bodies = int(body.max()) + 1
    low, high = np.full((bodies, 3), np.inf), np.full((bodies, 3), -np.inf)
    np.minimum.at(low, owner, corners)
    np.maximum.at(high, owner, corners)
    centres = 0.5 * (low + high)
    radius = np.zeros(bodies)
    np.maximum.at(radius, owner, np.sqrt(np.sum((corners - centres[owner]) ** 2, axis=1)))
    return centres, np.array([far_degree(k * r) for r in radius])


def _intensity_plan(geometry, k, body):
    """("whole" | "bodies" | None, count of the direction rule): the cheaper way to integrate |F|^2, or None when either
    would take more than a small part of the solve (or, on few triangles, a few seconds)."""
    g = geometry
    triangles = len(g.triangles)
    samples = len(FAR_RULES[6][1]) * triangles
    limit = max(2e8, 2.0 * triangles ** 2)
    whole = far_degree(k * np.sqrt(np.max(np.sum(g.nodes ** 2, axis=1)))) + 1
    options = [(samples * 2.0 * whole ** 2, "whole", whole)] if 2 * whole ** 2 <= _MOST_DIRECTIONS else []
    bodies = int(body.max()) + 1
    if bodies > 1:
        degrees = _body_degrees(g, k, body)[1]
        top = int(np.sort(degrees)[-2:].sum())
        count = top + 1                       # the product of two amplitudes and the cut plane wave: degree 2 top
        directions = 2 * count ** 2
        if directions <= _MOST_DIRECTIONS and bodies * directions <= _MOST_AMPLITUDES:
            pairs = 0.5 * bodies * (bodies - 1)
            own = len(FAR_RULES[6][1]) * np.sum(np.bincount(body) * 2.0 * (degrees + 1.0) ** 2)
            options.append((own + directions * pairs * top / 5.0, "bodies", count))
    work, way, count = min(options, default=(np.inf, None, None))
    return (way, count) if work <= limit else (None, None)


def _plane_wave_part(degree, argument, cosine):
    """exp(-i ``argument`` ``cosine``) without its harmonics above ``degree``."""
    order = np.arange(degree + 1)
    weight = (2 * order + 1) * (-1j) ** order * spherical_jn(order, argument)
    before, legendre = np.zeros_like(cosine), np.ones_like(cosine)
    total = np.zeros(len(cosine), dtype=complex)
    for n in range(degree + 1):
        total += weight[n] * legendre
        before, legendre = legendre, ((2 * n + 1) * cosine * legendre - n * before) / (n + 1)
    return total


def _whole_intensity(geometry, k, pressure, derivative, count):
    directions, weights = sphere_rule(count)
    amplitude = far_amplitude(geometry, k, pressure, derivative, directions, FAR_RULES[6])
    return float(np.sum(weights * (amplitude.real ** 2 + amplitude.imag ** 2)))


def _intensity_by_body(geometry, k, pressure, derivative, body, count):
    """With f_a the amplitude of body a about its own centre, of degree L_a, the cross term of a and b is the integral
    of f_a conj(f_b) exp(-i k x.d), d the vector between their centres. The product has no harmonics above L_a + L_b, so
    those of the plane wave above it integrate to zero and are left out: the directions depend on the bodies' sizes
    only, not on their distances, and the result is the same integral, not an approximation of it. Each amplitude is
    computed on the directions of its own degree and carried to the common ones."""
    centres, degrees = _body_degrees(geometry, k, body)
    directions, weights = sphere_rule(count)
    amplitudes = [finer_directions(far_amplitude(geometry, k, pressure, derivative, sphere_rule(degrees[n] + 1)[0],
                                                 FAR_RULES[6], np.flatnonzero(body == n), centres[n]), count)
                  for n in range(len(centres))]
    total = sum(float(np.sum(weights * (f.real ** 2 + f.imag ** 2))) for f in amplitudes)
    for a in range(len(centres)):
        for b in range(a):
            vector = centres[a] - centres[b]
            distance = float(np.sqrt(vector @ vector))
            cosine = directions @ (vector / distance) if distance > 0.0 else np.ones(len(directions))
            phase = _plane_wave_part(int(degrees[a] + degrees[b]), k * distance, cosine)
            fa, fb = amplitudes[a], amplitudes[b]
            real, imag = fa.real * fb.real + fa.imag * fb.imag, fa.imag * fb.real - fa.real * fb.imag
            total += 2.0 * float(np.sum(weights * (real * phase.real - imag * phase.imag)))
    return total


def far_intensity(geometry, k, pressure, derivative, body):
    """The integral of |F|^2 over all directions, Pa^2 m^2, or None when it would take too long.

    ``body`` (T,) numbers the triangles' bodies. The directions that the whole amplitude needs grow with the square of
    the group's extent; far-apart bodies are integrated by body instead (the same value to rounding)."""
    way, count = _intensity_plan(geometry, k, body)
    if way is None:
        return None
    if way == "whole":
        return _whole_intensity(geometry, k, pressure, derivative, count)
    return _intensity_by_body(geometry, k, pressure, derivative, body, count)
