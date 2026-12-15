# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact solutions and an exact-error integrator for the adaptive 2D tests (galerkin.adaptive).

The NIST adaptive-refinement benchmarks (W. F. Mitchell, "A collection of 2D elliptic problems for testing
adaptive grid refinement algorithms", Appl. Math. Comput. 220 (2013) 350-364): the reentrant corner (L),
the peak (P, alpha = 1000) and the mild wave front (W, alpha = 20). The solution gradient is rebuilt
here from a result's temperature, mesh and P2 edges and integrated against the closed-form gradient,
independently of galerkin's estimator. Elements at the L corner are split toward it.
"""
from __future__ import annotations

import numpy as np

TWO_PI = 2.0 * np.pi


# -- problems ------------------------------------------------------------------------------------

class Problem:
    name: str
    polygon: list
    singular_point = None

    def u(self, p): raise NotImplementedError
    def grad(self, p): raise NotImplementedError
    def f(self, p): raise NotImplementedError


class LShape(Problem):
    """NIST reentrant corner, omega = 3 pi/2: (-1,1)^2 minus [0,1]x[-1,0]."""
    name = "L"
    polygon = [(-1.0, -1.0), (0.0, -1.0), (0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (-1.0, 1.0)]
    singular_point = (0.0, 0.0)

    @staticmethod
    def _polar(p):
        x, y = p[:, 0], p[:, 1]
        r = np.hypot(x, y)
        th = np.arctan2(y, x)
        th = np.where(th < 0.0, th + TWO_PI, th)
        return r, th

    def u(self, p):
        r, th = self._polar(p)
        return r ** (2.0 / 3.0) * np.sin(2.0 * th / 3.0)

    def grad(self, p):
        r, th = self._polar(p)
        r = np.maximum(r, 1e-300)
        ur = (2.0 / 3.0) * r ** (-1.0 / 3.0) * np.sin(2.0 * th / 3.0)
        ut = (2.0 / 3.0) * r ** (-1.0 / 3.0) * np.cos(2.0 * th / 3.0)
        c, s = np.cos(th), np.sin(th)
        return np.stack([ur * c - ut * s, ur * s + ut * c], axis=1)

    def f(self, p):
        return np.zeros(len(p))


class Peak(Problem):
    """NIST peak, alpha = 1000 at (1/2, 1/2) on the unit square."""
    name = "P"
    polygon = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    alpha, xc, yc = 1000.0, 0.5, 0.5

    def u(self, p):
        s = (p[:, 0] - self.xc) ** 2 + (p[:, 1] - self.yc) ** 2
        return np.exp(-self.alpha * s)

    def grad(self, p):
        u = self.u(p)
        return np.stack([-2 * self.alpha * (p[:, 0] - self.xc) * u, -2 * self.alpha * (p[:, 1] - self.yc) * u], axis=1)

    def f(self, p):
        s = (p[:, 0] - self.xc) ** 2 + (p[:, 1] - self.yc) ** 2
        return -(4 * self.alpha ** 2 * s - 4 * self.alpha) * self.u(p)


class WaveFront(Problem):
    """NIST wave front, mild: atan(20 (r - 0.7)), r to (-0.05, -0.05), on the unit square."""
    name = "W"
    polygon = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    alpha, xc, yc, r0 = 20.0, -0.05, -0.05, 0.7

    def _r(self, p):
        return np.hypot(p[:, 0] - self.xc, p[:, 1] - self.yc)

    def u(self, p):
        return np.arctan(self.alpha * (self._r(p) - self.r0))

    def grad(self, p):
        r = self._r(p)
        ur = self.alpha / (1.0 + (self.alpha * (r - self.r0)) ** 2)
        return np.stack([ur * (p[:, 0] - self.xc) / r, ur * (p[:, 1] - self.yc) / r], axis=1)

    def f(self, p):
        r = self._r(p)
        d = self.alpha * (r - self.r0)
        ur = self.alpha / (1.0 + d ** 2)
        urr = -2.0 * self.alpha ** 3 * (r - self.r0) / (1.0 + d ** 2) ** 2
        return -(urr + ur / r)


PROBLEMS = {"L": LShape(), "P": Peak(), "W": WaveFront()}


# -- quadrature ------------------------------------------------------------------------------------

def duffy_rule(n):
    """n x n Gauss-Legendre Duffy product rule on the reference triangle: barycentric (n^2, 3), weights sum 1."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a) * (1 - b), a, (1 - a) * b], axis=-1).reshape(-1, 3)
    weights = (2 * w[:, None] * w[None, :] * (1 - a)).ravel()
    return bary, weights


def _corner_pieces(levels):
    """Sub-triangles (in parent barycentric coordinates) graded toward vertex 0: (P, 3, 3)."""
    pieces = []
    v0, v1, v2 = np.eye(3)
    for _ in range(levels):
        m01, m02, m12 = (v0 + v1) / 2, (v0 + v2) / 2, (v1 + v2) / 2
        pieces += [np.stack([m01, v1, m12]), np.stack([m02, m12, v2]), np.stack([m01, m12, m02])]
        v1, v2 = m01, m02
    pieces.append(np.stack([v0, v1, v2]))
    return np.array(pieces)


def solution_gradient(nodes, triangles, temperature, edges, bary):
    """grad T_h at barycentric points (Q, 3) of every triangle, (M, Q, 2); P2 when edges is given."""
    p = nodes[triangles]
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    b = np.stack([p[:, 1, 1] - p[:, 2, 1], p[:, 2, 1] - p[:, 0, 1], p[:, 0, 1] - p[:, 1, 1]], axis=1)
    c = np.stack([p[:, 2, 0] - p[:, 1, 0], p[:, 0, 0] - p[:, 2, 0], p[:, 1, 0] - p[:, 0, 0]], axis=1)
    gl = np.stack([b, c], axis=-1) / area2[:, None, None]                     # (M, 3, 2)
    tv = temperature[triangles]                                               # (M, 3)
    if edges is None:
        g = np.einsum("ma,mad->md", tv, gl)
        return np.broadcast_to(g[:, None, :], (len(triangles), len(bary), 2))
    n = len(nodes)
    keys = edges[:, 0] * n + edges[:, 1]
    out = np.einsum("ma,qa,mad->mqd", tv, 4 * bary - 1, gl)
    for a, bb in ((0, 1), (1, 2), (2, 0)):
        lo, hi = np.minimum(triangles[:, a], triangles[:, bb]), np.maximum(triangles[:, a], triangles[:, bb])
        te = temperature[n + np.searchsorted(keys, lo * n + hi)]
        out += 4 * te[:, None, None] * (bary[None, :, a, None] * gl[:, None, bb, :] + bary[None, :, bb, None] * gl[:, None, a, :])
    return out


def energy_error(problem, nodes, triangles, temperature, edges, n=6, levels=8, k=1.0):
    """||k^1/2 grad(u - T_h)|| and ||k^1/2 grad u|| with the n x n product rule; triangles with a vertex
    at the problem's singular point are split ``levels`` times toward it."""
    bary, w = duffy_rule(n)
    p = nodes[triangles]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    special = np.zeros(len(triangles), dtype=bool)
    if problem.singular_point is not None:
        sp = np.asarray(problem.singular_point)
        special = np.any(np.all(np.abs(p - sp) < 1e-14, axis=2), axis=1)
    err2 = tot2 = 0.0
    plain = ~special
    if plain.any():
        pts = np.einsum("qa,mad->mqd", bary, p[plain])
        gh = solution_gradient(nodes, triangles[plain], temperature, edges, bary)
        gu = problem.grad(pts.reshape(-1, 2)).reshape(pts.shape)
        err2 += float(np.sum(np.einsum("q,mqd->m", w, (gu - gh) ** 2) * area[plain]))
        tot2 += float(np.sum(np.einsum("q,mqd->m", w, gu ** 2) * area[plain]))
    for m in np.flatnonzero(special):
        tri = triangles[m]
        corner = int(np.flatnonzero(np.all(np.abs(nodes[tri] - np.asarray(problem.singular_point)) < 1e-14, axis=1))[0])
        perm = [corner, (corner + 1) % 3, (corner + 2) % 3]
        pieces = _corner_pieces(levels)                                       # in permuted barycentric coords
        for piece in pieces:
            sub_bary = bary @ piece                                           # (Q, 3) permuted
            parent = np.zeros_like(sub_bary)
            parent[:, perm] = sub_bary
            sub_area = area[m] * abs(np.linalg.det(piece))                 # barycentric rows: area ratio
            pts = parent @ nodes[tri]
            gh = solution_gradient(nodes, tri[None, :], temperature, edges, parent)[0]
            gu = problem.grad(pts)
            err2 += float(np.sum(w * np.sum((gu - gh) ** 2, axis=1)) * sub_area)
            tot2 += float(np.sum(w * np.sum(gu ** 2, axis=1)) * sub_area)
    return np.sqrt(k * err2), np.sqrt(k * tot2)


def zz_estimate(nodes, triangles, temperature):
    """P1 ZZ estimate: area-weighted nodal average of element gradients, ||G - grad T_h|| (k = 1)."""
    p = nodes[triangles]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    g = solution_gradient(nodes, triangles, temperature, None, np.full((1, 3), 1 / 3))[:, 0, :]
    G = np.zeros((len(nodes), 2)); W = np.zeros(len(nodes))
    for a in range(3):
        np.add.at(G, triangles[:, a], g * area[:, None]); np.add.at(W, triangles[:, a], area)
    G /= W[:, None]
    bary, w = duffy_rule(6)
    gr = np.einsum("qa,mad->mqd", bary, G[triangles])
    return float(np.sqrt(np.sum(np.einsum("q,mqd->m", w, (gr - g[:, None, :]) ** 2) * area)))


def fit_slope(n, e):
    n, e = np.asarray(n, float), np.asarray(e, float)
    A = np.column_stack([np.log(n), np.ones(len(n))])
    return float(np.linalg.lstsq(A, np.log(e), rcond=None)[0][0])


# -- runs ------------------------------------------------------------------------------------------

#: initial meshine sizes of the registered runs
INITIAL_SIZE = {"L": 0.25, "P": 0.125, "W": 0.125, "S": 0.25}
#: scikit-fem's MeshTri.init_lshaped domain, the problem of its ex22 example
S_POLYGON = [(-1.0, -1.0), (1.0, -1.0), (1.0, 0.0), (0.0, 0.0), (0.0, 1.0), (-1.0, 1.0)]


def mesher_for(name, size=None, max_points=300_000):
    """mesher(size_fn) meshing the problem's polygon with meshine, all boundary edges tagged 'outer'."""
    from meshine import Domain, generate
    polygon = S_POLYGON if name == "S" else PROBLEMS[name].polygon
    size = INITIAL_SIZE[name] if size is None else size

    def mesher(size_fn):
        domain = Domain(size=size)
        domain.add_region("body", polygon)
        return generate(domain, "outer", size_fn=size_fn, max_points=max_points)
    return mesher


def data_for(name):
    """Keyword data of solve_steady_heat_adaptive for a registered problem (k = 1)."""
    if name == "S":
        return dict(thermal_conductivity=1.0, prescribed_temperature={"outer": 0.0}, heat_source_density=1.0)
    problem = PROBLEMS[name]
    return dict(thermal_conductivity=1.0, prescribed_temperature={"outer": problem.u}, heat_source_density=problem.f)


def run(name, order=1, node_count_limit=100_000, record=None, **options):
    """The registered adaptive run (theta 0.5, tolerance 1e-6, 40 iterations); per-iteration rows to ``record``."""
    from galerkin.adaptive import solve_steady_heat_adaptive
    rows = [] if record is None else record

    def on_iteration(result):
        row = {"result": result, "N": result.history[-1].degree_of_freedom_count}
        if name != "S":
            row["error"], row["norm_u"] = energy_error(PROBLEMS[name], result.mesh.nodes, result.mesh.triangles,
                                                       result.temperature, result.edges)
            row["eta"] = result.relative_error_estimate * energy_norm(result)
        rows.append(row)

    settings = dict(element_order=order, relative_tolerance=1e-6, node_count_limit=node_count_limit,
                    iteration_limit=40, marking_fraction=0.5)
    settings.update(options)
    return solve_steady_heat_adaptive(mesher_for(name), on_iteration=on_iteration, **settings, **data_for(name)), rows


def energy_norm(result):
    """||grad T_h|| of a result, by the 6 x 6 product rule."""
    bary, w = duffy_rule(6)
    p = result.mesh.nodes[result.mesh.triangles]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    g = solution_gradient(result.mesh.nodes, result.mesh.triangles, result.temperature, result.edges, bary)
    return float(np.sqrt(np.sum(np.einsum("q,mqd->m", w, g ** 2) * area)))


def window(rows):
    """The rows with N >= N_end / 30 (the registered fit window)."""
    n_end = rows[-1]["N"]
    return [r for r in rows if r["N"] >= n_end / 30]


def uniform(name, node_limit=100_000):
    """Uniform meshes of size 0.25 * 2^-j (one solve each) until N >= node_limit: rows of N and error.

    The rule reaches one mesh past node_limit (about 4e5 nodes on L), beyond meshine's default point cap,
    which these meshes lift."""
    from galerkin.adaptive import solve_steady_heat_adaptive
    rows, j = [], 0
    while True:
        r = solve_steady_heat_adaptive(mesher_for(name, 0.25 * 2.0 ** -j, max_points=None), relative_tolerance=1e-6,
                                       node_count_limit=10 ** 9, iteration_limit=1, **data_for(name))
        error, _ = energy_error(PROBLEMS[name], r.mesh.nodes, r.mesh.triangles, r.temperature, None)
        rows.append({"N": r.history[-1].degree_of_freedom_count, "error": error})
        if rows[-1]["N"] >= node_limit:
            return rows
        j += 1
