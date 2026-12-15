# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Problems, exact solutions and an exact-error integrator for the adaptive 3D tests (galerkin.adaptive3d).

E: the L-prism (-1,1)^2 x (0,1) minus [0,1]x[-1,0]x(0,1) with T = r^(2/3) sin(2 theta/3) (r, theta in the
x-y plane, theta in [0, 3 pi/2]), Q = 0: the reentrant-edge singularity along x = y = 0. P: the unit cube
with T = exp(-200 |x - c|^2), c = (1/2, 1/2, 1/2). F: the Fichera domain (-1,1)^3 minus [0,1]^3 with Q = 1,
T = 0 (no closed form). The exact energy error is integrated from the closed-form gradient with a collapsed
Gauss-Jacobi rule, independently of the estimator; a tetrahedron with an edge on the singular line of E is
first split by two levels of red refinement (64 pieces).
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.special import roots_jacobi

TWO_PI = 2.0 * np.pi


class EdgeProblem:
    name = "E"

    @staticmethod
    def cells():
        return np.array([(i, j, k) for i in range(4) for j in range(4) for k in range(2) if not (i >= 2 and j < 2)])

    position = (-1.0, -1.0, 0.0)

    @staticmethod
    def _polar(p):
        r = np.hypot(p[:, 0], p[:, 1])
        th = np.arctan2(p[:, 1], p[:, 0])
        return r, np.where(th < 0.0, th + TWO_PI, th)

    def u(self, p):
        r, th = self._polar(p)
        return r ** (2.0 / 3.0) * np.sin(2.0 * th / 3.0)

    def grad(self, p):
        r, th = self._polar(p)
        r = np.maximum(r, 1e-300)
        ur = (2.0 / 3.0) * r ** (-1.0 / 3.0) * np.sin(2.0 * th / 3.0)
        ut = (2.0 / 3.0) * r ** (-1.0 / 3.0) * np.cos(2.0 * th / 3.0)
        c, s = np.cos(th), np.sin(th)
        return np.stack([ur * c - ut * s, ur * s + ut * c, np.zeros(len(p))], axis=1)

    def f(self, p):
        return np.zeros(len(p))

    @staticmethod
    def singular(nodes, tets):
        """Tetrahedra with an edge on the line x = y = 0."""
        on = (nodes[:, 0] == 0.0) & (nodes[:, 1] == 0.0)
        return on[tets].sum(axis=1) >= 2


class PeakProblem:
    name = "P"
    alpha, c = 200.0, np.array([0.5, 0.5, 0.5])
    position = (0.0, 0.0, 0.0)

    @staticmethod
    def cells():
        return np.array(list(itertools.product(range(4), repeat=3)))

    def u(self, p):
        return np.exp(-self.alpha * np.sum((p - self.c) ** 2, axis=1))

    def grad(self, p):
        return -2.0 * self.alpha * (p - self.c) * self.u(p)[:, None]

    def f(self, p):
        s = np.sum((p - self.c) ** 2, axis=1)
        return -(4.0 * self.alpha ** 2 * s - 6.0 * self.alpha) * self.u(p)

    @staticmethod
    def singular(nodes, tets):
        return np.zeros(len(tets), dtype=bool)


PROBLEMS = {"E": EdgeProblem(), "P": PeakProblem()}
CELL = {"E": 0.5, "P": 0.25, "F": 0.5}


def fichera_cells(cell=0.5):
    """Grid cubes of (-1,1)^3 minus [0,1]^3 with edge ``cell`` (origin at (-1, -1, -1))."""
    n = int(round(2.0 / cell))
    return np.array([c for c in itertools.product(range(n), repeat=3) if not all(i >= n // 2 for i in c)])


def initial_mesh(name, cell=None):
    from galerkin.adaptive3d import kuhn_mesh
    if name == "F":
        cell = CELL["F"] if cell is None else cell
        return kuhn_mesh(fichera_cells(cell), element_size=cell, position=(-1.0, -1.0, -1.0))
    problem = PROBLEMS[name]
    return kuhn_mesh(problem.cells(), element_size=CELL[name], position=problem.position)


def data_for(name):
    if name == "F":
        return dict(thermal_conductivity=1.0, prescribed_temperature={"outer": 0.0}, heat_source_density=1.0)
    problem = PROBLEMS[name]
    return dict(thermal_conductivity=1.0, prescribed_temperature={"outer": problem.u}, heat_source_density=problem.f)


def stroud_rule(n):
    """Collapsed Gauss-Jacobi rule on the reference tetrahedron: barycentric (n^3, 4), weights summing to 1."""
    xu, wu = roots_jacobi(n, 2.0, 0.0)
    xv, wv = roots_jacobi(n, 1.0, 0.0)
    xw, ww = np.polynomial.legendre.leggauss(n)
    u, v, w = (xu + 1) / 2, (xv + 1) / 2, (xw + 1) / 2
    U, V, W = np.meshgrid(u, v, w, indexing="ij")
    weights = (wu[:, None, None] * wv[None, :, None] * ww[None, None, :]).ravel()
    x, y, z = U.ravel(), (V * (1 - U)).ravel(), (W * (1 - U) * (1 - V)).ravel()
    return np.column_stack([1 - x - y - z, x, y, z]), weights / weights.sum()


def red_pieces(levels):
    """Sub-tetrahedra (in parent barycentric coordinates) of ``levels`` levels of red refinement: (8^L, 4, 4)."""
    pieces = [np.eye(4)]
    for _ in range(levels):
        out = []
        for P in pieces:
            v = list(P)
            m = {(a, b): (v[a] + v[b]) / 2 for a in range(4) for b in range(a + 1, 4)}
            mm = lambda a, b: m[(min(a, b), max(a, b))]
            out += [np.stack([v[0], mm(0, 1), mm(0, 2), mm(0, 3)]), np.stack([mm(0, 1), v[1], mm(1, 2), mm(1, 3)]),
                    np.stack([mm(0, 2), mm(1, 2), v[2], mm(2, 3)]), np.stack([mm(0, 3), mm(1, 3), mm(2, 3), v[3]])]
            # the octahedron, split along the diagonal m02-m13 into four
            for a, b in (((0, 1), (1, 2)), ((1, 2), (2, 3)), ((2, 3), (0, 3)), ((0, 3), (0, 1))):
                out.append(np.stack([mm(0, 2), mm(1, 3), mm(*a), mm(*b)]))
        pieces = out
    return np.array(pieces)


def gradients(nodes, tets):
    p = nodes[tets]
    E = p[:, 1:] - p[:, :1]
    grads = np.empty((len(tets), 4, 3))
    grads[:, 1:, :] = np.transpose(np.linalg.inv(E), (0, 2, 1))
    grads[:, 0, :] = -grads[:, 1:, :].sum(axis=1)
    return grads, np.abs(np.linalg.det(E)) / 6.0


def energy_error(problem, nodes, tets, temperature, n=6, levels=2):
    """(||grad(u - T_h)||, ||grad u||) with the n-point-per-direction rule; singular tetrahedra split first."""
    bary, w = stroud_rule(n)
    grads, volume = gradients(nodes, tets)
    gh = np.einsum("tid,ti->td", grads, temperature[tets])
    special = problem.singular(nodes, tets)
    err2 = tot2 = 0.0
    plain = np.flatnonzero(~special)
    for start in range(0, len(plain), 20_000):                       # chunks bound the (T, Q, 3) arrays
        part = plain[start:start + 20_000]
        pts = np.einsum("qa,tad->tqd", bary, nodes[tets[part]])
        gu = problem.grad(pts.reshape(-1, 3)).reshape(pts.shape)
        err2 += float(np.sum(np.einsum("q,tqd->t", w, (gu - gh[part][:, None, :]) ** 2) * volume[part]))
        tot2 += float(np.sum(np.einsum("q,tqd->t", w, gu ** 2) * volume[part]))
    if special.any():
        pieces = red_pieces(levels)                                  # (P, 4, 4) barycentric rows
        sub = np.einsum("qa,pab->pqb", bary, pieces).reshape(-1, 4)  # (P*Q, 4)
        sw = np.tile(w, len(pieces)) / len(pieces)                   # equal-volume pieces
        for t in np.flatnonzero(special):
            x = sub @ nodes[tets[t]]
            gu = problem.grad(x)
            err2 += float(np.sum(sw * np.sum((gu - gh[t]) ** 2, axis=1)) * volume[t])
            tot2 += float(np.sum(sw * np.sum(gu ** 2, axis=1)) * volume[t])
    return np.sqrt(err2), np.sqrt(tot2)


def integral(nodes, tets, temperature):
    _, volume = gradients(nodes, tets)
    return float(np.sum(volume * temperature[tets].mean(axis=1)))


def fit_slope(n, e):
    A = np.column_stack([np.log(np.asarray(n, float)), np.ones(len(n))])
    return float(np.linalg.lstsq(A, np.log(np.asarray(e, float)), rcond=None)[0][0])


def window(rows, key="N"):
    n_end = rows[-1][key]
    return [r for r in rows if r[key] >= n_end / 30]


def run(name, node_count_limit=200_000, record=None, **options):
    """The registered adaptive run (theta 0.5, tolerance 1e-6, 60 iterations); per-solve rows to ``record``."""
    from galerkin.adaptive3d import solve_steady_heat_adaptive_3d
    rows = [] if record is None else record

    def on_iteration(result):
        row = {"result": result, "N": result.history[-1].mesh_node_count}
        nodes, tets = result.mesh.nodes, result.mesh.tets
        grads, volume = gradients(nodes, tets)
        gh = np.einsum("tid,ti->td", grads, result.temperature[tets])
        row["norm_h"] = float(np.sqrt(np.sum(volume * np.sum(gh ** 2, axis=1))))
        row["eta"] = result.relative_error_estimate * row["norm_h"]
        if name == "F":
            row["J"] = integral(nodes, tets, result.temperature)
        else:
            row["error"], row["norm_u"] = energy_error(PROBLEMS[name], nodes, tets, result.temperature)
        rows.append(row)

    settings = dict(relative_tolerance=1e-6, node_count_limit=node_count_limit, iteration_limit=60,
                    marking_fraction=0.5)
    settings.update(options)
    return solve_steady_heat_adaptive_3d(initial_mesh(name), on_iteration=on_iteration, **settings,
                                         **data_for(name)), rows
