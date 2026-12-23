# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The iterative step solve of galerkin.transient_eddy_current3d (``solver="hx-pcg"``).

Internal module, consistent units: not part of galerkin's public API. PyAMG (``galerkin[amg]``) is imported only when
this path runs.

System. Every edge off the flux walls is an unknown (no tree gauge). The step matrix A_c = K + c M_sigma (c the step
coefficient: 1/dt for backward Euler, 1.5/dt for BDF2) is real, symmetric and positive semidefinite; its kernel is the
gradients of potentials that are constant on each conductor-and-wall group (the gauge incidence with the conducting
edges joined), as for the time-harmonic solve, and every load the engine builds is compatible with it.

Iteration. Conjugate gradients with the residual and the preconditioner output projected off that kernel each
iteration (galerkin._curl_iterate.projected_pcg), the power-of-two scaling, relative tolerance CG_RTOL against the
norm of the load (also with a starting value), the iteration cap of the free edges over the first iteration and the
corrections, up to CORRECTION_ROUNDS corrections on the recomputed residual whose projection accepts at
max(the load's kernel measure, EDDY_PROJECTION_FLOOR), a correction accepted on B: the column loop of
_curl_iterate.solve_complex in real arithmetic.

Preconditioner. The real auxiliary-space (Hiptmair-Xu) operator of _curl_iterate.eddy_preconditioner built on A_c
itself: one symmetric Gauss-Seidel sweep, the nodal vector interpolation with one smoothed-aggregation V-cycle, and
the gradient correction on the vertices of conducting tetrahedra off the flux walls. Set up once per coefficient.

Ports. The current-driven conductors (unknown V) and voltage-driven coils (unknown I) that border the direct system
are eliminated: once per coefficient the columns Y = A_c^-1 [-M d_cc, b_kv] are solved; each step solves
A_c a0 = f and then the small dense system of the border rows, a = a0 + Y (V, I).
"""
from __future__ import annotations

import time

import numpy as np

from . import _curl_iterate, _spd_solve
from ._magnetostatics3d_common import curls as _curls
from .core.tets import tet_gradients

#: the starting value of each step's a0 solve: the previous step's a0 (True) or zero (False); fixed by the
#: registered rule on the selection cases before the judged runs
WARM_START = False
#: solve each step for the increment a0_k - a0_{k-1} (the relative target on its own load, with an absolute floor)
#: instead of a0_k; amendment 2 (post hoc), after the registered solve missed on a port voltage
INCREMENT = True


class SolveFailed(Exception):
    """A step solve was not accepted (the cap, a breakdown, a projection, or no accepted correction)."""

    def __init__(self, what, counts):
        super().__init__(what)
        self.what = what
        self.counts = counts


class _Timed:
    """A matrix whose products are timed into counts["matvec_seconds"]."""

    def __init__(self, A, counts):
        self.A, self.counts = A, counts

    def __matmul__(self, v):
        t0 = time.perf_counter()
        out = self.A @ v
        self.counts["matvec_seconds"] += time.perf_counter() - t0
        return out


class StepSolver:
    """The solve of A_c x = b on the free edges for one step coefficient c."""

    def __init__(self, space, gauge, K, M, c, conducting, wall_nodes, inject):
        t0 = time.perf_counter()
        self.inject = inject
        free = gauge.free_edges
        self.free = free
        A = (K + c * inject["mass"] * M).tocsr()[free][:, free].tocsr()
        self.n = A.shape[0]
        self.cap = _spd_solve.iteration_cap(self.n)
        self.counts = {"matvec_seconds": 0.0, "precondition_seconds": 0.0, "projection_seconds": 0.0,
                       "laplacian_iterations": 0, "projection_passes": 0}
        diagonal = A.diagonal()
        if not (_spd_solve.enterable(diagonal) and np.all(np.isfinite(A.data))):
            raise SolveFailed("the step matrix cannot be scaled", dict(self.counts))
        self.matrix_exponent = _spd_solve.exponent(float(diagonal.max()))
        As = A.copy()
        As.data = np.ldexp(As.data, -self.matrix_exponent)
        self.A = As
        self.absA = abs(As).tocsr()
        mesh = space.mesh
        Pi = _curl_iterate.nodal_interpolation(space, free)
        vertices = np.unique(mesh.tets[conducting]) if conducting.any() else np.zeros(0, dtype=int)
        if len(wall_nodes):
            vertices = np.setdiff1d(vertices, wall_nodes)
        Gc = (_curl_iterate.vertex_gradients(space, free, vertices)
              if len(vertices) and inject["hx_gradient"] else None)
        apply, self.levels = _curl_iterate.eddy_preconditioner(As, Pi, Gc, real_only=True)
        projection = _curl_iterate.KernelProjection(gauge.incidence)
        self.G = projection.G
        counts = self.counts

        def timed_apply(r):
            t = time.perf_counter()
            z = apply(r)
            counts["precondition_seconds"] += time.perf_counter() - t
            return z

        def timed_project(v, c_):
            t = time.perf_counter()
            out = projection(v, counts)
            counts["projection_seconds"] += time.perf_counter() - t
            return out

        def inner_project(v, c_):            # inside the iteration (the injection J3 skips it)
            return timed_project(v, c_) if inject["hx_projection"] else v
        self.apply, self.project, self.inner_project = timed_apply, timed_project, inner_project
        g, _ = tet_gradients(mesh)
        self.curls = _curls(g, space.signs)
        self.space = space
        self.setup_seconds = time.perf_counter() - t0

    def curl_of(self, x):
        full = np.zeros(self.space.num_edges)
        full[self.free] = x
        return np.einsum("te,ted->td", full[self.space.tet_edges], self.curls)

    def solve(self, rhs, x0=None, previous=None, b_history=0.0):
        """(x, iterations, corrections, floor) of A_c x = rhs on the free edges; SolveFailed if not accepted.
        floor is None, or (when the solve stopped at the floor) the final residual over the full load's norm.

        previous (amendment 2): the previous step's solution; then the increment d = x - previous is solved,
        A_c d = rhs - A_c previous, with the absolute floor 2^-52 || |A_c| |previous| + |rhs| ||_2 on its residual;
        floor is True when the solve stopped there (d = 0 when the increment's load is already below it).
        b_history: the largest max |B| of the run's earlier solutions (physical units); the B acceptance is relative
        to the largest of it, the previous step's and the new field's, so a source switched off stays accepted."""
        if previous is not None:
            full_load = rhs
            rhs = rhs - self.A @ np.ldexp(previous, self.matrix_exponent)
        largest = float(np.max(np.abs(rhs))) if len(rhs) else 0.0
        if largest == 0.0:
            return (np.zeros(self.n) if previous is None else previous.copy()), 0, 0, (
                None if previous is None else 0.0)
        if not np.all(np.isfinite(rhs)):
            raise SolveFailed("a load that is not finite", dict(self.counts))
        load_exponent = _spd_solve.exponent(largest)
        b = np.ldexp(rhs, -load_exponent)
        start = None if x0 is None else np.ldexp(x0, self.matrix_exponent - load_exponent)
        base = np.zeros(self.n)
        floor = 0.0
        if previous is not None:
            base = np.ldexp(previous, self.matrix_exponent - load_exponent)
            floor = 2.0 ** -52 * float(np.linalg.norm(self.absA @ np.abs(base) + np.abs(np.ldexp(full_load,
                                                                                                -load_exponent))))
            projected = self.project(b, self.counts)
            if projected is None:
                raise SolveFailed("the increment's load projection did not converge", dict(self.counts))
            if float(np.linalg.norm(projected)) <= floor:
                full = float(np.linalg.norm(np.ldexp(full_load, -load_exponent)))
                return previous.copy(), 0, 0, float(np.linalg.norm(projected)) / full if full > 0 else 0.0
        # B acceptance against the largest of the new field, the previous step's and the run's largest so far: each
        # step solves for its increment with a floor scaled to the previous field, so a drive passing through zero or
        # switched off (and staying off) is not refused; the accuracy is then relative to the run's largest field
        b_previous = float(np.abs(self.curl_of(base)).max()) if previous is not None else 0.0
        b_previous = max(b_previous, float(np.ldexp(b_history, self.matrix_exponent - load_exponent)))
        target = max(_curl_iterate.kernel_measure(self.G, b), _curl_iterate.EDDY_PROJECTION_FLOOR)
        A = _Timed(self.A, self.counts)
        at_floor = floor > _curl_iterate.CG_RTOL * float(np.linalg.norm(b))
        x, converged, used = _curl_iterate.projected_pcg(A, b, self.cap, self.apply, self.inner_project,
                                                         self.counts, x0=start, floor=floor)
        total, corrections = used, 0
        if not converged:
            what = "the iteration cap" if used >= self.cap else "a breakdown of the iteration"
            raise SolveFailed(f"not converged: {what} after {used} iterations (cap {self.cap})", dict(self.counts))
        for _ in range(_curl_iterate.CORRECTION_ROUNDS):
            residual = b - A @ x
            if not np.all(np.isfinite(residual)):
                break
            ok = False
            for _pass in range(_curl_iterate.PROJECTION_PASSES):
                if _curl_iterate.kernel_measure(self.G, residual) <= target:
                    ok = True
                    break
                residual = self.project(residual, self.counts)
                if residual is None:
                    break
            else:
                ok = _curl_iterate.kernel_measure(self.G, residual) <= target
            if not ok:
                break
            correction, converged, used = _curl_iterate.projected_pcg(A, residual, self.cap - total, self.apply,
                                                                      self.inner_project, self.counts, floor=floor)
            total += used
            corrections += 1
            if not converged:
                break
            x = x + correction
            Bx = np.abs(self.curl_of(base + x)).max()         # B of the full field (the increment's base included)
            Be = np.abs(self.curl_of(correction)).max()
            scale = max(Bx, b_previous)
            if not (np.isfinite(Bx) and np.isfinite(Be) and scale > 0.0):
                break
            if Be <= _curl_iterate.ACCEPT_B * scale:
                out = np.ldexp(base + x, load_exponent - self.matrix_exponent)
                if not np.all(np.isfinite(out)):
                    break
                residual_at_floor = None
                if at_floor:
                    full = float(np.linalg.norm(np.ldexp(full_load, -load_exponent)))
                    final = float(np.linalg.norm(b - A @ x))
                    residual_at_floor = final / full if full > 0 else 0.0
                return out, total, corrections, residual_at_floor
        raise SolveFailed(f"no correction accepted after {total} iterations ({corrections} corrections)",
                          dict(self.counts))


class Stepper:
    """The per-step solve on the hx-pcg path, one StepSolver held at a time (the coefficients come in runs)."""

    def __init__(self, space, gauge, K, M, Md, bw, res, cc, kv, conducting, wall_nodes, inject):
        self.args = (space, gauge, K, M, conducting, wall_nodes, inject)
        self.free = gauge.free_edges
        self.Md = Md[self.free][:, cc]
        self.bw = bw[self.free][:, kv]
        self.res = res[kv] * inject["resistance"] if len(kv) else np.zeros(0)
        self.cc, self.kv = cc, kv
        self.inject = inject
        self.c = None
        self.solver = None
        self.previous = None
        self.b_max = 0.0                          # the largest max |B| of the a0 solutions so far
        self.info = {"path": "hx-pcg", "iterations": [], "corrections": [], "schur_iterations": [],
                     "setup_seconds": [], "levels": [], "solve_seconds": 0.0, "matvec_seconds": 0.0,
                     "precondition_seconds": 0.0, "projection_seconds": 0.0, "laplacian_iterations": 0,
                     "warm_start": WARM_START, "increment": INCREMENT, "floor_steps": [],
                     "floor_residuals": [], "floor_residual_max": None}

    def _coefficient(self, c):
        if c == self.c:
            return
        self._collect()
        self.solver = None                                       # release the previous coefficient's setup
        self.solver = StepSolver(*self.args[:4], c, *self.args[4:])
        self.c = c
        self.info["setup_seconds"].append(self.solver.setup_seconds)
        self.info["levels"].append(self.solver.levels)
        columns = np.hstack([-self.Md, self.bw]) * self.inject["hx_schur_sign"]
        Y = np.zeros((len(self.free), columns.shape[1]))
        used = []
        for j in range(columns.shape[1]):
            Y[:, j], it, _, _ = self.solver.solve(columns[:, j])
            used.append(it)
        self.info["schur_iterations"].append(used)
        self.Y = Y
        n, m = len(self.cc), len(self.kv)
        cs = self.inject["current_sign"]
        D = np.zeros((n + m, n + m))
        if n:
            D[:n] = cs * c * (self.Md.T @ Y)
        if m:
            D[n:] = c * self.inject["coil_term"] * (self.bw.T @ Y)
        self.D0 = D
        if not INCREMENT:
            self.previous = None              # a warm start begins again; the increment keeps a0 across coefficients

    def _collect(self):
        if self.solver is not None:
            for key in ("matvec_seconds", "precondition_seconds", "projection_seconds"):
                self.info[key] += self.solver.counts[key]
            self.info["laplacian_iterations"] += self.solver.counts["laplacian_iterations"]

    def step(self, c, f, r_cc, r_kv, G_cc):
        """(a on the free edges, V of the current-driven conductors, I of the voltage-driven coils)."""
        t0 = time.perf_counter()
        self._coefficient(c)
        x0 = self.previous if WARM_START and not INCREMENT else None
        previous = self.previous if INCREMENT else None
        a0, it, corr, at_floor = self.solver.solve(f, x0, previous, b_history=self.b_max)
        self.b_max = max(self.b_max, float(np.abs(self.solver.curl_of(a0)).max()))
        if at_floor is not None:                  # stopped at the absolute floor: its residual over the full load
            self.info["floor_steps"].append(len(self.info["iterations"]) + 1)
            self.info["floor_residuals"].append(at_floor)
            self.info["floor_residual_max"] = max(self.info["floor_residuals"])
        self.previous = a0
        self.info["iterations"].append(it)
        self.info["corrections"].append(corr)
        n, m = len(self.cc), len(self.kv)
        if n + m:
            D = self.D0.copy()
            if n:
                D[:n, :n] += G_cc
            if m:
                D[n:, n:] += np.diag(self.res)
            rhs = np.concatenate([r_cc - (self.inject["current_sign"] * c * (self.Md.T @ a0) if n else 0.0),
                                  r_kv - (c * self.inject["coil_term"] * (self.bw.T @ a0) if m else 0.0)])
            unknowns = np.linalg.solve(D, rhs)
            a = a0 + self.Y @ unknowns
        else:
            unknowns = np.zeros(0)
            a = a0
        self.info["solve_seconds"] += time.perf_counter() - t0
        return a, unknowns[:n], unknowns[n:]

    def finish(self):
        self._collect()
        self.solver = None
        return self.info
