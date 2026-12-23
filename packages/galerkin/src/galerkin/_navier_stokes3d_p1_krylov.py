# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""GMRES with a block preconditioner for the stabilised P1/P1 systems of galerkin.navier_stokes3d
(element_order=1, solver="gmres").

Internal module, consistent units: not part of galerkin's public API. PyAMG (the optional ``galerkin[amg]`` extra)
is imported only when a caller asks for solver="gmres".

On the free velocity components and every pressure vertex the system of galerkin._navier_stokes3d_p1 is

    K = [[F, G], [D, C]],

F the momentum-velocity block (viscous, convection, SUPG, grad-div and the Newton part), G the momentum-pressure
block (-int p div v and SUPG grad p), D the continuity-velocity block (int q div u and PSPG rho (w . grad) u) and C
the PSPG pressure-pressure block int tau_P grad q . grad p (positive semi-definite; not zero). Its Schur complement
is S = C - D F^-1 G, which is positive (G is close to -D^T), and the preconditioner is

    P = [[F^, G], [0, S^]]   (block upper triangular): p = S^-1 r_p, then u = F^-1 (r_u - G p),

with F^-1 one V-cycle of PyAMG smoothed aggregation on the whole velocity block (galerkin._navier_stokes3d_krylov's
options; node-major 3 x 3 blocks, the prescribed rows and columns replaced by the identity, the three translations
as near-null space; no random number) and S^ = C + M_w by sparse LU, M_w the lumped pressure mass with each
tetrahedron weighted by 1 / (mu + rho tau_C) (the grad-div form of the pressure-mass approximation of
D F^-1 D^T). When every velocity component is prescribed on the whole boundary the pressure constant is in the
kernel of K: S^ then has its first vertex pinned, the right side made mean free and the result shifted to zero
mean, and the solution's pressure is shifted to zero mean (the gauge of the direct path).

SciPy's GMRES on D K P^-1 y = D b, x = P^-1 y (right-preconditioned), restart 50, at most
galerkin._navier_stokes3d_krylov.INJECT["max_iterations"] iterations (1,000) per linear solve, zero start, the
relative residual ||D (b - K x)|| / ||D b|| recomputed at the end; D = diag(1 on the velocity rows, c on the
continuity rows), c = max|F_ij| / max|D_ij|, so that the norm weighs both kinds of row alike in any units, as the
Taylor-Hood path does.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres, splu

from . import _amg
from . import _navier_stokes3d_krylov as krylov


class Krylov:
    """The linear solver of one P1/P1 nonlinear solve: index maps built once, the velocity AMG hierarchy and the
    Schur factor per matrix."""

    def __init__(self, system):
        self.pyamg = _amg.require('solver="gmres"')
        setup, problem = system.setup, system.problem
        self.system, self.setup, self.problem = system, setup, problem
        n = system.n
        self.n = n
        self.free_velocity = setup.free_velocity
        self.pressure = 4*np.arange(n) + 3
        self.order = np.concatenate([self.free_velocity, self.pressure])
        self.velocity = (4*np.arange(n)[:, None] + np.arange(3)).ravel()           # node-major -> interleaved
        self.free3 = 3*(self.free_velocity//4) + self.free_velocity % 4
        mask = np.zeros(3*n)
        mask[self.free3] = 1.0
        self.mask = mask
        self.near_null = np.kron(np.ones((n, 1)), np.eye(3))                        # the three translations
        self.enclosed = setup.enclosed

    def _schur(self, C, tau):
        """The factor of S^ = C + M_w (pinned when enclosed)."""
        problem, system = self.problem, self.system
        weight = problem.volumes/(4*(system.viscosity + system.density*tau[2]))
        lumped = np.bincount(problem.mesh.tets.ravel(), weights=np.repeat(weight, 4), minlength=self.n)
        S = (C + sp.diags(lumped)).tocsr()
        if self.enclosed:
            S = S.tolil()
            S[0, :] = 0.0
            S[:, 0] = 0.0
            S[0, 0] = 1.0
            S = S.tocsr()
        return splu(S.tocsc(), permc_spec="COLAMD")

    def solve(self, matrix, rhs, eta, tau):
        """The iterate (interleaved, with the prescribed values) of matrix @ x = rhs on the free rows to the relative
        residual eta, the multiplier 0.0 and the GMRES iteration count; tau the element parameters of the matrix."""
        setup, order, n = self.setup, self.order, self.n
        matrix = sp.csr_matrix(matrix)
        y0 = np.zeros(4*n)
        y0[setup.keys] = setup.x[setup.keys]
        b = (rhs - matrix @ y0)[order]
        K = matrix[order][:, order].tocsr()
        nu = len(self.free_velocity)
        F, G, D, C = K[:nu, :nu], K[:nu, nu:], K[nu:, :nu], K[nu:, nu:]
        M = sp.diags(self.mask)
        block = matrix[self.velocity][:, self.velocity]
        full = (M @ block @ M + sp.diags(1.0 - self.mask)).tobsr(blocksize=(3, 3))
        hierarchy = self.pyamg.smoothed_aggregation_solver(full, B=self.near_null, BH=self.near_null.copy(),
                                                           **krylov.AMG_SETUP)
        cycle = hierarchy.aspreconditioner(cycle='V')
        schur = self._schur(C, tau)
        free3, n3 = self.free3, 3*n

        def vcycle(r_u):
            r = np.zeros(n3)
            r[free3] = r_u
            return np.asarray(cycle @ r)[free3]

        def schur_solve(r):
            if self.enclosed:
                r = r - np.mean(r)
                r[0] = 0.0
                z = schur.solve(r)
                return z - np.mean(z)
            return schur.solve(r)

        def precondition(y):
            r_u, r_p = y[:nu], y[nu:]
            p = schur_solve(r_p)
            return np.concatenate([vcycle(r_u - G @ p), p])

        d = np.ones(len(b))
        d[nu:] = krylov.continuity_row_scale(F, D)
        b = d*b
        norm_b = float(np.linalg.norm(b))
        if norm_b == 0.0:
            return self._finish(y0, np.zeros(len(b)), 0)
        operator = LinearOperator((len(b), len(b)), matvec=lambda y: d*(K @ precondition(y/d)), dtype=float)
        cap = krylov.INJECT["max_iterations"]
        count = [0]

        def tick(_):
            count[0] += 1

        y = np.zeros(len(b))
        x = np.zeros(len(b))
        residual = 1.0
        while True:
            left = cap - count[0]
            if left <= 0:
                break
            y, _ = gmres(operator, b, x0=y, rtol=eta, atol=0.0, restart=min(krylov.RESTART, left),
                         maxiter=max(1, left//krylov.RESTART), callback=tick, callback_type="pr_norm")
            x = precondition(y/d)
            residual = float(np.linalg.norm(b - d*(K @ x)))/norm_b
            if residual <= eta or not np.all(np.isfinite(x)):
                break
        if not np.all(np.isfinite(x)) or residual > eta:
            raise krylov.LinearStall(count[0], residual, eta)
        return self._finish(y0, x, count[0])

    def _finish(self, y0, x, iterations):
        out = y0.copy()
        out[self.order] = x
        if self.enclosed:
            mean = self.problem.mean
            out[3::4] -= (mean @ out[3::4])/np.sum(mean)
        return out, 0.0, iterations
