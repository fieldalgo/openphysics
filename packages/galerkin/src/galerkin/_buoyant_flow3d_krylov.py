# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flexible GMRES with a block Gauss-Seidel preconditioner for the Newton systems of galerkin.buoyant_flow3d
(solver="gmres"; package-private). PyAMG (the optional ``galerkin[amg]`` extra) is imported only then.

The Newton matrix on the free unknowns, in the order (u of every fluid part, p of every fluid part, T):

    J = [[F, B^T, -dF_b/dT], [B, 0, 0], [D, 0, A_T]]          (F, B block diagonal over the fluid parts)

is solved by flexible GMRES (galerkin._navier_stokes3d_krylov.fgmres: restart 50, at most 1,000 iterations, zero
start) to the inexact-Newton tolerance of galerkin.navier_stokes3d, max(1e-12, min(1e-4, 1e-2 r)) after a
normalized residual r. The preconditioner is block Gauss-Seidel, lower triangular in the order (u, p) then T
(Kirby and Mitchell): per fluid part, the navier_stokes3d block upper-triangular preconditioner applied once,
p = -S^-1 r_p with the least-squares commutator S^-1 = (B D^-1 B^T)^-1 (B D^-1 F D^-1 B^T) (B D^-1 B^T)^-1 (D the
diagonal of the velocity mass; an enclosed part's Laplacian pinned at its first vertex, which is the pressure
node held by the Newton system), then u = F^-1 (r_u - B^T p) by the two-level cycle of velocity_block="two_level"
(two block Gauss-Seidel sweeps, the P1 vertex coarse correction by one smoothed-aggregation V-cycle, two sweeps
back); then T = A_T^-1 (r_T - D u) by one smoothed-aggregation V-cycle on the temperature block (conduction,
advection and SUPG; Gauss-Seidel forward before and backward after, the setup options of
_navier_stokes3d_krylov.AMG_SETUP, no random draw). The coupling -dF_b/dT above the diagonal is not used.

Rows are weighted as galerkin.navier_stokes3d weights them, so that the relative 2-norm GMRES reduces weighs every
kind of row alike in any units: each part's continuity rows by max|F_ij| / max|B_ij| of that part, and the heat rows
by max|F_ij| / max|A_T,ij| (the largest over the parts). The preconditioner is applied to the unweighted vector.
"""
import numpy as np
import scipy.sparse as sp

from . import _amg
from . import _navier_stokes3d_krylov as _krylov

RESTART = _krylov.RESTART
MAX_ITERATIONS = _krylov.MAX_ITERATIONS
BLOCK_TOLERANCE = 1e-12          # the temperature-block solves of temperature_agreement and the conduction heat

#: test hooks for the registered checks G14 and the iteration cap
INJECT = {"t_block_identity": False, "flow_block_identity": False, "max_iterations": MAX_ITERATIONS,
          "stall_at": None}                # the 1-based index of a Newton linear solve made to stall (a test hook)

LinearStall = _krylov.LinearStall
#: the temperature block's V-cycle: the setup of the navier_stokes3d velocity block (no random draw), with two
#: symmetric Gauss-Seidel sweeps (forward then backward) before and after on every level, which suits the
#: nonsymmetric advection-diffusion block better than one sweep each way
T_AMG_SETUP = dict(_krylov.AMG_SETUP, presmoother=("gauss_seidel", {"sweep": "symmetric", "iterations": 2}),
                   postsmoother=("gauss_seidel", {"sweep": "symmetric", "iterations": 2}))
#: the heat rows' weight: "momentum" (max|F| / max|A_T|) or "one" (a test hook)
WEIGHTS = {"heat": "momentum"}


def forcing(r):
    """The relative residual asked of a linear solve after a nonlinear residual r (galerkin.navier_stokes3d's)."""
    return max(1e-12, min(1e-4, 1e-2 * r))


def t_vcycle(pyamg, A):
    """One smoothed-aggregation V-cycle on a (nonsymmetric) scalar block A, as a function of the residual."""
    if INJECT["t_block_identity"]:
        return lambda r: r.copy()
    A = sp.csr_matrix(A)
    ones = np.ones((A.shape[0], 1))
    cycle = pyamg.smoothed_aggregation_solver(A, B=ones, BH=ones.copy(), **T_AMG_SETUP).aspreconditioner(cycle="V")
    return lambda r: np.asarray(cycle @ r)


class PartBlock:
    """The fixed pieces of one fluid part's (u, p) preconditioner: the LSC Laplacian factor and mass diagonal of
    galerkin._navier_stokes3d_krylov.Krylov, the P2 -> P1 prolongation."""

    def __init__(self, part):
        self.part = part
        self.base = _krylov.Krylov(part.flow, "lsc", "two_level")
        self.pyamg = self.base.pyamg
        self.prolongation = _krylov.p2_to_p1_prolongation(part.setup.problem)
        self.n3 = 3 * part.n2
        self.free = part.free_u
        self.free_p = part.free_p

    def laplace_solve(self, r):
        base = self.base
        if base.enclosed:
            r = r - np.mean(r)
            r[0] = 0.0
            y = base.laplace.solve(r)
            return y - np.mean(y)
        return base.laplace.solve(r)

    def prepare(self, F):
        """The two-level cycle on the free velocity block F (the Newton part included)."""
        self.F = F
        free, n3 = self.free, self.n3
        mask = np.zeros(n3)
        mask[free] = 1.0
        embed = sp.csr_matrix((np.ones(len(free)), (free, np.arange(len(free)))), (n3, len(free)))
        full = (embed @ F @ embed.T + sp.diags(1.0 - mask)).tobsr(blocksize=(3, 3))
        csr = full.tocsr()
        P = self.prolongation
        coarse = (P.T @ csr @ P).tobsr(blocksize=(3, 3))
        nv = self.part.n1
        near_null = np.kron(np.ones((nv, 1)), np.eye(3))
        cycle = self.pyamg.smoothed_aggregation_solver(coarse, B=near_null, BH=near_null.copy(),
                                                       **_krylov.AMG_SETUP).aspreconditioner(cycle="V")
        relax = self.pyamg.relaxation.relaxation.block_gauss_seidel
        sweeps = _krylov.SMOOTHING_SWEEPS

        def velocity(r_u):
            r = np.zeros(n3)
            r[free] = r_u
            z = np.zeros(n3)
            relax(full, z, r, iterations=sweeps, sweep="forward", blocksize=3)
            z = z + P @ np.asarray(cycle @ (P.T @ (r - csr @ z)))
            relax(full, z, r, iterations=sweeps, sweep="backward", blocksize=3)
            return z[free]
        self.velocity = velocity

    def apply(self, r_u, r_p):
        """(u, p on the free pressure nodes) of the block upper-triangular preconditioner applied once."""
        if INJECT["flow_block_identity"]:
            return r_u.copy(), r_p.copy()
        base = self.base
        full = np.zeros(self.part.n1)
        full[self.free_p] = r_p
        y = self.laplace_solve(full)
        y = base.Bf @ (base.d_inv * (self.F @ (base.d_inv * (base.Bf.T @ y))))
        p = -self.laplace_solve(y)
        if self.part.gauge:
            p = p - p[0]                                    # the held node is 0; B^T 1 = 0 on an enclosed part
        u = self.velocity(r_u - base.Bf.T @ p)
        return u, p[self.free_p]


class CoupledKrylov:
    """The linear solver of one nonlinear solve: the parts' fixed pieces built once, the AMG hierarchies per
    Newton matrix."""

    def __init__(self, system):
        self.system = system
        self.blocks = [PartBlock(part) for part in system.parts]
        self.pyamg = self.blocks[0].pyamg if self.blocks else _amg.require('solver="gmres"')
        u_off = p_off = 0
        for block in self.blocks:
            nu, npf = len(block.free), len(block.free_p)
            block.u_slice, block.p_slice = slice(u_off, u_off + nu), slice(p_off, p_off + npf)
            u_off, p_off = u_off + nu, p_off + npf
        self.n_u, self.n_p, self.n_t = u_off, p_off, len(system.free_t)

    def solve(self, J, rhs, eta):
        """x with ||W (rhs - J x)|| <= eta ||W rhs|| (W the row weights), and the iteration count; LinearStall
        when the cap is reached first."""
        self.solves = getattr(self, "solves", 0) + 1
        if INJECT["stall_at"] == self.solves:
            raise LinearStall(0, float("inf"), eta)
        J = sp.csr_matrix(J)
        n_u, n_p = self.n_u, self.n_p
        top = 0.0
        weights = np.ones(J.shape[0])
        for block in self.blocks:
            rows = block.u_slice
            F = J[rows][:, rows].tocsr()
            block.prepare(F)
            Bp = J[n_u + block.p_slice.start:n_u + block.p_slice.stop][:, rows]
            weights[n_u + block.p_slice.start:n_u + block.p_slice.stop] = _krylov.continuity_row_scale(F, Bp)
            top = max(top, float(abs(F).max()) if F.nnz else 0.0)
        t0 = n_u + n_p
        A = J[t0:][:, t0:].tocsr()
        coupling = J[t0:][:, :n_u].tocsr()
        a_max = float(abs(A).max()) if A.nnz else 0.0
        if top > 0 and a_max > 0 and WEIGHTS["heat"] == "momentum":
            weights[t0:] = top / a_max
        vcycle = t_vcycle(self.pyamg, A)

        def precondition(y):
            r = y / weights
            z = np.empty_like(r)
            for block in self.blocks:
                u, p = block.apply(r[block.u_slice], r[n_u + block.p_slice.start:n_u + block.p_slice.stop])
                z[block.u_slice] = u
                z[n_u + block.p_slice.start:n_u + block.p_slice.stop] = p
            z[t0:] = vcycle(r[t0:] - coupling @ z[:n_u])
            return z

        b = weights * rhs
        norm_b = float(np.linalg.norm(b))
        if norm_b == 0.0:
            return np.zeros_like(rhs), 0
        cap = INJECT["max_iterations"]
        x, count = _krylov.fgmres(lambda v: weights * (J @ v), precondition, b, eta, RESTART, cap)
        residual = float(np.linalg.norm(b - weights * (J @ x))) / norm_b
        if not np.all(np.isfinite(x)) or residual > eta:
            raise LinearStall(count, residual, eta)
        return x, count


def block_solve(pyamg, A, b, tolerance=BLOCK_TOLERANCE):
    """A temperature-block solve A x = b by flexible GMRES with the T-block V-cycle, to ``tolerance``."""
    A = sp.csr_matrix(A)
    if not np.any(b):
        return np.zeros_like(b), 0
    vcycle = t_vcycle(pyamg, A)
    cap = INJECT["max_iterations"]
    x, count = _krylov.fgmres(lambda v: A @ v, vcycle, b, tolerance, RESTART, cap)
    residual = float(np.linalg.norm(b - A @ x)) / float(np.linalg.norm(b))
    if not np.all(np.isfinite(x)) or residual > tolerance:
        raise LinearStall(count, residual, tolerance)
    return x, count
