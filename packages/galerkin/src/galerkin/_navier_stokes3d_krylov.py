# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""GMRES with a block preconditioner for the linear systems of galerkin.navier_stokes3d (solver="gmres").

Internal module, consistent units: not part of galerkin's public API. PyAMG (the optional ``galerkin[amg]``
extra) is imported only when a caller asks for solver="gmres".

K = [[F, B^T], [B, 0]] on the free velocity components and every pressure vertex. GMRES runs right-preconditioned,
K P^-1 y = b, x = P^-1 y, so its residual is the true one; restart 50, at most MAX_ITERATIONS iterations per
linear solve, zero start, and the relative residual ||b - K x|| / ||b|| is recomputed at the end.

P = [[F^, B^T], [0, -S^]] (block upper triangular): p = -S^-1 r_p, then u = F^-1 (r_u - B^T p).

- F^-1: one V-cycle of PyAMG smoothed aggregation on the whole velocity block F (convection and the Newton part
  included), built on every velocity component in node-major 3 x 3 blocks with the prescribed rows and columns
  replaced by the identity, the three translations as near-null space; every option explicit, no random number.
- S^-1, "lsc" (scaled BFBt): (B D^-1 B^T)^-1 (B D^-1 F D^-1 B^T) (B D^-1 B^T)^-1, D the diagonal of the consistent
  velocity mass on the free components; B D^-1 B^T (vertex sized) by sparse LU. When the pressure constant is in
  its kernel (every velocity component prescribed on the whole boundary), the first vertex is pinned, the right
  side made mean free and the result shifted to zero mean.
- S^-1, "pressure_mass": the lumped P1 pressure mass divided by the viscosity (as the 3D Stokes MINRES).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres, splu

from . import _amg
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common

RESTART = 50
MAX_ITERATIONS = 1000

#: test hooks for the registered checks: an identity S^-1, an iteration cap
INJECT = {"schur_identity": False, "max_iterations": MAX_ITERATIONS}

AMG_SETUP = dict(
    symmetry='nonsymmetric',
    strength=('symmetric', {'theta': 0.0}),
    aggregate='standard',
    smooth=('jacobi', {'omega': 4.0 / 3.0, 'weighting': 'local'}),
    presmoother=('gauss_seidel', {'sweep': 'forward'}),
    postsmoother=('gauss_seidel', {'sweep': 'backward'}),
    improve_candidates=None,
    max_levels=10,
    max_coarse=10,
    coarse_solver='splu',
    keep=False,
)


class LinearStall(RuntimeError):
    """A linear solve did not reach its tolerance within the iteration cap."""

    def __init__(self, iterations, residual, target):
        super().__init__(f"GMRES reached {iterations} iterations at a relative residual of {residual:.3e} "
                         f"(target {target:.1e})")
        self.iterations, self.residual, self.target = iterations, residual, target


def velocity_mass_diagonal(problem):
    """The diagonal of the consistent P2 velocity mass, node-major (3 n2,)."""
    points, weights = common.duffy(4)                                        # exact for degree 4
    values, _ = adapter.tet10_basis(points)
    local = np.einsum("q,qn,t->tn", weights, values**2, 6*problem.volumes)
    out = np.zeros(problem.n2)
    np.add.at(out, problem.mesh.tets, local)
    return np.repeat(out, 3)


class Krylov:
    """The linear solver of one nonlinear solve: fixed pieces (mass diagonal, pressure Laplacian factor) built
    once, the velocity AMG hierarchy per matrix."""

    def __init__(self, system, schur):
        self.pyamg = _amg.require('solver="gmres"')
        setup, problem = system.setup, system.problem
        self.setup, self.problem, self.schur = setup, problem, schur
        free = setup.free
        self.free = free
        self.Bf = sp.csr_matrix(problem.B[:, free])
        self.enclosed = setup.enclosed
        if schur == "lsc":
            self.d_inv = 1/velocity_mass_diagonal(problem)[free]
            laplace = (self.Bf @ sp.diags(self.d_inv) @ self.Bf.T).tocsr()
            if self.enclosed:
                laplace = laplace.tolil()
                laplace[0, :] = 0.0
                laplace[:, 0] = 0.0
                laplace[0, 0] = 1.0
                laplace = laplace.tocsr()
            self.laplace = splu(laplace.tocsc(), permc_spec="COLAMD")
        else:
            lumped = np.bincount(problem.mesh.linear_mesh.tets.ravel(),
                                 weights=np.repeat(problem.volumes/(4*problem.viscosity), 4), minlength=problem.nv)
            self.lumped_inv = 1/lumped
        n2 = problem.n2
        mask = np.zeros(3*n2)
        mask[free] = 1.0
        self.mask = mask
        self.near_null = np.kron(np.ones((n2, 1)), np.eye(3))                 # the three translations

    def _laplace_solve(self, r):
        if self.enclosed:
            r = r - np.mean(r)
            r = r.copy()
            r[0] = 0.0
            y = self.laplace.solve(r)
            return y - np.mean(y)
        return self.laplace.solve(r)

    def _schur_inverse(self, r, F):
        if INJECT["schur_identity"]:
            return r.copy()
        if self.schur == "lsc":
            y = self._laplace_solve(r)
            y = self.Bf @ (self.d_inv*(F @ (self.d_inv*(self.Bf.T @ y))))
            return self._laplace_solve(y)
        return self.lumped_inv*r

    def solve(self, matrix, rhs, eta):
        """Velocity (with the prescribed values), pressure and multiplier 0.0 of [[matrix, B^T], [B, 0]] x =
        [rhs, 0] to the relative residual eta, and the GMRES iteration count."""
        setup, problem, free = self.setup, self.problem, self.free
        matrix = sp.csr_matrix(matrix)
        u = setup.u.copy()
        F = matrix[free][:, free].tocsr()
        Bf = self.Bf
        nu = len(free)
        b = np.concatenate([(rhs - matrix @ u)[free], -(problem.B @ u)])
        K = sp.bmat([[F, Bf.T], [Bf, None]], format="csr")
        M = sp.diags(self.mask)
        full = (M @ matrix @ M + sp.diags(1.0 - self.mask)).tobsr(blocksize=(3, 3))
        hierarchy = self.pyamg.smoothed_aggregation_solver(full, B=self.near_null, BH=self.near_null.copy(),
                                                           **AMG_SETUP)
        cycle = hierarchy.aspreconditioner(cycle='V')
        n3 = 3*problem.n2

        def precondition(y):
            r_u, r_p = y[:nu], y[nu:]
            p = -self._schur_inverse(r_p, F)
            r = np.zeros(n3)
            r[free] = r_u - Bf.T @ p
            return np.concatenate([np.asarray(cycle @ r)[free], p])

        n = len(b)
        norm_b = float(np.linalg.norm(b))
        if norm_b == 0.0:
            u[free] = 0.0
            return u, np.zeros(problem.nv), 0.0, 0
        operator = LinearOperator((n, n), matvec=lambda y: K @ precondition(y), dtype=float)
        cap = INJECT["max_iterations"]
        count = [0]

        def tick(_):
            count[0] += 1

        y = np.zeros(n)
        residual = 1.0
        while True:
            left = cap - count[0]
            if left <= 0:
                break
            y, _ = gmres(operator, b, x0=y, rtol=eta, atol=0.0, restart=min(RESTART, left),
                         maxiter=max(1, left//RESTART), callback=tick, callback_type="pr_norm")
            x = precondition(y)
            residual = float(np.linalg.norm(b - K @ x))/norm_b
            if residual <= eta or not np.all(np.isfinite(x)):
                break
        if not np.all(np.isfinite(x)) or residual > eta:
            raise LinearStall(count[0], residual, eta)
        u[free] = x[:nu]
        pressure = x[nu:]
        if self.enclosed:
            pressure = pressure - (problem.mean @ pressure)/np.sum(problem.mean)
        return u, pressure, 0.0, count[0]
