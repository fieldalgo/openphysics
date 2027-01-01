# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""GMRES with a block preconditioner for the linear systems of galerkin.navier_stokes3d (solver="gmres").

Internal module, consistent units: not part of galerkin's public API. PyAMG (the optional ``galerkin[amg]``
extra) is imported only when a caller asks for solver="gmres".

K = [[F, B^T], [B, 0]] on the free velocity components and every pressure vertex.

Every path solves the row-scaled system D K x = D b, D = diag(1 on the velocity rows, c on the continuity rows),
c = max|F_ij| / max|B_ij|: a momentum row's unit over a continuity row's, so the relative 2-norm that GMRES reduces
weighs both kinds of row alike in any units (without it, when mu / L is small the continuity rows fill the norm and
the momentum rows are never resolved). The preconditioner is applied to D^-1 y, so it is unchanged; the relative
residuals below are of the scaled system. INJECT["row_scale"] = "off" (c = 1) and "not_undone" (P applied to y)
are test hooks.

P = [[F^, B^T], [0, -S^]] (block upper triangular): p = -S^-1 r_p, then u = F^-1 (r_u - B^T p).

Before GMRES, every path computes the pressure p_0 whose gradient best balances the momentum right side, p_0 =
(B D_M^-1 B^T)^-1 B D_M^-1 b_u (D_M the diagonal of the velocity mass, the factor LSC uses), and returns x = (0, p_0)
without iterating when that alone meets the tolerance, ||D (b - K x)|| <= eta ||D b||. That is the case of a load
balanced by a pressure gradient, a liquid at rest under gravity: GMRES would stop with a velocity error of order
eta ||D b|| / |F|, a velocity with no flow to compare it with, which the normalized residual's continuity part
(relative to |B| |u|) never accepts and whose convection (rho large, mu small) stalls the next linear solve. Where
the fluid moves, the pressure alone leaves the velocity part of the residual and the check fails: GMRES runs as
before (on the G1, K and TB cases, the same bytes and counts).

The solver (INJECT["method"]):

- "single_vcycle", the default of solver="gmres": SciPy's GMRES on K P^-1 y = b, x = P^-1 y (right-preconditioned, so
  its residual is the true one), restart 50, at most MAX_ITERATIONS iterations per linear solve, zero start, the
  relative residual ||D (b - K x)|| / ||D b|| recomputed at the end; F^-1 one V-cycle of PyAMG smoothed aggregation on the
  whole velocity block F (convection and the Newton part included), built on every velocity component in node-major
  3 x 3 blocks with the prescribed rows and columns replaced by the identity, the three translations as near-null
  space; every option explicit, no random number.
- "inner" (a test hook): flexible GMRES outside (fgmres below; restart 50, the same cap) and F^-1 an inner
  right-preconditioned GMRES on F (fgmres with that V-cycle as a fixed preconditioner, restart and cap INNER_MAX, zero
  start) to the relative residual INNER_TOLERANCE; INJECT["inner"] = "scipy_left" uses SciPy's left-preconditioned
  GMRES for the inner solve instead (its tolerance bounds the preconditioned residual).
- "p_multigrid" (the cycle of velocity_block="two_level", galerkin.navier_stokes3d; as a hook value it is an alias):
  flexible GMRES outside and F^-1 one two-level cycle: SMOOTHING_SWEEPS block
  Gauss-Seidel sweeps forward, the P1 vertex coarse correction (P2 interpolation P, one smoothed-aggregation V-cycle on
  P^T F P; INJECT["coarse"] = False drops it), SMOOTHING_SWEEPS sweeps backward.

Neither met the registered mesh-independence gate (G2, K2'), so neither is the default. The two-level cycle is
offered as the explicit choice velocity_block="two_level" (see docs/packages/galerkin/navier_stokes3d.md).

The pressure block, for every method:

- S^-1, "lsc" (scaled BFBt): (B D^-1 B^T)^-1 (B D^-1 F D^-1 B^T) (B D^-1 B^T)^-1, D the diagonal of the consistent
  velocity mass on the free components; B D^-1 B^T (vertex sized) by sparse LU. When the pressure constant is in
  its kernel (every velocity component prescribed on the whole boundary), the first vertex is pinned, the right
  side made mean free and the result shifted to zero mean.
- S^-1, "pressure_mass": the lumped P1 pressure mass divided by the viscosity (as the 3D Stokes MINRES).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres
from .core.solve import splu

from . import _amg
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common

RESTART = 50
MAX_ITERATIONS = 1000
INNER_TOLERANCE = 1e-2
INNER_MAX = 30

#: test hooks for the registered checks: an identity S^-1, an iteration cap, the inner iteration limit, the
#: earlier single-V-cycle method ("single_vcycle") instead of the inner solve with FGMRES ("inner"), the inner
#: solve as first written ("scipy_left": SciPy's left-preconditioned GMRES, reported only), and the pressure-balance
#: check of Krylov.solve (False: GMRES is run even when a pressure alone meets the tolerance, the form before it)
INJECT = {"schur_identity": False, "max_iterations": MAX_ITERATIONS, "inner_max": INNER_MAX,
          "method": "single_vcycle", "inner": "right", "coarse": True, "row_scale": "on", "pressure_balance": True}
SMOOTHING_SWEEPS = 2


def p2_to_p1_prolongation(problem):
    """P (3 n2 x 3 n_v): P1 vertex velocities interpolated to the P2 nodes (vertices identity, edge midpoints the
    mean of their two vertices), node-major per component."""
    mesh = problem.mesh
    nv, n2 = problem.nv, problem.n2
    edges = np.asarray(mesh.edges)
    rows = np.concatenate([np.arange(nv), nv + np.arange(len(edges)), nv + np.arange(len(edges))])
    cols = np.concatenate([np.arange(nv), edges[:, 0], edges[:, 1]])
    vals = np.concatenate([np.ones(nv), np.full(len(edges), 0.5), np.full(len(edges), 0.5)])
    scalar = sp.csr_matrix((vals, (rows, cols)), shape=(n2, nv))
    return sp.kron(scalar, sp.eye(3), format="csr")


def fgmres(apply, precondition, b, rtol, restart, cap):
    """Right-preconditioned flexible GMRES from a zero start: x and the iteration count. Stops when the (recursive)
    residual is at most rtol ||b|| or after cap iterations."""
    n = len(b)
    x = np.zeros(n)
    norm_b = float(np.linalg.norm(b))
    count = 0
    while count < cap:
        r = b - apply(x)
        beta = float(np.linalg.norm(r))
        if beta <= rtol*norm_b:
            break
        m = min(restart, cap - count)
        V = np.zeros((m + 1, n))
        Z = np.zeros((m, n))
        H = np.zeros((m + 1, m))
        cs, sn = np.zeros(m), np.zeros(m)
        g = np.zeros(m + 1)
        g[0] = beta
        V[0] = r/beta
        k = 0
        for j in range(m):
            Z[j] = precondition(V[j])
            w = apply(Z[j])
            for i in range(j + 1):
                H[i, j] = w @ V[i]
                w = w - H[i, j]*V[i]
            H[j + 1, j] = float(np.linalg.norm(w))
            breakdown = H[j + 1, j] == 0.0                    # the Krylov space is invariant: x is exact
            if not breakdown:
                V[j + 1] = w/H[j + 1, j]
            for i in range(j):
                h0, h1 = H[i, j], H[i + 1, j]
                H[i, j], H[i + 1, j] = cs[i]*h0 + sn[i]*h1, -sn[i]*h0 + cs[i]*h1
            rho = float(np.hypot(H[j, j], H[j + 1, j]))
            cs[j], sn[j] = (1.0, 0.0) if rho == 0.0 else (H[j, j]/rho, H[j + 1, j]/rho)
            H[j, j], H[j + 1, j] = rho, 0.0
            g[j + 1] = -sn[j]*g[j]
            g[j] = cs[j]*g[j]
            count += 1
            k = j + 1
            if abs(g[j + 1]) <= rtol*norm_b or breakdown:
                break
        y = np.zeros(k)
        for i in range(k - 1, -1, -1):
            y[i] = (g[i] - H[i, i + 1:k] @ y[i + 1:]) / H[i, i]
        x = x + Z[:k].T @ y
        if abs(g[k]) <= rtol*norm_b or breakdown:
            break
    return x, count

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


VELOCITY_BLOCKS = ("two_level",)


def check_velocity_block(velocity_block, solver):
    """Refuse a velocity_block other than None or "two_level", and any velocity_block with solver="direct"."""
    if velocity_block is None:
        return
    if solver == "direct":
        raise ValueError("velocity_block applies to solver='gmres' only")
    if not isinstance(velocity_block, str) or velocity_block not in VELOCITY_BLOCKS:
        raise ValueError(f"velocity_block must be None or 'two_level', not {velocity_block!r}")


#: the edge ratio above which a GMRES stall is reported as a stretched-cell limit (docs/packages/galerkin/navier_stokes3d.md)
STRETCH_LIMIT = 4.0
#: the viscosity ratio from which a GMRES stall is reported as a viscosity contrast (post hoc, 2026-12-23: GMRES
#: matched the direct solve at a layer ratio of 1e2 and stalled at 1e4 and 1e6)
VISCOSITY_CONTRAST_LIMIT = 1e3


def cell_stretch(mesh):
    """The largest ratio of a tetrahedron's longest edge to its shortest, over the vertices of ``mesh``."""
    linear = getattr(mesh, "linear_mesh", mesh)
    corners = np.asarray(linear.nodes)[np.asarray(linear.tets)]
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    lengths = np.stack([np.linalg.norm(corners[:, i] - corners[:, j], axis=1) for i, j in pairs], axis=1)
    return float(np.max(lengths.max(axis=1)/lengths.min(axis=1)))


def stall_advice(mesh, otherwise, viscosity=None):
    """The advice of a GMRES stall: the stretched-cell limit and solver="direct" when a tetrahedron's edge ratio
    exceeds STRETCH_LIMIT; the viscosity contrast and solver="direct" when the largest element viscosity is at least
    VISCOSITY_CONTRAST_LIMIT times the smallest; else ``otherwise``."""
    found = []
    stretch = cell_stretch(mesh)
    if stretch > STRETCH_LIMIT:
        found.append(f"the mesh has a tetrahedron whose longest edge is {stretch:.3g} times its shortest (above "
                     f"{STRETCH_LIMIT:g}); this iterative solver is not validated on stretched cells")
    if viscosity is not None and np.size(viscosity):
        ratio = float(np.max(viscosity)) / float(np.min(viscosity))
        if ratio >= VISCOSITY_CONTRAST_LIMIT:
            found.append(f"the regions' viscosities differ by a factor {ratio:.3g} (from {VISCOSITY_CONTRAST_LIMIT:g} "
                         "on), the likely cause of the stall rather than the Reynolds number or the step")
    if not found:
        return otherwise
    return "; ".join(found) + ', use solver="direct"'


#: the cell Reynolds number rho U h / mu up to which velocity_block="two_level" needed fewer iterations than the
#: single V-cycle on every measured duct row (docs/packages/galerkin/navier_stokes3d.md, Velocity block)
TWO_LEVEL_CELL_REYNOLDS = 12.5


def stall_remedies(velocity_block, moving, step):
    """The remedies a GMRES stall on even cells names: solver="direct"; velocity_block=None when the two-level block
    was used; ``step`` (raising the Reynolds number, a smaller time step) only when the fluid has inertia
    (``moving``: some mass density is positive)."""
    remedies = ['solver="direct"']
    if velocity_block == "two_level":
        reach = (f', which held up better above a cell Reynolds number rho U h / mu of about '
                 f'{TWO_LEVEL_CELL_REYNOLDS:g}' if moving else "")
        remedies.append(f'velocity_block=None (the single V-cycle{reach})')
    if moving:
        remedies.append(step)
    head = ", ".join(remedies[:-1])
    return "use " + (f"{head} or {remedies[-1]}" if head else remedies[-1])


def velocity_mass_diagonal(problem):
    """The diagonal of the consistent P2 velocity mass, node-major (3 n2,)."""
    points, weights = common.duffy(4)                                        # exact for degree 4
    values, _ = adapter.tet10_basis(points)
    local = np.einsum("q,qn,t->tn", weights, values**2, 6*problem.volumes)
    out = np.zeros(problem.n2)
    np.add.at(out, problem.mesh.tets, local)
    return np.repeat(out, 3)


def continuity_row_scale(F, B):
    """c = max|F_ij| / max|B_ij| (1.0 when either block is empty or zero), the weight of the continuity rows."""
    top = float(abs(F).max()) if F.nnz else 0.0
    bottom = float(abs(B).max()) if B.nnz else 0.0
    return top/bottom if top > 0.0 and bottom > 0.0 else 1.0


class Krylov:
    """The linear solver of one nonlinear solve: fixed pieces (mass diagonal, pressure Laplacian factor) built
    once, the velocity AMG hierarchy per matrix."""

    def __init__(self, system, schur, velocity_block=None):
        self.pyamg = _amg.require('solver="gmres"')
        setup, problem = system.setup, system.problem
        self.setup, self.problem, self.schur = setup, problem, schur
        #: "two_level" runs the P2 -> P1 two-level cycle (the "p_multigrid" method); None leaves INJECT["method"]
        self.velocity_block = velocity_block
        free = setup.free
        self.free = free
        self.Bf = sp.csr_matrix(problem.B[:, free])
        self.enclosed = setup.enclosed
        # B D^-1 B^T for every Schur option: LSC's two pressure solves and the pressure-balance check of solve()
        self.d_inv = 1/velocity_mass_diagonal(problem)[free]
        laplace = (self.Bf @ sp.diags(self.d_inv) @ self.Bf.T).tocsr()
        if self.enclosed:
            laplace = laplace.tolil()
            laplace[0, :] = 0.0
            laplace[:, 0] = 0.0
            laplace[0, 0] = 1.0
            laplace = laplace.tocsr()
        self.laplace = splu(laplace.tocsc(), permc_spec="COLAMD")
        if schur != "lsc":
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

    def solve(self, matrix, rhs, eta, start=None):
        """Velocity (with the prescribed values), pressure and multiplier 0.0 of [[matrix, B^T], [B, 0]] x =
        [rhs, 0] to the relative residual eta, and the GMRES iteration count.

        start: None (the default: GMRES from zero on the whole system, eta relative to ||D b||) or (velocity
        (3 n2,), pressure (n_v,)), an iterate: GMRES then solves for the correction of x = x_0 + correction from
        zero, and eta is relative to the residual ||D (b - K x_0)|| of that iterate (the inexact-Newton form); D the
        row scaling of the module docstring."""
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

        def vcycle(r_u):
            r = np.zeros(n3)
            r[free] = r_u
            return np.asarray(cycle @ r)[free]

        inner = LinearOperator((nu, nu), matvec=vcycle, dtype=float)
        method = "p_multigrid" if self.velocity_block == "two_level" else INJECT["method"]
        if method == "p_multigrid":
            pmg = self._p_multigrid(full)
        self.inner_iterations = 0

        def velocity(r_u):
            if method == "single_vcycle":
                return vcycle(r_u)
            if method == "p_multigrid":
                r = np.zeros(n3)
                r[free] = r_u
                return pmg(r)[free]
            limit = INJECT["inner_max"]
            if INJECT["inner"] == "scipy_left":
                counter = [0]

                def tick(_):
                    counter[0] += 1

                z, _ = gmres(F, r_u, M=inner, x0=np.zeros(nu), rtol=INNER_TOLERANCE, atol=0.0, restart=limit,
                             maxiter=1, callback=tick, callback_type="pr_norm")
                self.inner_iterations += counter[0]
                return z
            z, count = fgmres(lambda v: F @ v, vcycle, r_u, INNER_TOLERANCE, limit, limit)
            self.inner_iterations += count
            return z

        def precondition(y):
            r_u, r_p = y[:nu], y[nu:]
            p = -self._schur_inverse(r_p, F)
            return np.concatenate([velocity(r_u - Bf.T @ p), p])

        n = len(b)
        x0 = None
        if start is not None:
            x0 = np.concatenate([np.asarray(start[0], dtype=float).ravel()[free], np.asarray(start[1], dtype=float)])
            b = b - K @ x0
        d = np.ones(n)
        if INJECT["row_scale"] != "off":
            d[nu:] = continuity_row_scale(F, Bf)
        unscale = (lambda y: y) if INJECT["row_scale"] == "not_undone" else (lambda y: y/d)
        balance = np.concatenate([np.zeros(nu), self._laplace_solve(Bf @ (self.d_inv*b[:nu]))])
        balance_residual = float(np.linalg.norm(d*(b - K @ balance)))
        b = d*b
        norm_b = float(np.linalg.norm(b))
        if norm_b == 0.0:
            if x0 is not None:
                return self._finish(u, x0, nu, 0)
            u[free] = 0.0
            return u, np.zeros(problem.nv), 0.0, 0
        if INJECT["pressure_balance"] and balance_residual <= eta*norm_b:
            # A pressure alone meets the tolerance (a load balanced by a pressure gradient, the fluid at rest): GMRES
            # would return a velocity of order eta ||b|| / |F| with no flow to measure it against.
            return self._finish(u, balance if x0 is None else x0 + balance, nu, 0)
        cap = INJECT["max_iterations"]
        if method != "single_vcycle":
            x, iterations = fgmres(lambda v: d*(K @ v), lambda y: precondition(unscale(y)), b, eta, RESTART, cap)
            residual = float(np.linalg.norm(b - d*(K @ x)))/norm_b
            if not np.all(np.isfinite(x)) or residual > eta:
                raise LinearStall(iterations, residual, eta)
            return self._finish(u, x if x0 is None else x0 + x, nu, iterations)
        operator = LinearOperator((n, n), matvec=lambda y: d*(K @ precondition(unscale(y))), dtype=float)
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
            x = precondition(unscale(y))
            residual = float(np.linalg.norm(b - d*(K @ x)))/norm_b
            if residual <= eta or not np.all(np.isfinite(x)):
                break
        if not np.all(np.isfinite(x)) or residual > eta:
            raise LinearStall(count[0], residual, eta)
        return self._finish(u, x if x0 is None else x0 + x, nu, count[0])

    def _p_multigrid(self, full):
        """z = F^-1 r by one two-level cycle: block Gauss-Seidel (SMOOTHING_SWEEPS forward), the P1 vertex coarse
        correction with one smoothed-aggregation V-cycle on P^T F P, block Gauss-Seidel (backward)."""
        relax = self.pyamg.relaxation.relaxation.block_gauss_seidel
        P = p2_to_p1_prolongation(self.problem)
        csr = full.tocsr()
        coarse = (P.T @ csr @ P).tobsr(blocksize=(3, 3))
        near_null = np.kron(np.ones((self.problem.nv, 1)), np.eye(3))
        cycle = self.pyamg.smoothed_aggregation_solver(coarse, B=near_null, BH=near_null.copy(),
                                                       **AMG_SETUP).aspreconditioner(cycle='V')

        def apply(r):
            z = np.zeros_like(r)
            relax(full, z, r, iterations=SMOOTHING_SWEEPS, sweep='forward', blocksize=3)
            if INJECT["coarse"]:
                z = z + P @ np.asarray(cycle @ (P.T @ (r - csr @ z)))
            relax(full, z, r, iterations=SMOOTHING_SWEEPS, sweep='backward', blocksize=3)
            return z

        return apply

    def _finish(self, u, x, nu, iterations):
        u[self.free] = x[:nu]
        pressure = x[nu:]
        if self.enclosed:
            pressure = pressure - (self.problem.mean @ pressure)/np.sum(self.problem.mean)
        return u, pressure, 0.0, iterations
