# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Block-preconditioned MINRES for the 3D Stokes saddle-point system (galerkin.stokes3d, solver="minres").

Internal module, consistent units: not part of galerkin's public API.

K = [[A, B^T], [B, 0]] on the free velocity components and every pressure vertex. The preconditioner is
P = diag(P_v, P_p), symmetric positive definite:

- P_v: per velocity component, an L D L^T of the mu-weighted scalar P2 stiffness S restricted to that component's
  free nodes, exact by default: DROP_TOLERANCE 0 takes the complete factor (splu) and solves with it as it is (an
  incomplete factor at drop 1e-4 lost its quality as h fell, and the iteration count grew). A positive drop tolerance,
  for the tests that compare the two, takes spilu, whose L U is not symmetric. Either is made
  with a symmetric ordering (MMD_AT_PLUS_A), no pivoting and no equilibration, S[q][:, q] = L U with q the inverse
  column permutation, and of spilu's only L and D = diag(U) are used: P_v = Q^T L D L^T Q, symmetric, positive definite when
  D > 0 (refused otherwise, as are unequal row and column permutations). Components with the same free nodes share
  one factor.
- P_v with velocity_block="amg" (solver="minres-amg" of galerkin.stokes3d): instead of the factor, one V-cycle of
  ``galerkin._amg.preconditioner`` (smoothed aggregation, symmetric block Gauss-Seidel, the constant near-null vector,
  no random draw) per velocity component, built on the same restricted S; components with the same free nodes share
  one hierarchy. The V-cycle is symmetric positive definite, as MINRES requires. PyAMG is imported only then.
- P_p: the lumped P1 pressure mass divided by mu (a diagonal).

With every velocity component prescribed on the whole boundary the pressure constant lies in the kernel of K; the
right side is consistent (the caller refuses a non-zero net flux), MINRES runs on the singular system, and the
caller shifts the pressure to zero mean.

With one viscosity the iteration is SciPy's ``minres``, restarted until the true residual is small enough. Across a viscosity
contrast that fails: SciPy stops on an estimate that puts velocity and pressure in one norm, long before the tolerance, and hundreds of
restarts throw away what the iteration had learnt of its few slow modes. ``keep_going=True`` takes ``_KrylovRun`` instead, the
same method stopped on its own preconditioned residual and on the true one.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, minres, spsolve_triangular
from .core.solve import spilu, splu

DROP_TOLERANCE = 0.0
FILL_FACTOR = 1000
MAX_ITERATIONS = 5000

#: the last solve's iteration count, the count of each MINRES call, the (nnz S, nnz L) of each distinct
#: velocity-block factor ((nnz S, AMG levels) with velocity_block="amg"), the true relative residual and MINRES info
#: (read by tests)
LAST = {}
#: ``keep_going``: iterations between two computations of the true residual, once the preconditioned one is small enough, and how much
#: further the preconditioned one may fall before a new run is started because the true one does not follow
CHECK_EVERY = 10
ROUNDING_MARGIN = 1e-3
#: how much larger than the tolerance the preconditioned residual may be when it is computed anew from the iterate
TRUST = 2.0
#: test hooks for the registered injection checks: an identity preconditioner, a pressure-block scale
INJECT = {"identity": False, "pressure_scale": 1.0}


class _SymmetricILU:
    """y = (Q^T L D L^T Q)^-1 x from the factor's L and the diagonal of U; of the complete factor, U = D L^T."""

    def __init__(self, matrix):
        options = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0)
        self.complete = DROP_TOLERANCE == 0
        if self.complete:
            try:
                factor = splu(matrix.tocsc(), options=dict(Equil=False, SymmetricMode=True), **options)
            except RuntimeError as exc:
                raise ValueError("the velocity block is not positive definite (a zero pivot)") from exc
        else:
            factor = spilu(matrix.tocsc(), drop_tol=DROP_TOLERANCE, fill_factor=FILL_FACTOR,
                           options=dict(Equil=False), **options)
        if not np.array_equal(factor.perm_r, factor.perm_c):
            raise ValueError("the factor of the velocity block has different row and column orderings")
        self.order = np.argsort(factor.perm_c)
        self.fill = (int(matrix.nnz), int(factor.L.nnz))
        self.diagonal = np.asarray(factor.U.diagonal())
        if not np.all(self.diagonal > 0):
            raise ValueError("the L D L^T of the velocity block is not positive definite (D <= 0)")
        self.factor = factor
        if self.complete:
            return
        self.lower = sp.csr_matrix(factor.L)
        self.upper_t = sp.csr_matrix(factor.L.T)
        # SuperLU returns L with unsorted row indices, and spsolve_triangular sorts them in a copy at every call:
        # sorted once here, the triangular solves are the same to the bit and several times faster. overwrite_A
        # below spares the copy itself: SciPy then sets the stored unit diagonal, which every call sets again.
        self.lower.sort_indices()
        self.upper_t.sort_indices()

    def solve(self, x):
        """y for a vector x, or for each column of x (the numbers of separate solves, to the bit)."""
        if self.complete:
            return self.factor.solve(np.asarray(x, dtype=float))
        z = x[self.order]
        y = spsolve_triangular(self.lower, z, lower=True, unit_diagonal=True, overwrite_A=True)
        diagonal = self.diagonal if y.ndim == 1 else self.diagonal[:, None]
        y = spsolve_triangular(self.upper_t, y/diagonal, lower=False, unit_diagonal=True, overwrite_A=True)
        out = np.empty_like(y)
        out[self.order] = y
        return out


class _AMGBlock:
    """y = one smoothed-aggregation V-cycle of galerkin._amg on the restricted scalar stiffness, applied to x."""

    def __init__(self, matrix):
        from . import _amg
        self.apply, levels = _amg.preconditioner(sp.csr_matrix(matrix))
        self.fill = (int(matrix.nnz), int(levels))

    def solve(self, x):
        """The V-cycle of a vector x, or of each column of x in turn."""
        if x.ndim == 2:
            return np.column_stack([self.solve(column) for column in x.T])
        return self.apply(np.ascontiguousarray(x, dtype=float))


def scalar_stiffness(mesh, gradients, volumes, viscosity, deriv):
    """S_ab = int mu grad phi_a . grad phi_b on all P2 nodes (degree-two rule, weights V/4)."""
    g = np.einsum("qnk,tki->tqni", deriv, gradients)
    local = np.einsum("tqai,tqbi,t->tab", g, g, viscosity*volumes/4)
    rows = np.repeat(mesh.tets, 10, axis=1).ravel()
    cols = np.tile(mesh.tets, (1, 10)).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(mesh.num_nodes,)*2)


class _KrylovRun:
    """Preconditioned MINRES for a symmetric K and a symmetric positive definite P^-1 (``apply``), one step at a time: the Lanczos
    recurrence of Paige and Saunders in the P^-1 inner product. ``x`` is the iterate, ``norm`` the P^-1 norm of its residual as
    the recurrence has it."""

    def __init__(self, system, apply, rhs, x):
        self.system, self.apply = system, apply
        self.x = np.zeros_like(rhs) if x is None else x
        self.v, self.v_old = (rhs.copy() if x is None else rhs - system @ x), np.zeros_like(rhs)
        self.z = apply(self.v)
        self.beta, self.beta_old = self._norm(self.z, self.v), 1.0
        self.norm = self.eta = self.beta
        self.w, self.w_old = np.zeros_like(rhs), np.zeros_like(rhs)
        self.cosine = self.cosine_old = 1.0
        self.sine = self.sine_old = 0.0

    @staticmethod
    def _norm(z, v):
        square = float(z @ v)
        if square < 0:
            raise ValueError("the preconditioner of the Stokes system is not positive definite")
        return np.sqrt(square)

    def step(self):
        """One iteration. False when the Krylov space is exhausted (the iterate is then the solution)."""
        if self.beta == 0:
            return False
        z = self.z/self.beta
        product = self.system @ z
        alpha = float(product @ z)
        v = product - (alpha/self.beta)*self.v - (self.beta/self.beta_old)*self.v_old
        z_next = self.apply(v)
        beta = self._norm(z_next, v)
        rho = self.cosine*alpha - self.cosine_old*self.sine*self.beta
        pivot = np.hypot(rho, beta)
        if pivot == 0:
            return False
        second = self.sine*alpha + self.cosine_old*self.cosine*self.beta
        third = self.sine_old*self.beta
        w = (z - third*self.w_old - second*self.w)/pivot
        self.cosine_old, self.cosine = self.cosine, rho/pivot
        self.sine_old, self.sine = self.sine, beta/pivot
        self.x = self.x + self.cosine*self.eta*w
        self.eta *= -self.sine
        self.norm = abs(self.eta)
        self.w_old, self.w = self.w, w
        self.v_old, self.v, self.z = self.v, v, z_next
        self.beta_old, self.beta = self.beta, beta
        return True


def _uninterrupted(system, rhs, apply, relative_tolerance, target, scale):
    """(x, iterations of each run, true relative residual, info): ``_KrylovRun`` until two residuals, both computed anew from the
    iterate, are small enough: ||b - K x|| at most ``target`` of ``scale``, and its P^-1 norm at most TRUST ``relative_tolerance`` of
    the right side's. While only the first is missing the same run goes on. A new one starts from the last iterate when the
    recurrence has drifted from the residual: its norm is small enough and the second is not, or it has passed ROUNDING_MARGIN
    of the tolerance and the first still is not. ``info`` is 0 when both are met, 1 when MAX_ITERATIONS are spent or a new run no longer
    halves what is missing."""
    x, calls, first, missing = None, [], None, np.inf
    while True:
        run = _KrylovRun(system, apply, rhs, x)
        first = run.norm if first is None else first
        enough, floor, count, going = relative_tolerance*first, ROUNDING_MARGIN*min(relative_tolerance*first, run.norm), 0, True
        while True:
            last = not going or run.norm <= floor or sum(calls) + count >= MAX_ITERATIONS or not np.isfinite(run.norm)
            if last or (run.norm <= enough and count % CHECK_EVERY == 0):
                r = rhs - system @ run.x
                residual = float(np.linalg.norm(r)/scale)
                weighted = np.sqrt(abs(float(r @ apply(r))))/(TRUST*enough) if enough > 0 else 0.0
                if last or residual <= target or weighted > 1:
                    break
            going = run.step()
            count += going
        calls.append(count)
        x, before, missing = run.x, missing, max(residual/target, weighted)
        if missing <= 1 or sum(calls) >= MAX_ITERATIONS or not missing <= 0.5*before:
            return x, calls, residual, int(not missing <= 1)


def solve(system, rhs, free, n_nodes, stiffness, lumped_pressure, relative_tolerance, velocity_block="ilu", keep_going=False):
    """MINRES on ``system`` (free velocity components first, then pressures). Returns (x, iterations, residual, info).
    velocity_block: "ilu" (the L D L^T factor) or "amg" (one V-cycle per component). keep_going: for regions of different
    viscosity, no restart before the tolerance is reached (see the module)."""
    block = {"ilu": _SymmetricILU, "amg": _AMGBlock}[velocity_block]
    component = free % 3
    node = free//3
    factors = {}
    shared = {}     # the components with the same free nodes: their positions in x, one row per component
    for c in range(3):
        mask = component == c
        nodes = node[mask]
        key = nodes.tobytes()
        if key not in factors and len(nodes):
            factors[key] = block(stiffness[nodes][:, nodes])
        if len(nodes):
            shared.setdefault(key, []).append(np.flatnonzero(mask))
    blocks = [(np.stack(positions, axis=1), factors[key]) for key, positions in shared.items()]
    n_u = len(free)

    def apply(x):
        x = np.asarray(x).ravel()
        if INJECT["identity"]:
            return x.copy()
        out = np.empty_like(x)
        for positions, factor in blocks:            # (nodes, components) positions
            out[positions] = factor.solve(x[positions])
        out[n_u:] = x[n_u:]/(lumped_pressure*INJECT["pressure_scale"])
        return out

    preconditioner = LinearOperator(system.shape, matvec=apply, dtype=float)
    count = [0]

    def tick(_):
        count[0] += 1

    # MINRES stops on the preconditioned residual norm; the acceptance is on the true residual. Restart from the
    # last iterate with the tolerance scaled by the remaining gap until ||b - K x|| <= 10 relative_tolerance ||b||
    # or MAX_ITERATIONS iterations are spent in total.
    scale = max(np.linalg.norm(rhs), np.finfo(float).tiny)
    target = 10*relative_tolerance
    x, rtol, info, calls = None, relative_tolerance, 0, []
    fill = [factor.fill for factor in factors.values()]
    if keep_going:
        x, calls, residual, info = _uninterrupted(system, rhs, apply, relative_tolerance, target, scale)
        LAST.clear()
        LAST.update(iterations=sum(calls), calls=calls, factors=fill, residual=residual, info=info)
        return x, sum(calls), residual, info
    while True:
        start = count[0]
        x, info = minres(system, rhs, x0=x, rtol=rtol, maxiter=max(MAX_ITERATIONS - count[0], 1),
                         M=preconditioner, callback=tick)
        calls.append(count[0] - start)
        residual = float(np.linalg.norm(rhs - system @ x)/scale)
        if residual <= target or count[0] >= MAX_ITERATIONS or not np.all(np.isfinite(x)):
            LAST.clear()
            LAST.update(iterations=count[0], calls=calls, factors=fill, residual=residual, info=info)
            return x, count[0], residual, info
        rtol = max(rtol*target/residual/10, np.finfo(float).eps)
