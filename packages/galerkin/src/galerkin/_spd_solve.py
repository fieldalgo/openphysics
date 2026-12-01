# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Dirichlet solve of a large symmetric positive definite system: conjugate gradients, then a direct solve.

Internal module, consistent units: not part of galerkin's public API. The steady 3D heat
solve (``galerkin.thermal3d``) is its one caller, and only above ``ITERATIVE_ABOVE`` free
unknowns; at or below that number it keeps ``galerkin.solver.solve_dirichlet`` (SuperLU's
``spsolve``) and its results bit for bit.

The rule, fixed before the implementation (docs/packages/galerkin/thermal3d.md):

- conjugate gradients on the free block with the diagonal as preconditioner, from zero, until
  ``||b - K x||_2 <= CG_RTOL ||b||_2``, for at most ``iteration_cap(n)`` iterations;
- then the residual of the whole system on the free rows, in the measure the heat solve gates
  (max norm over the max norm of ``|K| |x| + |f|``), must be at most ``RESIDUAL_LIMIT``;
- otherwise (the cap reached, the residual above the limit, or a diagonal that is not
  positive and finite) SuperLU factors the block in symmetric mode and solves it.

SuperLU is asked for ``MMD_AT_PLUS_A`` only together with ``SymmetricMode``: that ordering
without symmetric mode was measured 23 times slower than the default on a 12,220-unknown
heat system.
"""
import inspect

import numpy as np
import scipy.sparse.linalg as spla

ITERATIVE_ABOVE = 10_000
CG_RTOL = 1e-13
RESIDUAL_LIMIT = 1e-12

# SciPy 1.12 renamed cg's relative tolerance from ``tol`` to ``rtol``; checked once by signature.
_RTOL_NAME = "rtol" if "rtol" in inspect.signature(spla.cg).parameters else "tol"


def iteration_cap(n: int) -> int:
    """ceil(100 n^(1/3)) in integer arithmetic: the smallest m with m^3 >= 10^6 n."""
    target = 1_000_000 * int(n)
    m = max(int(round(target ** (1.0 / 3.0))), 1)
    while m ** 3 < target:
        m += 1
    while m > 1 and (m - 1) ** 3 >= target:
        m -= 1
    return m


def residual_measure(K, V, f, free) -> float:
    """max |K V - f| on the free rows over max(|K| |V| + |f|) on all rows (the heat solve's gate)."""
    residual = (K @ V - f)[free]
    if not len(free):
        return 0.0
    scale = max(float(np.linalg.norm(abs(K) @ np.abs(V) + np.abs(f), np.inf)), np.finfo(float).tiny)
    return float(np.linalg.norm(residual, np.inf)) / scale


def _iterate(A, b):
    """``(x, converged)`` of Jacobi-preconditioned conjugate gradients from zero."""
    diagonal = A.diagonal()
    n = A.shape[0]
    preconditioner = spla.LinearOperator((n, n), matvec=lambda v: v / diagonal, dtype=float)
    x, info = spla.cg(A, b, M=preconditioner, atol=0.0, maxiter=iteration_cap(n), **{_RTOL_NAME: CG_RTOL})
    return x, info == 0


def _direct(A, b):
    """SuperLU in symmetric mode. An exactly singular block raises RuntimeError."""
    factor = spla.splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options={"SymmetricMode": True})
    return factor.solve(b)


def solve_dirichlet_spd(K, f, dirichlet) -> np.ndarray:
    """``V`` with ``K V = f`` on the free nodes and ``V = g`` on the keys of ``dirichlet``.

    K: real symmetric (N, N) SciPy CSR whose free block is positive definite; f: (N,) real.
    dirichlet: {node index: value}. The split into free and fixed nodes is
    ``galerkin.solver.solve_dirichlet``'s. Raises RuntimeError for a singular free block.
    """
    n = K.shape[0]
    V = np.zeros(n)
    is_fixed = np.zeros(n, dtype=bool)
    if dirichlet:
        nodes = np.fromiter(dirichlet.keys(), dtype=int, count=len(dirichlet))
        V[nodes] = np.fromiter(dirichlet.values(), dtype=float, count=len(dirichlet))
        is_fixed[nodes] = True
    free = np.flatnonzero(~is_fixed)
    fixed = np.flatnonzero(is_fixed)
    if not len(free):
        return V
    rows = K[free]
    A = rows[:, free].tocsr()
    b = f[free] - rows[:, fixed] @ V[fixed]
    if not np.any(b):
        return V                                  # the solution of a positive definite block with b = 0
    diagonal = A.diagonal()
    if np.all(np.isfinite(diagonal)) and np.all(diagonal > 0):
        V[free], converged = _iterate(A, b)
        if converged and np.all(np.isfinite(V)) and residual_measure(K, V, f, free) <= RESIDUAL_LIMIT:
            return V
    V[free] = _direct(A, b)
    return V
