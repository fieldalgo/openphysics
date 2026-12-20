# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shifted-Laplacian preconditioned GMRES for the 3D Helmholtz system of galerkin.acoustics3d (solver="gmres").

Internal module, consistent units: not part of galerkin's public API. PyAMG (the optional ``galerkin[amg]`` extra) is
imported only when a caller asks for solver="gmres".

A = K - omega^2 M - i omega B_Z on the free nodes (complex symmetric; K and M carry the PML stretching when there is
one). The preconditioner is one V-cycle of PyAMG smoothed aggregation for complex symmetric matrices on the shifted
operator P = K - SHIFT omega^2 M - i omega B_Z, SHIFT = 1 + i: the imaginary part of the shift has the sign of the
boundary damping -i omega B_Z. Every option of the setup is explicit and none draws a random number (Jacobi
prolongation smoothing with the local Gershgorin weight, symmetric Gauss-Seidel before and after, sparse LU on the
coarsest level, the constant near-null vector).

For P2 (``prolongation`` given) the preconditioner is instead a two-level p-multigrid cycle: one forward Gauss-Seidel
sweep on the P2 shifted operator P, the coarse correction on the P1 vertex space (R the P2 interpolation of vertex
values restricted to the free nodes, one V-cycle of the same setup on R^T P R), one backward sweep. Smoothed
aggregation on the P2 node graph itself coarsened poorly: its iteration count grew 1.62 times on one halving of the
mesh, against 1.08 with this cycle.

The iteration is the right-preconditioned restarted GMRES of ``galerkin._complex_gmres`` (restart RESTART,
at most MAX_ITERATIONS iterations, zero start), so the residual it stops on is the true one; the relative residual
||b - A x|| / ||b|| is recomputed at the end and decides acceptance.
"""
import numpy as np

from ._complex_gmres import gmres

RESTART = 300
MAX_ITERATIONS = 3000
SHIFT = 1.0 + 1.0j

#: test hooks for the registered checks: the shift (1 is no shift), an identity preconditioner, and (P2) the single
#: V-cycle on the P2 operator instead of the two-level cycle
INJECT = {"shift": SHIFT, "identity": False, "two_level": True}
#: the last solve's iteration count, relative residual and AMG level count (read by tests)
LAST = {}

AMG_SETUP = dict(
    symmetry='symmetric',
    strength=('symmetric', {'theta': 0.0}),
    aggregate='standard',
    smooth=('jacobi', {'omega': 4.0 / 3.0, 'weighting': 'local'}),
    presmoother=('gauss_seidel', {'sweep': 'symmetric'}),
    postsmoother=('gauss_seidel', {'sweep': 'symmetric'}),
    improve_candidates=None,
    max_levels=10,
    max_coarse=10,
    coarse_solver='splu',
    keep=False,
)


def _vcycle(pyamg, P):
    hierarchy = pyamg.smoothed_aggregation_solver(P, B=np.ones((P.shape[0], 1), dtype=complex), **AMG_SETUP)
    cycle = hierarchy.aspreconditioner(cycle='V')
    return (lambda r: np.asarray(cycle @ r, dtype=complex).reshape(-1)), len(hierarchy.levels)


def _two_level(pyamg, P, R):
    """One forward Gauss-Seidel sweep on P, the coarse correction R (R^T P R)^-1_V-cycle R^T, one backward sweep."""
    from pyamg.relaxation.relaxation import gauss_seidel
    coarse = (R.T @ P @ R).tocsr()
    coarse.sum_duplicates()
    coarse.sort_indices()
    cycle, levels = _vcycle(pyamg, coarse)
    RT = R.T.tocsr()

    def apply(r):
        r = np.ascontiguousarray(r, dtype=complex)
        z = np.zeros_like(r)
        gauss_seidel(P, z, r, iterations=1, sweep='forward')
        z = z + R @ cycle(RT @ (r - P @ z))
        gauss_seidel(P, z, r, iterations=1, sweep='backward')
        return z
    return apply, levels + 1


def solve(A, K, M, B, omega, b, rtol, prolongation=None):
    """x with ||b - A x|| <= rtol ||b|| (or not: the caller checks LAST["residual"]), A, K, M, B the free blocks;
    prolongation (P2 only): the interpolation of the free P1 vertices to the free P2 nodes (csr)."""
    from . import _amg
    pyamg = _amg.require('solver="gmres"')
    A = A.tocsr()
    norm_b = float(np.linalg.norm(b))
    if norm_b == 0.0:
        LAST.clear()
        LAST.update(iterations=0, residual=0.0, levels=0)
        return np.zeros(A.shape[0], dtype=complex)
    if INJECT["identity"]:
        precondition, levels = (lambda r: r.copy()), 0
    else:
        P = (K - INJECT["shift"]*omega**2*M - 1j*omega*B).astype(complex).tocsr()
        P.sum_duplicates()
        P.sort_indices()
        if prolongation is not None and INJECT["two_level"]:
            precondition, levels = _two_level(pyamg, P, prolongation.tocsr())
        else:
            precondition, levels = _vcycle(pyamg, P)
    x, count = gmres(lambda v: A @ v, precondition, np.asarray(b, dtype=complex), rtol, RESTART, MAX_ITERATIONS)
    residual = float(np.linalg.norm(b - A @ x))/norm_b
    LAST.clear()
    LAST.update(iterations=count, residual=residual, levels=levels)
    return x
