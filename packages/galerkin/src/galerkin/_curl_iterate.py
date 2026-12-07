# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conjugate gradients on the ungauged 3D magnetostatic curl-curl system, with an auxiliary-space
(Hiptmair-Xu) preconditioner whose nodal part is a smoothed-aggregation V-cycle from the optional
PyAMG dependency (``galerkin[amg]``).

Internal module, consistent units: not part of galerkin's public API. Used by
``galerkin.magnetostatics3d.solve_magnetostatics_3d(..., solver="hx-pcg")``; the default direct
solve never imports this module's PyAMG path.

System. Every edge that is not on a flux wall is an unknown (no tree gauge). The free block K_f of
the curl-curl matrix is positive semidefinite; its kernel is spanned by the discrete gradients that
the tree-cotree gauge removes (``MagnetostaticGauge.incidence``). The caller checks that the load is
compatible (orthogonal to that kernel) before calling, exactly as for the direct solve, and the load
is not projected. Conjugate gradients then stay in the range of K_f up to rounding; B = curl A does not
see the kernel component, which is only reported.

Preconditioner (the beta = 0 form of Hiptmair-Xu, no gradient correction since G^T K G = 0 and the load
is compatible): z = S r + Pi (Pi^T K_f Pi)_AMG^-1 Pi^T r, where S is one symmetric Gauss-Seidel sweep on
K_f from zero (forward then backward), Pi the nodal vector interpolation (edge e = (i, j) with tangent
t_e receives (v_i + v_j)/2 . t_e) restricted to the free edges, and the AMG is one V-cycle of
``galerkin._amg.SETUP`` (no random draw) with the three constant vector fields as near-null space.
Both parts are symmetric positive semidefinite and their sum is positive definite on the range.

Iteration and acceptance follow ``galerkin._spd_solve``: the same power-of-two scaling, CG_RTOL and
iteration cap, ``_pcg`` with the preconditioner hook, and up to CORRECTION_ROUNDS corrections on the
recomputed residual. Because A is fixed only up to the kernel, a correction is accepted on B:
max over tetrahedra |curl e| <= ACCEPT_B * max |B|. None (not accepted) when the cap is reached, a step
is not a descent or a number is not finite, or no correction is accepted; the caller then solves
directly.
"""
import numpy as np
import scipy.sparse as sp

from . import _spd_solve
from ._spd_solve import CG_RTOL, CORRECTION_ROUNDS, iteration_cap  # noqa: F401  (iteration_cap patched in tests)

ACCEPT_B = 1e-12


def nodal_interpolation(space, free_edges) -> sp.csr_array:
    """Pi (len(free_edges), 3 N): edge dof of the linear nodal vector field, (v_i + v_j)/2 . (x_j - x_i)."""
    p = space.mesh.nodes
    e = space.edges[free_edges]
    d = p[e[:, 1]] - p[e[:, 0]]
    n = space.mesh.num_nodes
    rows = np.repeat(np.arange(len(e)), 6)
    cols = np.concatenate([3 * e[:, [0]] + np.arange(3), 3 * e[:, [1]] + np.arange(3)], axis=1).ravel()
    vals = 0.5 * np.concatenate([d, d], axis=1).ravel()
    return sp.csr_array((vals, (rows, cols)), shape=(len(e), 3 * n))


def amg_preconditioner(A, B):
    """``(apply, levels)``: one V-cycle of ``galerkin._amg.SETUP`` for the symmetric matrix A with the
    near-null space B (columns). The same setup as ``_amg.preconditioner``, which fixes B to one constant."""
    from . import _amg
    pyamg = _amg.require()
    hierarchy = pyamg.smoothed_aggregation_solver(A.tocsr(), B=B, **_amg.SETUP)
    operator = hierarchy.aspreconditioner(cycle="V")

    def apply(r):
        return np.asarray(operator @ r, dtype=float).reshape(-1)
    return apply, len(hierarchy.levels)


def hx_preconditioner(A, Pi):
    """``(apply, levels)``: z = S r + Pi M^-1 Pi^T r (module docstring). Pi has columns ordered
    node-major (3 i + component); columns that carry nothing are dropped before the AMG setup."""
    from . import _amg
    _amg.require()
    from pyamg.relaxation.relaxation import gauss_seidel
    Pi = Pi.tocsc()
    used = np.flatnonzero(np.diff(Pi.indptr) > 0)
    Pi = Pi[:, used].tocsr()
    Ap = (Pi.T @ A @ Pi).tocsr()
    Ap.sum_duplicates()
    comp = used % 3
    B = np.zeros((len(used), 3))
    B[np.arange(len(used)), comp] = 1.0
    amg, levels = amg_preconditioner(Ap, B)
    A = A.tocsr()
    PiT = Pi.T.tocsr()

    def apply(r):
        z = np.zeros_like(r)
        gauss_seidel(A, z, r, iterations=1, sweep="symmetric")
        return z + Pi @ amg(PiT @ r)
    return apply, levels


def solve(K, rhs, free, curl_of, *, Pi, counts):
    """The accepted free-edge solutions (n_free, k) of K_f x = rhs, or None; ``counts`` receives
    unknowns, cap, iterations (summed), corrections, last_correction (on B), levels.

    K: the free block K_f (CSR); rhs: (n_free, k); curl_of(x) -> (T, 3) the B of a free-edge vector
    (walls zero); Pi: nodal interpolation restricted to the free edges.
    """
    n = K.shape[0]
    cap = iteration_cap(n)
    counts.update(unknowns=n, cap=cap, iterations=0, corrections=0, last_correction=None, levels=None)
    diagonal = K.diagonal()
    if not (_spd_solve._enterable(diagonal) and np.all(np.isfinite(K.data)) and np.all(np.isfinite(rhs))):
        return None
    matrix_exponent = _spd_solve._exponent(float(diagonal.max()))
    A = K.copy().tocsr()
    A.data = np.ldexp(A.data, -matrix_exponent)
    diagonal = np.ldexp(diagonal, -matrix_exponent)
    apply, counts["levels"] = hx_preconditioner(A, Pi)
    out = np.zeros_like(rhs, dtype=float)
    for k in range(rhs.shape[1]):
        largest_load = float(np.max(np.abs(rhs[:, k])))
        if largest_load == 0.0:
            continue
        load_exponent = _spd_solve._exponent(largest_load)
        b = np.ldexp(rhs[:, k], -load_exponent)
        left = cap - counts["iterations"]
        x, converged, used = _spd_solve._pcg(A, diagonal, b, left, apply)
        counts["iterations"] += used
        if not converged:
            return None
        accepted = False
        for _ in range(CORRECTION_ROUNDS):
            residual = b - A @ x
            if not np.all(np.isfinite(residual)):
                return None
            left = cap - counts["iterations"]
            correction, converged, used = _spd_solve._pcg(A, diagonal, residual, left, apply)
            counts["iterations"] += used
            counts["corrections"] += 1
            if not converged:
                return None
            x = x + correction
            Bx = np.abs(curl_of(x)).max()
            Be = np.abs(curl_of(correction)).max()
            if not (np.isfinite(Bx) and Bx > 0.0 and np.isfinite(Be)):
                return None
            counts["last_correction"] = float(Be / Bx)
            if counts["last_correction"] <= ACCEPT_B:
                accepted = True
                break
        if not accepted:
            return None
        x = np.ldexp(x, load_exponent - matrix_exponent)
        if not np.all(np.isfinite(x)):
            return None
        out[:, k] = x
    return out
