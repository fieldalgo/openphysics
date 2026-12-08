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
recomputed residual. Amendment A1 (recorded before the registered runs): before each correction the
residual is projected onto the range, r <- r - G (G^T G)^+ G^T r with G the gauge incidence (rounding
leaves a kernel component in the recomputed residual that makes the correction equation
inconsistent); G^T G is grounded at one vertex and solved by conjugate gradients with
``galerkin._amg.preconditioner`` to CG_RTOL. One such solve leaves a kernel part of the order of
CG_RTOL, still above the load's own, so the projection is repeated (at most PROJECTION_PASSES) until
the residual's kernel measure is at most the load's (``kernel_measure``), or the rounding floor
PROJECTION_FLOOR = 64 eps if that is larger; otherwise not accepted. The measure is relative (both of
its sides scale with the vector), so the floor scales with the projected vector. Measured before it was
fixed: after two passes the measure stops decreasing and stays at rounding level (at most about 9 eps
on the meshes seen), above the load's own measure on some meshes; the floor sits above that but below
any residual that has not been projected at all. The load itself is not projected. Because A is fixed only
up to the kernel, a correction is accepted on B:
max over tetrahedra |curl e| <= ACCEPT_B * max |B|.

Projected iteration (registered fix R3/P1, chosen on selection meshes before the judged runs): on a
system without flux walls the recursively updated residual drifts into the kernel by rounding
(observed growth of |G^T r|/|r| from 1e-15 to 1e-1 near the target), the recurrence loses its
consistency and the iteration stops before the target. Each iteration therefore projects, with one
pass of the projection above, both the updated residual and the preconditioner output onto the range:
r_0 = P b, z_0 = P M r_0, p_0 = z_0; then alpha = r.z / p.Ap, x += alpha p, r <- P(r - alpha A p),
z <- P M r, p <- z + (r.z_new / r.z_old) p. The descent checks, the target ||r|| <= CG_RTOL ||b||
(on the projected recursive residual) and the cap are those of ``_spd_solve._pcg``; corrections use the
same iteration. Cost: two vertex-Laplacian solves per iteration (reported as laplacian_iterations). None (not accepted) when the cap is reached, a step
is not a descent or a number is not finite, or no correction is accepted; the caller then solves
directly.
"""
import numpy as np
import scipy.sparse as sp

from . import _spd_solve
from ._spd_solve import CG_RTOL, CORRECTION_ROUNDS, iteration_cap  # noqa: F401  (iteration_cap patched in tests)

ACCEPT_B = 1e-12
PROJECTION_PASSES = 3
PROJECTION_FLOOR = 64 * 2.0 ** -52     # rounding floor of the residual projection's acceptance target


def kernel_measure(G, v) -> float:
    """max |G^T v| / max(|G|^T |v|): the compatibility measure of galerkin.magnetostatics3d."""
    num = np.abs(G.T @ v)
    den = abs(G).T @ np.abs(v)
    scale = den.max() if den.size else 0.0
    return float(num.max() / scale) if scale > 0 else 0.0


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


class KernelProjection:
    """r -> r - G (G^T G)^+ G^T r for the gauge incidence G (free edges x vertices), the Laplacian
    grounded at vertex 0 and solved by PCG with galerkin._amg.preconditioner to CG_RTOL. ``counts``
    receives laplacian_iterations (summed); a solve that does not converge returns None."""

    def __init__(self, G):
        from . import _amg
        self.G = G.tocsr()
        L = (self.G.T @ self.G).tocsr()
        self.n = L.shape[0]
        self.L = L[1:][:, 1:].tocsr()
        self.diagonal = self.L.diagonal()
        self.apply, self.levels = _amg.preconditioner(self.L)

    def __call__(self, r, counts):
        g = (self.G.T @ r)[1:]
        if not np.any(g):
            return r
        scale = _spd_solve._exponent(float(np.max(np.abs(g))))
        y, converged, used = _spd_solve._pcg(self.L, self.diagonal, np.ldexp(g, -scale),
                                             iteration_cap(self.n), self.apply)
        counts["laplacian_iterations"] = counts.get("laplacian_iterations", 0) + used
        counts["projection_passes"] = counts.get("projection_passes", 0) + 1
        if not converged:
            return None
        full = np.zeros(self.n)
        full[1:] = np.ldexp(y, scale)
        return r - self.G @ full


def projected_pcg(A, b, maxiter, apply, project, counts):
    """``(x, converged, iterations)``: conjugate gradients with the residual and the preconditioner
    output projected onto the range each iteration (module docstring). ``project(v, counts)`` is one
    pass of KernelProjection; None from it ends the iteration as not converged."""
    x = np.zeros(len(b))
    target = CG_RTOL * float(np.linalg.norm(b))
    r = project(b, counts)
    if r is None or not np.isfinite(target):
        return x, False, 0
    z = project(apply(r), counts)
    if z is None:
        return x, False, 0
    p = z.copy()
    rz = float(r @ z)
    for iteration in range(1, maxiter + 1):
        if not (rz > 0.0 and np.isfinite(rz)):
            return x, False, iteration - 1
        Ap = A @ p
        curvature = float(p @ Ap)
        if not (curvature > 0.0 and np.isfinite(curvature)):
            return x, False, iteration - 1
        step = rz / curvature
        x = x + step * p
        r = project(r - step * Ap, counts)
        if r is None:
            return x, False, iteration
        norm = float(np.linalg.norm(r))
        if not np.isfinite(norm):
            return x, False, iteration
        if norm <= target:
            return x, True, iteration
        z = project(apply(r), counts)
        if z is None:
            return x, False, iteration
        rz_next = float(r @ z)
        p = z + (rz_next / rz) * p
        rz = rz_next
    return x, False, maxiter


def solve(K, rhs, free, curl_of, *, Pi, counts, incidence):
    """The accepted free-edge solutions (n_free, k) of K_f x = rhs, or None; ``counts`` receives
    unknowns, cap, iterations (summed), corrections, last_correction (on B), levels.

    K: the free block K_f (CSR); rhs: (n_free, k); curl_of(x) -> (T, 3) the B of a free-edge vector
    (walls zero); Pi: nodal interpolation restricted to the free edges; incidence: the gauge's kernel
    basis G (free edges x vertices) for the projection of the correction residuals (amendment A1).
    """
    n = K.shape[0]
    cap = iteration_cap(n)
    counts.update(unknowns=n, cap=cap, iterations=0, corrections=0, last_correction=None, levels=None,
                  laplacian_iterations=0, projection_passes=0)
    diagonal = K.diagonal()
    if not (_spd_solve._enterable(diagonal) and np.all(np.isfinite(K.data)) and np.all(np.isfinite(rhs))):
        return None
    matrix_exponent = _spd_solve._exponent(float(diagonal.max()))
    A = K.copy().tocsr()
    A.data = np.ldexp(A.data, -matrix_exponent)
    apply, counts["levels"] = hx_preconditioner(A, Pi)
    project = KernelProjection(incidence)
    out = np.zeros_like(rhs, dtype=float)
    for k in range(rhs.shape[1]):
        largest_load = float(np.max(np.abs(rhs[:, k])))
        if largest_load == 0.0:
            continue
        load_exponent = _spd_solve._exponent(largest_load)
        b = np.ldexp(rhs[:, k], -load_exponent)
        target = max(kernel_measure(project.G, b), PROJECTION_FLOOR)
        left = cap - counts["iterations"]
        x, converged, used = projected_pcg(A, b, left, apply, project, counts)
        counts["iterations"] += used
        if not converged:
            return None
        accepted = False
        for _ in range(CORRECTION_ROUNDS):
            residual = b - A @ x
            if not np.all(np.isfinite(residual)):
                return None
            for _pass in range(PROJECTION_PASSES):
                if kernel_measure(project.G, residual) <= target:
                    break
                residual = project(residual, counts)
                if residual is None:
                    return None
            else:
                if kernel_measure(project.G, residual) > target:
                    return None
            left = cap - counts["iterations"]
            correction, converged, used = projected_pcg(A, residual, left, apply, project, counts)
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
