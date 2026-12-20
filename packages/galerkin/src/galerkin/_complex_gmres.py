# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Right-preconditioned restarted GMRES for complex systems, with complex Givens rotations. A cycle that meets the
tolerance on its recursive residual is followed by a check of the true residual b - A x, and the iteration restarts
from x when that is still above the tolerance (until the iteration cap).

Internal module: not part of galerkin's public API. Used by the solver="gmres" paths of galerkin.acoustics3d and
galerkin.maxwell3d. The residual it stops on is that of the right-preconditioned system, i.e. the true one up to
rounding; the callers recompute ||b - A x|| and decide acceptance on that.
"""
import numpy as np


def gmres(apply, precondition, b, rtol, restart, cap):
    """Right-preconditioned restarted GMRES for complex systems from a zero start: x and the iteration count. Stops
    when the (recursive) residual is at most rtol ||b|| or after cap iterations."""
    n = len(b)
    x = np.zeros(n, dtype=complex)
    norm_b = float(np.linalg.norm(b))
    count = 0
    while count < cap:
        r = b - apply(x)
        beta = float(np.linalg.norm(r))
        if beta <= rtol*norm_b:
            break
        m = min(restart, cap - count)
        V = np.zeros((m + 1, n), dtype=complex)
        Z = np.zeros((m, n), dtype=complex)
        H = np.zeros((m + 1, m), dtype=complex)
        cs = np.zeros(m)
        sn = np.zeros(m, dtype=complex)
        g = np.zeros(m + 1, dtype=complex)
        g[0] = beta
        V[0] = r/beta
        k = 0
        breakdown = False
        for j in range(m):
            Z[j] = precondition(V[j])
            w = apply(Z[j])
            for i in range(j + 1):
                H[i, j] = np.vdot(V[i], w)
                w = w - H[i, j]*V[i]
            H[j + 1, j] = np.linalg.norm(w)
            breakdown = H[j + 1, j] == 0.0                    # the Krylov space is invariant: x is exact
            if not breakdown:
                V[j + 1] = w/H[j + 1, j]
            for i in range(j):
                h0, h1 = H[i, j], H[i + 1, j]
                H[i, j] = cs[i]*h0 + sn[i]*h1
                H[i + 1, j] = -np.conj(sn[i])*h0 + cs[i]*h1
            f, h = H[j, j], H[j + 1, j]
            rho = float(np.hypot(abs(f), abs(h)))
            if rho == 0.0:
                cs[j], sn[j] = 1.0, 0.0
            elif f == 0.0:
                cs[j], sn[j], H[j, j] = 0.0, 1.0, h
            else:
                phase = f/abs(f)
                cs[j], sn[j], H[j, j] = abs(f)/rho, phase*np.conj(h)/rho, phase*rho
            H[j + 1, j] = 0.0
            g[j + 1] = -np.conj(sn[j])*g[j]
            g[j] = cs[j]*g[j]
            count += 1
            k = j + 1
            if abs(g[j + 1]) <= rtol*norm_b or breakdown:
                break
        y = np.zeros(k, dtype=complex)
        for i in range(k - 1, -1, -1):
            y[i] = (g[i] - H[i, i + 1:k] @ y[i + 1:]) / H[i, i]
        x = x + Z[:k].T @ y
        if breakdown:
            break
        # the recursive residual can meet rtol while the true one does not (rounding): the next pass recomputes
        # b - A x, stops if that meets rtol and otherwise restarts from x
    return x, count
