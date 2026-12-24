# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The freezing sphere S of galerkin.phase_change3d, second reference method (a): finite differences in the
Landau variable.
Same problem as the front-tracking Chebyshev reference (R = 1, k = c = 1, L = 20, Ste = 0.5, isothermal; the liquid core at T_m), written
separately: uniform grid in xi on [0, 1] (xi = 0 at the front, 1 at the surface), central differences inside, a
one-sided second-order front gradient, Radau in time. M = 800 and 1600 points, and their Richardson value. NumPy/SciPy
only; no galerkin code."""
import json, math, sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.integrate import solve_ivp
from scipy.sparse import diags

R, k, c, dT, Ste = 1.0, 1.0, 1.0, 10.0, 0.5
Lh, alpha = c * dT / Ste, k / c
lam = brentq(lambda l: l * math.exp(l * l) * math.erf(l) - Ste / math.sqrt(math.pi), 1e-9, 3, xtol=1e-15)
TARGETS = (0.9, 0.6, 0.4)


def run(M, delta0=1e-4):
    xi = np.linspace(0.0, 1.0, M + 1)
    h = 1.0 / M
    wR = R * (-dT)                       # w = r (T - T_m) at the surface; w = 0 at the front
    ts = (delta0 / (2 * lam)) ** 2 / alpha
    s0 = R - delta0
    r = s0 + xi * delta0
    w0 = r * (-dT) * (1 - erf((R - r) / (2 * math.sqrt(alpha * ts))) / math.erf(lam))
    n = M - 1                            # interior unknowns xi_1 .. xi_{M-1}
    D2 = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n, n)) / h ** 2
    D1 = diags([-1.0, 1.0], [-1, 1], shape=(n, n)) / (2 * h)
    b2 = np.zeros(n); b2[-1] = wR / h ** 2          # boundary contributions (w_0 = 0 at the front)
    b1 = np.zeros(n); b1[-1] = wR / (2 * h)
    one_minus = 1.0 - xi[1:-1]

    def front_slope(w):
        return (-3 * 0.0 + 4 * w[0] - w[1]) / (2 * h)

    def rhs(t, y):
        w, s = y[:-1], y[-1]
        d = R - s
        sdot = k * front_slope(w) / (Lh * s * d)
        dw = alpha * (D2 @ w + b2) / d ** 2 + sdot * one_minus / d * (D1 @ w + b1)
        return np.r_[dw, sdot]

    events = []
    for a in TARGETS:
        ev = (lambda t, y, a=a: y[-1] - a * R)
        ev.terminal = a == TARGETS[-1]
        events.append(ev)
    from scipy.sparse import lil_matrix
    pattern = lil_matrix((n + 1, n + 1))
    for i in range(n):
        for j in (i - 1, i, i + 1):
            if 0 <= j < n:
                pattern[i, j] = 1
        pattern[i, 0] = pattern[i, 1] = pattern[i, n] = 1    # every row sees the front slope and s
    pattern[n, 0] = pattern[n, 1] = pattern[n, n] = 1
    sol = solve_ivp(rhs, (ts, 5.0), np.r_[w0[1:-1], s0], method="Radau", rtol=1e-11, atol=1e-12, events=events,
                    dense_output=True, jac_sparsity=pattern.tocsc())
    out = []
    for e in sol.t_events:
        t = float(e[0]); y = sol.sol(t); w, s = y[:-1], y[-1]; d = R - s
        dwdxi = (3 * wR - 4 * w[-1] + w[-2]) / (2 * h)            # one-sided at the surface
        dTdr = (dwdxi / d - wR / R) / R
        out.append(dict(t=t, Q=-4 * math.pi * R * R * k * dTdr))
    return out


if __name__ == "__main__":
    rows = {M: run(M) for M in (800, 1600)}
    rich = [dict(t=b["t"] + (b["t"] - a["t"]) / 3, Q=b["Q"] + (b["Q"] - a["Q"]) / 3) for a, b in zip(rows[800], rows[1600])]
    result = {"M800": rows[800], "M1600": rows[1600], "richardson": rich, "targets": TARGETS}
    json.dump(result, open(sys.argv[1], "w"), indent=1)
    for name, r in (("M=800", rows[800]), ("M=1600", rows[1600]), ("Richardson", rich)):
        print(name, "; ".join(f"t(s={a})={x['t']:.10f} s, Q={x['Q']:.8f} W" for a, x in zip(TARGETS, r)))
