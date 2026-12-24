# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""L6: an independent 1D method-of-lines reference for the solute gates TX1, TX1B and TX2.

Imports no OpenPhysics module. Cell-centred finite volumes on n cells of a 1 m column (z up, the bottom at z = 0), the
mixed form of Richards with the water content theta of each cell as its unknown (h = h(theta) of the van Genuchten
law, evaluated without cancellation) and the face conductivity the arithmetic mean of the two cells' K; the
conservative transport with unknown u = theta c (no sorption in TX), face values central, or third-order
upwind-biased where the face's cell Peclet number |w| dz / (theta D)_f exceeds 2, and the dispersion law of the
registration (alpha_L |w| + D_w theta_f^(10/3) / theta_s^2). Integrated by SciPy's solve_ivp (Radau, sparse Jacobian
pattern) at rtol 1e-9; four extra unknowns accumulate the water and solute crossing the top and the bottom, from which
the water and solute balances are reported.

TX1: h0 = -1 m, c0 = 0; rain 0.3 Ks with c = 1 for 6 h through the top (third-type: q c_in, no dispersive flux),
     then 18 h of drainage; bottom free drainage (unit gradient), solute leaving at the cell's c.
TX2: h0 = -z, c0 = 1; evaporation E through the top (no solute) for 24 h; bottom h = 0 held at z = 0 (a half cell
     away), water entering with c = 1 and leaving at the cell's c. E is chosen from the
     conductivity at the starting surface head:
     E = 0.25 K(h0 at the surface) = 0.25 K(-1 m).
TX1B (post hoc: TX1 flushes the column before 6 h): TX1 with rain 0.03 Ks.
run(case, n) returns {z, theta_<t>, c_<t>, h_<t>, water_balance_<t>, solute_balance_<t>, evaporation}.
"""
import math

import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp

TR, TS, ALPHA, NVG, KS, ELL = 0.102, 0.368, 3.35, 2.0, 9.22e-5, 0.5
MVG = 1.0 - 1.0 / NVG
AL, DW = 0.01, 2e-9
RAIN, T_RAIN, T_END = 0.3 * KS, 21600.0, 86400.0
#: TX1B (post hoc): TX1 with rain 0.03 Ks, so that the front stays inside the column
RAIN_B = 0.03 * KS
MARKS = (21600.0, 43200.0, 86400.0)


def se_of_h(h):
    a = ALPHA * np.abs(np.minimum(h, 0.0))
    return np.where(h < 0, (1.0 + a ** NVG) ** (-MVG), 1.0)


def theta_of_h(h):
    return TR + (TS - TR) * se_of_h(h)


def k_of_se(se, h):
    a = ALPHA * np.where(h < 0, -h, 1.0)
    an = a ** NVG
    log_rest = np.where(a > 1.0, -np.log1p(a ** (-NVG)), NVG * np.log(a) - np.log1p(an))
    bracket = -np.expm1(MVG * log_rest)
    return np.where(h < 0, KS * se ** ELL * bracket ** 2, KS)


def h_of_theta(theta):
    """Inverse retention law: (alpha |h|)^n = Se^(-1/m) - 1 = expm1(-log(Se)/m), log Se by log1p."""
    x = (theta - TS) / (TS - TR)
    with np.errstate(divide="ignore", invalid="ignore"):
        logse = np.log1p(np.minimum(x, 0.0))
        an = np.expm1(-logse / MVG)
        h = -np.power(np.maximum(an, 0.0), 1.0 / NVG) / ALPHA
    return np.where(x < 0, h, 0.0)


def kh(h):
    return k_of_se(se_of_h(h), h)


def build(case, n):
    dz = 1.0 / n
    zc = (np.arange(n) + 0.5) * dz
    rain = RAIN_B if case == "TX1B" else RAIN
    if case in ("TX1", "TX1B"):
        h0 = np.full(n, -1.0)
        c0 = np.zeros(n)
        evap = 0.0
    else:
        h0 = -zc
        c0 = np.ones(n)
        evap = 0.25 * float(kh(np.array([-1.0]))[0])
    th0 = theta_of_h(h0)
    y0 = np.concatenate([np.ravel(np.column_stack([th0, th0 * c0])), np.zeros(4)])

    def top_water(t):                     # upward flux through the top face (m/s)
        if case in ("TX1", "TX1B"):
            return -rain if t < T_RAIN else 0.0
        return evap

    def rhs(t, y):
        th = y[:2 * n:2]
        u = y[1:2 * n:2]
        h = h_of_theta(th)
        K = kh(h)
        c = u / th
        w = np.empty(n + 1)                 # upward water flux at the faces 0..n
        Kf = 0.5 * (K[:-1] + K[1:])
        w[1:-1] = -Kf * ((h[1:] - h[:-1]) / dz + 1.0)
        w[n] = top_water(t)
        if case in ("TX1", "TX1B"):
            w[0] = -K[0]
        else:
            w[0] = -0.5 * (K[0] + KS) * ((h[0] - 0.0) / (0.5 * dz) + 1.0)
        J = np.empty(n + 1)
        thf = 0.5 * (th[:-1] + th[1:])
        wi = w[1:-1]
        Df = AL * np.abs(wi) + DW * thf ** (10.0 / 3.0) / TS ** 2
        cent = 0.5 * (c[:-1] + c[1:])
        pe = np.abs(wi) * dz / np.maximum(Df, 1e-300)
        cf = cent.copy()
        big = pe > 2
        if np.any(big):
            # third-order upwind-biased face value: upwind side i (w > 0) uses c_{i-1}, c_i, c_{i+1}
            cm = np.concatenate([[c[0]], c[:-1]])          # c_{i-1} for face i+1/2 (i = 0..n-2)
            cp = np.concatenate([c[2:], [c[-1]]])          # c_{i+2}
            up = (-cm + 5 * c[:-1] + 2 * c[1:]) / 6.0
            dn = (2 * c[:-1] + 5 * c[1:] - cp) / 6.0
            cf = np.where(big, np.where(wi > 0, up, dn), cent)
        J[1:-1] = wi * cf - Df * (c[1:] - c[:-1]) / dz
        if case in ("TX1", "TX1B"):
            J[n] = (-rain * 1.0) if t < T_RAIN else 0.0
            J[0] = w[0] * c[0]
        else:
            J[n] = 0.0
            J[0] = w[0] * (1.0 if w[0] > 0 else c[0])
        dth = (w[:-1] - w[1:]) / dz
        du = (J[:-1] - J[1:]) / dz
        out = np.empty_like(y)
        out[:2 * n:2] = dth
        out[1:2 * n:2] = du
        out[2 * n:] = [w[n], w[0], J[n], J[0]]
        return out

    N = 2 * n + 4
    rows, cols = [], []
    for i in range(2 * n):
        cell = i // 2
        for j in range(max(0, 2 * (cell - 2)), min(2 * n, 2 * (cell + 3))):
            rows.append(i)
            cols.append(j)
    for i in range(2 * n, N):
        for j in list(range(0, 8)) + list(range(2 * n - 8, 2 * n)):
            rows.append(i)
            cols.append(j)
    pattern = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    return rhs, y0, pattern, zc, evap


def run(case, n):
    rhs, y0, pattern, zc, evap = build(case, n)
    if case in ("TX1", "TX1B"):
        phases = [(0.0, T_RAIN), (T_RAIN, T_END)]
    else:
        phases = [(0.0, T_END)]
    y = y0
    saved = {}
    nfev = 0
    for a, b in phases:
        ev = [m for m in MARKS if a < m <= b]
        sol = solve_ivp(rhs, (a, b), y, method="Radau", rtol=1e-9, atol=1e-13, jac_sparsity=pattern, t_eval=ev)
        if not sol.success:
            raise RuntimeError(sol.message)
        nfev += sol.nfev
        for k, m in enumerate(ev):
            saved[m] = sol.y[:, k]
        y = sol.y[:, -1]
    dz = 1.0 / n
    out = {"z": zc, "evaporation": evap}
    for m, v in saved.items():
        th, u = v[:2 * n:2], v[1:2 * n:2]
        out[f"theta_{int(m)}"] = th
        out[f"c_{int(m)}"] = u / th
        out[f"h_{int(m)}"] = h_of_theta(th)
        wtop, wbot, jtop, jbot = v[2 * n:]
        W = dz * np.sum(th) - dz * np.sum(y0[:2 * n:2])
        S = dz * np.sum(u) - dz * np.sum(y0[1:2 * n:2])
        out[f"water_balance_{int(m)}"] = abs(W - (wbot - wtop)) / max(abs(wbot) + abs(wtop), 1e-300)
        out[f"solute_balance_{int(m)}"] = abs(S - (jbot - jtop)) / max(abs(jbot) + abs(jtop), 1e-300)
    return out
