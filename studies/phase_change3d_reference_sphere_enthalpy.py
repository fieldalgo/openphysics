# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The freezing sphere S of galerkin.phase_change3d, second reference method (b): the sphere case S by an implicit 1D spherical enthalpy method, written
separately. Finite volumes in r on [0, R] (N cells, uniform), backward Euler with uniform steps from t = 0 (all liquid at
T_m, H = L; the surface face held at T_w), Newton per step on the cell enthalpies with the plateau slope 0, a banded
solve. The front radius s(t) is taken from the frozen volume: sum V_i (1 - f_i) = (4/3) pi (R^3 - s^3); the time at
which s crosses each target is interpolated linearly between steps. NumPy/SciPy only; no galerkin code."""
import json, math, sys
import numpy as np
from scipy.linalg import solve_banded

R, k, c, Tm, Tw, L = 1.0, 1.0, 1.0, 273.15, 263.15, 20.0
TARGETS = (0.9, 0.6, 0.4)


def theta_of(H):
    """T - T_m (the conduction acts on differences, so the absolute level 273 K does not enter its rounding)."""
    return np.where(H < 0, H / c, np.where(H > L, (H - L) / c, 0.0))


def slope(H, side=None):
    """dT/dH; at a kink (H = 0 or H = L) the slope of the side the step moves to (side +1 up, -1 down)."""
    d = np.where((H < 0) | (H > L), 1.0 / c, 0.0)
    if side is not None:
        d = np.where(H == 0.0, np.where(side < 0, 1.0 / c, 0.0), d)
        d = np.where(H == L, np.where(side > 0, 1.0 / c, 0.0), d)
    return d


def frac(H):
    return np.clip(H / L, 0.0, 1.0)


def run(N, steps, t_end):
    dr = R / N
    rf = np.linspace(0.0, R, N + 1)                  # faces
    V = 4 * math.pi / 3 * (rf[1:] ** 3 - rf[:-1] ** 3)
    A = 4 * math.pi * rf ** 2
    g = k * A[1:-1] / dr                             # interior face conductances
    gR = k * A[-1] / (dr / 2)                        # surface face to the last centre
    H = np.full(N, L)
    dt = t_end / steps
    s_prev, t_prev, hits, total_its = R, 0.0, {}, 0
    for n in range(1, steps + 1):
        H_old = H.copy()
        for it in range(100):
            th = theta_of(H)
            flux = np.zeros(N)
            q = g * (th[1:] - th[:-1])               # into cell i from i+1
            flux[:-1] += q; flux[1:] -= q
            flux[-1] += gR * ((Tw - Tm) - th[-1])
            Rn = V * (H - H_old) / dt - flux
            # each cell's own terms: |storage| and |conduction| of the drive, not of the absolute level
            scale = V * np.abs(H - H_old) / dt + V * np.abs(H) * np.finfo(float).eps / dt
            scale[:-1] += np.abs(q); scale[1:] += np.abs(q); scale[-1] += gR * abs((Tw - Tm) - th[-1])
            if np.max(np.abs(Rn)) <= 1e-12 * np.max(scale):
                break
            side = -np.sign(Rn)
            for _pass in range(3):                   # the side rule: a kink cell takes the slope it moves into
                d = slope(H, side)
                diag = V / dt + np.r_[g, 0.0] * d + np.r_[0.0, g] * d
                diag[-1] += gR * d[-1]
                up = np.zeros(N); lo = np.zeros(N)
                up[1:] = -g * d[1:]                  # d R_i / d H_{i+1}
                lo[:-1] = -g * d[:-1]                # d R_{i+1} / d H_i
                step = solve_banded((1, 1), np.vstack([up, diag, lo]), -Rn)
                kink = ((H == 0.0) | (H == L)) & (step != 0)
                wrong = kink & (np.sign(step) != side)
                if not wrong.any():
                    break
                side = np.where(wrong, np.sign(step), side)
            # one-sided kink rule: a cell that would cross a kink lands on it (H = 0 or L), then Newton resumes
            new = H + step
            for kink in (0.0, L):
                cross = ((H > kink) & (new < kink)) | ((H < kink) & (new > kink))
                new = np.where(cross, kink, new)
            H = new
            total_its += 1
        else:
            raise RuntimeError(f"step {n} did not converge")
        frozen = float(np.sum(V * (1 - frac(H))))
        s = (R ** 3 - frozen * 3 / (4 * math.pi)) ** (1 / 3)
        t = n * dt
        for a in TARGETS:
            if a not in hits and s <= a * R < s_prev:
                hits[a] = t_prev + (s_prev - a * R) / (s_prev - s) * (t - t_prev)
        s_prev, t_prev = s, t
        if len(hits) == len(TARGETS):
            break
    return {str(a): hits.get(a) for a in TARGETS}, total_its


if __name__ == "__main__":
    res, its = run(4000, 4000, 0.28)
    json.dump({"N": 4000, "steps": 4000, "t_end": 0.28, "times": res, "newton_iterations": its}, open(sys.argv[1], "w"),
              indent=1)
    print("enthalpy N=4000, 4000 steps to 0.28 s:", res, "iterations", its)
