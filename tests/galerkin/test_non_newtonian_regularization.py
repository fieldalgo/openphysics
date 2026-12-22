# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G8 of the non-Newtonian flow registration: the Papanastasiou regularization limit on the Bingham channel.

Channel of height H = 1 m, G = 60 Pa/m, mu_p = 1 Pa s, tau_y = 10 Pa (tau_y / mu_p = 10, the plug half-width
tau_y / G = 1/6), on the short strip with the exact traction (amendment 1, item 1). gamma_s = G (H/2) / mu_p.
Candidates m_r gamma_s in {10^1, 10^1.5, ..., 10^5}. For each: Q_h(m) the flow rate, Q_1D(m) the 1D regularized flow
rate (brentq + quad), Q_B the exact Bingham flow rate; d(m) = |Q_h - Q_1D|, g(m) = |Q_1D - Q_B|. The rule, fixed
before any run (amendment 1, item 3): start at ny = 32; keep the candidates with g >= 10 d; if fewer than three
consecutive candidates are kept, double ny (64, 128, 256, 512); take the three largest consecutive kept candidates;
the least-squares slope of log |Q_h - Q_B| against log m over them must lie in [-1.2, -0.8]; at the largest of the
three, the unyielded half-width is within H / ny of tau_y / G.
"""
import numpy as np
from scipy.integrate import quad

import non_newtonian_cases as nc
import galerkin.non_newtonian as nn

G, MU_P, TAU_Y = 60.0, 1.0, 10.0
GAMMA_S = G * nc.HALF / MU_P
CANDIDATES = 10.0 ** np.arange(1.0, 5.01, 0.5)


def _flow_1d(m_r):
    gamma = lambda xi: nc.rate_of_stress(lambda g: MU_P * g + nc.papanastasiou_stress(g, TAU_Y, m_r), G * xi)  # noqa
    cut = TAU_Y / G
    return 2 * sum(quad(lambda xi: xi * gamma(xi), a, b, epsabs=1e-15, epsrel=1e-13, limit=400)[0]
                   for a, b in ((0.0, cut), (cut, nc.HALF)))


def _flow_bingham():
    xi0, h = TAU_Y / G, nc.HALF
    # Q = 2 int_xi0^h xi (G xi - tau_y) / mu_p dxi  (u integrated by parts)
    return 2 * (G * (h ** 3 - xi0 ** 3) / 3 - TAU_Y * (h ** 2 - xi0 ** 2) / 2) / MU_P


def _solve(m_r, ny):
    mesh = nc.channel_mesh(ny)
    tau = lambda y: -G * (y - nc.HALF)                                                      # noqa: E731
    traction = {"left": lambda x, y: np.stack([0 * y, -tau(y)], axis=-1),
                "right": lambda x, y: np.stack([G * nc.HALF + 0 * y, tau(y)], axis=-1)}
    return nn.solve_non_newtonian_flow(
        mesh, viscosity_model=nn.Bingham(plastic_viscosity=MU_P, yield_stress=TAU_Y, regularization_time=m_r),
        mass_density=0.0, prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, traction=traction)


def _three_largest_consecutive(kept):
    best = None
    for i in range(len(kept) - 2):
        if kept[i] and kept[i + 1] and kept[i + 2]:
            best = i
    return None if best is None else [best, best + 1, best + 2]


def test_g8_regularization_limit(record_property):
    q_b = _flow_bingham()
    m_values = CANDIDATES / GAMMA_S
    q_1d = np.array([_flow_1d(m) for m in m_values])
    table = []
    for ny in (32, 64, 128, 256, 512):
        results = [_solve(m, ny) for m in m_values]
        q_h = np.array([r.volumetric_flow_rate_per_depth["right"] for r in results])
        d, g = np.abs(q_h - q_1d), np.abs(q_1d - q_b)
        kept = g >= 10 * d
        table.append({"ny": ny, "Q_h": q_h.tolist(), "d": d.tolist(), "g": g.tolist(), "kept": kept.tolist()})
        chosen = _three_largest_consecutive(kept)
        if chosen is not None:
            break
    record_property("table", table)
    record_property("Q_B", q_b)
    print("table", table)
    assert chosen is not None, "registered, not met: fewer than three consecutive candidates kept at ny = 512"
    err = np.abs(q_h[chosen] - q_b)
    slope = float(np.polyfit(np.log(m_values[chosen]), np.log(err), 1)[0])
    record_property("chosen", {"ny": ny, "m_r_gamma_s": CANDIDATES[chosen].tolist(), "slope": slope})
    print("ny", ny, "chosen", CANDIDATES[chosen], "errors", err, "slope", slope)
    assert -1.2 <= slope <= -0.8, slope
    largest = results[chosen[-1]]
    unyielded = ~np.asarray(largest.yielded)
    half = float(np.max(np.abs(largest.quadrature_points[..., 1][unyielded] - nc.HALF)))
    record_property("unyielded_half_width", half)
    print("half-width", half, "exact", TAU_Y / G, "bound", nc.H / ny)
    assert abs(half - TAU_Y / G) <= nc.H / ny
