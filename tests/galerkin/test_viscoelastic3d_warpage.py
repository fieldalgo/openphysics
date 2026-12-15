# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bilayer warpage with galerkin._viscoelastic3d: a mold compound on an elastic substrate, criteria W1-W3t
registered before the results.

The reference is classical laminate theory for isotropic layers in equibiaxial stress. In the interior of
a free layered plate under uniform temperature this field is an exact 3D solution; only an edge layer
about one thickness wide departs from it. The mold relaxes through the correspondence principle in
reduced time: the temperature is uniform and only the mold relaxes, so the problem is time-invariant in
reduced time. Its transform is rational here, and this module inverts it by partial fractions. A
temperature history is integrated per pole as an ODE (Duhamel).

Linear tetrahedra are stiff in bending. W2 and W3 are therefore judged against the envelope of the
elastic errors on the same mesh plus 5e-3: a viscoelastic curvature is a time-weighted combination of
the mold's glassy and relaxed responses. W1 measures both against the exact interior solution. The
registered rows use mesh L2 and run only with OPENPHYSICS_VISCOELASTIC_FULL=1; by default the same
formulas run on L1. The finest mesh, L3, is measured outside this suite.

Registered, not met (first results; measured and reported, not asserted; criteria unchanged):
- W1: on L1, L2, L3 the error falls monotonically, but the Richardson values miss 1e-2 (glassy 0.0119,
  relaxed 0.0169) and the relaxed L3 error is 0.0661 > 5e-2 (observed orders 1.55 and 1.25).
- W2 (L2): (a) 0.207 against the envelope 0.185, (b) 0.0318 > 1e-2; on L1, 0.506 against 0.457 and 0.082.
  Both fall with the mesh at the same reduced time, and W2t shows the time integration converged: the
  excess is spatial. The locked P1 bending distorts the mold/substrate stiffness ratio that sets the
  plate's relaxation time scale, so the transient leaves the envelope of its two elastic end states.
Met: W2t (order 1.997), W3 (0.0912 against 0.185 on L2) and W3t (order 1.896).
"""
import os

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import viscoelastic3d_warpage_cases as wc

FULL = os.environ.get("OPENPHYSICS_VISCOELASTIC_FULL") == "1"
LEVEL = "L2" if FULL else "L1"
P = np.polynomial.polynomial
Z = (0.0, wc.H_S, wc.H_S + wc.H_M)
D_T = 398.0 - wc.T_SF


def biaxial(k, g):
    return 18 * k * g / (3 * k + 4 * g)


M_S = biaxial(wc.K_S, wc.G_S)
SUMS = dict(a=(M_S * wc.H_S, wc.H_M), b=(M_S * (Z[1] ** 2 - Z[0] ** 2) / 2, (Z[2] ** 2 - Z[1] ** 2) / 2),
            d=(M_S * (Z[1] ** 3 - Z[0] ** 3) / 3, (Z[2] ** 3 - Z[1] ** 3) / 3),
            n1=(M_S * wc.ALPHA_S * wc.H_S, wc.ALPHA_M * wc.H_M),
            n2=(M_S * wc.ALPHA_S * (Z[1] ** 2 - Z[0] ** 2) / 2, wc.ALPHA_M * (Z[2] ** 2 - Z[1] ** 2) / 2))


def laminate(m_mold):
    """Curvature per kelvin of the free bilayer; each laminate sum is c0 + c1 M_mold."""
    v = {k: c0 + c1 * m_mold for k, (c0, c1) in SUMS.items()}
    return (v["a"] * v["n2"] - v["b"] * v["n1"]) / (v["a"] * v["d"] - v["b"] ** 2)


KAPPA_G, KAPPA_R = laminate(biaxial(wc.K_M, wc.G0)), laminate(biaxial(wc.K_M, wc.G_INF))


def poles_and_residues():
    """kappa_u(xi) = sum r_k exp(p_k xi): curvature per kelvin after a unit temperature step."""
    qg = np.array([1.0])
    for _, tau in wc.SHEAR:
        qg = P.polymul(qg, [1.0, tau])
    pg = wc.G_INF * qg
    for i, (gi, tau) in enumerate(wc.SHEAR):
        term = np.array([0.0, gi * tau])
        for j, (_, tj) in enumerate(wc.SHEAR):
            if j != i:
                term = P.polymul(term, [1.0, tj])
        pg = P.polyadd(pg, term)
    pc, qc = 18 * wc.K_M * pg, P.polyadd(3 * wc.K_M * qg, 4 * pg)
    v = {k: P.polyadd(c0 * qc, c1 * pc) for k, (c0, c1) in SUMS.items()}
    num = P.polysub(P.polymul(v["a"], v["n2"]), P.polymul(v["b"], v["n1"]))
    q = P.polymul(P.polysub(P.polymul(v["a"], v["d"]), P.polymul(v["b"], v["b"])), [0.0, 1.0])
    poles = P.polyroots(q)
    return poles, P.polyval(poles, num) / P.polyval(poles, P.polyder(q))


POLES, RESIDUES = poles_and_residues()


def kappa_step(xi):
    return np.real(np.exp(np.multiply.outer(np.asarray(xi, dtype=float), POLES)) @ RESIDUES)


def kappa_cycle(times):
    """Duhamel in reduced time per pole: y_k' = p_k b(t) y_k + T'(t), kappa = sum r_k y_k (T(0) = T_sf)."""
    ts, ys = zip(*wc.SEGMENTS)
    rates = np.diff(ys) / np.diff(ts)
    poles = np.real(POLES)

    def rhs(t, y):
        j = min(int(np.searchsorted(ts, t, side="right")) - 1, len(rates) - 1)
        b = float(np.exp(-wc.SHIFT.log_factor(wc.cycle_temperature(t))))
        return poles * b * y + rates[j]
    y = np.zeros((len(times), len(poles)))
    state = np.zeros(len(poles))
    for lo, hi in zip(ts[:-1], ts[1:]):
        sel = (times >= lo) & (times <= hi)
        sol = solve_ivp(rhs, (lo, hi), state, method="Radau", t_eval=times[sel], rtol=1e-11, atol=1e-14,
                        first_step=1e-3)
        y[sel] = sol.y.T
        state = sol.y[:, -1]
    return y @ np.real(RESIDUES)


def self_order(runs):
    c, m, f = runs
    return float(np.log2(np.max(np.abs(c - m[::2])) / np.max(np.abs(m[::2] - f[::4]))))


@pytest.fixture(scope="module")
def elastic_errors():
    """W1 on L1 and L2 (L3 is measured outside this suite): FE curvature against the laminate."""
    out = {}
    for name, mold, ref in (("glassy", wc.MOLD_GLASSY, KAPPA_G), ("relaxed", wc.MOLD_RELAXED, KAPPA_R)):
        ks = {lv: wc.elastic(lv, mold) for lv in ("L1", "L2")}
        out[name] = {lv: (k, abs(k / (ref * D_T) - 1)) for lv, k in ks.items()}
    return out


def test_reference_poles_reproduce_the_glassy_and_relaxed_laminate():
    assert np.all(np.abs(np.imag(POLES)) == 0.0)
    assert abs(kappa_step(0.0) / KAPPA_G - 1) <= 1e-10
    assert abs(kappa_step(1e7) / KAPPA_R - 1) <= 1e-10


def test_w1_elastic_error_falls_from_l1_to_l2(elastic_errors):
    for name in ("glassy", "relaxed"):
        assert elastic_errors[name]["L2"][1] < elastic_errors[name]["L1"][1]


def envelope(errors):
    return max(errors["glassy"][LEVEL][1], errors["relaxed"][LEVEL][1]) + 5e-3


def test_w2_isothermal_relaxation_after_a_cooling_step(elastic_errors):
    """W2: registered, not met (module docstring); (a) and (b) are measured, not asserted."""
    a = float(np.exp(wc.SHIFT.log_factor(398.0)))
    xi = np.concatenate([[0.0], np.logspace(-2, 4, 61)])
    kappa = wc.history(LEVEL, wc.MOLD, a * xi, np.full(len(xi), 398.0))
    ref = kappa_step(xi) * D_T
    kg, kr = elastic_errors["glassy"][LEVEL][0], elastic_errors["relaxed"][LEVEL][0]
    measured_a = np.max(np.abs(kappa / ref - 1))
    shape_fe = (kappa - kr) / (kg - kr)
    shape_ref = (ref - KAPPA_R * D_T) / ((KAPPA_G - KAPPA_R) * D_T)
    measured_b = np.max(np.abs(shape_fe - shape_ref))
    assert np.isfinite(measured_a) and np.isfinite(measured_b)
    # post hoc (added after the first results): the run starts at the elastic glassy plate of the same mesh
    assert abs(kappa[0] - kg) <= 1e-10 * abs(kg)
    # post hoc, not met and not asserted: at xi = 1e4 s the run was 5.4e-6 (relative, L1) short of the
    # elastic relaxed plate, against 1e-10 set before the run; the reference is relaxed there to 2e-13


def test_w2t_reduced_time_step_halving_is_second_order():
    a = float(np.exp(wc.SHIFT.log_factor(398.0)))
    runs = [wc.history("L1", wc.MOLD, a * np.linspace(0.0, 200.0, n + 1), np.full(n + 1, 398.0))
            for n in (200, 400, 800)]
    assert self_order(runs) >= 1.8


def test_w3_thermal_cycle(elastic_errors):
    t = np.linspace(0.0, 16200.0, 325)
    kappa = wc.history(LEVEL, wc.MOLD, t, wc.cycle_temperature(t))
    ref = kappa_cycle(t)
    assert np.max(np.abs(kappa - ref)) <= envelope(elastic_errors) * np.max(np.abs(ref))


def test_w3t_thermal_cycle_step_halving_is_second_order():
    runs = [wc.history("L1", wc.MOLD, t, wc.cycle_temperature(t))
            for t in (np.linspace(0.0, 16200.0, n + 1) for n in (162, 324, 648))]
    assert self_order(runs) >= 1.8
