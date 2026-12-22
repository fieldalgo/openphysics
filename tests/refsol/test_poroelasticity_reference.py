# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.poroelasticity: Terzaghi's column and Mandel's problem against limits and identities that do not share
code with the series (undrained and drained states, the early- and late-time asymptotes of Terzaghi, Mandel's
equilibrium and traction-free face, the root identity of registration gate R1).

Parameters of the registration's cases: Terzaghi E 1e7, nu 0.25, alpha 1, M 5e7 (S 2e-8), kappa/mu 1e-10;
Mandel E 1e7, nu 0.2, alpha 1, M 1e9, kappa/mu 1e-10.
"""
import math

import numpy as np
import pytest
from scipy.special import erf

from refsol import poroelasticity as rp
from refsol.poroelasticity import _mandel_roots

TERZAGHI = dict(youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8,
                permeability=1e-13, dynamic_viscosity=1e-3)
MANDEL = dict(youngs_modulus=1e7, poisson_ratio=0.2, biot_coefficient=1.0, storage_coefficient=1e-9,
              permeability=1e-13, dynamic_viscosity=1e-3)
H, SIGMA, A, B, F = 1.0, 1e4, 1.0, 1.0, 1e4


def column(points, time, **material):
    return rp.terzaghi_consolidation(points, time=time, length=H, traction=(0.0, -SIGMA), **{**TERZAGHI, **material})


def quarter(points, time):
    return rp.mandel(points, time=time, length=(A, B), force_per_depth=(0.0, -F), **MANDEL)


def moduli(material):
    E, nu = material["youngs_modulus"], material["poisson_ratio"]
    G = E / (2 * (1 + nu))
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    return G, lam


def line(n=401):
    y = np.linspace(0.0, H, n)
    return np.column_stack([np.zeros_like(y), y])


# -- Terzaghi ------------------------------------------------------------------------------------------------------

def test_terzaghi_undrained_and_drained_states():
    G, lam = moduli(TERZAGHI)
    Kv, M = lam + 2 * G, 1 / TERZAGHI["storage_coefficient"]
    r0 = column(line(), 0.0)
    assert r0.initial_pore_pressure == pytest.approx(M * SIGMA / (Kv + M), rel=1e-14)
    assert r0.settlement == pytest.approx(SIGMA * H / (Kv + M), rel=1e-14)
    late = column(line(), 50 * H**2 / r0.consolidation_coefficient)
    assert abs(late.settlement / (SIGMA * H / Kv) - 1) <= 1e-12                             # R1: U(50 T_c) = 1
    assert np.max(np.abs(late.pore_pressure)) <= 1e-12 * r0.initial_pore_pressure
    assert np.allclose(late.displacement[:, 1], -SIGMA * line()[:, 1] / Kv, rtol=0, atol=1e-12 * SIGMA * H / Kv)


def test_terzaghi_coefficient_and_the_incompressible_limit():
    G, lam = moduli(TERZAGHI)
    Kv, M, mob = lam + 2 * G, 1 / TERZAGHI["storage_coefficient"], 1e-10
    r = column(line(), 0.0)
    assert r.consolidation_coefficient == pytest.approx(mob * M * Kv / (Kv + M), rel=1e-14)
    s0 = column(line(), 0.0, storage_coefficient=0.0)
    assert s0.initial_pore_pressure == SIGMA and s0.settlement == 0.0
    assert s0.consolidation_coefficient == pytest.approx(mob * Kv, rel=1e-14)


def test_terzaghi_early_time_is_the_half_space_solution():
    r0 = column(line(), 0.0)
    for T in (1e-6, 1e-4):
        t = T * H**2 / r0.consolidation_coefficient
        r = column(line(), t)
        xi = H - line()[:, 1]
        near = xi <= 0.3 * H
        half_space = r0.initial_pore_pressure * erf(xi / (2 * math.sqrt(r0.consolidation_coefficient * t)))
        assert np.max(np.abs(r.pore_pressure - half_space)[near]) <= 1e-9 * r0.initial_pore_pressure, T
        # settlement: s_u + (s_inf - s_u) 2 sqrt(T / pi) to first order
        G, lam = moduli(TERZAGHI)
        s_inf = SIGMA * H / (lam + 2 * G)
        expected = r0.settlement + (s_inf - r0.settlement) * 2 * math.sqrt(T / math.pi)
        assert r.settlement == pytest.approx(expected, rel=1e-9), T


def test_terzaghi_late_time_is_one_mode():
    r0 = column(line(), 0.0)
    T = 2.0
    r = column(line(), T * H**2 / r0.consolidation_coefficient)
    xi = H - line()[:, 1]
    mode = 4 * r0.initial_pore_pressure / math.pi * np.sin(math.pi * xi / (2 * H)) * math.exp(-math.pi**2 * T / 4)
    assert np.max(np.abs(r.pore_pressure - mode)) <= 1e-12 * r0.initial_pore_pressure


def test_terzaghi_strain_matches_the_effective_stress():
    # d u_y / dy = (-sigma_0 + alpha p) / K_v at every time (1D equilibrium with sigma_yy = -sigma_0).
    G, lam = moduli(TERZAGHI)
    r0 = column(line(), 0.0)
    pts = line(2001)
    for T in (0.01, 0.1, 0.5):
        r = column(pts, T * H**2 / r0.consolidation_coefficient)
        y, uy = pts[:, 1], r.displacement[:, 1]
        strain = np.gradient(uy, y, edge_order=2)
        expected = (-SIGMA + r.pore_pressure) / (lam + 2 * G)
        inner = slice(5, -5)
        assert np.max(np.abs(strain - expected)[inner]) <= 1e-5 * SIGMA / (lam + 2 * G), T
        assert r.settlement == pytest.approx(-uy[-1], rel=1e-12), T


# -- Mandel --------------------------------------------------------------------------------------------------------

def grid(n=201):
    x = np.linspace(0.0, A, n)
    return np.column_stack([x, np.full_like(x, 0.5 * B)])


def test_mandel_root_identity_r1():
    r = quarter(grid(), 0.0)
    nu, nu_u = MANDEL["poisson_ratio"], r.undrained_poisson_ratio
    ratio = (1 - nu) / (nu_u - nu)
    expected = (nu_u - nu) / (2 * (1 - nu_u))
    errors = {}
    for n in (1600, 6400):
        roots = _mandel_roots(ratio, n)
        errors[n] = abs(np.sum(np.sin(roots) * np.cos(roots) / (roots - np.sin(roots) * np.cos(roots))) / expected - 1)
    assert errors[6400] <= 1e-4 and errors[1600] >= 3.5 * errors[6400], errors


def test_mandel_roots_solve_their_equation():
    nu, nu_u = MANDEL["poisson_ratio"], quarter(grid(), 0.0).undrained_poisson_ratio
    ratio = (1 - nu) / (nu_u - nu)
    roots = _mandel_roots(ratio, 20000)
    residual = (np.sin(roots) - ratio * roots * np.cos(roots)) / (ratio * roots)
    assert np.max(np.abs(residual)) <= 1e-11                                      # rounding at a ~ 6e4
    j = np.arange(len(roots))
    assert np.all((roots > j * np.pi) & (roots < j * np.pi + np.pi / 2))


def test_mandel_coefficient_two_forms():
    r = quarter(grid(), 0.0)
    G, lam = moduli(MANDEL)
    M, alpha = 1 / MANDEL["storage_coefficient"], MANDEL["biot_coefficient"]
    lam_u = lam + alpha**2 * M
    assert r.consolidation_coefficient == pytest.approx(1e-10 * M * (lam + 2 * G) / (lam_u + 2 * G), rel=1e-12)


def test_mandel_early_rise_grows_with_the_square_root_of_time():
    # Mandel-Cryer: drainage at x = a sheds load to the interior, whose pressure rises uniformly above p_0 at a rate
    # proportional to sqrt(t) at early times; the displacements stay at their undrained values to that order.
    r0 = quarter(grid(), 0.0)
    x = grid()[:, 0]
    inner = x <= 0.5 * A
    rise = {}
    for T in (1e-6, 1e-5):
        r = quarter(grid(), T * A**2 / r0.consolidation_coefficient)
        d = r.pore_pressure[inner] / r0.initial_pore_pressure - 1
        assert np.all(d > 0) and np.ptp(d) <= 1e-6 * np.mean(d), T
        rise[T] = float(np.mean(d))
        scale = F / moduli(MANDEL)[0]
        assert np.max(np.abs(r.displacement - r0.displacement)) <= 1e-2 * scale, T
    assert rise[1e-5] / rise[1e-6] == pytest.approx(math.sqrt(10), rel=2e-2), rise


def test_mandel_drained_limit():
    G, _lam = moduli(MANDEL)
    nu = MANDEL["poisson_ratio"]
    r0 = quarter(grid(), 0.0)
    r = quarter(grid(), 40 * A**2 / r0.consolidation_coefficient)
    x, y = grid()[:, 0], grid()[:, 1]
    assert np.max(np.abs(r.pore_pressure)) <= 1e-12 * r0.initial_pore_pressure
    assert np.allclose(r.displacement[:, 0], F * nu / (2 * G * A) * x, rtol=1e-12, atol=1e-18)
    assert np.allclose(r.displacement[:, 1], -F * (1 - nu) / (2 * G * A) * y, rtol=1e-12, atol=1e-18)


@pytest.mark.parametrize("T", [0.01, 0.05, 0.2, 1.0])
def test_mandel_equilibrium_and_traction_free_face(T):
    # From u and p: int_0^a sigma_yy dx = -F and sigma_xx(x = a) = 0.
    G, lam = moduli(MANDEL)
    alpha = MANDEL["biot_coefficient"]
    r0 = quarter(grid(), 0.0)
    pts = grid(4001)
    t = T * A**2 / r0.consolidation_coefficient
    r = quarter(pts, t)
    x = pts[:, 0]
    exx = np.gradient(r.displacement[:, 0], x, edge_order=2)
    eyy = quarter(np.array([[0.0, B]]), t).displacement[0, 1] / B                     # u_y is linear in y
    syy = lam * (exx + eyy) + 2 * G * eyy - alpha * r.pore_pressure
    sxx = (lam + 2 * G) * exx + lam * eyy - alpha * r.pore_pressure
    force = np.trapezoid(syy, x)
    assert force == pytest.approx(-F, rel=1e-6), (T, force)
    assert abs(sxx[-1]) <= 1e-5 * F / A, (T, sxx[-1])


def test_mandel_cryer_peak():
    r0 = quarter(grid(), 0.0)
    T = np.linspace(0.04, 0.11, 141)
    centre = np.array([quarter(np.array([[0.0, 0.0]]), t * A**2 / r0.consolidation_coefficient).pore_pressure[0]
                       for t in T]) / r0.initial_pore_pressure
    k = int(np.argmax(centre))
    assert centre[k] == pytest.approx(1.10595, abs=5e-5) and T[k] == pytest.approx(0.0725, abs=1e-3)


# -- refusals ------------------------------------------------------------------------------------------------------

def test_refusals():
    with pytest.raises(TypeError):
        rp.terzaghi_consolidation(line(), time="1 s", length=H, traction=(0.0, -SIGMA), **TERZAGHI)
    with pytest.raises(ValueError, match="traction"):
        rp.terzaghi_consolidation(line(), time=1.0, length=H, traction=(0.0, SIGMA), **TERZAGHI)
    with pytest.raises(ValueError, match="points"):
        rp.terzaghi_consolidation([[0.0, 2.0]], time=1.0, length=H, traction=(0.0, -SIGMA), **TERZAGHI)
    with pytest.raises(ValueError, match="too small"):
        rp.terzaghi_consolidation(line(), time=1e-12, length=H, traction=(0.0, -SIGMA), **TERZAGHI)
    with pytest.raises(ValueError, match="both be 0"):
        rp.terzaghi_consolidation(line(), time=1.0, length=H, traction=(0.0, -SIGMA),
                                  **{**TERZAGHI, "biot_coefficient": 0.0, "storage_coefficient": 0.0})
    with pytest.raises(ValueError, match="biot_coefficient"):
        rp.mandel(grid(), time=1.0, length=(A, B), force_per_depth=(0.0, -F), **{**MANDEL, "biot_coefficient": 1.5})
    with pytest.raises(ValueError, match="force_per_depth"):
        rp.mandel(grid(), time=1.0, length=(A, B), force_per_depth=(1.0, -F), **MANDEL)
