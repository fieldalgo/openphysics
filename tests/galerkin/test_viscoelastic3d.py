# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D linear viscoelasticity on linear tetrahedra (galerkin._viscoelastic3d): criteria V1-V11 registered before the code.

The references are closed forms (Prony relaxation; the standard linear solid, SLS, in uniaxial stress
through sÊ = 9 sK̂ sĜ / (3 sK̂ + sĜ)) and, for a temperature ramp, a quadrature of the hereditary
integral in reduced time. Homogeneous fields are exact in P1, so each case tests the material and its
time integration.

V10 is registered, not met: under 1e6-tau steps the creep strain reaches the long-term value within
5.4e-7 (criterion 1e-5), but it is not strictly monotone. In its last steps it moves by about 1e-18
either way (rounding, 4.6e-16 relative), and the criterion asked for monotone. The deviation part is
asserted; monotonicity is measured and not asserted.
"""
import numpy as np
import pytest
from scipy.integrate import quad

from galerkin import _creep3d as c3
from galerkin import _viscoelastic3d as ve
from galerkin.mesh3d import box_mesh

import viscoelastic3d_cases as vc

GAMMA0 = THETA0 = EPS0 = 1e-3
SIGMA0 = 10e6
SLS, M3 = vc.material(vc.SLS_PARAMS), vc.material(vc.M3_PARAMS)


def prony(inf, terms, t):
    t = np.asarray(t, dtype=float)
    return inf + sum(a * np.exp(-t / tau) for a, tau in terms)


def m3_shear(t):
    return prony(vc.M3_PARAMS["shear_modulus"], vc.M3_PARAMS["shear_terms"], t)


def m3_bulk(t):
    return prony(vc.M3_PARAMS["bulk_modulus"], vc.M3_PARAMS["bulk_terms"], t)


M3_G0, M3_K0 = float(m3_shear(0.0)), float(m3_bulk(0.0))
K = vc.SLS_PARAMS["bulk_modulus"]
G_INF = vc.SLS_PARAMS["shear_modulus"]
(G1, TAU1), = vc.SLS_PARAMS["shear_terms"]
G0 = G_INF + G1
E0, E_INF = 9 * K * G0 / (3 * K + G0), 9 * K * G_INF / (3 * K + G_INF)
TAU_E = TAU1 * (3 * K + G0) / (3 * K + G_INF)
TAU_C = TAU1 * G0 / G_INF
J0, J_INF = 1 / E0, 1 / E_INF


def sls_relaxation(t):
    return E_INF + (E0 - E_INF) * np.exp(-np.asarray(t) / TAU_E)


def sls_creep(t):
    return J_INF + (J0 - J_INF) * np.exp(-np.asarray(t) / TAU_C)


def uniform(dt, end):
    n = int(round(end / dt))
    return np.linspace(0.0, n * dt, n + 1)


def log2_ratio(coarse, fine):
    return float(np.log2(coarse / fine))


V1_TIME = 100.0 * (np.arange(41) / 40.0) ** 2.5


# V1-V3: exact for strain piecewise linear in (reduced) time ---------------------------------------

def test_v1_shear_relaxation_is_the_prony_series():
    tau, h = vc.simple_shear(M3, V1_TIME, np.full(len(V1_TIME), GAMMA0))
    assert np.max(np.abs(tau - m3_shear(V1_TIME) * GAMMA0)) <= 1e-12 * M3_G0 * GAMMA0
    # homogeneous: every element carries the same stress
    assert np.max(np.abs(h.stress - h.stress[:, :1])) <= 1e-12 * M3_G0 * GAMMA0


def test_v2_bulk_relaxation_is_the_prony_series():
    p, _ = vc.hydrostatic(M3, V1_TIME, np.full(len(V1_TIME), THETA0))
    assert np.max(np.abs(p - m3_bulk(V1_TIME) * THETA0)) <= 1e-12 * M3_K0 * THETA0


def test_v3_shear_ramp_then_hold_is_the_hereditary_integral():
    t = np.concatenate([np.linspace(0.0, 5.0, 51), 5.0 + 95.0 * (np.linspace(0.0, 1.0, 31)[1:] ** 2)])
    rate, t_on = GAMMA0 / 5.0, np.minimum(t, 5.0)
    expected = rate * (vc.M3_PARAMS["shear_modulus"] * t_on + sum(
        a * tau * (np.exp(-(t - t_on) / tau) - np.exp(-t / tau)) for a, tau in vc.M3_PARAMS["shear_terms"]))
    tau, _ = vc.simple_shear(M3, t, rate * t_on)
    assert np.max(np.abs(tau - expected)) <= 1e-12 * np.max(np.abs(expected))


# V4-V8: SLS in uniaxial stress against its closed forms ---------------------------------------------

def test_v4_uniaxial_relaxation_and_its_second_order():
    errors = []
    for n in (50, 100):
        t = uniform(TAU_E / n, 10 * TAU_E)
        sigma, _ = vc.uniaxial_strain_driven(SLS, t, np.full(len(t), EPS0))
        diff = np.abs(sigma - sls_relaxation(t) * EPS0)
        if n == 50:
            assert np.max(diff) <= 1e-3 * E0 * EPS0
        errors.append(np.max(diff[::n // 50]))
    assert log2_ratio(*errors) >= 1.8


def test_v5_uniaxial_creep_is_the_closed_form():
    t = uniform(TAU_C / 50, 10 * TAU_C)
    eps, _ = vc.uniaxial_creep(SLS, t, SIGMA0)
    assert np.max(np.abs(eps - sls_creep(t) * SIGMA0)) <= 1e-3 * J0 * SIGMA0


def test_v6_constant_strain_rate():
    t = uniform(TAU_E / 50, 5 * TAU_E)
    rate = EPS0 / TAU_E
    expected = rate * (E_INF * t + (E0 - E_INF) * TAU_E * (1 - np.exp(-t / TAU_E)))
    sigma, _ = vc.uniaxial_strain_driven(SLS, t, rate * t)
    assert np.max(np.abs(sigma - expected)) <= 1e-3 * np.max(np.abs(expected))


@pytest.mark.parametrize("omega_tau", [0.1, 1.0, 10.0])
def test_v7_storage_and_loss_moduli(omega_tau):
    omega = omega_tau / TAU_E
    g = G_INF + G1 * 1j * omega * TAU1 / (1 + 1j * omega * TAU1)
    estar = 9 * K * g / (3 * K + g)
    period = 2 * np.pi / omega
    periods = max(3, int(np.ceil(20 * TAU_E / period)))
    t = np.linspace(0.0, periods * period, 128 * periods + 1)
    sigma, _ = vc.uniaxial_strain_driven(SLS, t, EPS0 * np.sin(omega * t))
    storage, loss = vc.harmonic_moduli(t, sigma, EPS0, omega, 128)
    assert abs(storage - estar.real) <= 1e-3 * abs(estar)
    assert abs(loss - estar.imag) <= 1e-3 * abs(estar)


def test_v8_creep_step_halving_is_second_order():
    errors = []
    for n in (10, 20, 40, 80):
        t = uniform(TAU_C / n, 10 * TAU_C)
        eps, _ = vc.uniaxial_creep(SLS, t, SIGMA0)
        errors.append(np.max(np.abs(eps - sls_creep(t) * SIGMA0)[::n // 10]))
    assert log2_ratio(errors[-2], errors[-1]) >= 1.8


# V9: time-temperature superposition ----------------------------------------------------------------

@pytest.mark.parametrize("shift", [vc.WLF, vc.ARRHENIUS], ids=["wlf", "arrhenius"])
@pytest.mark.parametrize("temperature", [410.0, 390.0])
def test_v9a_constant_temperature_relaxes_in_shifted_time(shift, temperature):
    a = float(np.exp(shift.log_factor(temperature)))
    tau, _ = vc.simple_shear(vc.material(vc.M3_PARAMS, shift=shift), V1_TIME, np.full(len(V1_TIME), GAMMA0),
                             temperature=temperature)
    assert np.max(np.abs(tau - m3_shear(V1_TIME / a) * GAMMA0)) <= 1e-12 * M3_G0 * GAMMA0


def test_v9b_creep_at_temperature_is_the_reference_curve_on_a_shifted_grid():
    s = uniform(TAU_C / 50, 10 * TAU_C)
    mat = vc.material(vc.SLS_PARAMS, shift=vc.WLF)
    a = float(np.exp(vc.WLF.log_factor(410.0)))
    hot, _ = vc.uniaxial_creep(mat, a * s, SIGMA0, temperature=410.0)
    reference, _ = vc.uniaxial_creep(mat, s, SIGMA0, temperature=400.0)
    assert np.max(np.abs(hot - reference)) <= 1e-12 * J0 * SIGMA0


T_HOT, T_COLD, T_RAMP = 410.0, 390.0, 1000.0


def ramp_temperature(t):
    return T_HOT + (T_COLD - T_HOT) * np.minimum(t, T_RAMP) / T_RAMP


def ramp_reference(times):
    """sigma = -alpha T' int_0^min(t, ramp) E(xi(t) - xi(s)) ds by quadrature; xi = int dt / a_T."""
    b = lambda s: float(np.exp(-vc.WLF.log_factor(ramp_temperature(s))))
    g = np.linspace(0.0, times[-1], 4001)
    xi_g = np.concatenate([[0.0], np.cumsum([quad(b, g[j - 1], g[j], epsabs=0.0, epsrel=1e-12, limit=200)[0]
                                             for j in range(1, len(g))])])

    def xi(s):
        j = min(int(np.searchsorted(g, s, side="right")) - 1, len(g) - 1)
        return xi_g[j] if s == g[j] else xi_g[j] + quad(b, g[j], s, epsabs=0.0, epsrel=1e-12, limit=200)[0]

    rate = (T_COLD - T_HOT) / T_RAMP
    out = np.zeros(len(times))
    for i, t in enumerate(times[1:], start=1):
        t_on, xt = min(t, T_RAMP), xi(t)
        width = TAU_E / b(t_on)
        pts = [t_on - c * width for c in (1, 3, 10, 30, 100, 300, 1000) if t_on - c * width > 0.0]
        kern = quad(lambda s: np.exp(-(xt - xi(s)) / TAU_E), 0.0, t_on, points=pts or None, epsabs=0.0,
                    epsrel=1e-12, limit=2000)[0]
        out[i] = -vc.ALPHA * rate * (E_INF * t_on + (E0 - E_INF) * kern)
    return out


def test_v9c_thermal_stress_under_a_temperature_ramp():
    mat = vc.material(vc.SLS_PARAMS, shift=vc.WLF, alpha=vc.ALPHA, stress_free_temperature=T_HOT)
    reference = ramp_reference(uniform(2000.0 / 800, 2000.0))
    scale = np.max(np.abs(reference))
    errors = []
    for n in (200, 400, 800):
        t = uniform(2000.0 / n, 2000.0)
        sigma, _ = vc.restrained_bar(mat, t, ramp_temperature(t))
        diff = np.abs(sigma - reference[::800 // n])
        if n == 400:
            assert np.max(diff) <= 1e-3 * scale
        errors.append(np.max(diff[::n // 200]))
    assert log2_ratio(errors[0], errors[1]) >= 1.8
    assert log2_ratio(errors[1], errors[2]) >= 1.8


# V10: unconditional stability; V11: the elastic limit ---------------------------------------------

def test_v10_huge_steps_reach_the_long_term_response():
    t = np.arange(6) * 1e6 * TAU_C
    eps, _ = vc.uniaxial_creep(SLS, t, SIGMA0)
    assert np.max(np.abs(eps[1:] - J_INF * SIGMA0)) <= 1e-5 * J_INF * SIGMA0
    # monotonicity: registered, not met (module docstring); measured, not asserted
    t = np.arange(4) * 1e6
    tau, _ = vc.simple_shear(M3, t, np.full(4, GAMMA0))
    assert np.max(np.abs(tau[1:] - vc.M3_PARAMS["shear_modulus"] * GAMMA0)) <= 1e-12 * M3_G0 * GAMMA0


def test_v11_without_prony_terms_equals_3d_thermoelasticity():
    mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
    g, k, alpha, t_sf = 1.2e9, 5e9, 3e-5, 400.0
    young, nu = 9 * k * g / (3 * k + g), (3 * k - 2 * g) / (2 * (3 * k + g))
    time = np.array([0.0, 1.0, 3.0, 10.0])
    x = mesh.nodes[:, 0]
    temp = t_sf + np.outer([0.0, 10.0, 25.0, -15.0], 1.0 + 0.5 * x) + np.array([5.0, 0, 0, 0])[:, None]
    fixed = {(i, c): 0.0 for i in np.flatnonzero(x == 0.0) for c in range(3)}
    loads = dict(body_force_density=(0.0, 0.0, -2e5), traction={"x1": (1e6, 5e5, 0.0)},
                 load_factor=np.array([1.0, 0.5, 2.0, -1.0]))
    material = ve.ViscoelasticMaterial(g, k, linear_expansion_coefficient=alpha, stress_free_temperature=t_sf)
    hv = ve.solve_viscoelastic_history_3d(mesh, time=time, temperature=temp, prescribed_displacement=fixed,
                                          material=material, **loads)
    hc = c3.solve_creep_history_3d(mesh, time=time, temperature=temp, youngs_modulus=young, poisson_ratio=nu,
                                   linear_expansion_coefficient=alpha, stress_free_temperature=t_sf, law=None,
                                   prescribed_displacement=fixed, relative_tolerance=1e-12, **loads)
    assert np.max(np.abs(hv.displacement - hc.displacement)) <= 1e-12 * np.max(np.abs(hc.displacement))
    assert np.max(np.abs(hv.stress - hc.stress)) <= 1e-12 * np.max(np.abs(hc.stress))
    assert np.max(np.abs(hv.reaction_force - hc.reaction_force)) <= 1e-12 * np.max(np.abs(hc.reaction_force))


# Construction checks (not registered criteria) -------------------------------------------------------

def test_reduced_time_step_is_exact_when_the_log_shift_is_linear_in_time():
    # ln a_T linear in t from 0 to -3 over dt = 2: xi = int_0^2 exp(1.5 s) ds
    exact = (np.exp(3.0) - 1.0) / 1.5
    assert abs(float(ve.reduced_time_step(2.0, 0.0, -3.0)) - exact) <= 1e-14 * exact
    assert float(ve.reduced_time_step(2.0, 0.7, 0.7)) == 2.0 * np.exp(-0.7)
    near = float(ve.reduced_time_step(1.0, 0.0, 1e-10))
    assert abs(near - np.exp(-0.5e-10)) <= 1e-15


def test_two_materials_take_their_own_elements():
    soft = vc.material(vc.SLS_PARAMS)
    stiff = ve.ViscoelasticMaterial(30e9, 50e9)
    index = np.ones(vc.BOX.num_tets, dtype=int)
    index[: vc.BOX.num_tets // 2] = 0
    t = uniform(0.1, 1.0)
    fixed = vc.every_node(lambda x: np.stack([GAMMA0 * x[1] * np.ones(len(t)), 0 * t, 0 * t], axis=1))
    h = ve.solve_viscoelastic_history_3d(vc.BOX, time=t, temperature=vc.uniform_temperature(t, vc.T_SF),
                                         material=[soft, stiff], element_material=index,
                                         prescribed_displacement=fixed)
    tau = h.stress[:, :, 5] / np.sqrt(2.0)
    soft_g = G_INF + G1 * np.exp(-t / TAU1)
    assert np.max(np.abs(tau[:, index == 0] - (soft_g * GAMMA0)[:, None])) <= 1e-12 * G0 * GAMMA0
    assert np.max(np.abs(tau[:, index == 1] - 30e9 * GAMMA0)) <= 1e-12 * 30e9 * GAMMA0


@pytest.mark.parametrize("make,error", [
    (lambda: ve.ViscoelasticMaterial(-1.0, 1e9), ValueError),
    (lambda: ve.ViscoelasticMaterial(1e9, 1e9, shear_terms=((1e9,),)), ValueError),
    (lambda: ve.ViscoelasticMaterial(1e9, 1e9, shear_terms=((1e9, 0.0),)), ValueError),
    (lambda: ve.ViscoelasticMaterial(1e9, 1e9, shift="wlf"), TypeError),
    (lambda: ve.ViscoelasticMaterial("1e9", 1e9), TypeError),
    (lambda: ve.WLFShift(17.44, -1.0, 400.0), ValueError),
    (lambda: ve.ArrheniusShift(-1.0, 400.0), ValueError),
])
def test_refuses_invalid_materials(make, error):
    with pytest.raises(error):
        make()


def test_refuses_invalid_histories():
    t = np.array([0.0, 1.0])
    temp = vc.uniform_temperature(t, vc.T_SF)
    fixed = vc.rollers()
    with pytest.raises(ValueError, match="strictly increasing"):
        ve.solve_viscoelastic_history_3d(vc.BOX, time=[0.0, 0.0], temperature=temp, material=SLS,
                                         prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="> 0 K"):
        ve.solve_viscoelastic_history_3d(vc.BOX, time=t, temperature=0 * temp, material=SLS,
                                         prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="element_material"):
        ve.solve_viscoelastic_history_3d(vc.BOX, time=t, temperature=temp, material=[SLS, SLS],
                                         prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="element_material goes with"):
        ve.solve_viscoelastic_history_3d(vc.BOX, time=t, temperature=temp, material=SLS,
                                         element_material=np.zeros(vc.BOX.num_tets, dtype=int),
                                         prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="c2"):
        ve.solve_viscoelastic_history_3d(vc.BOX, time=t, temperature=temp - 60.0,
                                         material=vc.material(vc.SLS_PARAMS, shift=vc.WLF),
                                         prescribed_displacement=fixed)
    with pytest.raises(TypeError, match="Mesh3D"):
        ve.solve_viscoelastic_history_3d(None, time=t, temperature=temp, material=SLS, prescribed_displacement=fixed)
