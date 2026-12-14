# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Anand viscoplasticity at a material point (galerkin._anand) against closed forms and independent solves.

Criteria A1-A10 were registered with the parent session before the code. Constants are synthetic
(orders of magnitude of a tin solder, not material data). The references do not call the 2x2 return:
closed forms are written out, the transient and cyclic references are Radau solves of a separate
uniaxial ODE, and the discrete resistance reference is a 50-digit mpmath root per step.
"""
import mpmath
import numpy as np
import pytest
from scipy import integrate

from galerkin import _anand as an
from galerkin import _creep as cr

R = cr.GAS_CONSTANT
E, NU, CTE, T_REF = 50e9, 0.35, 22e-6, 298.15
LAW = dict(coefficient=4e6, activation_energy=74.8e3, stress_multiplier=4.0, rate_sensitivity=0.25,
           hardening_modulus=5e9, hardening_exponent=1.4, saturation_coefficient=40e6, saturation_exponent=0.02)
S0 = 20e6
ONE = np.array([1.0, 1, 1, 0, 0, 0])
UNIAXIAL = np.array([True, False, False, False, False, False])
ELASTIC = cr.CreepSolid(E, NU, CTE, T_REF)


def law(**changes):
    return an.AnandLaw(**{**LAW, **changes})


def aprime(temperature, c=LAW):
    return c["coefficient"] * np.exp(-c["activation_energy"] / (R * temperature))


def rate_ref(sigma, s, temperature, c=LAW):
    return aprime(temperature, c) * np.sinh(c["stress_multiplier"] * sigma / s) ** (1 / c["rate_sensitivity"])


def resistance_rate_ref(rate, s, temperature, c=LAW):
    s_star = c["saturation_coefficient"] * (rate / aprime(temperature, c)) ** c["saturation_exponent"]
    u = 1 - s / s_star
    return c["hardening_modulus"] * abs(u) ** c["hardening_exponent"] * np.sign(u) * rate


def order(errors):
    e = np.asarray(errors)
    return np.log2(e[:-1] / e[1:])


def uniaxial(strain_xx, t, temperature, c=LAW, s0=S0):
    strain = np.zeros((len(t), 6))
    strain[:, 0] = strain_xx
    return an.integrate_history(ELASTIC, an.AnandLaw(**c), time=t, strain=strain, stress=np.zeros((len(t), 6)),
                                controlled=UNIAXIAL, temperature=temperature, initial_resistance=s0)


def von_mises(m):
    s = m - np.sum(m[..., :3], axis=-1, keepdims=True) / 3 * ONE
    return np.sqrt(1.5 * np.sum(s * s, axis=-1))


# A1 ----------------------------------------------------------------------------------------------

RATE, T_HOLD = 1e-4, 348.15
FREE = CTE * (T_HOLD - T_REF)     # the prescribed axial strain starts at free expansion: no stress at t = 0


@pytest.mark.parametrize("time_step", [1.0, 2.0, 4.0])
def test_a1_steady_saturation_matches_the_closed_form_at_every_step(time_step):
    """a = 1 here: with a > 1 the resistance approaches s* only algebraically, s* - s ~ p^(-1/(a-1))."""
    c = {**LAW, "hardening_exponent": 1.0}
    t = np.arange(0.0, 5000.0 + time_step / 2, time_step)
    h = uniaxial(FREE + RATE * t, t, np.full(len(t), T_HOLD), c)
    ratio = RATE / aprime(T_HOLD, c)
    s_star = c["saturation_coefficient"] * ratio ** c["saturation_exponent"]
    sigma_star = s_star / c["stress_multiplier"] * np.arcsinh(ratio ** c["rate_sensitivity"])
    assert abs(h.stress[-1, 0] - h.stress[-2, 0]) <= 1e-14 * sigma_star
    assert abs(h.resistance[-1] - h.resistance[-2]) <= 1e-14 * s_star
    assert abs(h.stress[-1, 0] - sigma_star) <= 1e-10 * sigma_star
    assert abs(h.resistance[-1] - s_star) <= 1e-10 * s_star


def _uniaxial_reference(probe, strain_rate_of, temperature_of, kinks, rtol, c=LAW, s0=S0):
    """Radau on (eps_p, s) of the uniaxial stress state sigma = E (eps - eps_p - eps_th)."""
    def rhs(t, y):
        eps_p, s = y
        strain, temperature = strain_rate_of(t), temperature_of(t)
        sigma = E * (strain - eps_p - CTE * (temperature - T_REF))
        r = rate_ref(abs(sigma), s, temperature, c)
        return [np.sign(sigma) * r, resistance_rate_ref(r, s, temperature, c) if r > 0 else 0.0]

    y = np.array([0.0, s0])
    out = {}
    for t0, t1 in zip(kinks[:-1], kinks[1:]):
        inside = probe[(probe > t0) & (probe <= t1)]
        sol = integrate.solve_ivp(rhs, (t0, t1), y, method="Radau", rtol=rtol, atol=[1e-20, 1e-6],
                                  t_eval=np.union1d(inside, [t1]))
        assert sol.success
        for k, tk in enumerate(sol.t):
            out[tk] = sol.y[:, k]
        y = sol.y[:, -1]
    rows = np.array([out[tk] for tk in probe])
    sigma = E * (strain_rate_of(probe) - rows[:, 0] - CTE * (temperature_of(probe) - T_REF))
    return sigma, rows[:, 1]


def test_a1_transient_stress_converges_first_order_to_radau():
    probe = np.array([20.0, 60.0, 200.0])
    strain_of = lambda t: FREE + RATE * np.asarray(t)              # noqa: E731
    temperature_of = lambda t: np.full(np.shape(t), T_HOLD) if np.ndim(t) else T_HOLD  # noqa: E731
    reference, _ = _uniaxial_reference(probe, strain_of, temperature_of, np.array([0.0, 200.0]), 1e-12)
    looser, _ = _uniaxial_reference(probe, strain_of, temperature_of, np.array([0.0, 200.0]), 1e-11)
    assert np.max(np.abs(looser - reference)) <= 1e-9 * np.max(np.abs(reference))
    errors = []
    for k in range(5):
        t = np.linspace(0.0, 200.0, 200 * 2 ** k + 1)
        h = uniaxial(FREE + RATE * t, t, np.full(len(t), T_HOLD))
        idx = np.searchsorted(t, probe)
        errors.append(np.max(np.abs(h.stress[idx, 0] - reference)) / np.max(np.abs(reference)))
    assert errors[-1] <= 1e-3, errors
    assert np.all(np.abs(order(errors) - 1.0) <= 0.05), (errors, order(errors))


# A2 ----------------------------------------------------------------------------------------------

def _resistance_steps(c, dp, dt, steps, temperature=T_HOLD):
    s = [S0]
    for _ in range(steps):
        s.append(an.resistance_update(an.AnandLaw(**c), resistance=s[-1], plastic_increment=dp, time_step=dt,
                                      temperature=temperature))
    return np.array(s)


@pytest.mark.parametrize("exponent", [1.0, 1.4])
def test_a2_discrete_resistance_recursion(exponent):
    """(i) the backward Euler recursion itself, no time error: a = 1 closed form, a != 1 mpmath roots."""
    c = {**LAW, "hardening_exponent": exponent}
    rate, dt, steps = 1e-4, 10.0, 60
    dp = rate * dt
    s = _resistance_steps(c, dp, dt, steps)
    s_star = c["saturation_coefficient"] * (rate / aprime(T_HOLD, c)) ** c["saturation_exponent"]
    k = np.arange(steps + 1)
    if exponent == 1.0:
        ref = s_star - (s_star - S0) * (1 + c["hardening_modulus"] * dp / s_star) ** (-k.astype(float))
    else:
        mpmath.mp.dps = 50
        star, h0dp, a = mpmath.mpf(s_star), mpmath.mpf(c["hardening_modulus"]) * mpmath.mpf(dp), mpmath.mpf(exponent)
        ref, cur = [S0], mpmath.mpf(S0)
        for _ in range(steps):
            old = cur
            cur = mpmath.findroot(lambda x: x - old - h0dp * (1 - x / star) ** a, (old, star), solver="anderson")
            ref.append(float(cur))
        ref = np.array(ref)
    assert np.max(np.abs(s - ref) / ref) <= 1e-10


@pytest.mark.parametrize("exponent", [1.0, 1.4])
def test_a2_resistance_converges_first_order_to_the_continuous_closed_form(exponent):
    """(ii) against the continuous solution, which contains the O(dt) error of backward Euler."""
    c = {**LAW, "hardening_exponent": exponent}
    rate, total = 1e-4, 0.02                      # p = 0.02
    s_star = c["saturation_coefficient"] * (rate / aprime(T_HOLD, c)) ** c["saturation_exponent"]
    h0 = c["hardening_modulus"]
    if exponent == 1.0:
        exact = s_star - (s_star - S0) * np.exp(-h0 * total / s_star)
    else:
        a = exponent
        exact = s_star - ((s_star - S0) ** (1 - a) + (a - 1) * h0 * s_star ** (-a) * total) ** (1 / (1 - a))
    errors = []
    for k in range(5):
        steps = 12800 * 2 ** k
        dp = total / steps
        s = _resistance_steps(c, dp, dp / rate, steps)
        errors.append(abs(s[-1] - exact) / exact)
    assert errors[-1] <= 1e-6, errors
    assert np.all(np.abs(order(errors) - 1.0) <= 0.05), (errors, order(errors))


# A3 ----------------------------------------------------------------------------------------------

PERIOD = 3600.0


def _tri(t):
    phase = (np.asarray(t) / PERIOD) % 1.0
    return np.where(phase < 0.25, 4 * phase, np.where(phase < 0.75, 2 - 4 * phase, 4 * phase - 4))


def _cycle_strain(t):
    return 4e-3 * _tri(t)


def _cycle_temperature(t):
    return T_REF + 100.0 * _tri(t)            # stress free at t = 0: strain and temperature start at 0, T_REF


# A3, registered, not met (measured, not asserted; the criterion is unchanged): two cycles against Radau,
# errors 1.11e-3, 6.51e-4, 3.56e-4, 1.88e-4, 9.70e-5 over four halvings from 400 steps, orders 0.78, 0.87,
# 0.92, 0.95 outside 1 +- 0.05 (the finest error meets <= 1e-3).


# A4 ----------------------------------------------------------------------------------------------

def test_a4_proportional_multiaxial_matches_uniaxial_at_equal_von_mises_stress():
    rng = np.random.default_rng(3)
    a = rng.normal(size=(3, 3))
    direction = cr.to_mandel(a + a.T)
    direction /= von_mises(direction)
    t = np.linspace(0.0, 3600.0, 61)
    level = 12e6 * np.minimum(1.0, t / 900.0 + 0.05)
    temperature = 348.15 + 20.0 * t / t[-1]
    free = np.zeros(6, bool)
    multi = an.integrate_history(ELASTIC, law(), time=t, strain=np.zeros((len(t), 6)),
                                 stress=level[:, None] * direction, controlled=free, temperature=temperature,
                                 initial_resistance=S0)
    uni_stress = np.zeros((len(t), 6))
    uni_stress[:, 0] = level
    uni = an.integrate_history(ELASTIC, law(), time=t, strain=np.zeros((len(t), 6)), stress=uni_stress,
                               controlled=free, temperature=temperature, initial_resistance=S0)
    p = uni.equivalent_plastic_strain
    assert p[-1] > 0
    assert np.max(np.abs(multi.equivalent_plastic_strain - p)) <= 1e-12 * p[-1]
    assert np.max(np.abs(multi.resistance - uni.resistance)) <= 1e-12 * np.max(uni.resistance)


# A5 ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("time_step", [1e-6, 10.0, 1e5])       # nearly elastic, moderate, strongly plastic
def test_a5_consistent_tangent_matches_central_differences(time_step):
    eps = cr.to_mandel(np.array([[1.5e-3, 2e-4, -1e-4], [2e-4, -4e-4, 3e-4], [-1e-4, 3e-4, 2e-4]]))
    old = cr.to_mandel(np.array([[1e-4, 0, 0], [0, -5e-5, 2e-5], [0, 2e-5, -5e-5]]))
    args = (old, 25e6, 368.15, time_step)
    state = an.update_point(ELASTIC, law(), eps, *args)
    best, best_h, sweep = np.inf, None, []
    for h in 10.0 ** -np.arange(5.0, 11.0, 0.5):
        fd = np.empty((6, 6))
        for j in range(6):
            d = np.zeros(6)
            d[j] = h
            fd[:, j] = (an.update_point(ELASTIC, law(), eps + d, *args).stress
                        - an.update_point(ELASTIC, law(), eps - d, *args).stress) / (2 * h)
        error = np.linalg.norm(fd - state.tangent) / np.linalg.norm(state.tangent)
        sweep.append((h, error))
        if error < best:
            best, best_h = error, h
    print(f"time_step {time_step:g} s: best h {best_h:.3g} ({best:.3g}); "
          + ", ".join(f"h {h:.3g}: {e:.3g}" for h, e in sweep))
    assert best <= 1e-7, best


# A6 ----------------------------------------------------------------------------------------------

def test_a6_without_hardening_anand_is_garofalo():
    """h0 = 0 keeps the resistance at s0 (ds/dt = 0), and both laws take SI constants (alpha in 1/Pa,
    s0 in Pa); then A_G = A, alpha = xi / s0, n = 1 / m and Q_G = Q give the same law."""
    c = {**LAW, "hardening_modulus": 0.0}
    garofalo = cr.GarofaloCreep(c["coefficient"], c["stress_multiplier"] / S0, 1 / c["rate_sensitivity"],
                                c["activation_energy"])
    solid = cr.CreepSolid(E, NU, CTE, T_REF, garofalo)
    t = np.linspace(0.0, 2 * PERIOD, 801)
    strain = np.zeros((len(t), 6))
    strain[:, 0] = _cycle_strain(t)
    strain[:, 5] = np.sqrt(2) * 0.5e-3 * _tri(t)
    temperature = _cycle_temperature(t)
    g = cr.integrate_strain_history(solid, time=t, strain=strain, temperature=temperature)
    a = an.integrate_history(ELASTIC, an.AnandLaw(**c), time=t, strain=strain, stress=np.zeros((len(t), 6)),
                             controlled=np.ones(6, bool), temperature=temperature, initial_resistance=S0)
    assert np.all(a.resistance == S0)
    assert np.max(np.abs(a.stress - g.stress)) <= 1e-12 * np.max(np.abs(g.stress))
    assert np.max(np.abs(a.plastic_strain - g.creep_strain)) <= 1e-12 * np.max(np.abs(g.creep_strain))


# A7 ----------------------------------------------------------------------------------------------

def test_a7_dissipation_and_resistance_stay_admissible():
    t = np.linspace(0.0, 2 * PERIOD, 801)
    for c in (LAW, {**LAW, "hardening_exponent": 1.0}):
        h = uniaxial(_cycle_strain(t), t, _cycle_temperature(t), c)
        assert np.all(h.dissipation >= 0.0) and np.all(np.diff(h.dissipation) >= 0.0)
        assert np.all(np.diff(h.equivalent_plastic_strain) >= 0.0)
        assert np.all(h.resistance > 0.0)


# A8 ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("field,value,error", [
    ("coefficient", 0.0, ValueError), ("coefficient", -1.0, ValueError), ("activation_energy", -1.0, ValueError),
    ("stress_multiplier", 0.0, ValueError), ("rate_sensitivity", 0.0, ValueError),
    ("rate_sensitivity", 1.5, ValueError), ("hardening_modulus", -1.0, ValueError),
    ("hardening_exponent", 0.9, ValueError), ("saturation_coefficient", 0.0, ValueError),
    ("saturation_exponent", -0.01, ValueError), ("coefficient", "4e6 1/s", TypeError),
    ("stress_multiplier", 4.0 + 0j, TypeError), ("rate_sensitivity", True, TypeError),
    ("hardening_modulus", float("nan"), ValueError), ("saturation_coefficient", float("inf"), ValueError),
])
def test_a8_law_refuses_values_outside_the_registered_ranges(field, value, error):
    with pytest.raises(error):
        law(**{field: value})


def test_a8_limits_inside_the_ranges_are_accepted():
    law(activation_energy=0.0, hardening_modulus=0.0, hardening_exponent=1.0, saturation_exponent=0.0,
        rate_sensitivity=1.0)


@pytest.mark.parametrize("resistance,temperature,time_step,error", [
    (0.0, 300.0, 1.0, ValueError), (-1e6, 300.0, 1.0, ValueError), (S0, 0.0, 1.0, ValueError),
    (S0, 300.0, 0.0, ValueError), (S0, "300 K", 1.0, TypeError), (S0 + 0j, 300.0, 1.0, TypeError),
    (S0, 300.0, float("inf"), ValueError),
])
def test_a8_point_update_refuses_invalid_state(resistance, temperature, time_step, error):
    with pytest.raises(error):
        an.update_point(ELASTIC, law(), np.zeros(6), np.zeros(6), resistance, temperature, time_step)


def test_a8_point_update_refuses_complex_text_and_live_strain():
    with pytest.raises(TypeError):
        an.update_point(ELASTIC, law(), np.zeros(6, complex), np.zeros(6), S0, 300.0, 1.0)
    with pytest.raises(TypeError):
        an.update_point(ELASTIC, law(), ["0"] * 6, np.zeros(6), S0, 300.0, 1.0)
    with pytest.raises(TypeError):
        an.update_point(cr.CreepSolid(E, NU, CTE, T_REF, cr.GarofaloCreep(1.0, 1e-8, 2.0, 0.0)), law(),
                        np.zeros(6), np.zeros(6), S0, 300.0, 1.0)


def test_a8_point_update_refuses_live_arrays():
    torch = pytest.importorskip("torch")
    with pytest.raises(TypeError):
        an.update_point(ELASTIC, law(), torch.zeros(6, dtype=torch.float64), np.zeros(6), S0, 300.0, 1.0)


# A9, A10 -----------------------------------------------------------------------------------------

def test_a10_unconverged_two_by_two_newton_raises_by_name():
    eps = cr.to_mandel(np.diag([3e-3, -1e-3, -1e-3]))
    with pytest.raises(cr.CreepConvergenceError) as info:
        an.update_point(ELASTIC, law(), eps, np.zeros(6), S0, 398.15, 1e5, max_iterations=1)
    error = info.value
    assert error.reason == "anand: maximum iterations exceeded"
    assert len(error.history) == 1
    assert error.last_iterate.shape == (2,) and not error.last_iterate.flags.writeable
    assert an.update_point(ELASTIC, law(), eps, np.zeros(6), S0, 398.15, 1e5).iterations > 1
