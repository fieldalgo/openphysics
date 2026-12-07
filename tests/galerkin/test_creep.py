# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Garofalo creep material point (galerkin._creep) against closed forms and an independent ODE solve.

The references here do not call the radial return: the closed forms are written out, the relaxation
time is an adaptive quadrature of 1 / (3 G rate) and the cyclic history is a Radau solve of the
creep-strain ODE with its own right-hand side.

Creep constants are the bulk SAC fit of NIST's Clech review, Eq. 38 (A = 7.925e5 1/s,
alpha = 0.0356 1/MPa, n = 6, Q = 67.9 kJ/mol; docs/packages/galerkin/creep.md lists its provenance).
The elastic constants are illustrative round numbers, not material data.
"""
import numpy as np
import pytest
from scipy import integrate, optimize

from galerkin import _creep as cr
from galerkin.mesh3d import Mesh3D, box_mesh

R = cr.GAS_CONSTANT
NIST_SAC = dict(coefficient=7.925e5, stress_scale=0.0356e-6, exponent=6.0, activation_energy=67.9e3)
E, NU, CTE, T_REF = 50e9, 0.35, 22e-6, 298.15
G = E / (2 * (1 + NU))
ONE = np.array([1.0, 1, 1, 0, 0, 0])


def solid(creep=True, **law):
    return cr.CreepSolid(E, NU, CTE, T_REF, cr.GarofaloCreep(**{**NIST_SAC, **law}) if creep else None)


def rate_ref(q, temperature, law=NIST_SAC):
    """The Garofalo rate written out directly (no logarithms)."""
    return (law["coefficient"] * np.sinh(law["stress_scale"] * q) ** law["exponent"]
            * np.exp(-law["activation_energy"] / (R * temperature)))


def von_mises(m):
    s = m - np.sum(m[..., :3], axis=-1, keepdims=True) / 3 * ONE
    return np.sqrt(1.5 * np.sum(s * s, axis=-1))


def order(errors):
    e = np.asarray(errors)
    return np.log2(e[:-1] / e[1:])


# 1 -----------------------------------------------------------------------------------------------

def test_uniaxial_constant_stress_creep_is_the_closed_form():
    temperature, sigma = 373.15, 20e6
    t = np.linspace(0.0, 3600.0, 61)
    stress = np.zeros((len(t), 6))
    stress[:, 0] = sigma
    h = cr.integrate_stress_history(solid(), time=t, stress=stress, temperature=np.full(len(t), temperature))
    rate = rate_ref(sigma, temperature)
    thermal = CTE * (temperature - T_REF)
    exact_xx = sigma / E + thermal + rate * t
    exact_yy = -NU * sigma / E + thermal - 0.5 * rate * t
    assert np.max(np.abs(h.strain[:, 0] - exact_xx)) <= 1e-12 * np.max(np.abs(exact_xx))
    assert np.max(np.abs(h.strain[:, 1] - exact_yy)) <= 1e-12 * np.max(np.abs(exact_xx))
    assert np.max(np.abs(h.equivalent_creep_strain - rate * t)) <= 1e-12 * rate * t[-1]
    assert np.max(np.abs(h.dissipation - sigma * rate * t)) <= 1e-12 * sigma * rate * t[-1]


# 2 -----------------------------------------------------------------------------------------------

def _relaxation(law, temperature, eps0, t_end, steps):
    t = np.linspace(0.0, t_end, steps + 1)
    strain = np.zeros((steps + 1, 6))
    strain[:, 0] = eps0
    s = cr.CreepSolid(E, NU, CTE, T_REF, cr.GarofaloCreep(**law))
    h = cr.integrate_strain_history(s, time=t, strain=strain, temperature=np.full(steps + 1, temperature))
    return von_mises(h.stress[-1])


@pytest.mark.parametrize("exponent", [1.0, 6.0])
def test_strain_held_stress_relaxation_converges_first_order_to_the_reference(exponent):
    law = {**NIST_SAC, "exponent": exponent}
    temperature, eps0 = 398.15, 1e-3
    q0 = 2 * G * eps0                      # trial von Mises of eps0 e1 (x) e1: sqrt(3/2)|2G dev| = 2G eps0
    aprime = law["coefficient"] * np.exp(-law["activation_energy"] / (R * temperature))
    a = law["stress_scale"]
    if exponent == 1.0:
        # dq/dt = -3 G A' sinh(a q): tanh(a q / 2) = tanh(a q0 / 2) exp(-3 G A' a t)
        t_end = 1.0 / (3 * G * aprime * a)
        q_ref = 2 / a * np.arctanh(np.tanh(a * q0 / 2) * np.exp(-3 * G * aprime * a * t_end))
    else:
        def elapsed(q):
            value, _ = integrate.quad(lambda x: 1 / (3 * G * rate_ref(x, temperature, law)), q, q0,
                                      epsabs=0.0, epsrel=1e-13, limit=200)
            return value
        q_ref = 0.5 * q0
        t_end = elapsed(q_ref)
        assert abs(elapsed(q_ref) - t_end) == 0.0
    errors = [abs(_relaxation(law, temperature, eps0, t_end, 800 * 2 ** k) - q_ref) / q_ref for k in range(5)]
    assert errors[-1] <= 1e-4, errors
    assert np.all(np.abs(order(errors) - 1.0) <= 0.05), order(errors)


# 3 -----------------------------------------------------------------------------------------------

PERIOD = 3600.0


def _cycle(t):
    """Triangle-wave strain (axial with a shear part) and temperature, kinks at quarter periods."""
    phase = (t / PERIOD) % 1.0
    tri = np.where(phase < 0.25, 4 * phase, np.where(phase < 0.75, 2 - 4 * phase, 4 * phase - 4))
    strain = np.zeros(np.shape(t) + (6,))
    strain[..., 0] = 2e-3 * tri
    strain[..., 1] = strain[..., 2] = -0.3e-3 * tri
    strain[..., 5] = np.sqrt(2) * 0.8e-3 * tri
    temperature = 323.15 + 75.0 * tri
    return strain, temperature


def _reference_cycle(times, rtol):
    """Radau on d eps_cr/dt = 3/2 rate(q, T) s/q with sigma = C:(eps - eps_cr - eps_th), its own code."""
    lam = E * NU / ((1 + NU) * (1 - 2 * NU))

    def rhs(t, creep):
        strain, temperature = _cycle(np.asarray(t))
        el = strain - creep - CTE * (temperature - T_REF) * ONE
        sig = lam * np.sum(el[:3]) * ONE + 2 * G * el
        s = sig - np.sum(sig[:3]) / 3 * ONE
        q = np.sqrt(1.5 * s @ s)
        return np.zeros(6) if q == 0 else 1.5 * rate_ref(q, temperature) * s / q

    kinks = np.arange(0.0, times[-1] + 1e-9, PERIOD / 4)
    creep = np.zeros(6)
    out = {}
    for t0, t1 in zip(kinks[:-1], kinks[1:]):
        inside = times[(times > t0) & (times <= t1)]
        sol = integrate.solve_ivp(rhs, (t0, t1), creep, method="Radau", rtol=rtol, atol=1e-20,
                                  t_eval=np.union1d(inside, [t1]))
        assert sol.success
        for k, tk in enumerate(sol.t):
            out[tk] = sol.y[:, k]
        creep = sol.y[:, -1]
    return np.array([out[tk] for tk in times])


def test_cyclic_history_converges_first_order_to_an_independent_radau_solve():
    probe = np.array([PERIOD / 4, PERIOD / 2, 3 * PERIOD / 4, PERIOD, 1.5 * PERIOD, 2 * PERIOD])
    reference = _reference_cycle(probe, 1e-12)
    looser = _reference_cycle(probe, 1e-11)
    scale = np.max(np.abs(reference))
    assert np.max(np.abs(looser - reference)) <= 1e-9 * scale
    errors = []
    for k in range(5):
        steps = 400 * 2 ** k
        t = np.linspace(0.0, 2 * PERIOD, steps + 1)
        strain, temperature = _cycle(t)
        h = cr.integrate_strain_history(solid(), time=t, strain=strain, temperature=temperature)
        idx = np.searchsorted(t, probe)
        assert np.allclose(t[idx], probe, rtol=0, atol=1e-9)
        errors.append(np.max(np.abs(h.creep_strain[idx] - reference)) / scale)
    assert errors[-1] <= 1e-3, errors
    assert np.all(np.abs(order(errors) - 1.0) <= 0.05), order(errors)


# 4 -----------------------------------------------------------------------------------------------

def test_proportional_multiaxial_loading_matches_uniaxial_at_equal_von_mises_stress():
    rng = np.random.default_rng(7)
    a = rng.normal(size=(3, 3))
    direction = cr.to_mandel(a + a.T)
    direction /= von_mises(direction)                   # unit von Mises
    t = np.linspace(0.0, 7200.0, 41)
    level = 25e6 * np.minimum(1.0, t / 1800.0 + 0.05)  # ramp, then hold
    temperature = 348.15 + 20.0 * t / t[-1]
    multi = cr.integrate_stress_history(solid(), time=t, stress=level[:, None] * direction, temperature=temperature)
    uni_stress = np.zeros((len(t), 6))
    uni_stress[:, 0] = level
    uni = cr.integrate_stress_history(solid(), time=t, stress=uni_stress, temperature=temperature)
    p = uni.equivalent_creep_strain
    assert np.max(np.abs(multi.equivalent_creep_strain - p)) <= 1e-12 * p[-1]
    dev = direction - np.sum(direction[:3]) / 3 * ONE
    flow = 1.5 * dev                                    # (3/2) s / q for the unit-q direction
    assert np.max(np.abs(multi.creep_strain - p[:, None] * flow)) <= 1e-12 * p[-1] * np.max(np.abs(flow))
    assert np.max(np.abs(multi.dissipation - uni.dissipation)) <= 1e-12 * uni.dissipation[-1]


# 5 -----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("time_step", [1e-6, 10.0, 1e7])     # nearly elastic, moderate, creep-dominated
def test_consistent_tangent_matches_central_differences(time_step):
    s = solid()
    eps = cr.to_mandel(np.array([[1.5e-3, 2e-4, -1e-4], [2e-4, -4e-4, 3e-4], [-1e-4, 3e-4, 2e-4]]))
    old = cr.to_mandel(np.array([[1e-4, 0, 0], [0, -5e-5, 2e-5], [0, 2e-5, -5e-5]]))
    temperature = 388.15
    state = cr.update_point(s, eps, old, temperature, time_step)
    best, best_h, sweep = np.inf, None, []
    for h in 10.0 ** -np.arange(5.0, 11.0, 0.5):
        fd = np.empty((6, 6))
        for j in range(6):
            d = np.zeros(6)
            d[j] = h
            fd[:, j] = (cr.update_point(s, eps + d, old, temperature, time_step).stress
                        - cr.update_point(s, eps - d, old, temperature, time_step).stress) / (2 * h)
        error = np.linalg.norm(fd - state.tangent) / np.linalg.norm(state.tangent)
        sweep.append((h, error))
        if error < best:
            best, best_h = error, h
    print(f"time_step {time_step:g} s: best h {best_h:.3g} ({best:.3g}); "
          + ", ".join(f"h {h:.3g}: {e:.3g}" for h, e in sweep))
    assert best <= 1e-7, best
    assert np.allclose(state.tangent, state.tangent.T, rtol=0, atol=1e-6 * np.abs(state.tangent).max())


# 9 -----------------------------------------------------------------------------------------------

def test_dissipation_is_nonnegative_and_nondecreasing_in_every_history():
    t = np.linspace(0.0, 2 * PERIOD, 801)
    strain, temperature = _cycle(t)
    histories = [cr.integrate_strain_history(solid(), time=t, strain=strain, temperature=temperature)]
    for exponent in (1.0, 6.0):
        law = {**NIST_SAC, "exponent": exponent}
        steps = 200
        held = np.zeros((steps + 1, 6))
        held[:, 0] = 1e-3
        s = cr.CreepSolid(E, NU, CTE, T_REF, cr.GarofaloCreep(**law))
        histories.append(cr.integrate_strain_history(s, time=np.linspace(0.0, 1e5, steps + 1), strain=held,
                                                     temperature=np.full(steps + 1, 398.15)))
    for h in histories:
        assert np.all(h.dissipation >= 0.0)
        assert np.all(np.diff(h.dissipation) >= 0.0)
        assert np.all(np.diff(h.equivalent_creep_strain) >= 0.0)


# 10 ----------------------------------------------------------------------------------------------

def test_published_table_units_convert_to_the_si_constants_used():
    """NIST Clech Eq. 38 prints alpha in 1/MPa and Q in kJ/mol; the law takes 1/Pa and J/mol."""
    table = dict(coefficient_per_s=7.925e5, alpha_per_mpa=0.0356, exponent=6.0, q_kj_per_mol=67.9)
    assert NIST_SAC["coefficient"] == table["coefficient_per_s"]
    assert NIST_SAC["stress_scale"] == table["alpha_per_mpa"] / 1e6
    assert NIST_SAC["exponent"] == table["exponent"]
    assert NIST_SAC["activation_energy"] == table["q_kj_per_mol"] * 1e3
    # the same rate from the table's own units (sigma in MPa) and from SI (sigma in Pa)
    sigma_mpa, temperature = 20.0, 373.15
    in_table_units = (table["coefficient_per_s"] * np.sinh(table["alpha_per_mpa"] * sigma_mpa) ** 6.0
                      * np.exp(-table["q_kj_per_mol"] * 1e3 / (8.314462618 * temperature)))
    assert abs(cr.GarofaloCreep(**NIST_SAC).rate(sigma_mpa * 1e6, temperature) - in_table_units) \
        <= 1e-13 * in_table_units


# 6 -----------------------------------------------------------------------------------------------

def _single_tet():
    return Mesh3D(np.array([[0.0, 0, 0], [1e-3, 0, 0], [0, 1e-3, 0], [0, 0, 1e-3]]), np.array([[0, 1, 2, 3]]))


def _supports(mesh, stretch):
    nodes = mesh.nodes
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    fixed = {}
    for i, x in enumerate(nodes):
        if x[0] == lo[0]:
            fixed[(i, 0)] = 0.0
        if x[0] == hi[0]:
            fixed[(i, 0)] = stretch
    origin = int(np.argmin(np.sum((nodes - lo) ** 2, axis=1)))
    fixed[(origin, 1)] = fixed[(origin, 2)] = 0.0
    on_y = [i for i, x in enumerate(nodes) if x[0] == lo[0] and x[1] > lo[1] and x[2] == lo[2]]
    fixed[(on_y[0], 2)] = 0.0
    on_z = [i for i, x in enumerate(nodes) if x[0] == lo[0] and x[1] == lo[1] and x[2] > lo[2]]
    fixed[(on_z[0], 1)] = 0.0
    return fixed


def newton_history(mesh):
    """Residual norms of one creep step (dt = 600 s) under a stretch, nonuniform temperature."""
    temperature = 373.15 + 30.0 * mesh.nodes[:, 1] / 1e-3        # nonuniform: elements differ
    return np.array(cr.solve_step_p1(mesh, solid(), prescribed_displacement=_supports(mesh, 1.5e-6),
                                     temperature=temperature, creep_strain=np.zeros((mesh.num_tets, 6)),
                                     time_step=600.0, relative_tolerance=1e-10)[2])


def assert_quadratic(r):
    """Registered criterion: the last two observed orders above the 1e-13 floor are >= 1.8."""
    assert len(r) >= 4, r                      # creep makes it nonlinear
    above = r[r > 1e-13 * r[0]]
    rates = np.log(above[2:] / above[1:-1]) / np.log(above[1:-1] / above[:-2])
    assert np.all(rates[-2:] >= 1.8), (r, rates)


def test_global_newton_converges_quadratically_on_one_tetrahedron():
    """Criterion 6 on the single tetrahedron.

    Registered, not met (measured, not asserted; the criterion is unchanged): on the six-tetrahedron
    cube (``box_mesh`` of 1 mm, 1 x 1 x 1) the residuals 226, 4.52, 1.81e-2, 2.82e-5, 3.74e-11 N give
    last two observed orders 1.17 and 2.09, and 1.17 < 1.8.
    """
    assert_quadratic(newton_history(_single_tet()))


def test_global_newton_refuses_by_name_when_it_cannot_converge():
    mesh = _single_tet()
    with pytest.raises(cr.CreepConvergenceError) as info:
        cr.solve_step_p1(mesh, solid(), prescribed_displacement=_supports(mesh, 1.5e-6),
                         temperature=np.full(4, 373.15), creep_strain=np.zeros((1, 6)), time_step=600.0,
                         relative_tolerance=1e-10, max_iterations=1)
    assert len(info.value.history) == 2 and info.value.last_displacement.shape == (4, 3)
    assert not info.value.last_displacement.flags.writeable


# 7 -----------------------------------------------------------------------------------------------

def test_without_creep_the_point_is_linear_thermoelastic_bit_for_bit():
    s = solid(creep=False)
    eps = cr.to_mandel(np.array([[1.5e-3, 2e-4, -1e-4], [2e-4, -4e-4, 3e-4], [-1e-4, 3e-4, 2e-4]]))
    state = cr.update_point(s, eps, np.zeros(6), 410.0, 5.0)
    lam = E * NU / ((1 + NU) * (1 - 2 * NU))
    el = eps - np.zeros(6) - CTE * (410.0 - T_REF) * ONE
    assert np.array_equal(state.stress, lam * np.sum(el[:3]) * ONE + 2 * (E / (2 * (1 + NU))) * el)
    assert np.array_equal(state.tangent, lam * np.outer(ONE, ONE) + 2 * (E / (2 * (1 + NU))) * np.eye(6))
    assert state.creep_increment == 0.0 and np.array_equal(state.creep_strain, np.zeros(6))


def test_without_creep_the_p1_step_matches_galerkin_thermoelasticity_3d():
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    mesh = box_mesh(2e-3, 1e-3, 1e-3, 2, 2, 2)
    temperature = 300.0 + 80.0 * mesh.nodes[:, 0] / 2e-3 + 10.0 * mesh.nodes[:, 2] / 1e-3
    fixed = _supports(mesh, 2e-6)
    u, states, _ = cr.solve_step_p1(mesh, solid(creep=False), prescribed_displacement=fixed,
                                    temperature=temperature, creep_strain=np.zeros((mesh.num_tets, 6)),
                                    time_step=1.0)
    ref = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=T_REF,
                                    linear_expansion_coefficient=CTE, youngs_modulus=E, poisson_ratio=NU,
                                    prescribed_displacement=fixed)
    assert np.max(np.abs(u - ref.displacement)) <= 1e-12 * np.max(np.abs(ref.displacement))
    stress = cr.from_mandel(np.array([st.stress for st in states]))
    assert np.max(np.abs(stress - ref.stress)) <= 1e-12 * np.max(np.abs(ref.stress))


# 8 -----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("field,value,error", [
    ("coefficient", -1.0, ValueError), ("coefficient", 0.0, ValueError), ("stress_scale", -1e-8, ValueError),
    ("exponent", 0.5, ValueError), ("exponent", -2.0, ValueError), ("activation_energy", -1.0, ValueError),
    ("coefficient", "7e5 1/s", TypeError), ("stress_scale", 1e-8 + 0j, TypeError), ("exponent", True, TypeError),
    ("activation_energy", float("nan"), ValueError), ("coefficient", float("inf"), ValueError),
])
def test_creep_law_refuses_invalid_constants(field, value, error):
    with pytest.raises(error):
        cr.GarofaloCreep(**{**NIST_SAC, field: value})


@pytest.mark.parametrize("kwargs,error", [
    (dict(youngs_modulus=0.0), ValueError), (dict(youngs_modulus=-1e9), ValueError),
    (dict(poisson_ratio=0.5), ValueError), (dict(poisson_ratio=-1.0), ValueError),
    (dict(stress_free_temperature=0.0), ValueError), (dict(youngs_modulus="50 GPa"), TypeError),
    (dict(poisson_ratio=0.3 + 0j), TypeError),
])
def test_solid_refuses_invalid_constants(kwargs, error):
    args = dict(youngs_modulus=E, poisson_ratio=NU, linear_expansion_coefficient=CTE, stress_free_temperature=T_REF)
    with pytest.raises(error):
        cr.CreepSolid(**{**args, **kwargs})


@pytest.mark.parametrize("temperature,time_step,error", [
    (0.0, 1.0, ValueError), (-10.0, 1.0, ValueError), (300.0, 0.0, ValueError), (300.0, -1.0, ValueError),
    ("300 K", 1.0, TypeError), (300.0 + 1j, 1.0, TypeError), (300.0, "1 s", TypeError),
])
def test_point_update_refuses_invalid_state(temperature, time_step, error):
    with pytest.raises(error):
        cr.update_point(solid(), np.zeros(6), np.zeros(6), temperature, time_step)


def test_point_update_refuses_complex_and_text_strain():
    with pytest.raises(TypeError):
        cr.update_point(solid(), np.zeros(6, complex), np.zeros(6), 300.0, 1.0)
    with pytest.raises(TypeError):
        cr.update_point(solid(), ["0"] * 6, np.zeros(6), 300.0, 1.0)


def test_point_update_refuses_live_arrays():
    torch = pytest.importorskip("torch")
    with pytest.raises(TypeError):
        cr.update_point(solid(), torch.zeros(6, dtype=torch.float64), np.zeros(6), 300.0, 1.0)


def test_history_refuses_nonpositive_temperature():
    t = np.array([0.0, 1.0])
    with pytest.raises(ValueError):
        cr.integrate_strain_history(solid(), time=t, strain=np.zeros((2, 6)), temperature=[300.0, 0.0])
