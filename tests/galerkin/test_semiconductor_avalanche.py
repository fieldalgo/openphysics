# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor's impact ionisation (Chynoweth's local model) against an independent p+n reference.

Registration d1e7f6ba... Changes after it, all post hoc:
- the reference's M(x) (its amendment 1: the registered form had the exponent's orientation reversed);
- its field solve at tol 1e-6 (1e-8 and below reach solve_bvp's node limit; 1e-4 and 1e-6 agree to 1e-6 in the
  ionisation integral);
- the diffusion share of I_0 is about 1e-5, not the registered estimate of 2 % (kept in the reference);
- no generation on edges that touch an ohmic contact;
- each Newton call converges without ionisation first and goes on with it from there.

The coefficients are test inputs: van Overstraeten and de Man (1970), silicon, the holes' low-field range (the
largest field here, about 4e7 V/m, sits at that range's upper end).
"""
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid

import galerkin._drift_diffusion as dd
import semiconductor_avalanche_cases as R
from galerkin.mesh import layered_rectangle_mesh, rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion

J = R.Junction()
ION = dict(zip(("electron_a", "electron_b", "hole_a", "hole_b"), J.coefficients))
# R.bias_for (brentq, xtol 1e-6 V), rounded to 0.1 mV; R.breakdown_voltage likewise
TARGETS = {1.1: -27.5424, 2: -43.1612, 5: -48.7895, 10: -50.3038, 20: -51.0138}
V_BR = -51.6962
LEVELS = (1, 2, 4)


def strip(scale):
    """One row of cells: 0.5 um of p+ (1 nm cells at scale 1), 4.5 um of n near the junction, 20.5 um beyond."""
    cells = [int(500 * scale), int(400 * scale), int(160 * scale)]
    return layered_rectangle_mesh([0.5e-6, 4.5e-6, 20.5e-6], 1e-7, cells, 1, region_names=["p", "near", "far"])


def solve(mesh, volts, **kwargs):
    return solve_drift_diffusion(
        mesh, relative_permittivity=11.7, temperature=J.temperature, intrinsic_carrier_concentration=J.ni,
        electron_mobility=J.mu_n, hole_mobility=J.mu_p, donor_concentration={"p": 0.0, "near": J.n_d, "far": J.n_d},
        acceptor_concentration={"p": J.n_a, "near": 0.0, "far": 0.0}, electron_lifetime=J.tau, hole_lifetime=J.tau,
        ohmic_contacts={"left": list(volts), "right": 0.0}, bias_step=1.0, **kwargs)


def multiplication(off, on):
    return np.array([b.inward_current_per_depth["left"] / a.inward_current_per_depth["left"] for a, b in zip(off, on)])


# ---- the reference ----------------------------------------------------------------------------------------------

def test_reference_equal_coefficients_give_one_over_one_minus_alpha_w():
    a, b = 1e6, 1e8
    j = replace(J, coefficients=(a, b, a, b))
    x = np.linspace(0.0, 2e-6, 2001)
    E = np.full_like(x, 3e7)
    alpha = a * np.exp(-b / 3e7)
    M, integral = R.multiplication(j, x, E)
    assert np.allclose(M, 1.0 / (1.0 - alpha * 2e-6), rtol=1e-12)
    assert integral == pytest.approx(alpha * 2e-6, rel=1e-12)


def test_reference_without_holes_multiplies_electrons_by_the_integral_ahead():
    """alpha_p = 0: a pair born at x gives exp(int_x^W alpha_n) (electrons move to +x), so M(0) = e^int, M(W) = 1."""
    j = replace(J, coefficients=(J.coefficients[0], J.coefficients[1], 0.0, 1.0))
    x = np.linspace(0.0, 2e-6, 4001)
    E = 2e7 + 1e13 * x                                  # not symmetric, so the orientation shows
    M, _ = R.multiplication(j, x, E)
    an = R.alphas(j, E)[0]
    ahead = cumulative_trapezoid(an[::-1], x[::-1], initial=0.0)[::-1]
    assert np.allclose(M, np.exp(-ahead), rtol=1e-12)
    assert M[-1] == pytest.approx(1.0, abs=1e-12) and M[0] > 1.5


def test_reference_breakdown_is_where_the_ionisation_integral_reaches_one():
    x, _, E = R.field(J, V_BR)
    an, ap = R.alphas(J, E)
    phi = cumulative_trapezoid(an - ap, x, initial=0.0)
    assert np.trapezoid(an * np.exp(-phi), x) == pytest.approx(1.0, abs=1e-4)     # Sze's form
    assert R.ionisation_integral(J, V_BR) == pytest.approx(1.0, abs=1e-4)


# ---- inputs -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("table, error, pattern", [
    ([1.0], TypeError, "must map"),
    ({k: v for k, v in ION.items() if k != "hole_b"}, ValueError, r"missing \['hole_b'\]"),
    ({**ION, "electron_c": 1.0}, ValueError, r"unknown \['electron_c'\]"),
    ({**ION, "hole_a": -1.0}, ValueError, "hole_a"),
    ({**ION, "electron_b": 0.0}, ValueError, "electron_b"),
])
def test_coefficient_tables_are_refused_without_defaults(table, error, pattern):
    with pytest.raises(error, match=pattern):
        solve_drift_diffusion(rectangle_mesh(1e-6, 0.5e-6, 4, 2), relative_permittivity=11.7, temperature=300.0,
                              intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
                              donor_concentration=1e22, ohmic_contacts={"left": 0.0, "right": 0.0},
                              impact_ionisation=table)


def test_ionisation_derivatives_match_differences():
    """The edge generation's derivatives in Delta, g and h, away from the kinks (a flux or Delta of 0), with sides
    that differ (alpha is their mean; a = 0 on one side is a region without ionisation)."""
    rng = np.random.default_rng(3)
    problem = dd.Problem.__new__(dd.Problem)
    problem.vt = 0.025852
    m = 64

    def two(a, b):
        return np.array([np.full(m, a), np.where(np.arange(m) % 3 == 0, 0.0, b)])
    problem.ii = dict(a_n=two(7e7, 5e7), b_n=two(1.2e8, 1.0e8), a_p=two(1.6e8, 1e8), b_p=two(2e8, 1.5e8),
                      length=rng.uniform(1e-9, 2e-8, m), live=np.ones(m, bool))
    problem.ii["b_n"][1][problem.ii["b_n"][1] == 0] = 1.0
    problem.ii["b_p"][1][problem.ii["b_p"][1] == 0] = 1.0
    f = dict(delta=rng.choice([-1, 1], m) * rng.uniform(0.5, 30, m), g=rng.normal(size=m), h=rng.normal(size=m))
    k = problem.ionisation(f)
    assert np.count_nonzero(k["G"]) > m // 4
    for name, key in (("delta", "dG_ddelta"), ("g", "dG_dg"), ("h", "dG_dh")):
        step = 1e-6 * np.abs(f[name])
        up, down = dict(f), dict(f)
        up[name], down[name] = f[name] + step, f[name] - step
        numeric = (problem.ionisation(up)["G"] - problem.ionisation(down)["G"]) / (2 * step)
        assert np.allclose(k[key], numeric, rtol=1e-6, atol=1e-12 * np.abs(numeric).max()), name


def test_zero_coefficients_give_the_current_without_ionisation():
    """a = 0 everywhere: no generation, so the converged state and the current are those without ionisation."""
    mesh = layered_rectangle_mesh([0.05e-6, 0.45e-6, 1.0e-6], 1e-7, [50, 80, 20], 1, region_names=["p", "near", "far"])
    off = solve(mesh, [-5.0])[0]
    none = {**ION, "electron_a": 0.0, "hole_a": 0.0}
    on = solve(mesh, [-5.0], impact_ionisation=none)[0]
    assert on.inward_current_per_depth["left"] == pytest.approx(off.inward_current_per_depth["left"], rel=1e-12)
    assert np.allclose(on.electric_potential, off.electric_potential, rtol=0, atol=1e-12)   # V (a Newton step more)


def test_region_tables_need_every_semiconductor_region():
    mesh = layered_rectangle_mesh([0.05e-6, 0.45e-6], 1e-7, [5, 5], 1, region_names=["p", "n"])
    for table, pattern in (({**ION, "hole_b": {"p": 1e8}}, r"no value for region\(s\) \['n'\]"),
                           ({**ION, "hole_b": {"p": 1e8, "n": 1e8, "x": 1e8}}, r"unknown region")):
        with pytest.raises(ValueError, match=pattern):
            solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0,
                                  intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
                                  donor_concentration={"p": 0.0, "n": 1e22}, acceptor_concentration={"p": 1e24, "n": 0},
                                  ohmic_contacts={"left": 0.0, "right": 0.0}, impact_ionisation=table)


# ---- A1 at one point on a coarse mesh (the default run) ---------------------------------------------------------

def test_a1_one_point_on_a_coarse_mesh():
    """A1's bound at M = 2 on half the coarsest gate mesh (a smoke check; the gate itself is the slow test below)."""
    mesh = strip(0.5)
    volts = [TARGETS[2]]
    M = multiplication(solve(mesh, volts), solve(mesh, volts, impact_ionisation=ION))[0]
    assert abs(M / R.current_ratio(J, TARGETS[2])[0] - 1) < 1e-2


def test_injection_electron_coefficients_for_holes_fail_a1():
    """With the electrons' coefficients for holes too, V_BR moves to -40.35 V, so A1's M = 10 point is past it (the
    ramp stops there: reported). Below it, at -35 V, the error is far above A1's bound."""
    mesh = strip(0.2)
    swapped = {**ION, "hole_a": ION["electron_a"], "hole_b": ION["electron_b"]}
    M = multiplication(solve(mesh, [-35.0]), solve(mesh, [-35.0], impact_ionisation=swapped))[0]
    assert abs(M / R.current_ratio(J, -35.0)[0] - 1) > 0.5


# ---- A1, A2, A4 on three meshes ---------------------------------------------------------------------------------

_SWEEPS = {}


def sweep(level):
    """(I/I_0 at TARGETS, Newton iterations per point off and on) on the strip at ``level``, computed once."""
    if level not in _SWEEPS:
        mesh = strip(level)
        off = solve(mesh, TARGETS.values())
        on = solve(mesh, TARGETS.values(), impact_ionisation=ION)
        _SWEEPS[level] = (multiplication(off, on), np.array([r.solver["iterations"] for r in off]),
                          np.array([r.solver["iterations"] for r in on]),
                          np.array([r.solver["multiplication_estimate"] for r in on]))
    return _SWEEPS[level]


@pytest.fixture(scope="module")
def reference():
    return np.array([R.current_ratio(J, v)[0] for v in TARGETS.values()])


@pytest.mark.slow
@pytest.mark.parametrize("level", LEVELS)
def test_a1_multiplication_and_a4_iterations(level, reference):
    """A1: within 1e-2 of the reference on the finest mesh, falling with the mesh (from M = 2 up; at M = 1.1 every
    level is below 1e-4). A4: the sweep to M = 10 takes at most 3 times the iterations without ionisation."""
    M, off, on, estimate = sweep(level)
    errors = np.abs(M / reference - 1)
    assert on[:4].sum() <= 3 * off[:4].sum()
    assert np.all(np.abs(estimate / M - 1) < 1e-3)              # post hoc: measured at most 7e-5
    if level == LEVELS[-1]:
        assert errors.max() < 1e-2
        coarser = [np.abs(sweep(lv)[0] / reference - 1) for lv in LEVELS[:-1]]
        assert np.all(coarser[0][1:] > coarser[1][1:]) and np.all(coarser[1][1:] > errors[1:])
        assert max(c[0] for c in coarser) < 1e-4 and errors[0] < 1e-4


@pytest.mark.slow
def test_a2_breakdown_voltage_from_a_line_in_one_over_m(reference):
    """A2: 1/M at the M = 5, 10, 20 biases fitted by a line and taken to 0, within 1e-2 of the root on the finest
    mesh. The same fit on the reference's M shows the fit's own error (about 1.5e-3)."""
    volts = np.array(list(TARGETS.values()))[2:]
    M = sweep(LEVELS[-1])[0][2:]

    def zero(m):
        slope, intercept = np.polyfit(volts, 1.0 / m, 1)
        return -intercept / slope

    assert abs(zero(M) / V_BR - 1) < 1e-2
    assert abs(zero(reference[2:]) / V_BR - 1) < 2e-3
    assert abs(zero(M) / zero(reference[2:]) - 1) < 1e-4


@pytest.mark.slow
def test_held_out_edge_injection_multiplies_by_m_n(monkeypatch):
    """Held out (reported, not gated): a generation G_0 added here on the p+ nodes within 10 nm of the junction,
    whose electrons cross the whole depleted region, so the added current is multiplied by M(0) = M_n. Measured on
    the coarsest mesh: -4.0e-4, -1.2e-3, -2.5e-3 at M = 2, 5, 10 (on twice the mesh: -2.7e-4, -6.6e-4, -1.3e-3)."""
    mesh = strip(1)
    x = mesh.nodes[:, 0]
    band = (x > 0.49e-6) & (x < 0.4995e-6)
    volts = [TARGETS[2], TARGETS[5], TARGETS[10]]
    plain = dd.recombination

    def with_source(device, n, p, ni, excess=None):
        r, dr_n, dr_p = plain(device, n, p, ni, excess=excess)
        return r - 1e28 * band[device.pieces["node"]], dr_n, dr_p

    base = [solve(mesh, volts), solve(mesh, volts, impact_ionisation=ION)]
    monkeypatch.setattr(dd, "recombination", with_source)
    lit = [solve(mesh, volts), solve(mesh, volts, impact_ionisation=ION)]
    for k, v in enumerate(volts):
        added = [lit[i][k].inward_current_per_depth["left"] - base[i][k].inward_current_per_depth["left"]
                 for i in (0, 1)]
        xr, _, E = R.field(J, v)
        m_n = R.multiplication(J, xr, E)[0][0]
        assert abs(added[1] / added[0] / m_n - 1) < 1e-2


def capture_problem(monkeypatch):
    """The engine's problem and state at each _result call (the last one: the last point solved)."""
    import galerkin.semiconductor as sc
    seen, real = {}, sc._result

    def grab(problem, state, volts, iterations, norms):
        seen["problem"], seen["state"] = problem, state.copy()
        return real(problem, state, volts, iterations, norms)
    monkeypatch.setattr(sc, "_result", grab)
    return seen


def test_injection_a_jacobian_without_dg_breaks_a4(monkeypatch):
    """One Newton call at the M = 2 point from the converged state without ionisation: without the generation's
    derivatives it takes more than A4's 3 times the iterations with them (measured 47 against 13), or does not
    converge in its budget (as at M = 5)."""
    seen = capture_problem(monkeypatch)
    solve(strip(0.5), [TARGETS[2]], impact_ionisation=ION)
    problem, state = seen["problem"], seen["state"]
    ii, problem.ii = problem.ii, None
    assert problem._newton_orders(state)[0]
    problem.ii = ii
    start = state.copy()
    ok, with_dg, _ = problem._newton_orders(state)
    assert ok
    ionisation = dd.Problem.ionisation
    monkeypatch.setattr(dd.Problem, "ionisation",
                        lambda self, f: {**ionisation(self, f), "dG_ddelta": 0.0, "dG_dg": 0.0, "dG_dh": 0.0})
    ok, without_dg, _ = problem._newton_orders(start)
    assert not ok or without_dg > 3 * with_dg


# ---- the result's fields, the iteration limit, the breakdown warning (post hoc, registered before they ran) -----

def test_the_result_reports_the_estimate_and_the_phases():
    off, on = solve(strip(0.2), [TARGETS[1.1]]), solve(strip(0.2), [TARGETS[1.1]], impact_ionisation=ION)
    info = on[0].solver
    M = multiplication(off, on)[0]
    assert abs(info["multiplication_estimate"] / M - 1) < 1e-3
    assert info["avalanche_current_per_depth"] > 0 and sum(info["ionisation_phase_iterations"]) <= info["iterations"]
    assert np.isnan(on.equilibrium.solver["multiplication_estimate"])          # no current above its rounding
    assert "multiplication_estimate" not in off[0].solver                      # off: today's keys


@pytest.mark.parametrize("value, error", [(0, ValueError), (2.5, TypeError), (True, TypeError), ("100", TypeError)])
def test_iteration_limit_is_a_positive_integer_and_needs_ionisation(value, error):
    with pytest.raises(error, match="iteration_limit"):
        solve(strip(0.1), [-1.0], impact_ionisation=ION, iteration_limit=value)
    with pytest.raises(ValueError, match="with impact_ionisation only"):
        solve(strip(0.1), [-1.0], iteration_limit=100)


def test_the_iteration_limit_returns_the_points_solved_so_far():
    """The limit is the first point's own count on this machine (no count is fixed across kernels); the second point,
    29 V further, needs more (measured 465 against about three times that)."""
    first = solve(strip(0.2), [-1.0], impact_ionisation=ION)[0].solver["iterations"]
    with pytest.raises(dd.DriftDiffusionIterationLimitError) as caught:
        solve(strip(0.2), [-1.0, -30.0], impact_ionisation=ION, iteration_limit=first)
    words = str(caught.value)
    assert "bias point 2 of 2" in words and f"used more than {first} Newton iterations" in words
    assert len(caught.value.points) == 2 and caught.value.points[1].electrode_potential["left"] == -1.0


def test_a_ramp_that_fails_with_ionisation_names_it_and_the_estimate(monkeypatch):
    import galerkin.semiconductor as sc
    ramp, budget = sc._ramp, dd.NEWTON_ITERATIONS

    def one_iteration_to_point_two(problem, state, start, target, method, step, index, count, predictor):
        monkeypatch.setattr(dd, "NEWTON_ITERATIONS", 1 if index == 1 else budget)
        return ramp(problem, state, start, target, method, step, index, count, predictor)
    monkeypatch.setattr(sc, "_ramp", one_iteration_to_point_two)
    with pytest.raises(dd.DriftDiffusionConvergenceError, match="Impact ionisation is on: the last converged state "
                                                                "has a multiplication estimate of"):
        solve(strip(0.2), [-1.0, -10.0], impact_ionisation=ION)


def test_the_breakdown_warning_is_once_per_sweep_and_names_the_points(monkeypatch):
    """The warning's text and count, with the limit lowered so that a cheap sweep passes it (the registered
    predictions at 1e3 are the slow tests below)."""
    import galerkin.semiconductor as sc
    mesh, volts = strip(0.2), [-10.0, -20.0, -30.0]                 # estimates 1.0013, 1.026, 1.141
    monkeypatch.setattr(sc, "BREAKDOWN_MULTIPLICATION", 1.01)
    with pytest.warns(RuntimeWarning, match="is past avalanche breakdown") as caught:
        solve(mesh, volts, impact_ionisation=ION)
    words = [str(w.message) for w in caught if "avalanche" in str(w.message)]
    assert len(words) == 1
    assert words[0].startswith("bias point 2 of 3") and "(2 point(s) in all)" in words[0]
    assert "the last point below it is bias point 1" in words[0] and "series resistance and space charge" in words[0]


@pytest.mark.slow
def test_p3_the_default_limit_stops_past_breakdown_with_the_points_before():
    """Prediction P3 (registered before it ran): -52 V with the default limit."""
    with pytest.raises(dd.DriftDiffusionIterationLimitError) as caught:
        solve(strip(1), list(TARGETS.values()) + [-52.0], impact_ionisation=ION)
    assert "bias point 6 of 6" in str(caught.value) and len(caught.value.points) == 6


@pytest.mark.slow
def test_p4_swapped_coefficients_stop_before_m2_naming_the_estimate():
    """Prediction P4' (registered before it ran, after the fix of the rerun): the convergence error, not the
    limit's, near the swapped root (-40.348 V), with a last estimate of at least 100 (measured 5,275)."""
    swapped = {**ION, "hole_a": ION["electron_a"], "hole_b": ION["electron_b"]}
    with pytest.raises(dd.DriftDiffusionConvergenceError) as caught:
        solve(strip(1), [TARGETS[2]], impact_ionisation=swapped)
    assert not isinstance(caught.value, dd.DriftDiffusionIterationLimitError)
    words = str(caught.value)
    estimate = float(words.split("multiplication estimate of ")[1].split(";")[0])
    assert "-40.34" in words and estimate >= 100


@pytest.mark.slow
def test_contact_edges_halving_the_first_cell_moves_m_by_under_1e_3():
    """Edges at ohmic contacts add no generation (a model choice, post hoc): with the first cell at both contacts
    halved, M at the M = 2, 5, 10 biases moves by under 1e-3 (measured at most 2.5e-6)."""
    mesh = layered_rectangle_mesh([0.5e-9, 1e-9, 0.5e-6, 4.5e-6, 20.4e-6, 20.45e-6, 20.5e-6], 1e-7,
                                  [1, 1, 499, 400, 159, 1, 1], 1, region_names=["p1", "p2", "p", "near", "far", "f2", "f3"])
    p_side = {"p1", "p2", "p"}
    names = ["p1", "p2", "p", "near", "far", "f2", "f3"]
    common = dict(relative_permittivity=11.7, temperature=J.temperature, intrinsic_carrier_concentration=J.ni,
                  electron_mobility=J.mu_n, hole_mobility=J.mu_p,
                  donor_concentration={r: 0.0 if r in p_side else J.n_d for r in names},
                  acceptor_concentration={r: J.n_a if r in p_side else 0.0 for r in names},
                  electron_lifetime=J.tau, hole_lifetime=J.tau, bias_step=1.0)
    volts = [TARGETS[2], TARGETS[5], TARGETS[10]]
    halved = multiplication(solve_drift_diffusion(mesh, ohmic_contacts={"left": volts, "right": 0.0}, **common),
                            solve_drift_diffusion(mesh, ohmic_contacts={"left": volts, "right": 0.0},
                                                  impact_ionisation=ION, **common))
    plain = multiplication(solve(strip(1), volts), solve(strip(1), volts, impact_ionisation=ION))
    assert np.all(np.abs(halved / plain - 1) < 1e-3)


# ---- held out: a graded junction (registered before it ran) ----------------------------------------------------

G = R.GradedJunction()
GRADED_TARGETS = {2: -44.1576, 5: -49.9699, 10: -51.5377, 20: -52.2734}   # R.graded_current_ratio, brentq
GRADED_V_BR = -52.9809


@pytest.mark.slow
@pytest.mark.parametrize("level", LEVELS)
def test_held_out_graded_junction(level):
    """A Gaussian p+ diffusion (1e25 m^-3, 0.1 um) into 1e22 m^-3: M within 1e-2 of the reference at M = 2, 5, 10
    on the finest mesh (20 reported), and V_BR from the 1/M line at M = 5, 10, 20 within 1e-2 of the root."""
    common = dict(relative_permittivity=11.7, temperature=G.temperature, intrinsic_carrier_concentration=G.ni,
                  electron_mobility=G.mu_n, hole_mobility=G.mu_p, electron_lifetime=G.tau, hole_lifetime=G.tau,
                  donor_concentration=lambda x, y: np.full_like(x, G.n_d),
                  acceptor_concentration=lambda x, y: G.n_a * np.exp(-(x / G.spread) ** 2),
                  ohmic_contacts={"left": list(GRADED_TARGETS.values()), "right": 0.0}, bias_step=1.0)
    mesh = strip(level)
    M = multiplication(solve_drift_diffusion(mesh, **common),
                       solve_drift_diffusion(mesh, impact_ionisation=ION, **common))
    errors = np.abs(M / np.array(list(GRADED_TARGETS)) - 1)
    volts = np.array(list(GRADED_TARGETS.values()))[1:]
    slope, intercept = np.polyfit(volts, 1.0 / M[1:], 1)
    if level == LEVELS[-1]:
        assert errors[:3].max() < 1e-2
        assert abs(-intercept / slope / GRADED_V_BR - 1) < 1e-2
