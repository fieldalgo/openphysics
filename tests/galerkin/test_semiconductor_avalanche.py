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
import warnings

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


@pytest.mark.parametrize("points", [
    [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)],                                   # right
    [(0.0, 0.0), (1.0, 0.0), (-0.5, 0.8660254037844386)],                    # obtuse, 120 deg
    [(0.0, 0.0), (1.0, 0.0), (0.5, 0.01)],                                   # stretched, 100:1
], ids=["right", "obtuse", "stretched"])
def test_r1_the_current_vector_is_rebuilt_exactly_from_its_edge_components(points):
    """Amendment 2, R1: a constant current in 12 directions, given by its components along the three edges, comes
    back from the coupling-weighted fit to rounding."""
    p = np.array([points], dtype=float)
    geometry = dd.box_geometry(p[0], np.array([[0, 1, 2]]))
    fit = dd.current_fit(p, geometry.cot)[0]
    opposite = p[0][dd._B] - p[0][dd._A]
    tangent = opposite / np.hypot(opposite[:, 0], opposite[:, 1])[:, None]
    for angle in np.linspace(0.0, 2 * np.pi, 12, endpoint=False):
        J = 3.7 * np.array([np.cos(angle), np.sin(angle)])
        assert np.allclose(fit @ (tangent @ J), J, rtol=0, atol=1e-12 * 3.7)


def test_the_element_jacobian_matches_differences(monkeypatch):
    """M3 on a mesh whose junction runs along its diagonal (the field crosses every edge obliquely), off the state
    solved without ionisation (amendment 3: with F_c the coupled solve on this unresolved 75 nm mesh stops at its
    iteration limit). The comparison is the generation's own Jacobian against Richardson-extrapolated central
    differences (post hoc method: the plain difference's truncation, ~h^2, exceeded 1e-6 where only the generation
    acts); blocks below the differences' floor are left out."""
    seen = capture_problem(monkeypatch)
    L = 0.6e-6
    mesh = rectangle_mesh(L, L, 8, 8)
    solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0, intrinsic_carrier_concentration=1e16,
                          electron_mobility=0.14, hole_mobility=0.045, electron_lifetime=1e-7, hole_lifetime=1e-7,
                          donor_concentration=lambda x, y: np.where(x + y > L, 2e23, 0.0),
                          acceptor_concentration=lambda x, y: np.where(x + y > L, 0.0, 2e23),
                          ohmic_contacts={"left": [-6.0], "right": 0.0}, bias_step=1.0)
    problem, state = seen["problem"], seen["state"]
    from galerkin.semiconductor import _ionisation_elements
    problem.set_impact_ionisation(*_ionisation_elements(ION, mesh, problem.d.semi_elements))
    state.delta_n[problem.s] += 0.3 * np.sin(np.arange(problem.N))[problem.s]
    assert np.abs(problem.generation(state, problem.fluxes(state))).max() > 0
    blocks = R.generation_jacobian_check(problem, state)
    resolved = {k: v for k, v in blocks.items() if v is not None}
    assert len(resolved) >= 4
    for key, (error, scale) in resolved.items():
        assert error <= 1e-6 * scale, (key, error, scale)


# ---- A1 at one point on a coarse mesh (the default run) ---------------------------------------------------------

@pytest.mark.slow
def test_a1_one_point_on_a_coarse_mesh():
    """A1's bound at M = 2 on half the coarsest gate mesh (a smoke check; the gate itself is the slow test below)."""
    mesh = strip(0.5)
    volts = [TARGETS[2]]
    M = multiplication(solve(mesh, volts), solve(mesh, volts, impact_ionisation=ION))[0]
    assert abs(M / R.current_ratio(J, TARGETS[2])[0] - 1) < 1e-2


@pytest.mark.slow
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
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            on = solve(mesh, TARGETS.values(), impact_ionisation=ION)
        # the A1 meshes resolve the multiplication and keep their contacts neutral: neither check warns
        assert not [w for w in caught if "ohmic contact" in str(w.message) or "ionisation length" in str(w.message)]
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


@pytest.mark.slow
def test_injection_a_jacobian_without_dg_breaks_a4(monkeypatch):
    """One Newton call at the M = 2 point from the converged state without ionisation: without the generation's
    derivatives it takes more than A4's 3 times the iterations with them, or does not converge in its budget."""
    seen = capture_problem(monkeypatch)
    solve(strip(0.5), [TARGETS[2]], impact_ionisation=ION)
    problem, state = seen["problem"], seen["state"]
    ii, problem.ii = problem.ii, None
    assert problem._newton_orders(state)[0]
    problem.ii = ii
    start = state.copy()
    ok, with_dg, _ = problem._newton_orders(state)
    assert ok
    element = dd.Problem.element_ionisation

    def without_dg(self, state, f, jacobian=False):
        if not jacobian:
            return element(self, state, f)
        gen, derivatives = element(self, state, f, jacobian=True)
        return gen, {key: 0.0 * value for key, value in derivatives.items()}
    monkeypatch.setattr(dd.Problem, "element_ionisation", without_dg)
    ok, without_dg_count, _ = problem._newton_orders(start)
    assert not ok or without_dg_count > 3 * with_dg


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
    # the review's second finding: "past avalanche breakdown" only when the last estimate exceeds the limit
    import re
    import galerkin.semiconductor as sc
    estimate = float(re.search(r"multiplication estimate of ([0-9.e+-]+?)\.? ", words).group(1))
    assert estimate < sc.BREAKDOWN_MULTIPLICATION
    assert "Past avalanche breakdown" not in words and "so the cause is not avalanche breakdown" in words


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


# ---- amendment 2: a strip whose edges cross the field at 45 degrees (R2, R5) ---------------------------------------

DIAGONAL = replace(J, n_a=2e23, n_d=3e22, p_side=3e-6, n_side=3e-6)
DIAGONAL_TARGETS = {2: -22.4987, 5: -26.4589, 10: -27.5765, 20: -28.1084}   # R.bias_for on DIAGONAL, brentq
DIAGONAL_V_BR = -28.6245


def diagonal_multiplication(h, volts):
    mesh, junction = R.diagonal_strip(3e-6, h), 1e-6
    common = dict(relative_permittivity=11.7, temperature=J.temperature, intrinsic_carrier_concentration=J.ni,
                  electron_mobility=J.mu_n, hole_mobility=J.mu_p, electron_lifetime=J.tau, hole_lifetime=J.tau,
                  donor_concentration=lambda x, y: np.where(x > junction, DIAGONAL.n_d, 0.0),
                  acceptor_concentration=lambda x, y: np.where(x > junction, 0.0, DIAGONAL.n_a),
                  ohmic_contacts={"left": list(volts), "right": 0.0}, bias_step=1.0)
    return multiplication(solve_drift_diffusion(mesh, **common),
                          solve_drift_diffusion(mesh, impact_ionisation=ION, **common))


@pytest.mark.slow
def test_r2_the_45_degree_strip_against_the_1d_reference():
    """Amendment 2, R2: on the finest of h = 20, 10, 5 nm, M within 1e-2 at M = 2, 5, 10 and V_BR from the 1/M line
    at M = 5, 10, 20 within 1e-2 of the root."""
    volts = np.array(list(DIAGONAL_TARGETS.values()))
    reference = np.array([R.current_ratio(DIAGONAL, v)[0] for v in volts])
    errors = {}
    for h in (20e-9, 10e-9, 5e-9):
        M = diagonal_multiplication(h, volts)
        errors[h] = M / reference - 1
    print("R2", {h: np.round(e, 5).tolist() for h, e in errors.items()})
    assert np.abs(errors[5e-9][:3]).max() < 1e-2
    slope, intercept = np.polyfit(volts[1:], 1.0 / (reference[1:] * (1 + errors[5e-9][1:])), 1)
    assert abs(-intercept / slope / DIAGONAL_V_BR - 1) < 1e-2


@pytest.mark.slow
def test_r5_the_edge_field_fails_r2(monkeypatch):
    """Amendment 2, R5: the registered edge form (kept as an injection) on the same strip, 20 nm, misses M = 10 by
    far more than R2's bound."""
    monkeypatch.setattr(dd, "IONISATION_FORM", "edge")
    M = diagonal_multiplication(20e-9, [DIAGONAL_TARGETS[10]])[0]
    assert abs(M / R.current_ratio(DIAGONAL, DIAGONAL_TARGETS[10])[0] - 1) > 0.5


# ---- amendment 2: the review's items 3 and 4 (registered before code) ----------------------------------------------

def test_a_contact_on_a_depleted_layer_warns(recwarn):
    """Reach-through: the cathode on a 1 um n layer that the field depletes, with 100 nm cells there; the elements
    left out next to the contact hold alpha h above 1e-2, so the sweep warns (the multiplication there is lost)."""
    mesh = layered_rectangle_mesh([0.5e-6, 1.5e-6], 1e-7, [50, 10], 1, region_names=["p", "n"])
    sweep = solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=J.temperature,
                                  intrinsic_carrier_concentration=J.ni, electron_mobility=J.mu_n, hole_mobility=J.mu_p,
                                  donor_concentration={"p": 0.0, "n": J.n_d}, acceptor_concentration={"p": J.n_a, "n": 0},
                                  electron_lifetime=J.tau, hole_lifetime=J.tau, ohmic_contacts={"left": [-30.0], "right": 0},
                                  bias_step=1.0, impact_ionisation=ION)
    assert sweep[0].solver["contact_ionisation"] > 1e-2
    words = [str(w.message) for w in recwarn if "next to an ohmic contact" in str(w.message)]
    assert len(words) == 1 and "reach-through" in words[0]


def test_cells_coarser_than_the_ionisation_length_warn(recwarn):
    """250 nm cells across the high-field region: fewer than 5 cells across 1 / alpha at the peak, so it warns."""
    sweep = solve(strip(0.04), [TARGETS[10]], impact_ionisation=ION)
    assert sweep[0].solver["ionisation_cells"] < 5
    assert len([w for w in recwarn if "cells across the ionisation length" in str(w.message)]) == 1


# ---- amendment 3: the field component along each carrier's current (registered before code) ------------------------

TRANSISTOR = dict(relative_permittivity={"oxide": 3.9, "si": 11.7}, temperature=300.0,
                  intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
                  electron_lifetime=1e-7, hole_lifetime=1e-7, insulator_regions=["oxide"],
                  work_function_difference={"gate": -0.4}, bias_step=0.1)


def transistor(gate, **kwargs):
    """The review's n-MOS (1 um channel, 5 nm oxide, body 1e23, n+ 1e25, gate -0.4 V from midgap) at 50 mV drain:
    (mesh, the sweep, the captured problem and state of its last point)."""
    import galerkin.semiconductor as sc
    mesh, nplus = R.transistor_mesh()
    seen, real = {}, sc._result

    def grab(problem, state, volts, iterations, norms):
        seen["problem"], seen["state"] = problem, state.copy()
        return real(problem, state, volts, iterations, norms)
    sc._result = grab
    try:
        sweep = solve_drift_diffusion(
            mesh, donor_concentration=lambda x, y: np.where(nplus(x, y), 1e25, 0.0),
            acceptor_concentration=lambda x, y: np.where(nplus(x, y), 0.0, 1e23),
            ohmic_contacts={"source": 0.0, "drain": [0.05], "body": 0.0}, gate_contacts={"gate": gate},
            **TRANSISTOR, **kwargs)
    finally:
        sc._result = real
    return mesh, sweep, seen["problem"], seen["state"]


def ionisation_on_the_state(mesh, problem, state):
    """Amendment 3, change 1: e int G over the drain current from the converged state without ionisation (the
    generation computed there, not fed back)."""
    from galerkin.semiconductor import _ionisation_elements
    problem.set_impact_ionisation(*_ionisation_elements(ION, mesh, problem.d.semi_elements))
    drain = problem.contact_currents(state)[0]
    return problem.avalanche_current(state), drain


@pytest.mark.slow
@pytest.mark.parametrize("gate", [1.0, 2.0, 3.0])
def test_m1_a_channel_at_50_mv_generates_nothing_and_m4_the_whole_field_does(gate, monkeypatch):
    """M1: e int G / I_D below 1e-3 at 50 mV drain, from the coupled run and from the state without ionisation
    (measured 4.3e-7, 2.5e-7, 2.2e-6 at 1, 2, 3 V). M4: amendment 2's |E| form on the same state must fail M1
    (measured 2.05, 7.80, 12.3)."""
    mesh, off, problem, state = transistor(gate)
    drain = abs(off.results[-1].inward_current_per_depth["drain"])
    on = transistor(gate, impact_ionisation=ION)[1].results[-1]
    assert abs(on.solver["avalanche_current_per_depth"]) / abs(on.inward_current_per_depth["drain"]) < 1e-3
    assert abs(ionisation_on_the_state(mesh, problem, state)[0]) / drain < 1e-3
    monkeypatch.setattr(dd, "IONISATION_DRIVE", "magnitude")
    assert abs(problem.avalanche_current(state)) / drain > 1e-3


@pytest.mark.slow
def test_m3_the_generation_jacobian_on_the_transistor():
    """M3 on the transistor at 2 V gate (the comparison: generation_jacobian_check). The psi columns and the electron
    blocks within 1e-6; the hole blocks are registered, not met (1.2e-15 against differences of 2.6e-18, where the
    hole current nearly vanishes; see the page)."""
    mesh, _off, problem, state = transistor(2.0)
    ionisation_on_the_state(mesh, problem, state)
    # h = 2.5e-7: at 1e-6 the extrapolated difference's own truncation (falling as h^4: 4.1e-10, 1.3e-12, 5.5e-15 at
    # 4e-6, 1e-6, 2.5e-7) is 1.1e-6 of the electron block, the limit itself
    blocks = R.generation_jacobian_check(problem, state, h=2.5e-7)
    for key in ((1, 0), (2, 0), (1, 1), (2, 1)):
        error, scale = blocks[key]
        assert error <= 1e-6 * scale, (key, error, scale)


@pytest.mark.slow
def test_m6_a_gate_at_flat_band_leaves_the_junction_alone():
    """M6 (change 3): A1's strip at its finest level with a 10 nm oxide on top and a gate over the far n region at
    flat band: M at A1's targets within 1e-4 of the same mesh without the gate (measured 8.1e-14); F_c does not vanish
    there (M up to 8). The oxide itself changes M from A1's strip (1.85 against 2.00 at the M = 2 target): it carries
    displacement along the strip beside the silicon."""
    from galerkin.mesh import Mesh
    x = np.unique(strip(LEVELS[-1]).nodes[:, 0])
    y = np.array([0.0, 1e-7, 1.1e-7])
    X, Y = np.meshgrid(x, y, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    idx = np.arange(len(nodes)).reshape(len(y), len(x))
    a, b, c, d = idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel(), idx[1:, :-1].ravel()
    tri = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    cx, cy = nodes[tri].mean(axis=1).T
    regions = np.where(cy > 1e-7, 3, np.where(cx < 0.5e-6, 0, np.where(cx < 5e-6, 1, 2)))
    Xn, Yn = nodes.T
    tags = {"left": np.flatnonzero((Xn == 0) & (Yn <= 1e-7)), "right": np.flatnonzero((Xn == x[-1]) & (Yn <= 1e-7)),
            "gate": np.flatnonzero((Yn == y[-1]) & (Xn >= 10e-6))}
    mesh = Mesh(nodes, tri, tags, regions=regions, region_names=["p", "near", "far", "oxide"])
    flat = R.thermal_voltage(J) * np.arcsinh(J.n_d / (2 * J.ni))
    volts = list(TARGETS.values())
    common = dict(relative_permittivity={"p": 11.7, "near": 11.7, "far": 11.7, "oxide": 3.9}, temperature=J.temperature,
                  intrinsic_carrier_concentration=J.ni, electron_mobility=J.mu_n, hole_mobility=J.mu_p,
                  donor_concentration={"p": 0.0, "near": J.n_d, "far": J.n_d},
                  acceptor_concentration={"p": J.n_a, "near": 0.0, "far": 0.0}, electron_lifetime=J.tau,
                  hole_lifetime=J.tau, insulator_regions=["oxide"], bias_step=1.0,
                  ohmic_contacts={"left": volts, "right": 0.0})
    M = []
    for gates in ({}, {"gate_contacts": {"gate": flat}, "work_function_difference": {"gate": 0.0}}):
        M.append(multiplication(solve_drift_diffusion(mesh, **common, **gates),
                                solve_drift_diffusion(mesh, impact_ionisation=ION, **common, **gates)))
    assert np.abs(M[1] / M[0] - 1).max() <= 1e-4 and M[0][-1] > 5
