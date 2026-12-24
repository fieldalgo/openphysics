# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor's Newton solve: the symmetric elimination order and its fallbacks.

Gates of the registration "strong inversion by elimination order" (sha256 d634306f...): Q1 strong inversion on a
graded MOS strip, Q6 today's order fails Q1, Q7 the fallbacks; Q4 other regimes against today's order. Material
numbers are test inputs ("silicon-like").
"""
import numpy as np
import pytest

import galerkin._drift_diffusion as dd
from galerkin import semiconductor as sc
from galerkin.mesh import layered_rectangle_mesh
from test_semiconductor import mos_surface_potential_exact

T = 300.0
SILICON_LIKE = dict(relative_permittivity=11.7, temperature=T, electron_mobility=0.14, hole_mobility=0.045,
                    intrinsic_carrier_concentration=1e16)
G10 = [(3.9, 0.0), (3.9, -0.9), (11.7, 0.0), (11.7, -0.9)]


def graded_mos(level, gates, phi_ms, eps_oxide):
    """G10's strip with a graded 10 nm silicon layer at the interface: h = 0.08 / level nm there."""
    mesh = layered_rectangle_mesh([10e-9, 20e-9, 210e-9, 1010e-9], 1e-8,
                                  [10 * level, 125 * level, 95 * level, 50 * level], 1,
                                  region_names=["oxide", "interface", "near", "far"])
    sweep = sc.solve_drift_diffusion(
        mesh, relative_permittivity={"oxide": eps_oxide, "interface": 11.7, "near": 11.7, "far": 11.7},
        temperature=T, intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
        acceptor_concentration=1e23, electron_lifetime=1e-7, hole_lifetime=1e-7, insulator_regions=["oxide"],
        ohmic_contacts={"right": 0.0}, gate_contacts={"left": gates}, work_function_difference={"left": phi_ms})
    interface = np.isclose(mesh.nodes[:, 0], 10e-9, rtol=0, atol=1e-15)
    return sweep, interface


def todays_order(monkeypatch):
    """Every Newton call with SciPy's default order and partial pivoting only (the solve before this change)."""
    run = dd.Problem._newton
    monkeypatch.setattr(dd.Problem, "newton", lambda self, state: run(self, state, "default"))


def pn_strip(volts):
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    return sc.solve_drift_diffusion(mesh, donor_concentration={"p": 0.0, "n": 1e23},
                                    acceptor_concentration={"p": 1e23, "n": 0.0}, electron_lifetime=1e-7,
                                    hole_lifetime=1e-7, ohmic_contacts={"left": volts, "right": 0.0},
                                    bias_step=0.05, **SILICON_LIKE)


def identical(a, b):
    return all(x.inward_current_per_depth == y.inward_current_per_depth
               and np.array_equal(x.electric_potential, y.electric_potential) for x, y in zip(a, b))


@pytest.mark.slow
@pytest.mark.parametrize("eps_oxide, phi_ms", G10)
def test_q1_strong_inversion_on_a_graded_mesh(eps_oxide, phi_ms):
    """Gates 1 and 2 V on levels 1, 2, 4: the surface potential within 1e-3 V of the first integral on the finest
    level, falling, every point ended by the 1e-10 rule (measured: <= 8e-5 V on the finest level)."""
    errors = []
    for level in (1, 2, 4):
        sweep, interface = graded_mos(level, [1.0, 2.0], phi_ms, eps_oxide)
        errors.append([abs(r.electric_potential[interface].mean() - mos_surface_potential_exact(g, phi_ms, eps_oxide))
                       for g, r in zip((1.0, 2.0), sweep)])
        assert not any(r.solver["rounding_floor"] for r in sweep)
    errors = np.array(errors)
    assert np.all(np.diff(errors, axis=0) < 0), errors
    assert np.all(errors[-1] <= 1e-3), errors


def test_q6_todays_order_stops_before_strong_inversion(monkeypatch):
    """3.9 / 0 on the graded level 1: today's order stops near 0.96 V."""
    todays_order(monkeypatch)
    with pytest.raises(sc.DriftDiffusionConvergenceError):
        graded_mos(1, [2.0], 0.0, 3.9)


def test_q7_a_newton_call_that_stops_early_with_the_new_order_is_rerun_with_todays(monkeypatch):
    """Amendment 1 (post hoc): a call that stops early (here every new-order solve refused as singular) is rerun
    with today's solve, the answer equals today's double for double, and the result counts the reruns."""
    todays_order(monkeypatch)
    today = pn_strip([0.4, 0.7])
    monkeypatch.undo()
    solve = dd._newton_solve

    def refused_when_symmetric(A, b, order, dissection):
        if order == "symmetric":
            raise ValueError("singular sparse matrix (injected)")
        return solve(A, b, order, dissection)

    monkeypatch.setattr(dd, "_newton_solve", refused_when_symmetric)
    rerun = pn_strip([0.4, 0.7])
    assert identical(rerun, today)
    assert all(r.solver["elimination_fallbacks"] >= 1 for r in rerun)
    assert all(r.solver["iterations"] == t.solver["iterations"] + r.solver["elimination_fallbacks"]
               for r, t in zip(rerun, today))


def test_q7_a_call_that_uses_its_whole_budget_is_rerun_only_at_the_last_halving(monkeypatch):
    """Amendment 1 (post hoc): a new-order call that fails after all its iterations goes to the ramp's halving; only
    before the ramp gives up is the step tried once with today's solve. Here the ramp is held to 2 Newton
    iterations a call, so every step fails."""
    run, orders = dd.Problem._newton, []

    def spy(self, state, order):
        orders.append(order)
        return run(self, state, order)

    ramp, limit = sc._ramp, dd.NEWTON_ITERATIONS

    def two_iterations(*args):
        monkeypatch.setattr(dd, "NEWTON_ITERATIONS", 2)
        try:
            return ramp(*args)
        finally:
            monkeypatch.setattr(dd, "NEWTON_ITERATIONS", limit)

    monkeypatch.setattr(dd.Problem, "_newton", spy)
    monkeypatch.setattr(sc, "_ramp", two_iterations)
    with pytest.raises(sc.DriftDiffusionConvergenceError, match="after 8 halvings"):
        pn_strip([0.4])
    ramps = 2                                              # the predicted sweep, then its rerun without the predictor
    assert orders.count("default") == ramps
    assert orders.count("symmetric") == 1 + ramps * (dd.HALVINGS + 1)      # the equilibrium, then each step


def test_q7_an_exactly_singular_factor_takes_todays_options(monkeypatch):
    todays_order(monkeypatch)
    today = pn_strip([0.4, 0.7])
    monkeypatch.undo()
    import scipy.sparse.linalg as sla
    real, calls = sla.splu, []

    def singular_when_symmetric(matrix, **options):
        if options.get("permc_spec") == "MMD_AT_PLUS_A":
            calls.append(1)
            raise RuntimeError("Factor is exactly singular (injected)")
        return real(matrix, **options)

    monkeypatch.setattr(sla, "splu", singular_when_symmetric)
    assert identical(pn_strip([0.4, 0.7]), today) and calls


def test_q4_a_high_injection_diode_agrees_with_todays_order(monkeypatch):
    """The 1e23 m^-3 pn strip at 0.6 and 0.9 V: contact currents within 1e-9 relative plus their rounding scales,
    Newton iterations at most 1.5 times today's."""
    new = pn_strip([0.6, 0.9])
    todays_order(monkeypatch)
    old = pn_strip([0.6, 0.9])
    for a, b in zip(new, old):
        for tag in ("left", "right"):
            ia, ib = a.inward_current_per_depth[tag], b.inward_current_per_depth[tag]
            scale = (a.solver["current_rounding_scale_per_depth"][tag]
                     + b.solver["current_rounding_scale_per_depth"][tag])
            assert abs(ia - ib) <= 1e-9 * max(abs(ia), abs(ib)) + scale
        assert a.solver["iterations"] <= 1.5 * b.solver["iterations"]


def test_q4_a_wide_gap_diode_keeps_its_current_balance():
    """Condition 3 of the approval: ni 1e-4 m^-3, 1e22 m^-3 on both sides, at -1, 1 and 2 V. With the new order the
    two contacts' currents are equal and opposite within 1e-9 plus their rounding scales (measured: to 1e-15). With
    today's order they are not (-1.13e-30 against 7.3e-31 A/m at -1 V; 4e-3 apart at 1 V), so Q4's agreement
    between the orders is registered, not met there: today's order is the one off."""
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    sweep = sc.solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=T, electron_mobility=0.14,
                                     hole_mobility=0.045, intrinsic_carrier_concentration=1e-4,
                                     donor_concentration={"p": 0.0, "n": 1e22},
                                     acceptor_concentration={"p": 1e22, "n": 0.0}, electron_lifetime=1e-7,
                                     hole_lifetime=1e-7, ohmic_contacts={"left": [-1.0, 1.0, 2.0], "right": 0.0},
                                     bias_step=0.05)
    for r in sweep:
        il, ir = r.inward_current_per_depth["left"], r.inward_current_per_depth["right"]
        scale = sum(r.solver["current_rounding_scale_per_depth"].values())
        assert abs(il + ir) <= 1e-9 * max(abs(il), abs(ir)) + scale
