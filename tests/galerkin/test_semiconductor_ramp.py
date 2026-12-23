# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor's bias ramp: the secant predictor and its fallback.

Gates of the predictor's short registration (in its commit): a reverse sweep of a power diode that the ramp
without the predictor could not finish within minutes; the same currents as without the predictor; a predicted
step that fails is tried again from the last converged state; ramps through zero bias and with a change of
direction. Material numbers are test inputs ("silicon-like").
"""
import numpy as np
import pytest

from galerkin import semiconductor as sc
from galerkin.mesh import layered_rectangle_mesh

SILICON_LIKE = dict(relative_permittivity=11.7, temperature=300.0, electron_mobility=0.14, hole_mobility=0.045,
                    intrinsic_carrier_concentration=1e16)


def power_diode(volts, step=1.0):
    """100 um: 5 um of p+ (1e24 m^-3) on an n drift region (1e20 m^-3), SRH 1 us, h = 0.25 um."""
    mesh = layered_rectangle_mesh([5e-6, 100e-6], 0.25e-6, [20, 380], 1, region_names=["p", "n"])
    return sc.solve_drift_diffusion(mesh, donor_concentration={"p": 0.0, "n": 1e20},
                                    acceptor_concentration={"p": 1e24, "n": 0.0}, electron_lifetime=1e-6,
                                    hole_lifetime=1e-6, ohmic_contacts={"left": volts, "right": 0.0},
                                    bias_step=step, **SILICON_LIKE)


def pn_strip(volts, step=0.05):
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    return sc.solve_drift_diffusion(mesh, donor_concentration={"p": 0.0, "n": 1e23},
                                    acceptor_concentration={"p": 1e23, "n": 0.0}, electron_lifetime=1e-7,
                                    hole_lifetime=1e-7, ohmic_contacts={"left": volts, "right": 0.0},
                                    bias_step=step, **SILICON_LIKE)


def close(a, b):
    """Two results of the same bias point: currents within 1e-8 relative plus their rounding scales, potentials
    within 1e-9 V."""
    ia, ib = a.inward_current_per_depth["left"], b.inward_current_per_depth["left"]
    scale = a.solver["current_rounding_scale_per_depth"]["left"] + b.solver["current_rounding_scale_per_depth"]["left"]
    return abs(ia - ib) <= 1e-8 * max(abs(ia), abs(ib)) + scale and \
        np.max(np.abs(a.electric_potential - b.electric_potential)) <= 1e-9


def test_a_reverse_sweep_of_a_power_diode_ends_within_its_iteration_budget():
    """To -50 and -150 V in 1 V steps: 713 and 875 Newton iterations with the predictor (measured; the ramp
    without it did not finish within 400 s). The generation current, q ni W / (tau_n + tau_p) per area with the
    abrupt-junction depletion width W, bounds it from above within 6 %."""
    sweep = power_diode([-50.0, -150.0])
    assert [r.solver["iterations"] for r in sweep] == pytest.approx([713, 875], abs=100)
    for volts, result in zip((-50.0, -150.0), sweep):
        built_in = 0.0258520 * np.log(1e24 * 1e20 / 1e32)
        width = np.sqrt(2 * 11.7 * 8.8541878128e-12 * (built_in - volts) / (1.602176634e-19 * 1e20))
        generation = 1.602176634e-19 * 1e16 * width / 2e-6 * 0.25e-6
        assert 0.90 * generation <= -result.inward_current_per_depth["left"] <= 1.0 * generation


def test_a_failed_predicted_step_is_tried_from_the_last_converged_state(monkeypatch):
    """A predictor that always guesses badly (every delta moved by 40 V_T) must not change what converges or the
    answer: each predicted step fails and is tried again from the last converged state."""
    plain = pn_strip([-0.5, 0.4])
    calls = {"predicted": 0}

    def bad(problem, state, history, t_new, volts):
        calls["predicted"] += 1
        state.delta_n[problem.s] += 40.0
        state.delta_p[problem.s] -= 40.0

    monkeypatch.setattr(sc, "_predict", bad)
    guessed = pn_strip([-0.5, 0.4])
    assert calls["predicted"] > 0
    assert all(close(a, b) for a, b in zip(plain, guessed))


@pytest.mark.parametrize("volts", [[-1.0, 0.5, -0.5], [0.3, -0.3, 0.3]])
def test_ramps_through_zero_and_with_a_change_of_direction_equal_the_unpredicted_ones(monkeypatch, volts):
    predicted = pn_strip(volts)
    monkeypatch.setattr(sc, "_predict", lambda *args: None)
    plain = pn_strip(volts)
    assert all(close(a, b) for a, b in zip(predicted, plain))
