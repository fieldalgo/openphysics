# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body cooled to its ambient by convection is not refused by the transient solve's component heat balance.

Two faults, both needed for the repair. First case: a copper-like square of side 0.1 m (k 70 W/(m K), rho c 2.1e6 J/(m^3 K)) with h = 12.3 W/(m^2 K) on every
side, from 343.15 K to an ambient of 293.15 K, 60 steps to 3e5 s. Its convective rate h (T - T_a) is formed from
summands of about 246 W that cancel; once the net rates fell to about 4e-9 W the floor cap (1e-6 of the rates)
refused the exact discrete solution at 1.65e5 s. The balance now also accepts an imbalance within 4 eps of the
convection term's own summands (the phase-change solve's rule, shared), and an imbalance just above the old limit
is still refused while heat flows. Second (review cases): later, at some 47 time constants, the first direct solve of
a step left a uniform error of cond x eps x |u| (7e-12 K on a steel square, imbalance equal to the throughput); its
refinement removed it but scored the same 1.0, because the throughput is then itself rounding, and the tie went to
the first solve. Candidates are now ranked by score, then by free residual.
"""
import numpy as np
import pytest

from galerkin import transient_heat as th
from galerkin._heat_balance import FLOOR_CAP, ROUNDING_FACTOR
from galerkin._phase_change_regions import CONVECTION_ROUNDING
from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import ThermalConductivityModel, solve_transient_heat

T0, TA, EPS = 343.15, 293.15, np.finfo(float).eps
SIDES = ("left", "right", "top", "bottom")


def cooled(**options):
    m = rectangle_mesh(0.1, 0.1, 8, 8)
    kw = dict(thermal_conductivity=70.0, volumetric_heat_capacity=2.1e6, time=np.linspace(0.0, 3e5, 61),
              initial_temperature=np.full(m.num_nodes, T0), prescribed_temperature={},
              convection={t: (12.3, TA) for t in SIDES})
    kw.update(options)
    return solve_transient_heat(m, **kw)


CASES = {
    "cartesian": {},
    "axisymmetric": {"coordinate_system": "axisymmetric", "convection": {t: (12.3, TA) for t in SIDES[1:]}},
    "conductivity model": {"thermal_conductivity": ThermalConductivityModel(
        lambda t: 70.0 * (1 + 1e-3 * (np.asarray(t) - 300.0)), (200.0, 900.0))},
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_a_body_cooled_to_its_ambient_runs_through(name):
    result = cooled(**CASES[name])
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-9


@pytest.mark.parametrize("short", [1.0, 10.0, 0.1])
def test_short_steps_after_the_body_has_relaxed_run_through(short):
    """The storage rate M (T - T_prev) / dt differences two temperatures of nearly equal size, so at the ambient it
    rounds at eps |M| (|T| + |T_prev|) / dt; the convection floor alone is far below that for short steps. Twenty steps
    of 1, 10 or 0.1 s after the relaxed run were refused at the first (Linux; macOS refused the 5000 s step 48 of
    the case above). With the storage rate's rounding in the floor they run through (before the change each raised
    TransientHeatStepError)."""
    times = np.concatenate([np.linspace(0.0, 3e5, 61), 3e5 + short * np.arange(1, 21)])
    result = cooled(time=times)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-9


def _old_limit(throughput, nodal):
    return 1e-10 * throughput + min(ROUNDING_FACTOR * EPS * nodal, FLOOR_CAP * throughput)


@pytest.mark.parametrize("step", [0, 10, 20, 30])
def test_an_imbalance_just_above_the_old_limit_is_refused_while_heat_flows(monkeypatch, step):
    # Injection: at one step, the computed imbalance is replaced by 1.01 x the limit of before the repair.
    calls, kept = [], th._balance_kept

    def injected(imbalance, throughput, nodal, level):
        calls.append(throughput)
        if len(calls) - 1 == step:
            assert 1.01 * _old_limit(throughput, nodal) > CONVECTION_ROUNDING * EPS * level   # heat flows here
            imbalance = 1.01 * _old_limit(throughput, nodal)
        return kept(imbalance, throughput, nodal, level)
    monkeypatch.setattr(th, "_balance_kept", injected)
    with pytest.raises(ValueError):
        cooled()


def test_a_lost_heat_equal_to_the_rates_is_refused_at_the_ambient(monkeypatch):
    # Injection: at the step that was refused before (1.65e5 s), an imbalance equal to the whole throughput.
    calls, kept = [], th._balance_kept

    def injected(imbalance, throughput, nodal, level):
        calls.append(throughput)
        if len(calls) == 33:
            imbalance = throughput
        return kept(imbalance, throughput, nodal, level)
    monkeypatch.setattr(th, "_balance_kept", injected)
    with pytest.raises(ValueError):
        cooled()


@pytest.mark.parametrize("imbalance, throughput, nodal, level, accepted", [
    (5e-15, 4e-9, 492.0, 492.0, True),        # the refused step: rounding of the convective summands
    (4 * EPS * 492.0 * 1.01, 4e-9, 492.0, 492.0, False),
    (5e-15, 4e-9, 492.0, 0.0, False),          # without convection: the capped rule of before
    (1.01 * (1e-10 * 226.0 + 4 * EPS * 5089.0), 226.0, 5089.0, 492.0, False),
])
def test_the_rule(imbalance, throughput, nodal, level, accepted):
    assert th._balance_kept(imbalance, throughput, nodal, level) is accepted


#: review cases (side m, k W/(m K), h W/(m^2 K), start above the ambient K, rho c J/(m^3 K)): every side convective,
#: 8 x 8 cells, 100 steps to 60 time constants rho c L / (4 h)
BODIES = {"steel": (0.1, 45.0, 10.0, 50.0, 3.6e6), "aluminium": (0.02, 237.0, 10.0, 50.0, 2.4e6),
          "copper 5 mm": (0.005, 400.0, 5.0, 80.0, 3.45e6), "silicon 0.5 mm": (5e-4, 150.0, 10.0, 100.0, 1.6e6),
          "casting": (0.1, 30.0, 50.0, 1500.0, 3.9e6)}


def body(name, cells=8, spans=60, steps=101, **options):
    side, k, h, rise, rc = BODIES[name]
    m = rectangle_mesh(side, side, cells, cells)
    span = spans * rc * side / (4 * h)
    kw = dict(thermal_conductivity=k, volumetric_heat_capacity=rc, time=np.linspace(0.0, span, steps),
              initial_temperature=np.full(m.num_nodes, TA + rise), prescribed_temperature={},
              convection={t: (h, TA) for t in SIDES})
    kw.update(options)
    return solve_transient_heat(m, **kw)


@pytest.mark.parametrize("name", sorted(BODIES))
def test_review_bodies_run_through_sixty_time_constants(name):
    result = body(name)
    assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-9


def test_held_out_a_thin_foil_long_run_and_a_finer_mesh():
    # Cases not used to find the repair: a 50 um copper foil over 200 time constants, steel on 32 x 32 cells.
    BODIES["copper 50 um"] = (5e-5, 400.0, 10.0, 80.0, 3.45e6)
    try:
        for result in (body("copper 50 um", spans=200, steps=401), body("steel", cells=32)):
            assert np.max(np.abs(np.asarray(result.temperature)[-1] - TA)) < 1e-9
    finally:
        del BODIES["copper 50 um"]


def test_a_lost_heat_of_1e_7_of_the_largest_throughput_late_in_the_run_is_refused(monkeypatch):
    calls, kept = [], th._balance_kept

    def injected(imbalance, throughput, nodal, level):
        calls.append(throughput)
        if len(calls) == 90:
            imbalance = 1e-7 * max(calls)
        return kept(imbalance, throughput, nodal, level)
    monkeypatch.setattr(th, "_balance_kept", injected)
    with pytest.raises(ValueError):
        body("steel")


def test_of_two_candidates_with_equal_scores_the_smaller_free_residual_ranks_first():
    # The choice itself (the cooling runs test it only while they hit the tie): the steel square's step 77, where
    # the first solve and its refinement both scored 1.0, with free residuals 4e-13 and 7e-17.
    first, refined = th._refinement_rank(1.0, 4.17e-13), th._refinement_rank(1.0, 6.1e-17)
    assert refined < first
    assert th._refinement_rank(0.5, 1.0) < th._refinement_rank(1.0, 0.0)      # the score decides first
