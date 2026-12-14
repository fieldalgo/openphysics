# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_transient_heat_3d's interval_iteration: a heat source chosen per interval by iteration, against
the solve's own factorizations.

Independent check: an insulated body heated uniformly by q0 (1 + gamma theta), theta = T - T0, stays
uniform, so P1 is exact and backward Euler gives the closed form theta_n = (theta_(n-1) + dt q0 / C) /
(1 - gamma dt q0 / C); a fixed-point iteration on the source in each interval converges to it.
"""
import numpy as np
import pytest

from galerkin import _thermal3d
from galerkin.mesh3d import box_mesh
from galerkin.transient_heat3d import (IntervalTrial, solve_transient_heat_3d,
                                       transient_heat_3d_factorization_plan)

T0 = 300.0


def plain_inputs(mesh):
    left = {int(n): 310.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    initial = np.full(mesh.num_nodes, T0)
    initial[list(left)] = 310.0
    return dict(thermal_conductivity=2.0, volumetric_heat_capacity=5.0, prescribed_temperature=left,
                initial_temperature=initial, convection=None)


def test_accepting_the_first_attempt_gives_the_plain_solve():
    mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
    times = np.array([0.0, 0.5, 1.0, 2.0])
    q = np.linspace(1.0, 3.0, mesh.num_tets)
    plain = solve_transient_heat_3d(mesh, time=times, heat_source_density=q, **plain_inputs(mesh))
    seen = []

    def first(index, start, attempt):
        seen.append(index)
        assert not start.flags.writeable
        return attempt(q)

    iterated = solve_transient_heat_3d(mesh, time=times, interval_iteration=first, **plain_inputs(mesh))
    assert seen == [0, 1, 2]
    for name in ("temperature", "stored_heat", "generated_heat_rate", "reaction_heat_rate", "heat_storage_rate"):
        np.testing.assert_allclose(getattr(iterated, name), getattr(plain, name), rtol=1e-12, atol=1e-12)


def test_a_fixed_point_on_the_source_meets_the_closed_form_and_factors_once_per_step_size(monkeypatch):
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    q0, gamma, capacity = 4.0, 0.05, 10.0
    times = np.linspace(0.0, 2.0, 9)
    made = []
    original = _thermal3d.StepFactorizations

    class Counted(original):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            made.append(self)

    monkeypatch.setattr(_thermal3d, "StepFactorizations", Counted)
    attempts = []

    def fixed_point(index, start, attempt):
        theta = float(np.mean(start)) - T0
        for _ in range(100):
            trial = attempt(q0 * (1 + gamma * theta))
            new = float(np.mean(trial.temperature)) - T0
            attempts.append(index)
            if abs(new - theta) <= 1e-13:
                return trial
            theta = new
        raise AssertionError("no convergence")

    result = solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=capacity, time=times,
                                     initial_temperature=np.full(mesh.num_nodes, T0), interval_iteration=fixed_point)
    theta, dt = 0.0, times[1] - times[0]
    for n in range(1, len(times)):
        theta = (theta + dt * q0 / capacity) / (1 - gamma * dt * q0 / capacity)
        np.testing.assert_allclose(result.temperature[n], T0 + theta, rtol=0, atol=1e-11)
    assert len(set(attempts)) == 8 and len(attempts) > 8                      # several attempts per interval
    plan = transient_heat_3d_factorization_plan(time=times)
    assert len(made) == 1 and made[0].made == plan.factorizations == 1      # one factorization for every attempt
    # the accepted source is the interval's generated heat
    np.testing.assert_allclose(result.generated_heat_rate.sum(axis=1),
                               q0 * (1 + gamma * (result.temperature[1:].mean(axis=1) - T0)), rtol=1e-9)


@pytest.mark.parametrize("extra, message", [
    (dict(heat_source_density=1.0), "heat_source_density must be None"),
    (dict(radiation={"x0": (0.5, 300.0)}), "radiation"),
])
def test_refusals(extra, message):
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    with pytest.raises(ValueError, match=message):
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, time=[0.0, 1.0],
                                initial_temperature=np.full(mesh.num_nodes, T0),
                                interval_iteration=lambda i, s, attempt: attempt(0.0), **extra)


def test_a_conductivity_model_a_callable_density_and_a_foreign_trial_are_refused():
    from galerkin.thermal import ThermalConductivityModel
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    common = dict(volumetric_heat_capacity=1.0, time=[0.0, 1.0, 2.0], initial_temperature=np.full(mesh.num_nodes, T0))
    model = ThermalConductivityModel(lambda t: 1.0 + 0.001 * (t - 300.0), (200.0, 900.0), lambda t: 0.001 + 0 * t)
    with pytest.raises(ValueError, match="conductivity model"):
        solve_transient_heat_3d(mesh, thermal_conductivity=model, interval_iteration=lambda i, s, a: a(0.0), **common)
    with pytest.raises(ValueError, match="callable"):
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, interval_iteration=lambda i, s, a: a(lambda t: 1.0),
                                **common)
    kept = []

    def stale(index, start, attempt):
        trial = attempt(0.0)
        kept.append(trial)
        return kept[0]                                  # interval 1 returns interval 0's trial

    with pytest.raises(ValueError, match="trial of interval 1"):
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, interval_iteration=stale, **common)
    with pytest.raises(ValueError, match="trial of interval 0"):
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, interval_iteration=lambda i, s, a: None, **common)
    assert IntervalTrial.__slots__
