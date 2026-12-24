# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time limit of the elastic iteration: ``galerkin.elasticity3d.iteration_time_limit`` and
``galerkin._spd_solve.TimeBudget``.

Within ``iteration_time_limit(duration=...)`` the conjugate-gradient iteration of an elastic solve stops once a
lower bound on the end of its solve passes the limit: each call after the first takes at least ``DEADLINE_SHARE``
(0.6) of the first call's time, and the solve makes at least ``DEADLINE_CALLS`` (4) calls. The bound is replayed on
the eleven accepted order 2 CAD solves with AMG of data/spd_time_budget_p2.json (18,759 to 514,227 unknowns) with
the limit at each solve's own end: it never stops one of them. A stopped iteration is not accepted: the
factorization follows, or with ``direct_fallback=False`` the refusal says why and carries ``iteration_stopped``.
Without the context, and with a limit the solve ends within, the fields are those of a solve without it, byte for
byte.
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin.elasticity3d import iteration_time_limit
from test_elasticity3d_iterative_solve import STEEL, cube, held, strain_of

RUNS = json.loads((Path(__file__).parent / "data" / "spd_time_budget_p2.json").read_text())["runs"]


class Clock:
    """``time.monotonic`` in the solve module, set by the test."""

    def __init__(self, monkeypatch, t=0.0):
        self.t = t
        monkeypatch.setattr(spd.time, "monotonic", lambda: self.t)


def test_the_constants_are_the_measured_ones():
    assert (spd.DEADLINE_SHARE, spd.DEADLINE_CALLS, spd.DEADLINE_CHECK_EVERY) == (0.6, 4, 10)


def test_the_bound_during_the_first_call(monkeypatch):
    clock = Clock(monkeypatch, 100.0)
    budget = spd.TimeBudget(deadline=200.0)
    budget.begin()
    clock.t = 150.0             # 50 s into the first call: at least 3 x 0.6 x 50 = 90 s more, 240 > 200
    assert budget.over() and budget.stopped == dict(elapsed_s=50.0, at_least_s=pytest.approx(140.0))
    budget = spd.TimeBudget(deadline=200.0)
    clock.t = 100.0
    budget.begin()
    clock.t = 130.0             # 30 s: 130 + 54 = 184 <= 200
    assert not budget.over() and budget.stopped is None


def test_the_bound_after_the_first_call(monkeypatch):
    clock = Clock(monkeypatch, 0.0)
    budget = spd.TimeBudget(deadline=250.0)
    budget.begin()
    clock.t = 100.0
    budget.end()                # the first call took 100 s: three more of at least 60 s each
    assert (budget.first, budget.done) == (100.0, 1)
    budget.begin()
    clock.t = 110.0             # 10 s into the second: 110 + 50 + 2 x 60 = 280 > 250
    assert budget.over() and budget.stopped["at_least_s"] == pytest.approx(280.0)
    budget = spd.TimeBudget(deadline=300.0)
    clock.t = 0.0
    budget.begin()
    clock.t = 100.0
    budget.end()
    budget.begin()
    clock.t = 180.0             # 80 s into the second: its rest is past 0.6 of the first, 180 + 0 + 120 = 300
    assert not budget.over()
    budget.end()
    for _ in range(2):          # every call owed done: the bound is now
        budget.begin()
        clock.t += 1.0
        budget.end()
    budget.begin()
    clock.t = 299.0
    assert not budget.over() and budget.done == 4


@pytest.mark.parametrize("run", RUNS, ids=[r["model"] for r in RUNS])
def test_the_bound_never_stops_a_measured_solve_before_its_end(monkeypatch, run):
    clock = Clock(monkeypatch, run["calls"][0]["start_s"])
    end = run["calls"][-1]["end_s"]
    budget = spd.TimeBudget(deadline=end)
    assert len(run["calls"]) >= spd.DEADLINE_CALLS
    for call in run["calls"]:
        clock.t = call["start_s"]
        budget.begin()
        for t in call["every_10_s"]:
            clock.t = t
            assert not budget.over(), (call, t, budget.stopped)
        clock.t = call["end_s"]
        budget.end()


def test_without_the_context_a_solve_has_no_budget():
    mesh, _face, build = cube(16)
    assert build().factor.time_budget is None
    with iteration_time_limit(duration=60.0):
        assert build().factor.time_budget is not None
        with iteration_time_limit():
            assert build().factor.time_budget is None
        assert build().factor.time_budget is not None
    assert build().factor.time_budget is None


@pytest.mark.parametrize("duration", [-1.0, math.nan, math.inf])
def test_a_duration_that_is_not_a_finite_time_is_refused(duration):
    with pytest.raises(ValueError, match="duration must be finite and at least 0 s"):
        iteration_time_limit(duration=duration)


def test_a_limit_the_solve_ends_within_changes_no_bit():
    mesh, _face, build = cube(16)
    plain = build().fields(strain_of(mesh))
    with iteration_time_limit(duration=1e6):
        system = build()
        limited = system.fields(strain_of(mesh))
    assert system.factor.stopped is None and system.factor.factorizations == 0
    for key in ("displacement", "strain", "stress", "reaction_force", "residual_force"):
        assert limited[key].tobytes() == plain[key].tobytes(), key


def test_without_fallback_a_stopped_iteration_is_the_refusal_and_says_why():
    mesh, _face, _build = cube(16)
    support, _ = held(mesh.nodes)
    with iteration_time_limit(duration=0.0):
        system = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, direct_fallback=False, **STEEL)
    with pytest.raises(ValueError, match="^the elastic system of 13,872 unknowns was not solved: the iteration would "
                                         r"not have finished before its deadline \(after 10 iterations in \d+ s it "
                                         r"needed at least \d+ s\), and direct_fallback is off") as refused:
        system.fields(strain_of(mesh))
    stopped = refused.value.iteration_stopped
    assert stopped["iterations"] == spd.DEADLINE_CHECK_EVERY and stopped["at_least_s"] >= stopped["elapsed_s"] > 0
    assert system.factor.factorizations == 0 and system.factor.last.get("stopped") == "time"


def test_with_fallback_a_stopped_iteration_is_factored(monkeypatch):
    built, factor = [], e3._definite_factor
    monkeypatch.setattr(e3, "_definite_factor", lambda operator, dissected: built.append(operator.shape[0]) or factor(operator, dissected))
    mesh, _face, build = cube(16)
    plain = build().fields(strain_of(mesh))
    with iteration_time_limit(duration=0.0):
        system = build()
    fields = system.fields(strain_of(mesh))
    assert built == [13_872] and system.factor.factorizations == 1 and system.factor.stopped is not None
    u, ref = fields["displacement"], plain["displacement"]
    assert np.abs(u - ref).max() <= 1e-8 * np.abs(ref).max()
