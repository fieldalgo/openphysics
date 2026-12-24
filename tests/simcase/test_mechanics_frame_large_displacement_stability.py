# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: the stability of the end state.

- The record carries ``negative_eigenvalue_count`` (S,), the engine's count of negative eigenvalues of the symmetric
  tangent; the summary says whether the end state is stable, unstable or not determined.
- R1: an arc-length path that reaches its stop condition or the full load on an unstable state, having started
  stable, warns W-PATH-END-UNSTABLE ("the final state is unstable: ..."); one whose count was not determined says
  that its stability was not determined. An unstable end can be right: the first case is a correct path, stopped on
  the descending branch of a shallow arch past its limit point.
- R2: an arc-length step that fails the engine's branch-continuity test at the minimum arc length warns
  W-PATH-BRANCH-UNSURE at physics.<e>.path.
"""
import numpy as np
import pytest

import frame_large_cases as cases
from simcase import Document, run

R1_WORDS = ("the final state is unstable: a real structure held by this load would not stay there; the path may "
            "also have changed branch")


def _arch(stop, chords=8, **extra):
    path = {"control": "arc_length",
            "arc_length": {"stop_displacement": {"node": f"n{chords // 2}", "component": "uy", "value": stop},
                           "max_steps": 400}}
    d = cases.parabolic_arch(path, chords=chords)
    d["physics"]["frame"].update(extra)
    return run(Document.from_dict(d), verbose=False)


def _codes(r):
    return [x.code for x in r.doc.diagnostics if x.severity != "info"]


def test_an_arc_length_path_stopped_on_the_descending_branch_warns_that_its_end_is_unstable():
    r = _arch("-0.08 m")
    assert r.solved.stop_reason == "stop_displacement" and [c.kind for c in r.critical_points()] == ["limit"]
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-END-UNSTABLE"]
    assert w.path == "physics.frame.path" and w.message.startswith(R1_WORDS)
    assert "1 negative eigenvalue of the symmetric tangent" in w.message
    s = r.summary()
    assert s["end_state"] == {"stability": "unstable", "state": len(r.solved.load_factor) - 1,
                              "negative_eigenvalue_count": 1}
    assert [n["topic"] for n in s["notes"]][:2] == ["elastic", "end_unstable"]
    a = r.arrays()
    assert np.array_equal(a["negative_eigenvalue_count"], r.solved.negative_eigenvalue_count)
    assert a["negative_eigenvalue_count"][0] == 0 and a["negative_eigenvalue_count"][-1] == 1
    assert "end state: unstable (1 negative eigenvalue), W-PATH-END-UNSTABLE" in r.headline()


def test_an_arc_length_path_stopped_before_its_limit_point_ends_stable_without_the_warning():
    r = _arch("-0.02 m")
    assert "W-PATH-END-UNSTABLE" not in _codes(r)
    assert r.summary()["end_state"]["stability"] == "stable"
    assert "end state: stable (0 negative eigenvalues)" in r.headline()


def test_without_the_critical_point_search_the_end_state_is_not_determined_and_r1_is_silent():
    r = _arch("-0.08 m", critical_points=False)
    assert "W-PATH-END-UNSTABLE" not in _codes(r)
    assert r.summary()["end_state"] == {"stability": "not determined", "state": len(r.solved.load_factor) - 1,
                                        "negative_eigenvalue_count": None}
    assert set(r.arrays()["negative_eigenvalue_count"]) == {-1}


def test_an_end_count_that_was_not_determined_says_so_never_stable(monkeypatch):
    from galerkin import _frame3d_nonlinear as nl
    monkeypatch.setattr(nl, "inertia", lambda k, dense_limit=None, sign=None: -1)
    r = _arch("-0.02 m")
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-END-UNSTABLE"]
    assert w.message.startswith("the final state's stability was not determined")
    assert r.summary()["end_state"]["stability"] == "not determined"
    assert "end state: not determined, W-PATH-END-UNSTABLE" in r.headline()


def test_a_step_that_fails_the_branch_test_at_the_minimum_arc_length_warns_w_path_branch_unsure():
    """R2 in the kind: fixed 30 mm steps on the 20-chord arch with 12 kN at the crown (1e-3 sideways); the step to
    state 34 cannot be shortened and fails the branch-continuity test."""
    d = cases.parabolic_arch({"control": "arc_length",
                              "arc_length": {"initial": "30 mm", "minimum": "30 mm", "maximum": "30 mm",
                                             "stop_load_factor": 1, "max_steps": 300}})
    d["physics"]["frame"]["nodal_loads"][0]["force"] = ["12 N", "-12 kN", "0 N"]
    r = run(Document.from_dict(d), verbose=False)
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-BRANCH-UNSURE"]
    assert w.path == "physics.frame.path"
    assert w.message.startswith("the arc-length step to state 34, between load factors -2.10")
    assert "may have changed branch" in w.message and "a sign, not a proof" in w.message
    assert "W-FRAME-ENGINE" not in _codes(r)
    assert "W-PATH-END-UNSTABLE" in _codes(r)                         # and it ends on an unstable state


@pytest.mark.slow
def test_under_load_control_every_arch_that_ends_unstable_warns_w_critical_point_passed():
    """Amendment 1, condition 1: R1 is not raised under load control, because there a state past a critical point
    already raises W-CRITICAL-POINT-PASSED. Over the 72 arches of the study, by load factors 0.05, 0.10, ..., 1:
    every run whose last converged state (of the partial result, for a stopped run) has a negative eigenvalue warns
    W-CRITICAL-POINT-PASSED (8 such runs, 20 stopped runs, measured)."""
    from simcase.mechanics_nonlinear3d import PathStoppedError
    factors = [k / 20 for k in range(1, 21)]
    unstable, missing = 0, []
    for n, arch in enumerate(cases.SWEEP_ARCHES):
        d = cases.sweep_arch(*arch, {"control": "load", "load_factors": factors})
        try:
            r = run(Document.from_dict(d), verbose=False)
        except PathStoppedError as e:
            r = e.partial
        if r.arrays()["negative_eigenvalue_count"][-1] > 0:
            unstable += 1
            if "W-CRITICAL-POINT-PASSED" not in _codes(r):
                missing.append(n)
        assert "W-PATH-END-UNSTABLE" not in _codes(r)
    assert unstable == 8 and missing == []
