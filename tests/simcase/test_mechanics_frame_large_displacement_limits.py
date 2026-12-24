# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: L3, limit points that the path's own states contradict.

After an arc-length path the kind reads its stored states (no solve). L3a: every state between two consecutive
placed limit points has its load factor within theirs (to 1e-9 max |λ| plus the larger bracket width), after the
last limit λ stays on its side, and before the first it stays below it when it is a maximum. L3b: a state where λ
turns with no change of the critical-point indicators, and no limit point placed next to it, is a reversal. Either
warns W-LIMIT-POINT-CONTRADICTED at physics.<e>.path, once, naming the first state.
"""
import types

import numpy as np
import pytest

import frame_large_cases as cases
from simcase import Document, run
from simcase import mechanics_frame_large as mfl
from simcase.mechanics_nonlinear3d import PathStoppedError


def _run(d):
    try:
        return run(Document.from_dict(d), verbose=False)
    except PathStoppedError as e:
        return e.partial


def _limit(lam, after, kind="limit", width=1e-6):
    return types.SimpleNamespace(kind=kind, load_factor=lam, after_step=after,
                                 bracket_load_factor=np.array([lam - width / 2, lam + width / 2]))


def _result(lam, count=None, sign=None, limits=(), control="arc_length", critical=True):
    """A stand-in for a run result: the rule reads the load factors, the counts, the signs and the placed points."""
    n = len(lam)
    solved = types.SimpleNamespace(load_factor=np.asarray(lam, float),
                                   negative_eigenvalue_count=np.asarray(count if count is not None else [0] * n),
                                   determinant_sign=np.asarray(sign if sign is not None else [1] * n))
    return types.SimpleNamespace(solved=solved, inputs={"control": control, "critical_points": critical},
                                 critical_points=lambda: tuple(limits))


# ---------------------------------------------------------------------------------------- the rule on its own

def test_a_path_up_over_a_limit_and_down_agrees_with_it():
    lam = [0.0, 0.4, 0.8, 0.95, 0.9, 0.6, 0.3]          # a maximum between states 3 and 4, then down
    r = _result(lam, count=[0, 0, 0, 0, 1, 1, 1], sign=[1, 1, 1, 1, -1, -1, -1], limits=[_limit(0.96, 3)])
    assert mfl.limit_contradictions(r) == {"a": None, "b": None}


def test_a_state_past_the_last_maximum_contradicts_it():
    lam = [0.0, 0.4, 0.8, 0.95, 0.9, 0.97, 0.8]         # after the maximum at 0.96, state 5 is above it
    r = _result(lam, count=[0, 0, 0, 0, 1, 1, 1], sign=[1, 1, 1, 1, -1, -1, -1], limits=[_limit(0.96, 3)])
    found = mfl.limit_contradictions(r)
    assert found["a"][0] == 5 and "lies above the limit point at 0.96 placed after state 3" in found["a"][1]
    assert found["b"][0] == 5                            # λ turns at 5 with the count steady at 1 (at 4 it changes)


LAM = [0.0, 0.5, 0.9, 0.7, 0.2, -0.3, 0.1, -0.15, -0.18, 0.1]   # maximum 0.95 after 2, minimum -0.19 after 8,
COUNT = [0, 0, 0, 1, 1, 1, 1, 1, 1, 0]                          # and between them a turn at state 5 (-0.3)
SIGN = [1, 1, 1, -1, -1, -1, -1, -1, -1, 1]                     # below that minimum and one at 6, the count at 1


def test_a_state_between_two_limits_outside_their_load_factors_contradicts_them():
    r = _result(LAM, COUNT, SIGN, limits=[_limit(0.95, 2), _limit(-0.19, 8)])
    found = mfl.limit_contradictions(r)
    assert found["a"][0] == 5 and "lies below the limit point at -0.19 placed after state 8" in found["a"][1]
    assert found["b"][0] == 5


def test_the_tolerance_is_the_larger_bracket_width():
    wide = [_limit(0.95, 2), _limit(-0.19, 8, width=0.25)]
    assert mfl.limit_contradictions(_result(LAM, COUNT, SIGN, wide))["a"] is None
    narrow = [_limit(0.95, 2), _limit(-0.19, 8, width=0.10)]
    assert mfl.limit_contradictions(_result(LAM, COUNT, SIGN, narrow))["a"][0] == 5


def test_before_the_first_maximum_the_load_factor_stays_below_it():
    lam = [0.0, 0.5, 1.2, 0.9, 0.95, 0.8]                # state 2 above the maximum placed after state 3
    count = [0, 0, 0, 0, 1, 1]
    sign = [1, 1, 1, 1, -1, -1]
    found = mfl.limit_contradictions(_result(lam, count, sign, [_limit(0.96, 3)]))
    assert found["a"][0] == 2
    assert found["b"][0] == 2                            # λ turns at state 2 with no change of the indicators


def test_a_turn_with_no_change_of_the_indicators_is_a_reversal():
    lam = [0.0, 0.3, 0.6, 0.5, 0.2]
    found = mfl.limit_contradictions(_result(lam))
    assert found["a"] is None
    assert found["b"][0] == 2 and "the path reversed its direction or a limit point was missed" in found["b"][1]
    count = [0, 0, 0, 1, 1]                              # the count changes: a limit point there, not a reversal
    assert mfl.limit_contradictions(_result(lam, count, [1, 1, 1, -1, -1]))["b"] is None
    assert mfl.limit_contradictions(_result(lam, limits=[_limit(0.62, 2)]))["b"] is None


def test_the_rule_needs_arc_length_and_the_indicators():
    lam = [0.0, 0.3, 0.6, 0.5, 0.2]
    assert mfl.limit_contradictions(_result(lam, control="load")) == {"a": None, "b": None}
    assert mfl.limit_contradictions(_result(lam, critical=False)) == {"a": None, "b": None}


# ---------------------------------------------------------------------------------------- on a path

REVERSING = (0.2, 1e-3, 12, 12)                             # rise (m), sideways fraction, load (kN), chords


def _reversing_arch():
    return cases.sweep_arch(*REVERSING, {"control": "arc_length", "arc_length": {"stop_load_factor": 1,
                                                                             "max_steps": 200}})


def test_the_arch_whose_path_reverses_names_state_61():
    """Rise 0.2 m, 12 chords, 12 kN, 1e-3 sideways, stop at 1 in 200 steps: limits placed at 0.97217 (after state
    12) and -0.51776 (after state 122), but λ turns at states 61 (-0.521) and 91 (0.9769) with no change of the
    count or the sign: the path reversed there, and state 61 lies below the minimum placed later."""
    r = _run(_reversing_arch())
    found = mfl.limit_contradictions(r)
    assert found["a"][0] == 61 and found["b"][0] == 61
    assert "placed after state 122" in found["a"][1]
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-LIMIT-POINT-CONTRADICTED"]
    assert w.path == "physics.frame.path" and w.severity == "warning"
    assert w.message.startswith("state 61 (λ -0.52") and float(w.message.split()[3][:-1]) == pytest.approx(-0.521, abs=5e-4)
    assert "λ turns at state 61" in w.message
    assert "check with a smaller path.arc_length.maximum" in w.message


def test_the_check_reads_the_states_only(monkeypatch):
    """L3 changes nothing of the path: with it switched off the states, the critical points and every other
    diagnostic are the same."""
    d = cases.parabolic_arch({"control": "arc_length", "arc_length": {"maximum": "5 mm", "max_steps": 60}})
    on = _run(d)
    monkeypatch.setattr(mfl, "limit_contradictions", lambda result: {"a": None, "b": None})
    off = _run(d)
    for name in ("load_factor", "displacement", "rotation_quaternion", "negative_eigenvalue_count",
                 "determinant_sign"):
        assert np.array_equal(getattr(on.solved, name), getattr(off.solved, name)), name
    assert [(c.kind, c.load_factor, c.after_step) for c in on.solved.critical_points] == \
        [(c.kind, c.load_factor, c.after_step) for c in off.solved.critical_points]
    assert [(x.code, x.path, x.message) for x in on.doc.diagnostics if x.code != "W-LIMIT-POINT-CONTRADICTED"] == \
        [(x.code, x.path, x.message) for x in off.doc.diagnostics]


def test_a_path_that_agrees_with_its_limit_points_does_not_warn():
    r = _run(cases.parabolic_arch({"control": "arc_length", "arc_length": {"maximum": "5 mm", "max_steps": 120}}))
    assert [c for c in r.solved.critical_points if c.kind == "limit"]
    assert mfl.limit_contradictions(r) == {"a": None, "b": None}
    assert "W-LIMIT-POINT-CONTRADICTED" not in [x.code for x in r.doc.diagnostics]


# ---------------------------------------------------------------------------------------- limit points of one class in a row

TWO_MAXIMA = [0.0, 0.15, 0.2138, 0.212, 0.20, 0.19, 0.195, 0.205, 0.2139, 0.21, 0.18]   # maxima after 2 and 8
TWO_MAXIMA_COUNT = [0, 0, 0, 1, 1, 2, 2, 2, 2, 3, 3]          # bifurcations between them change the count
TWO_MAXIMA_SIGN = [1, 1, 1, -1, -1, 1, 1, 1, 1, -1, -1]


def _two_maxima(lam=TWO_MAXIMA):
    return _result(lam, TWO_MAXIMA_COUNT, TWO_MAXIMA_SIGN,
                   limits=[_limit(0.21385, 2), _limit(0.2139, 5, kind="bifurcation"), _limit(0.21395, 8)])


def test_two_maxima_in_a_row_bound_the_states_between_them_from_above_only():
    """Two maxima placed in a row with bifurcations between them: the states fall to 0.19 between them, where an
    unplaced minimum lies; that is no contradiction (it was one of the rule before, a false warning on domes)."""
    assert mfl.limit_contradictions(_two_maxima()) == {"a": None, "b": None}


def test_a_state_above_two_maxima_in_a_row_still_contradicts_them():
    lam = list(TWO_MAXIMA)
    lam[6] = 0.25                                         # a third maximum between them, above both
    found = mfl.limit_contradictions(_two_maxima(lam))
    assert found["a"][0] == 6 and "lies above the limit point at 0.21395 placed after state 8" in found["a"][1]


def test_two_minima_in_a_row_bound_the_states_between_them_from_below_only():
    lam = [-v for v in TWO_MAXIMA]
    r = _result(lam, TWO_MAXIMA_COUNT, TWO_MAXIMA_SIGN, limits=[_limit(-0.21385, 2), _limit(-0.21395, 8)])
    assert mfl.limit_contradictions(r)["a"] is None
    lam[6] = -0.25
    r = _result(lam, TWO_MAXIMA_COUNT, TWO_MAXIMA_SIGN, limits=[_limit(-0.21385, 2), _limit(-0.21395, 8)])
    assert mfl.limit_contradictions(r)["a"][0] == 6


def test_two_maxima_in_a_row_name_the_minimum_that_is_not_placed():
    found = mfl.unplaced_limits(_two_maxima())
    assert found[0] == 2
    assert found[1] == ("between the limit points placed after states 2 and 8 the load factor falls to 0.19 (state "
                        "5): a minimum there is not placed")


def test_two_minima_in_a_row_name_the_maximum_that_is_not_placed():
    lam = [-v for v in TWO_MAXIMA]
    r = _result(lam, TWO_MAXIMA_COUNT, TWO_MAXIMA_SIGN, limits=[_limit(-0.21385, 2), _limit(-0.21395, 8)])
    assert mfl.unplaced_limits(r)[1] == ("between the limit points placed after states 2 and 8 the load factor rises "
                                         "to -0.19 (state 5): a maximum there is not placed")


def test_limit_points_that_alternate_leave_nothing_unplaced():
    assert mfl.unplaced_limits(_result(LAM, COUNT, SIGN, limits=[_limit(0.95, 2), _limit(-0.19, 8)])) is None
    assert mfl.unplaced_limits(_result(LAM, control="load", limits=[_limit(0.95, 2), _limit(0.9, 8)])) is None


def test_the_kind_gives_the_unplaced_extremum_as_an_info(monkeypatch):
    d = cases.parabolic_arch({"control": "arc_length", "arc_length": {"maximum": "5 mm", "max_steps": 60}})
    assert "I-LIMIT-POINT-UNPLACED" not in [x.code for x in _run(d).doc.diagnostics]
    monkeypatch.setattr(mfl, "unplaced_limits", lambda result: (3, "between the limit points placed after states 3 "
                                                                   "and 9 the load factor falls to 0.5 (state 6): a "
                                                                   "minimum there is not placed"))
    (info,) = [x for x in _run(d).doc.diagnostics if x.code == "I-LIMIT-POINT-UNPLACED"]
    assert info.path == "physics.frame.path" and info.severity == "info"
    assert info.message.startswith("between the limit points placed after states 3 and 9")
    assert "smaller path.arc_length.maximum" in info.message
