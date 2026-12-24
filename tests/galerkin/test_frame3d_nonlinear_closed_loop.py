# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: (c) as amended, a rerun with half the step after a doubling back.

When the doubling-back test (R4) fires at state i (back at state j) and the negative-eigenvalue counts at i and j are
equal and determined, the engine runs the path again from the start with initial, minimum and maximum halved (the
maximum of the steps up to state i only), up to 2 i states, and adds what it found to R4's warning: whether the rerun
came back too, to a state within DOUBLE_BACK_RADIUS ds_i of state j with equal counts (``rerun_came_back``: the path
may be a closed loop; it is not proved), or why not. The warning is never taken out. With counts that differ no rerun
is made. The rerun is logged, is recorded in ``path_return`` with its cost, changes none of the returned states, and
is never made when R4 does not fire. ``confirm_returns=False`` switches it off.
"""
import logging
import warnings

import numpy as np
import pytest

from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import solve_frame_3d_nonlinear
from test_frame3d_nonlinear_control import shallow_arch

LINE = ("arc-length state {i} came back to state {j}; rerunning with half the step to see whether it comes back there "
        "too")


def _arch(confirm=True, on_state=None, **arc):
    nodes, members, held, force, crown = shallow_arch()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                        arc_length=arc, confirm_returns=confirm, on_state=on_state)


def _returns(r):
    return [w for w in r.warnings if "came back within" in w]


def _logged(caplog):
    return [x for x in caplog.records if x.name == "galerkin.frame3d"]


def test_the_registered_rerun_values():
    assert (nl.RETURN_RERUN_SCALE, nl.RETURN_RERUN_STEPS) == (0.5, 2)


def test_the_development_arch_is_rerun_once_and_its_doubling_back_stands(caplog):
    """The tests' arch with default steps comes back at state 84 to state 10. Its rerun with half the step does not
    come back within 168 states (its 5 mm and 2.5 mm paths do not either): the warning stands with that reason."""
    caplog.set_level(logging.INFO, logger="galerkin.frame3d")
    before = nl.factorization_count()
    r = _arch()
    used = nl.factorization_count() - before
    back = r.path_return
    i, j = back["state"], back["earlier"]
    assert (i, j) == (84, 10)
    assert back["rerun"] and not back["rerun_came_back"]
    assert [x.getMessage() for x in _logged(caplog)] == [LINE.format(i=i, j=j)] and back["log"] == LINE.format(i=i, j=j)
    assert _logged(caplog)[0].levelno == logging.INFO
    assert back["reason"] == "a rerun with half the step reached 168 states without coming back"
    assert back["rerun_states"] == 169 and back["rerun_state"] is None
    assert 0 < back["factorizations"] < used and back["seconds"] > 0
    (w,) = _returns(r)
    assert w.endswith("; " + back["reason"])


def test_switched_off_there_is_no_rerun_and_the_path_is_the_same(caplog):
    caplog.set_level(logging.INFO, logger="galerkin.frame3d")
    before = nl.factorization_count()
    on = _arch(max_steps=90)
    used_on = nl.factorization_count() - before
    before = nl.factorization_count()
    off = _arch(False, max_steps=90)
    used_off = nl.factorization_count() - before
    assert len(_logged(caplog)) == 1                                  # the run with the rerun only
    assert off.path_return["rerun"] is False and off.path_return["factorizations"] == 0
    assert used_off == used_on - on.path_return["factorizations"]
    (w,) = _returns(off)
    assert w.endswith("; no rerun with half the step was made (confirm_returns=False)")
    for name in ("load_factor", "displacement", "rotation", "rotation_quaternion", "negative_eigenvalue_count",
                 "determinant_sign", "iteration_count"):
        assert np.array_equal(getattr(on, name), getattr(off, name)), name
    assert [(c.kind, c.load_factor, c.after_step) for c in on.critical_points] == \
        [(c.kind, c.load_factor, c.after_step) for c in off.critical_points]


def test_a_path_that_the_caller_ended_is_not_rerun(caplog):
    """The path comes back at state 84; on_state ends it there. A caller out of time is not kept waiting for the
    rerun, which costs up to another solve of the path; the warning stays and says so."""
    caplog.set_level(logging.INFO, logger="galerkin.frame3d")
    r = _arch(on_state=lambda k, lam: "out of time" if k == 84 else None)
    assert r.stop_reason == "caller" and len(r.load_factor) == 85
    assert _logged(caplog) == [] and r.path_return["rerun"] is False
    (w,) = _returns(r)
    assert w.endswith("; no rerun with half the step was made: the caller ended the path")


def test_a_path_that_does_not_come_back_is_not_rerun(caplog):
    caplog.set_level(logging.INFO, logger="galerkin.frame3d")
    before = nl.factorization_count()
    on = _arch(maximum=5e-3, max_steps=60)
    used_on = nl.factorization_count() - before
    before = nl.factorization_count()
    off = _arch(False, maximum=5e-3, max_steps=60)
    assert nl.factorization_count() - before == used_on
    assert on.path_return is None and off.path_return is None and not _logged(caplog)
    assert np.array_equal(on.displacement, off.displacement)


def _rerun_returns(monkeypatch, change=None):
    """Make the rerun return the first run itself (optionally changed): a stand-in for a path that closes."""
    inner = nl.run
    first = []

    def run(system, **kw):
        if first:                                                      # the rerun
            again = first[0]
            if change is not None:
                change(again)
            return again
        out = inner(system, **kw)
        first.append(out)
        return out
    monkeypatch.setattr(nl, "run", run)


def test_a_return_that_the_rerun_repeats_keeps_its_warning_and_says_so(monkeypatch):
    _rerun_returns(monkeypatch)
    r = _arch(max_steps=90)
    back = r.path_return
    assert back["rerun_came_back"] and (back["rerun_state"], back["rerun_earlier"]) == (back["state"], back["earlier"])
    assert back["reason"] == (f"a rerun with half the step came back at its state {back['state']} to its state "
                              f"{back['earlier']}, 0.000e+00 from state {back['earlier']}, with the same "
                              "negative-eigenvalue count: the path may be a closed loop of the equilibrium path; this "
                              "does not prove it")
    (w,) = _returns(r)                                                 # R4's warning stays
    assert w.endswith("; " + back["reason"])


def test_counts_that_differ_make_no_rerun(monkeypatch, caplog):
    """Amendment 3 b: with the counts at i and j unequal no rerun could show a closed loop, so none is made."""
    caplog.set_level(logging.INFO, logger="galerkin.frame3d")
    before = nl.factorization_count()
    off = _arch(False, max_steps=90)
    used_off = nl.factorization_count() - before
    inner = nl.run

    def run(system, **kw):
        out = inner(system, **kw)
        if out.returned is not None:
            out.records[out.returned[1]].count += 1                     # state j's count no longer that of i
        return out
    monkeypatch.setattr(nl, "run", run)
    before = nl.factorization_count()
    r = _arch(max_steps=90)
    assert nl.factorization_count() - before == used_off               # no rerun: nothing factored beyond the path
    back = r.path_return
    assert not back["rerun"] and back["factorizations"] == 0 and not _logged(caplog)
    assert back["reason"].startswith(f"no rerun with half the step was made: the negative-eigenvalue count at state "
                                     f"{back['state']} (")
    (w,) = _returns(r)
    assert w.endswith("; " + back["reason"])


def test_a_rerun_that_comes_back_elsewhere_or_with_another_count_does_not_confirm(monkeypatch):
    def elsewhere(again):
        i, j, *rest = again.returned
        again.returned = (i, j - 9, *rest)              # state 1: the same count, far from j
    _rerun_returns(monkeypatch, elsewhere)
    r = _arch(max_steps=90)
    j = r.path_return["earlier"]
    assert not r.path_return["rerun_came_back"]
    assert f"to its state {j - 9}," in r.path_return["reason"] and "more than 0.25 of the step" in r.path_return["reason"]
    (w,) = _returns(r)
    assert w.endswith(r.path_return["reason"])

    def counted(again):
        i, j, *rest = again.returned
        again.records[i].count += 1
    monkeypatch.undo()
    _rerun_returns(monkeypatch, counted)
    r = _arch(max_steps=90)
    assert not r.path_return["rerun_came_back"]
    assert r.path_return["reason"].endswith("but their negative-eigenvalue counts differ or are not determined")


def test_confirm_returns_is_a_bool():
    with pytest.raises(ValueError, match="confirm_returns must be True or False"):
        _arch(confirm=1)
