# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: (c), a closed loop told apart from a path that doubled back.

When the doubling-back test (R4) fires at state i (back at state j), the engine runs the path again from the start
with initial, minimum and maximum halved, up to 2 i states. The return is a confirmed closed loop when the
negative-eigenvalue count at i equals the count at j on both runs and the rerun comes back too, to a state within
DOUBLE_BACK_RADIUS ds_i of state j; then R4's warning is taken out. Otherwise it stands, with the reason. The rerun is
logged, is recorded in ``path_return`` with its cost, changes none of the returned states, and is never made when R4
does not fire. ``confirm_returns=False`` switches it off.
"""
import logging
import warnings

import numpy as np
import pytest

from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import solve_frame_3d_nonlinear
from test_frame3d_nonlinear_control import shallow_arch

LINE = ("arc-length state {i} came back to state {j}; rerunning with half the step to tell a closed loop from a "
        "doubling back")


def _arch(confirm=True, **arc):
    nodes, members, held, force, crown = shallow_arch()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                        arc_length=arc, confirm_returns=confirm)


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
    assert back["rerun"] and not back["closed_loop"]
    assert [x.getMessage() for x in _logged(caplog)] == [LINE.format(i=i, j=j)] and back["log"] == LINE.format(i=i, j=j)
    assert _logged(caplog)[0].levelno == logging.INFO
    assert back["reason"] == "the rerun with half the step reached 168 states without coming back"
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


def test_a_return_that_the_rerun_repeats_with_the_same_count_is_a_closed_loop(monkeypatch):
    _rerun_returns(monkeypatch)
    r = _arch(max_steps=90)
    back = r.path_return
    assert back["closed_loop"] and (back["rerun_state"], back["rerun_earlier"]) == (back["state"], back["earlier"])
    assert back["reason"].startswith(f"the rerun with half the step came back at its state {back['state']} to its "
                                     f"state {back['earlier']}, 0.000e+00 from state {back['earlier']}")
    assert _returns(r) == []                                           # R4's warning is taken out


def test_a_rerun_that_comes_back_elsewhere_or_with_another_count_does_not_confirm(monkeypatch):
    def elsewhere(again):
        i, j, *rest = again.returned
        again.returned = (i, j - 9, *rest)              # state 1: the same count, far from j
    _rerun_returns(monkeypatch, elsewhere)
    r = _arch(max_steps=90)
    j = r.path_return["earlier"]
    assert not r.path_return["closed_loop"]
    assert f"to its state {j - 9}," in r.path_return["reason"] and "more than 0.25 of the step" in r.path_return["reason"]
    (w,) = _returns(r)
    assert w.endswith(r.path_return["reason"])

    def counted(again):
        i, j, *rest = again.returned
        again.records[i].count += 1
    monkeypatch.undo()
    _rerun_returns(monkeypatch, counted)
    r = _arch(max_steps=90)
    assert not r.path_return["closed_loop"]
    assert r.path_return["reason"].startswith(f"the negative-eigenvalue count at state {r.path_return['state']}")


def test_confirm_returns_is_a_bool():
    with pytest.raises(ValueError, match="confirm_returns must be True or False"):
        _arch(confirm=1)
