# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: R4, an arc-length path that comes back to its own earlier state.

After each converged arc-length state i the engine looks for the earliest earlier state j with d(i, j) ≤
DOUBLE_BACK_RADIUS ds_i, i − j ≥ DOUBLE_BACK_GAP and some state between them at least DOUBLE_BACK_LEAVE ds_i from j
(d in the scaled norm of (u, λ ‖K₀⁻¹q‖), ds_i the arc length of the step that reached i). It warns once per path
("arc-length state i came back within ... of state j"), reads the converged states only and factors nothing. Load
control never runs it: there the load factors are the user's.
"""
import math
import re
import types
import warnings

import numpy as np
import pytest

from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import solve_frame_3d_nonlinear
from test_frame3d_nonlinear_control import shallow_arch

WORDS = re.compile(r"^arc-length state (\d+) came back within (\S+) of state (\d+) \(load factor (\S+)\) after "
                   r"leaving it by (\S+), in the scaled norm of \(u, λ ‖K₀⁻¹q‖\), against the arc length (\S+) of "
                   r"its step")


def _returns(r):
    return [WORDS.match(w) for w in r.warnings if "came back within" in w]


def test_the_registered_doubling_back_values():
    """Chosen on the development data only (the tests' arch and the 72 arches of the path-branch sweep)."""
    assert (nl.DOUBLE_BACK_RADIUS, nl.DOUBLE_BACK_LEAVE, nl.DOUBLE_BACK_GAP) == (0.25, 5.0, 3)


# ---------------------------------------------------------------------------------------- the rule on its own

def _point_path(points, lam):
    """A system of one free node (translations only) and converged records at the given positions and load
    factors: the rule reads nothing else."""
    system = types.SimpleNamespace(n=1, size=3, dof=np.array([[0, 1, 2, -1, -1, -1]]), free=np.arange(3),
                                   disp_scale=np.ones(3))
    one = np.array([[1.0, 0.0, 0.0, 0.0]])
    recs = [types.SimpleNamespace(state=nl.State(np.array([p], float), one.copy()), load_factor=float(l))
            for p, l in zip(points, lam)]
    return system, recs


def _first(points, lam, scale=1.0):
    system, recs = _point_path(points, lam)
    r = nl._Returns(scale)
    for i in range(1, len(recs)):
        found = r.check(system, recs[:i + 1])
        if found is not None:
            return found
    return None


def test_a_closed_loop_warns_at_the_first_state_that_comes_back_naming_the_earliest_close_state():
    t = np.linspace(0.0, 2.0 * math.pi, 41)
    points = np.c_[np.cos(t), np.sin(t), 0 * t]                       # a circle, step 0.157, back on state 0
    i, j, close, far, ds = _first(points, 0 * t)
    assert (i, j) == (40, 0) and close < 1e-12 and far >= nl.DOUBLE_BACK_LEAVE * ds
    assert ds == pytest.approx(2.0 * math.sin(math.pi / 40))


def test_a_path_that_only_turns_round_or_stays_near_does_not_warn():
    x = np.r_[np.arange(10.0), np.arange(8.0, -1.0, -1.0)]          # out and back along a line, steps of 1: state 10
    points = np.c_[x, 0 * x, 0 * x]                                  # is on state 8, 11 on 7, ...
    i, j, *_ = _first(points, 0 * x)
    assert (i, j) == (14, 4)                                         # ... and state 14, on 4, the first 5 steps away
    near = np.c_[np.r_[0.0, 1.0, 2.0, 2.5, 2.2, 1.9, 1.6], np.zeros((7, 2))]
    assert _first(near, np.zeros(7)) is None                         # back, but never 5 steps away
    assert _first(points[:4], np.zeros(4)) is None                   # neighbours: i − j < 3


def test_the_load_factor_counts_in_the_distance():
    t = np.linspace(0.0, 2.0 * math.pi, 41)
    points = np.c_[np.cos(t), np.sin(t), 0 * t]
    assert _first(points, t / (2 * math.pi), scale=1.0) is None      # the same u, but λ 1 higher: not back
    assert _first(points, t / (2 * math.pi), scale=1e-6)[:2] == (40, 0)


# ---------------------------------------------------------------------------------------- on a path

def _arch(**arc):
    nodes, members, held, force, crown = shallow_arch()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                        arc_length=arc)


def test_the_development_arch_with_default_steps_comes_back_to_its_first_branch_and_warns_once():
    """The tests' arch, default steps, 100 states: past its limit (after state 11) it falls, turns back up with sway
    of the other sign and at state 84 returns to the states before the limit (0.6 mm from state 10)."""
    r = _arch()
    (found,) = _returns(r)
    i, j = int(found.group(1)), int(found.group(3))
    close, ds = float(found.group(2)), float(found.group(6))
    assert 83 <= i <= 85
    assert close <= nl.DOUBLE_BACK_RADIUS * ds
    # the nearest qualifying state is named (states 5 to 12 lie within 9 mm of state 84; state 10 is 0.66 mm away)
    assert 9 <= j <= 11 and r.load_factor[j] == pytest.approx(float(found.group(4)), rel=1e-8)
    assert close < 1e-3


def test_the_doubling_back_test_reads_the_states_only(monkeypatch):
    """R4 changes no state and factors nothing: the path with it switched off is bitwise the same. (The rerun that
    tells a closed loop from a doubling back, made when R4 fires, is counted apart: ``path_return``.)"""
    before = nl.factorization_count()
    on = _arch(max_steps=90)
    used_on = nl.factorization_count() - before - on.path_return["factorizations"]
    monkeypatch.setattr(nl._Returns, "check", lambda self, system, records: None)
    before = nl.factorization_count()
    off = _arch(max_steps=90)
    assert nl.factorization_count() - before == used_on
    assert np.array_equal(on.load_factor, off.load_factor) and np.array_equal(on.displacement, off.displacement)
    assert len(_returns(on)) == 1 and _returns(off) == []


def test_a_load_control_list_that_returns_to_earlier_states_does_not_warn(monkeypatch):
    """C1: under load control the load factors are the user's. The public entry takes only increasing factors, so
    the engine's load path is given the returning list [0.5, 1, 0.5, 0] directly: it goes back exactly to its earlier
    states and R4 says nothing."""
    inner = nl._load_path
    monkeypatch.setattr(nl, "_load_path", lambda system, out, factors, *a: inner(system, out, [0.5, 1.0, 0.5, 0.0],
                                                                                    *a))
    nodes, members, held, force, crown = shallow_arch()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        r = solve_frame_3d_nonlinear(nodes, members, held=held, force={crown: (1.0, -5e3, 0.0)}, control="load",
                                     load_factors=[0.1, 0.2, 0.3, 0.4])
    assert list(r.load_factor) == [0.0, 0.5, 1.0, 0.5, 0.0]
    assert not [w for w in r.warnings if "came back" in w]
    assert not [w for w in caught if "came back" in str(w.message)]
    scale = float(np.max(np.abs(r.displacement)))
    for later, first in ((3, 1), (4, 0)):
        assert np.max(np.abs(r.displacement[later] - r.displacement[first])) <= 1e-9 * scale
        assert np.max(np.abs(r.rotation[later] - r.rotation[first])) <= 1e-9 * max(np.max(np.abs(r.rotation)), 1e-300)
