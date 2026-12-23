# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: the opt-in restart trigger restart_trigger="gross-or-sustained".

The rule (``fsi._restart_cause``), with r_k the interface residual at iterate k >= 1 of an attempt and f ten times the
iterate's stopping level: restart when |r_k| > 100 |r_0| and |r_k| > f (gross growth), or when k >= 2,
|r_k| > 10 |r_(k-1)|, |r_(k-1)| > |r_(k-2)| and |r_k| > 1000 f (sustained growth above the stopping band).

- each clause fires on its own, and each of its conditions alone blocks it (the rule on residual sequences);
- the default "step-growth" rule is the tenfold growth between iterates, unchanged;
- on 3 steps of 0.01 s of the plate cavity of fsi_transient_cases: with nothing triggered the opt-in trigger gives the
  default's result bit for bit; an overshoot injected at the first update of one attempt (the residual grows about
  3000-fold over r_0) is recovered by one restart; one injected into every attempt exhausts the 2 restarts in 6
  iterates with the message "the interface residual grew";
- any other value is refused.
"""
import numpy as np
import pytest

import fsi_transient_cases as c
import galerkin.fsi as fsi
from galerkin.fsi import FsiConvergenceError, solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
GS = "gross-or-sustained"


def cause(norms, floor=1e-12, trigger=GS):
    return fsi._restart_cause(trigger, [float(n) for n in norms], floor)


def test_the_gross_clause_fires_above_100_times_the_first_residual_and_the_floor():
    assert cause([1e-3, 1.01e-1]) == "the interface residual grew 101-fold over the attempt's first"
    assert cause([1e-3, 1e-4, 1e-5, 1.01e-1]).startswith("the interface residual grew 101-fold over")
    assert cause([1e-3, 0.99e-1]) is None                          # 99 times r_0: no
    assert cause([1e-3, 1.01e-1], floor=1.02e-1) is None           # below the floor: no
    assert cause([1e-3, 1.01e-1], floor=1.0e-1) is not None


def test_the_sustained_clause_needs_two_growths_and_1000_floors():
    floor = 1e-9
    grown = [1e-3, 1e-7, 2e-7, 2.1e-6]                             # r_3 = 10.5 r_2, r_2 > r_1, r_3 = 2100 f
    assert cause(grown, floor) == "the interface residual grew 10.5-fold in one iteration after growing"
    assert cause([1e-3, 1e-7, 0.9e-7, 2.1e-6], floor) is None      # r_2 < r_1: a single jump, no
    assert cause([1e-3, 1e-7, 2e-7, 1.9e-6], floor) is None        # 9.5-fold: no
    assert cause(grown, 2.2e-9) is None                            # r_3 below 1000 f: a bounce near the tolerance, no
    assert cause([1e-7, 2.1e-6], floor) is None                    # k = 1 has no r_(k-2): only the gross clause, 21 r_0


def test_neither_clause_fires_at_the_first_iterate_or_on_a_falling_residual():
    assert cause([1.0]) is None
    assert cause([1e-3, 5e-4, 2e-4, 1e-4]) is None
    assert cause([1.7e-4, 3.6e-4, 1e-4]) is None                   # the non-monotone start of IQN-ILS: about 2 r_0
    assert cause([1e-3, 1e-6, 1.6e-5], 1e-12) is None              # a single 16-fold jump far below r_0


def test_the_default_rule_is_the_tenfold_growth_between_iterates():
    assert cause([1.0], trigger="step-growth") is None
    grown = cause([1e-3, 1e-6, 1.01e-5], trigger="step-growth")
    assert grown == "the interface residual grew 10.1-fold in one iteration"
    assert cause([1e-3, 1e-6, 0.99e-5], trigger="step-growth") is None
    assert cause([1e-3, 1e-6, 1.01e-5], floor=1.0, trigger="step-growth") is not None   # no floor in the default


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(4) * 0.01, initial_displacement=u0)
    return mesh, kw


@pytest.fixture(scope="module")
def plain(cavity):
    mesh, kw = cavity
    return solve_transient_fsi_2d(mesh, **kw)


def _arrays(result):
    return [np.asarray(result.solid.displacement), np.asarray(result.solid.velocity),
            np.asarray(result.flow.velocity), np.asarray(result.flow.pressure),
            np.asarray(result.interface_power_solid), np.asarray(result.interface_power_fluid)]


def test_without_a_trigger_the_opt_in_rule_changes_no_bit(cavity, plain):
    mesh, kw = cavity
    opted = solve_transient_fsi_2d(mesh, **kw, restart_trigger=GS)
    assert opted.coupling_restarts == plain.coupling_restarts == (0, 0, 0)
    assert opted.coupling_iterations == plain.coupling_iterations
    assert opted.coupling_histories == plain.coupling_histories
    for a, b in zip(_arrays(opted), _arrays(plain)):
        assert np.array_equal(a, b)


def test_a_gross_overshoot_is_recovered_by_one_restart(cavity, plain, monkeypatch):
    mesh, kw = cavity
    monkeypatch.setattr(fsi, "_update_hook",
                        lambda step, attempt, k, d: d * 3.0 if (step == 2 and attempt == 0 and k == 0) else d)
    result = solve_transient_fsi_2d(mesh, **kw, restart_trigger=GS)
    assert result.coupling_restarts == (0, 1, 0)
    history = result.coupling_histories[1]
    assert history[1] > 100 * history[0]                           # the grown residual is recorded, then the restart
    assert history[-1] <= 1e-6
    a = np.asarray(result.solid.displacement[-1])
    b = np.asarray(plain.solid.displacement[-1])
    assert np.max(np.abs(a - b)) <= 1e-5 * np.max(np.abs(b))


def test_an_overshoot_in_every_attempt_exhausts_the_restarts(cavity, monkeypatch):
    mesh, kw = cavity
    monkeypatch.setattr(fsi, "_update_hook", lambda step, attempt, k, d: d * 3.0 if (step == 2 and k == 0) else d)
    message = (r"time step 2 \(t = 0\.02 s\): the interface residual grew .*-fold over the attempt's first "
               r".*2 restarts of at most 2")
    with pytest.raises(FsiConvergenceError, match=message) as caught:
        solve_transient_fsi_2d(mesh, **kw, restart_trigger=GS)
    assert len(caught.value.history) == 6                          # two iterates in each of the three attempts


def test_restart_trigger_must_be_a_known_name(cavity):
    mesh, kw = cavity
    for bad in ("tenfold", "", None, 1):
        with pytest.raises((ValueError, TypeError)):
            solve_transient_fsi_2d(mesh, **kw, restart_trigger=bad)
    with pytest.raises(ValueError, match='restart_trigger must be "step-growth" or "gross-or-sustained"'):
        solve_transient_fsi_2d(mesh, **kw, restart_trigger="tenfold")
