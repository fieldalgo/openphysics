# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._rans_common.StepControl: the stall rule of the Spalart-Allmaras solve (registered 2027-01-01).

On the flat plate at nu = 5e-8 on its finest mesh, switched evolution relaxation lowered the CFL on every step once
the momentum control rose (85 -> 5.9 over 33 steps): the solve took 188 steps, and with the first cell 0.275 times as
high it did not converge in 400 (main 4ba78f1e). After three rises
in a row with the residual at or below 1e-2, the rule raises the CFL to at least 1e3 and keeps it there until a step
is undone. These tests replay the recorded steps (data/rans_step_control_records.json, main 4ba78f1e) through the
decision without a mesh: K acts at step 9; the level-2 plate at nu = 1e-8 (converges today) and the first 300 steps
of the level-1 plate at nu = 2e-9 do not act. The solve that turns the rule on is the Spalart-Allmaras one only.
Two slow tests solve the two plates with the rule: 18 steps (at most 60 registered) and 24 (at most 100); two
starts changed by 1e-10 gave N1 the same 24 steps.
"""
import json
from pathlib import Path

import numpy as np
import pytest

import galerkin._rans_common as common
import rans_cases as rc
import rans_sst_solver_cases as sc
from galerkin.rans import RansConvergenceError, solve_rans_spalart_allmaras_2d

RECORDS = json.loads((Path(__file__).parent / "data" / "rans_step_control_records.json").read_text(encoding="utf-8"))


def replay(record, stall):
    """(the CFL after each step, the steps at which the rule acted) of a recorded sequence."""
    control, cfls = common.StepControl(stall=stall), []
    for step, (res, value) in enumerate(zip(record["residual"], record["control"])):
        if control.undoes(value):
            control.rejected()
        else:
            control.accepted(step, res, value)
        cfls.append(control.cfl)
    return np.array(cfls), control.acts


@pytest.mark.parametrize("name", ["K", "level2_nu1e-8", "level1_nu2e-9_300"])
def test_the_replay_without_the_rule_is_the_recorded_cfl(name):
    cfls, acts = replay(RECORDS[name], stall=False)
    assert np.array_equal(cfls, np.array(RECORDS[name]["cfl"])) and acts == []


def test_the_rule_acts_in_the_stall_of_the_known_case():
    """K: three rises from step 7 with the residual at 6.6e-4; the rule acts at step 9 (rule off: planted fault P1)."""
    cfls, acts = replay(RECORDS["K"], stall=True)
    assert acts[0] == 9 and cfls[9] == max(float(np.max(RECORDS["K"]["cfl"][:9])), common.CFL_STALL)


@pytest.mark.parametrize("name", ["level2_nu1e-8", "level1_nu2e-9_300"])
def test_the_rule_does_not_act_in_a_start_up_or_a_converging_solve(name):
    """Three rises happen there too, but with the residual above 1e-2 (the residual condition removed: fault P4)."""
    cfls, acts = replay(RECORDS[name], stall=True)
    assert acts == [] and np.array_equal(cfls, np.array(RECORDS[name]["cfl"]))


def _steps(control, sequence):
    for step, (res, value) in enumerate(sequence):
        if control.undoes(value):
            control.rejected()
        else:
            control.accepted(step, res, value)
    return control


def test_the_floor_is_the_largest_accepted_cfl_and_an_undone_step_removes_it():
    rising = [(1e-3, 1.0 * 1.01 ** k) for k in range(5)]
    control = _steps(common.StepControl(stall=True), rising)
    assert control.acts == [3] and control.cfl >= common.CFL_STALL and control.floor == common.CFL_STALL
    control.cfl = 0.5 * common.CFL_STALL                      # not an accepted step's CFL: not the floor's value
    _steps(control, [(1e-3, 100.0)])                           # undone (more than tenfold)
    assert control.floor == 0.0 and control.rises == 0 and control.cfl == 0.05 * common.CFL_STALL


def test_the_rule_acts_at_most_three_times():
    rising = [(1e-3, 1.01 ** k) for k in range(30)]
    control = _steps(common.StepControl(stall=True), rising)
    assert control.acts == [3, 6, 9]


def test_only_the_spalart_allmaras_solve_turns_the_rule_on(monkeypatch):
    """Planted fault P2 (the rule in the SST solve) makes this fail; SST's steps are unchanged by construction."""
    seen = []
    real = common.StepControl.__init__

    def spy(self, **kwargs):
        seen.append(bool(kwargs.get("stall")))
        real(self, **kwargs)

    monkeypatch.setattr(common.StepControl, "__init__", spy)
    sc.short_channel()
    with pytest.raises(RansConvergenceError):
        solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), max_steps=1, **rc.plate_conditions(1e-6))
    assert seen == [False, True]


def test_a_solve_that_reaches_max_steps_raises_and_says_what_to_change():
    """Planted fault P3 (the last state returned instead) makes this fail."""
    with pytest.raises(RansConvergenceError, match=r"did not reach 1e-08 in 5 steps.*the stall rule did not act; last "
                       r"residual by block: momentum .* at \(.*\) m; continuity .*; nt .* at \(.*\) m; no result is "
                       r"returned: start from the solution on a coarser mesh") as caught:
        solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), max_steps=5, **rc.plate_conditions(1e-6))
    assert len(caught.value.history) == 6


def _sequenced_level_3(nu, first_y_factor, monkeypatch):
    """The level-3 plate at nu solved from the level-2 solution (itself from level 1), with the first cell height of
    every level scaled by ``first_y_factor``."""
    monkeypatch.setitem(rc.PLATE_M3, "first_y", rc.PLATE_M3["first_y"] * first_y_factor)
    conditions, prev = rc.plate_conditions(nu), None
    for level in (1, 2, 3):
        start = {}
        if prev is not None:
            ev = prev.evaluate
            start = {"initial_velocity": lambda x, y, ev=ev: ev(np.column_stack([x.ravel(), y.ravel()]))["velocity"]
                     .reshape(x.shape + (2,)),
                     "initial_spalart_allmaras_working_variable": lambda x, y, ev=ev: ev(
                         np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)}
        kw = {**conditions, **start}
        if level == 3:
            return solve_rans_spalart_allmaras_2d(rc.plate_mesh(3), max_steps={1.0: 60, 0.275: 100}[first_y_factor], **kw)
        prev = solve_rans_spalart_allmaras_2d(rc.plate_mesh(level), **kw)


@pytest.mark.slow
@pytest.mark.parametrize("factor", [1.0, 0.275], ids=["K", "N1"])
def test_the_plate_at_nu_5e_8_converges_on_its_finest_mesh(factor, monkeypatch):
    """K (registered spacing): 188 steps without the rule, 18 with it, at most 60 registered. N1 (first cell 0.275 times
    as high): not converged in 400 steps without the rule, 24 with it, at most 100 registered."""
    flow = _sequenced_level_3(5e-8, factor, monkeypatch)
    assert flow.residual_history[-1] <= common.TOLERANCE

