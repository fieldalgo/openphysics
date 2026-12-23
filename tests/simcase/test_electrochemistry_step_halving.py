# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A transient run's first step is checked against the same interval in two half steps (registered 2026-12-23), where
the step was restarted or a species fell below its start by more than half of it.

A backward-Euler step of kinetics whose product speeds up its own reaction can have more than one solution, and a
second solution of the full step is in general not reproduced by the halves. A disagreement in an electrode's current
(opposite signs, or a factor of two) refuses a restarted step and warns otherwise. The halves only judge: the run keeps
the full step's states. Every step size of the registered cell is measured in the results; these tests keep a
representative set."""
from __future__ import annotations

import json
import warnings

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document, DocumentError, run
from test_electrochemistry_solid_start import EXAMPLE, engine
from test_electrochemistry_start_review import accelerating
from test_electrochemistry_transient_start import transient

pytestmark = pytest.mark.filterwarnings("error::RuntimeWarning")


def test_an_ordinary_first_step_that_its_halves_do_not_reproduce_warns_and_keeps_its_states(monkeypatch):
    """One 5 s step with the collector 0.4 V below U converges from 0 V to an anodic current (+0.002087 A/m) at a
    cathodic collector, with P falling from 1 to -0.008 mol/m^3 (judged: more than half of its start). The two 2.5 s
    halves give -0.1069 A/m: opposite signs. It warns, W-STEP-HALVES-DISAGREE at the electrode, and the states are
    the same as without the check."""
    doc = accelerating(0.0, collector=-0.4, total=5.0)
    with pytest.warns(UserWarning, match=r"the first step and the same interval in two half steps disagree at "
                                         r"'electrode' \(0\.002087 against -0\.1069 A/m\): the step may have several "
                                         r"solutions; take smaller steps"):
        result = run(Document.from_dict(doc), verbose=False)
    assert result.solved.first_step_halved is True and result.solved.first_step_restarted is False
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"]
    assert found.path.endswith(".porous_electrodes.electrode")
    monkeypatch.setattr(ec, "_judge_halves", lambda *a, **k: "")
    plain = engine(doc)()
    for a, b in zip(result.solved.states, plain.states):
        for name in a.concentration:
            assert np.array_equal(np.asarray(a.concentration[name]), np.asarray(b.concentration[name]))
        assert np.array_equal(np.asarray(a.electric_potential), np.asarray(b.electric_potential))


def test_a_restarted_first_step_that_its_halves_do_not_reproduce_is_refused():
    """One 10 s step at the same collector: the restart converges to +0.00109 A/m; the halves give +0.0001115 A/m,
    a factor of ten apart. Refused with the next step to take smaller first steps."""
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(accelerating(0.0, collector=-0.4, total=10.0)), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED", (e.code, str(e))
    assert ("the restarted first step and the same interval in two half steps disagree at 'electrode' (0.00109 "
            "against 0.0001115 A/m)") in str(e), str(e)
    assert "converged to a state that the same interval in two half steps does not reproduce" in str(e), str(e)
    assert str(e).endswith("Next step: take smaller first steps: put the first study time closer to 0"), str(e)


@pytest.mark.parametrize("depleted", [False, True], ids=["far cell", "depleted, i0 proportional to c"])
def test_a_restarted_state_with_one_answer_is_halved_and_silent(depleted):
    """The far cell at 0.1 / 3.9 V and its depleted form are restarted, so their first step is judged; their halves
    agree, and nothing is said."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = engine(transient("0.1 V", "3.9 V", "0 V", "3.6 V", depleted))()
    assert result.first_step_restarted is True and result.first_step_halved is True
    assert not any("half steps" in w for s in result.states for w in s.warnings)


def test_an_ordinary_run_is_not_judged_and_costs_no_extra_solve(monkeypatch):
    """The shipped porous transient example: not restarted and no large fall, so no half steps are solved."""
    calls = []
    original = ec._Solver.solve

    def counted(self, u0, prev=None, dt=None):
        calls.append(dt)
        return original(self, u0, prev, dt)
    monkeypatch.setattr(ec._Solver, "solve", counted)
    result = engine(json.loads(EXAMPLE.read_text(encoding="utf-8")))()
    assert result.first_step_halved is False and len(calls) == len(result.states) - 1


def test_the_summary_gives_why_the_first_attempt_stopped_and_whether_the_step_was_halved():
    """The far cell is restarted (its first attempt: an exactly singular factorisation) and halved; the shipped porous
    transient is neither. The summary gives the engine's words and flag as they are."""
    far = run(Document.from_dict(transient("0.1 V", "3.9 V", "0 V", "3.6 V")), verbose=False)
    s = far.summary()
    assert (s["first_step_restarted"], s["first_attempt"], s["first_step_halved"]) == (
        True, far.solved.first_attempt, True)
    assert s["first_attempt"] == "Factor is exactly singular"
    plain = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False).summary()
    assert (plain["first_step_restarted"], plain["first_attempt"], plain["first_step_halved"]) == (False, "", False)
