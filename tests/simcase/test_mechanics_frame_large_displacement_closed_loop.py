# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: (c), a closed loop told apart from a path that doubled back.

When the engine's doubling-back test fires, the engine runs the path again with half the step (``confirm_returns``,
an option of the engine, not a document key). A return the rerun confirms gives I-PATH-CLOSED-LOOP (info) at
physics.<e>.path; otherwise W-PATH-DOUBLED-BACK stands and says why. The rerun's line is in the run's log.
"""
import re

import pytest

import frame_large_cases as cases
from galerkin import _frame3d_nonlinear as nl
from simcase import Document, run
from simcase import mechanics_frame_large as mfl

LINE = ("arc-length state 84 came back to state 10; rerunning with half the step to tell a closed loop from a "
        "doubling back")


def _arch():
    return run(Document.from_dict(cases.parabolic_arch({"control": "arc_length", "arc_length": {}})), verbose=False)


def test_the_tests_arch_doubles_back_and_says_that_the_rerun_did_not_come_back():
    r = _arch()
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-DOUBLED-BACK"]
    found = re.search(r"; check with a smaller path\.arc_length\.maximum\. A rerun with half the step did not confirm "
                      r"a closed loop: the rerun with half the step reached 168 states without coming back \(the "
                      r"rerun cost (\d+) factorizations and 169 states\)$", w.message)
    assert found is not None, w.message
    assert int(found.group(1)) > 0
    assert "I-PATH-CLOSED-LOOP" not in [x.code for x in r.doc.diagnostics]
    assert LINE in r.log


def test_a_return_the_rerun_confirms_is_informed_as_a_closed_loop(monkeypatch):
    """A stand-in for a closed path: the rerun is made to return the first run itself."""
    inner = nl.run
    first = []

    def fake(system, **kw):
        if first:
            return first[0]
        first.append(inner(system, **kw))
        return first[0]
    monkeypatch.setattr(nl, "run", fake)
    r = _arch()
    codes = [x.code for x in r.doc.diagnostics]
    assert "W-PATH-DOUBLED-BACK" not in codes and "W-FRAME-ENGINE" not in codes
    (i,) = [x for x in r.doc.diagnostics if x.code == "I-PATH-CLOSED-LOOP"]
    assert i.severity == "info" and i.path == "physics.frame.path"
    assert i.message.startswith("the path closes on itself at state 84 (back at state 10): confirmed with half the "
                                "step; a closed loop of the equilibrium path (the rerun with half the step came back "
                                "at its state 84 to its state 10")
    assert LINE in r.log


def test_with_the_rerun_switched_off_the_warning_says_no_rerun_was_made(monkeypatch):
    engine = mfl._engine()
    monkeypatch.setattr(mfl, "_engine", lambda: lambda *a, **kw: engine(*a, confirm_returns=False, **kw))
    r = _arch()
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-DOUBLED-BACK"]
    assert w.message.endswith("; check with a smaller path.arc_length.maximum. No rerun with half the step was made "
                              "(the engine's confirm_returns was off)")
    assert LINE not in r.log


def test_the_document_has_no_key_for_the_rerun():
    d = cases.parabolic_arch({"control": "arc_length", "arc_length": {"confirm_returns": False}})
    with pytest.raises(Exception) as e:
        run(Document.from_dict(d), verbose=False)
    assert "confirm_returns" in str(e.value)
