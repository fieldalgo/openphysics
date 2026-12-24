# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: (c) as amended, a rerun with half the step after a doubling back.

When the engine's doubling-back test fires, the engine runs the path again with half the step (``confirm_returns``,
an option of the engine, not a document key), unless the counts at the two states differ. W-PATH-DOUBLED-BACK is
always given and says what the rerun found: that it came back too (the path may be a closed loop; not proved), or
why not, or why no rerun was made. The rerun's line is in the run's log. The return's verdict does not depend on the
path after the return: the same arch with 100 and with 600 steps says the same.
"""
import re

import pytest

import frame_large_cases as cases
from galerkin import _frame3d_nonlinear as nl
from simcase import Document, run
from simcase import mechanics_frame_large as mfl
from simcase.mechanics_nonlinear3d import PathStoppedError

LINE = ("arc-length state 84 came back to state 10; rerunning with half the step to see whether it comes back "
        "there too")


def _arch():
    return run(Document.from_dict(cases.parabolic_arch({"control": "arc_length", "arc_length": {}})), verbose=False)


def test_the_tests_arch_doubles_back_and_says_that_the_rerun_did_not_come_back():
    r = _arch()
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-DOUBLED-BACK"]
    found = re.search(r"; check with a smaller path\.arc_length\.maximum\. A rerun with half the step reached 168 states "
                      r"without coming back \(the rerun cost (\d+) factorizations and 169 states\)$", w.message)
    assert found is not None, w.message
    assert int(found.group(1)) > 0
    assert LINE in r.log


def test_a_return_the_rerun_repeats_keeps_the_warning_and_says_it_may_be_a_closed_loop(monkeypatch):
    """A stand-in for a closed path: the rerun is made to return the first run itself. The warning stays."""
    inner = nl.run
    first = []

    def fake(system, **kw):
        if first:
            return first[0]
        first.append(inner(system, **kw))
        return first[0]
    monkeypatch.setattr(nl, "run", fake)
    r = _arch()
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-DOUBLED-BACK"]
    assert ("; check with a smaller path.arc_length.maximum. A rerun with half the step came back at its state 84 to "
            "its state 10, 0.000e+00 from state 10, with the same negative-eigenvalue count: the path may be a closed "
            "loop of the equilibrium path; this does not prove it (the rerun cost ") in w.message
    assert "I-PATH-CLOSED-LOOP" not in [x.code for x in r.doc.diagnostics]
    assert LINE in r.log


def test_the_verdict_does_not_depend_on_the_path_after_the_return():
    """Amendment 3, R1: arch 29 (rise 0.15 m, 1e-3 sideways, 12 kN, 20 chords, stop at λ = 1) comes back at state 84 to
    state 10 with 100 and with 600 steps; the rerun's step was taken from the whole path, so 600 steps told it a closed
    loop. With the steps up to the return only, both say the same."""
    out = []
    for steps in (100, 600):
        d = cases.sweep_arch(0.15, 1e-3, 12, 20, {"control": "arc_length", "arc_length": {"stop_load_factor": 1,
                                                                                         "max_steps": steps}})
        try:
            r = run(Document.from_dict(d), verbose=False)
        except PathStoppedError as e:                   # 100 steps stop short of λ = 1; the part is kept
            r = e.partial
        back = r.solved.path_return
        out.append({k: back[k] for k in ("state", "earlier", "rerun_came_back", "rerun_states", "reason")})
        assert [x.code for x in r.doc.diagnostics].count("W-PATH-DOUBLED-BACK") == 1
    assert out[0] == out[1]
    assert (out[0]["state"], out[0]["earlier"], out[0]["rerun_came_back"]) == (84, 10, False)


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
