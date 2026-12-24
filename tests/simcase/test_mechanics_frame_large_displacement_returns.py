# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: R4, an arc-length path that comes back to its own earlier state.

The engine records the first arc-length state that came back close to an earlier state after the path had left it;
the kind warns W-PATH-DOUBLED-BACK at physics.<e>.path, with both states, the earlier state's load factor and the
distances. A load-controlled path cannot come back by itself: its load factors must increase.
"""
import re

import pytest

import frame_large_cases as cases
from simcase import Document, DocumentError, run

WORDS = re.compile(r"^state (\d+) came back within (\S+) m of state (\d+) at load factor (\S+) after leaving it "
                   r"\(the path went (\S+) m away from it in between; distances in the engine's scaled norm of the "
                   r"displacement and the load factor\): the path may have doubled back onto a branch it already "
                   r"followed, or the equilibrium path may be a closed loop; check with a smaller "
                   r"path.arc_length.maximum\. A rerun with half the step did not confirm a closed loop: .+ \(the "
                   r"rerun cost \d+ factorizations and \d+ states\)$")


def _codes(r):
    return [x.code for x in r.doc.diagnostics if x.severity != "info"]


def test_the_tests_arch_with_default_steps_warns_that_its_path_came_back():
    """The tests' arch with the default arc length (100 states, no stop): past its limit point it falls, turns back up
    and at state 84 is back among its states before the limit (0.6 mm from state 10)."""
    r = run(Document.from_dict(cases.parabolic_arch({"control": "arc_length", "arc_length": {}})), verbose=False)
    (w,) = [x for x in r.doc.diagnostics if x.code == "W-PATH-DOUBLED-BACK"]
    assert w.path == "physics.frame.path"
    found = WORDS.match(w.message)
    assert found is not None, w.message
    i, j = int(found.group(1)), int(found.group(3))
    assert 83 <= i <= 85 and 9 <= j <= 11
    assert float(found.group(4)) == pytest.approx(float(r.solved.load_factor[j]), rel=1e-11)
    assert "W-FRAME-ENGINE" not in _codes(r)


def test_a_path_that_does_not_come_back_does_not_warn():
    r = run(Document.from_dict(cases.parabolic_arch({"control": "arc_length",
                                                     "arc_length": {"maximum": "5 mm", "max_steps": 120}})),
            verbose=False)
    assert "W-PATH-DOUBLED-BACK" not in _codes(r) and "W-FRAME-ENGINE" not in _codes(r)


def test_a_load_control_list_that_returns_is_refused_so_load_control_never_comes_back():
    """C1 in the kind: the list [0.5, 1, 0.5, 0] is refused (the load factors must increase from above 0), so a
    load-controlled path never returns to its states; the engine's own load path, given such a list, does not warn
    either (tests/galerkin/test_frame3d_nonlinear_returns.py)."""
    with pytest.raises(DocumentError) as e:
        run(Document.from_dict(cases.parabolic_arch({"control": "load", "load_factors": [0.5, 1, 0.5, 0]})),
            verbose=False)
    assert e.value.code == "E-DOMAIN" and "must increase" in str(e.value)
