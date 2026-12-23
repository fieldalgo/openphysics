# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D frames page keeps each answer with the document it was asked for.

The view (workspace-frame-view.mjs) runs in node with a fake context whose server answers arrive in an order the test
chooses (studio_frame_view_runner.mjs):

- a check answered late, for an older version of the document, does not replace the check of the newer one;
- a run that ends after another document was opened leaves that document alone: its record is not added to the new
  document's runs and its refusal does not block the new document's Run; so does a load path that stopped (P9);
- a state chosen on a load path whose redraw is still pending when another document opens is not drawn (P9).
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_frame_cases as c  # noqa: E402

RUNNER = HERE / "studio_frame_view_runner.mjs"


def path_record():
    """The record of a short load path (Lee under load control to λ = 0.6, five states), made with the route's own
    record functions."""
    import copy
    import frame_large_cases as cases
    from simcase import Document, run
    from simcase.studio import frame_runs as fr
    doc = cases.lee(path={"control": "load", "load_factors": [0.15, 0.3, 0.45, 0.6]})
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return json.loads(fr.record_text(fr.record_of("frame-path", doc, fr.record_body(result))))


@pytest.fixture(scope="module")
def answers():
    doc = c.example(c.NAMES[0])
    done = subprocess.run([c.node_exe(), str(RUNNER), c.STATIC.as_uri() + "/"], input=json.dumps({"doc": doc, "path": path_record()}),
                          capture_output=True, text=True, encoding="utf-8", timeout=120)
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout)


def test_a_late_check_of_an_older_document_is_dropped(answers):
    a = answers["late_check"]
    assert a["shown_parts"] == 4
    assert a["checked_members"] == 12                  # the newer document's check: 3 members in 4 parts
    assert a["refusal"] is None                        # the older document's size refusal does not block Run


@pytest.mark.parametrize("ending", ["done", "refused", "stopped"])
def test_a_run_that_ends_after_another_document_opened_leaves_it_alone(answers, ending):
    a = answers[f"run_{ending}"]
    assert a["document"] == "document_b"
    assert a["records"] == 0                           # A's record is not shown under B
    assert a["refusal"] is None                        # A's refusal does not block B's Run


def test_p9_a_late_state_redraw_for_another_document_is_dropped(answers):
    assert answers["state_drawn"]["drawn"] == {"run": "frame-path", "state": 2}
    late = answers["state_late"]
    assert late["drawn"] == {"run": "frame-path", "state": 2}             # A's state 1 is never drawn
    assert answers["state_last"]["drawn"] == {"run": "frame-other", "state": 4}
