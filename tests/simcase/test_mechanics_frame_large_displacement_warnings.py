# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: every warning of the engine reaches the document's diagnostics.

Each engine warning becomes one diagnostic with a code and a document path: the two jump warnings of a
load-controlled step W-PATH-JUMP, critical-point indicators that changed under load control W-CRITICAL-POINT-PASSED,
a critical point the engine could not place W-CRITICAL-POINT-UNPLACED (its bracket in the summary), arc length out of
max_steps before its stop condition E-PATH-STOPPED, and any other text W-FRAME-ENGINE, word for word.
"""
import dataclasses
import re
from pathlib import Path

import pytest

import frame_large_cases as cases
from simcase import Document, run
from simcase import mechanics_frame_large as fl

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")   # the engine's warnings become diagnostics

ROOT = Path(__file__).resolve().parents[2]
#: the perfect cantilever at three times its Euler load, by load control (the engine's indicators change at 0.5)
OVER_EULER = {"control": "load", "load_factors": {"values": [0.25, 0.5, 0.75, 1.0]}}
#: the arch with fixed arc-length steps of 30 mm (minimum = maximum: the engine never shortens them); chosen on a
#: trial run, a configuration and not a threshold: the step after state 2 leaves the branch, its critical point
#: cannot be bisected, and the path reaches λ ≥ 1, which the arch with short steps never does
ARCH_LONG = {"control": "arc_length", "arc_length": {"initial": "30 mm", "minimum": "30 mm", "maximum": "30 mm",
                                                     "max_steps": 6}}


def _run(doc):
    return run(Document.from_dict(doc), verbose=False)


def found(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


ENGINE_CODES = ("W-PATH-JUMP", "W-CRITICAL-POINT-PASSED", "W-CRITICAL-POINT-UNPLACED", "W-FRAME-ENGINE")


def test_indicators_changed_under_load_control_are_a_warning_at_the_load_factor():
    """The perfect column at 3 P_cr by load control: the engine warns that its indicators changed at 0.5."""
    result = _run(cases.column_at(OVER_EULER, 3.0))
    engine = [m for m in result.solved.warnings if "the critical-point indicators changed" in m]
    assert len(engine) == 1 and engine[0].startswith("load factor 0.5:")
    passed = found(result, "W-CRITICAL-POINT-PASSED")
    assert [d.path for d in passed] == ["physics.frame.path.load_factors[1]"]
    assert "0 -> 2" in passed[0].message and "since load factor 0.25" in passed[0].message
    assert "control arc_length" in passed[0].message
    assert sum(len(found(result, c)) for c in ENGINE_CODES) == len(result.solved.warnings)


def test_an_unplaced_critical_point_is_a_warning_with_its_bracket_in_the_summary():
    result = _run(cases.parabolic_arch(ARCH_LONG))
    points = result.critical_points()
    unplaced = [k for k, c in enumerate(points) if not c.refined]
    assert unplaced, "configuration: the long steps leave a critical point unplaced"
    warned = found(result, "W-CRITICAL-POINT-UNPLACED")
    assert len(warned) == len(unplaced) == sum("could not be placed" in m for m in result.solved.warnings)
    assert {d.path for d in warned} == {"physics.frame.path"}
    s = result.summary()
    for k, d in zip(unplaced, warned):
        c = points[k]
        bracket = s["critical_points"][k]["bracket"]
        assert bracket["load_factor"] == {"unit": "1", "values": [float(v) for v in c.bracket_load_factor]}
        assert bracket["length"] == {"value": float(c.bracket_width), "unit": "m"}
        assert s["critical_points"][k]["refined"] is False
        lo, hi = c.bracket_load_factor
        assert f"load factors {lo:.12g} to {hi:.12g}" in d.message and f"critical_points[{k}].bracket" in d.message
        assert "another branch" in d.message and "path.arc_length.maximum" in d.message
    assert sum(len(found(result, c)) for c in ENGINE_CODES) == len(result.solved.warnings)


def test_any_other_engine_warning_is_w_frame_engine_word_for_word(monkeypatch):
    engine = fl._engine()
    text = "a warning this kind has no words for"

    def solve(*args, **kw):
        out = engine(*args, **kw)
        return dataclasses.replace(out, warnings=out.warnings + (text,))
    monkeypatch.setattr(fl, "_engine", lambda: solve)
    result = _run(cases.column({"control": "load", "load_factors": {"values": [1.0]}}))
    other = found(result, "W-FRAME-ENGINE")
    assert [(d.path, d.message) for d in other] == [("physics.frame", f"the engine warned: {text}")]
    assert result.summary()["engine_warnings"] == [text]


@pytest.mark.parametrize("page", ["docs/packages/simcase/frame_large_displacement3d.md",
                                  "docs/locales/ko/pages/packages/simcase/frame_large_displacement3d.md"])
def test_the_page_says_that_long_arc_steps_can_change_branch(page):
    text = re.sub(r"\s+", " ", (ROOT / page).read_text(encoding="utf-8"))
    for code in ENGINE_CODES[1:]:
        assert f"`{code}`" in text, code
    english = "ko" not in page
    assert ("can change branch" if english else "다른 가지로 옮겨 갈 수 있습니다") in text
    assert "`maximum`" in text and ("two step sizes" if english else "두 단계 크기") in text
