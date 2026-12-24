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

import numpy as np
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


# ------------------------------------------------------------------------------------------- W-PATH-JUMP

#: the column at its Euler load with 1e-3 of it sideways, by load control (the engine's increment ratio warns at 0.9
#: and 1, its secant check does not)
AT_EULER = {"control": "load", "load_factors": {"values": [0.5, 0.9, 1.0]}}
AT_EULER_ARC = {"control": "arc_length", "arc_length": {"max_steps": 400, "stop_load_factor": 1}}


def test_an_increment_ratio_alone_says_may_and_not_another_branch():
    result = _run(cases.column_at(AT_EULER, 1.0, sideways=1e-3))
    engine = result.solved.warnings
    assert engine and all("the displacement increment per unit load factor is" in m for m in engine)
    jumps = found(result, "W-PATH-JUMP")
    assert [d.path for d in jumps] == ["physics.frame.path.load_factors[1]", "physics.frame.path.load_factors[2]"]
    for d in jumps:
        assert "may have jumped" in d.message and "secant check found the step continuous" in d.message
        assert "lies on another branch" not in d.message
    notes = [n for n in result.summary()["notes"] if "jump" in n["topic"]]
    assert [n["topic"] for n in notes] == ["possible_jump", "possible_jump"]
    assert all("may have jumped" in n["en"] and "lies on another branch" not in n["en"] for n in notes)
    assert all("건너뛰었을 수 있습니다" in n["ko"] for n in notes)
    # the states are those of arc length, whose path has no limit point: the step did not jump
    arc = _run(cases.column_at(AT_EULER_ARC, 1.0, sideways=1e-3))
    assert not [c for c in arc.critical_points() if c.kind == "limit"]
    assert arc.solved.load_factor[-1] == 1.0
    u_load, u_arc = result.solved.displacement[-1], arc.solved.displacement[-1]
    assert np.max(np.abs(u_load - u_arc)) <= 1e-6 * np.max(np.abs(u_arc))


def test_the_secant_check_s_jump_still_lies_on_another_branch():
    doc = cases.two_bar_truss({"control": "load", "load_factors": {"values": [0.9 * 3.8108719041808e-4,
                                                                             1.05 * 3.8108719041808e-4]}})
    doc["materials"]["unit"]["youngs_modulus"] = {"value": "1 Pa", "accept": {"W-MAGNITUDE": "the unit truss"}}
    result = _run(doc)
    assert any("the path jumped" in m for m in result.solved.warnings)
    (jump,) = found(result, "W-PATH-JUMP")
    assert "lies on another branch" in jump.message and "the path jumped" in jump.message
    assert [n["topic"] for n in result.summary()["notes"] if "jump" in n["topic"]] == ["jump"]


# ------------------------------------------------------------------------------------------- a bifurcation below 1

#: the perfect column at three times its Euler load by arc length to λ = 1 (the steps of the L13 column)
OVER_EULER_ARC = {"control": "arc_length", "arc_length": {"initial": "0.00001 m", "maximum": "0.00004 m",
                                                          "max_steps": 200, "stop_load_factor": 1}}


def test_a_bifurcation_below_the_full_load_warns_without_saying_the_load_is_not_carried():
    result = _run(cases.column_at(OVER_EULER_ARC, 3.0))
    points = result.critical_points()
    assert [c.kind for c in points] == ["bifurcation"] and 0 < points[0].load_factor < 1
    assert points[0].load_factor == pytest.approx(1 / 3, rel=1e-2)
    (warned,) = found(result, "W-BIFURCATION-BELOW-LOAD")
    assert warned.path == "physics.frame.nodal_loads"
    assert f"bifurcation at load factor {points[0].load_factor:.12g} (< 1)" in warned.message
    assert "unbuckled branch" in warned.message and "imperfection" in warned.message
    assert "does not carry" not in warned.message
    assert not found(result, "W-LOAD-ABOVE-LIMIT")
    s = result.summary()
    assert s["full_load_reached"] is True and s["complete"] is True
    assert s["bifurcation_below_full_load"] == {"load_factor": {"value": points[0].load_factor, "unit": "1"},
                                                "after_step": points[0].after_step}


# ------------------------------------------------------------------------------------------- the critical-point search

@pytest.mark.parametrize("path, search", [
    ({**OVER_EULER_ARC, "critical_points": False}, "not searched"),
    ({**OVER_EULER, "critical_points": False}, "not searched"),
    (OVER_EULER, "not placed under load control"),
    (OVER_EULER_ARC, "placed"),
])
def test_the_headline_and_summary_say_how_critical_points_were_looked_for(path, search):
    path = dict(path)
    doc = cases.column_at({k: v for k, v in path.items() if k != "critical_points"}, 3.0)
    if "critical_points" in path:
        doc["physics"]["frame"]["critical_points"] = path["critical_points"]
    result = _run(doc)
    s = result.summary()
    assert s["critical_point_search"] == search
    shown = "bifurcation 0.33" if search == "placed" else search
    assert f"critical points: {shown}" in result.headline()
    assert "critical points: none" not in result.headline()


# ------------------------------------------------------------------------------------------- W-YIELD-EXCEEDED

TRUSS_LIMIT = 3.8108719041808e-4


def _truss(path, yield_stress=None):
    doc = cases.two_bar_truss(path)
    doc["materials"]["unit"]["youngs_modulus"] = {"value": "1 Pa", "accept": {"W-MAGNITUDE": "the unit truss"}}
    if yield_stress is not None:
        doc["materials"]["unit"]["yield_stress"] = f"{yield_stress:.17g} Pa"
    return doc


def test_a_truss_bar_without_section_points_is_checked_with_n_over_a():
    path = {"control": "load", "load_factors": {"values": [0.25 * TRUSS_LIMIT, 0.5 * TRUSS_LIMIT]}}
    plain = _run(_truss(path))
    axial = abs(plain.solved.normal_force) / 1.0                       # A = 1 m²
    assert not len(plain.model.members[0].section.section_points)
    yield_stress = 0.5 * float(axial[-1].max())
    result = _run(_truss(path, yield_stress))
    (warned,) = found(result, "W-YIELD-EXCEEDED")
    first = int((axial.max(axis=1) > yield_stress).argmax())
    assert f"first at state {first} " in warned.message and "a truss bar" in warned.message
    largest = float(axial[first].max())
    assert f"{largest:.6g} Pa" in warned.message


def test_the_yield_message_names_the_largest_stress_of_its_state():
    """Lee at half its load with a yield stress of 0.3 of its fibre stress there: many members are over yield at that
    state, and the message gives the largest fibre stress, not the first member found over yield."""
    from test_mechanics_frame_large_displacement import fibre_stress_numpy
    path = {"control": "load", "load_factors": {"values": [0.5]}}
    plain = _run(cases.lee(path=path))
    sigma = fibre_stress_numpy(plain)
    yield_stress = 0.3 * float(sigma[1])
    doc = cases.lee(path=path)
    doc["materials"]["lee"]["yield_stress"] = f"{yield_stress:.17g} Pa"
    result = _run(doc)
    (warned,) = found(result, "W-YIELD-EXCEEDED")
    assert "first at state 1 " in warned.message
    assert f"fibre stress {sigma[1]:.6g} Pa" in warned.message and "also over yield there" in warned.message


# ------------------------------------------------------------------------------------------- load_factors

def test_load_factors_take_a_bare_list_of_any_length_like_values():
    factors = [0.1 * k for k in range(1, 11)]
    bare = _run(cases.column({"control": "load", "load_factors": factors}))
    tagged = _run(cases.column({"control": "load", "load_factors": {"values": factors}}))
    assert list(bare.solved.load_factor[1:]) == factors
    assert bare.solved.displacement.tobytes() == tagged.solved.displacement.tobytes()
    assert "10 load factors to 1" in bare.doc.summary()


@pytest.mark.parametrize("value, code, where", [
    (["0.5", "1"], "E-UNIT-UNKNOWN", "physics.frame.path.load_factors[0]"),
    ({"values": ["0.5", "1"]}, "E-UNIT-UNKNOWN", "physics.frame.path.load_factors.values[0]"),
    ({"values": [0.5, 1], "unit": "1"}, "E-UNIT-NOT-ACCEPTED", "physics.frame.path.load_factors.unit"),
    ([0.5, [1.0]], "E-VALUE-FORM", "physics.frame.path.load_factors[1]"),
])
def test_load_factors_refuse_strings_units_and_nesting(value, code, where):
    from simcase import DocumentError
    with pytest.raises(DocumentError) as err:
        Document.from_dict(cases.column({"control": "load", "load_factors": value})).validate()
    assert (err.value.code, err.value.path) == (code, where)


@pytest.mark.parametrize("page", ["docs/packages/simcase/frame_large_displacement3d.md",
                                  "docs/locales/ko/pages/packages/simcase/frame_large_displacement3d.md"])
def test_the_page_gives_the_load_factor_forms_the_reader_takes(page):
    text = re.sub(r"\s+", " ", (ROOT / page).read_text(encoding="utf-8"))
    assert '`[0.25, 0.5, 0.75, 1]` ' in text and '`{"values": [0.25, 0.5, 0.75, 1]}`' in text
    assert "numbers as strings" not in text and "문자열 숫자 목록" not in text


# ------------------------------------------------------------------------------------------- notes of the review

@pytest.mark.parametrize("node, component, held", [("base", "uz", ["clamped"]), ("left", "uy", ["pinned"]),
                                                    ("apex", "uz", ["uz"])])
def test_a_stop_displacement_on_a_held_component_is_refused(node, component, held):
    from simcase import DocumentError
    stop = {"node": node, "component": component, "value": "-0.1 m"}
    path = {"control": "arc_length", "arc_length": {"stop_displacement": stop}}
    doc = cases.column(path) if node == "base" else _truss(path)
    doc["physics"]["frame"]["held"][node] = held
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    assert err.value.code == "E-CONTRACT"
    assert err.value.path == "physics.frame.path.arc_length.stop_displacement.component"
    assert f"{component} of node {node} is held" in str(err.value)


def test_a_polygonal_arch_gives_one_coarse_warning_naming_its_chords():
    result = _run(cases.parabolic_arch(ARCH_LONG))
    (coarse,) = found(result, "W-COARSE-COMPRESSED-MEMBER")
    assert coarse.path == "geometry.frame.members.m1"
    assert "20 straight runs" in coarse.message
    assert all(f"m{k} (1)" in coarse.message for k in range(1, 21))
    assert "straight chords" in coarse.message


#: the cantilever elastica under a dead tip load across it, PL²/EI = 10: tip deflection / L (Mattiasson 1981,
#: inextensible; the shear-flexible, extensible beam here converges 9e-4 above it)
ELASTICA_10 = 0.81061


@pytest.mark.parametrize("parts, low, high", [(1, 0.03, 0.05), (4, 0.0, 1e-3)])
def test_one_element_on_the_elastica_is_several_percent_off_as_the_page_says(parts, low, high):
    import math
    ei = 210e9 * 0.05 ** 4 / 12
    doc = cases.column({"control": "load", "load_factors": [k / 20 for k in range(1, 21)]}, parts=parts)
    doc["physics"]["frame"]["nodal_loads"] = [{"node": "top", "force": [f"{10 * ei / 4.0:.17g} N", "0 N", "0 N"]}]
    result = _run(doc)
    tip = result.solved.displacement[-1, result.model.node_index["top"], 0] / 2.0
    assert low <= abs(tip - ELASTICA_10) / ELASTICA_10 <= high
    assert not math.isnan(tip)


# ------------------------------------------------------------------------------------------- critical_point_displacement

def test_the_record_holds_the_displacement_of_each_critical_point(tmp_path):
    from physmat import units
    result = _run(cases.parabolic_arch(ARCH_LONG))
    points = result.critical_points()
    assert len(points) >= 2
    got = result.arrays()["critical_point_displacement"]
    assert got.shape == (len(points), len(result.model.node_names), 3) and got.dtype == np.float64
    for k, c in enumerate(points):
        assert got[k].tobytes() == np.asarray(c.displacement, dtype=float).tobytes()
    assert units.quantity("critical_point_displacement").unit == "m"
    s = result.summary()
    assert s["field_units"]["critical_point_displacement"] == "m"
    assert s["field_locations"]["critical_point_displacement"] == "critical_points"
    assert s["field_shapes"]["critical_point_displacement"] == list(got.shape)
    with np.load(result.save(tmp_path / "out") / "fields.npz") as saved:
        assert saved["critical_point_displacement"].tobytes() == got.tobytes()
    none = _run(cases.column({"control": "load", "load_factors": [1.0]}))
    assert none.arrays()["critical_point_displacement"].shape == (0, len(none.model.node_names), 3)


def test_a_frame_document_gives_one_pm_rounding_warning_with_the_count_and_the_largest_move():
    """L2: the 12-chord arch moves 16 node coordinates onto the pm grid by 1e-3 pm or more; one W-PM-ROUNDING says
    so, at the largest move, whose words are those of the per-number warning it replaces."""
    from physmat import units
    from simcase import Document
    doc = Document.from_dict(cases.parabolic_arch({"control": "arc_length", "arc_length": {}}, chords=12))
    (w,) = [d for d in doc.diagnostics if d.code == "W-PM-ROUNDING"]
    moved = []
    for node, xyz in cases.parabolic_arch({}, chords=12)["geometry"]["frame"]["nodes"].items():
        for i, v in enumerate(xyz):
            g = units.length_to_pm(v, "m", path=f"geometry.frame.nodes.{node}[{i}]")
            moved += [(abs(g.picometres - g.exact), d) for d in g.diagnostics if d.code == "W-PM-ROUNDING"]
    assert len(moved) == 16
    largest = max(moved, key=lambda t: t[0])[1]
    assert w.path == largest.path == "geometry.frame.nodes.n1[0]"
    assert w.message == (f"16 shape numbers of the frame block moved onto the pm grid by 1e-3 pm or more; the "
                         f"largest move is at {largest.path}: {largest.message}")
