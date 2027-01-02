# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-STRESS-UNBOUNDED``: a 3D elastic run says when its largest stress stands at an edge where the exact stress has no upper limit.

Here the exponents against published and closed values, the note on documents whose answer is known, the kinds that give it, and damage
on purpose. The rate on random documents against three to five meshes is in docs/packages/simcase/mesh_check.md.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import solid_mesh_check_documents as made  # noqa: E402

from simcase import Document, run, stress_maxima  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODE = stress_maxima.CODE
NOTHING, FRAME, ALL = np.zeros((3, 3)), np.eye(3), (0, 1, 2)
STEEL, SOFT = stress_maxima.tensor(1, 0.3), stress_maxima.tensor(0.1, 0.3)


def notes(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def sectors(*parts, stress=None):
    at, out = 0.0, []
    for k, (angle, c) in enumerate(parts):
        out.append((at, at + math.radians(angle), c, NOTHING if stress is None or k else stress))
        at += math.radians(angle)
    return out


# ----------------------------------------------------------------------------- the exponents

@pytest.mark.parametrize("parts, held, expected", [
    ([(360, STEEL)], ((), ()), 0.5),                                                       # a crack
    ([(270, STEEL)], ((), ()), 0.5444837),                                                 # Williams
    ([(90, STEEL)], (ALL, ()), 0.7111729),                                                 # clamped beside free, plane strain
    ([(180, STEEL)], ((1,), ()), 0.5),                                                     # the end of a roller on a flat side
    ([(90, STEEL), (270, SOFT)], None, 0.7317830),                                         # an inclusion's corner, along the edge
    ([(90, stress_maxima.tensor(1, 0.0))], (ALL, ()), None),
    ([(90, STEEL)], ((1,), ()), None), ([(180, STEEL)], ((), ()), None), ([(90, STEEL)], ((), ()), None),
    ([(120, STEEL), (240, STEEL)], None, None)])
def test_exponents_against_known_values(parts, held, expected):
    found, logarithm = stress_maxima.exponent(sectors(*parts), FRAME, held)
    assert found == (None if expected is None else pytest.approx(expected, abs=1e-4)) and not logarithm


@pytest.mark.parametrize("angle", [200, 240, 300, 330])
@pytest.mark.parametrize("held", [((), ()), (ALL, ()), (ALL, ALL)])
def test_exponents_against_the_2d_search(angle, held):
    """``corner_exponents`` has the plane and the antiplane field apart, by another method."""
    from simcase.corner_exponents import elastic_exponent, heat_exponent
    names = ["clamped" if h else "free" for h in held]
    plane = elastic_exponent([(math.radians(angle), (1.0, 0.3))], names, "strain")
    along = heat_exponent([(math.radians(angle), 1.0)], ["fixed" if h else "free" for h in held])
    expected = min(e.value for e in (plane, along) if e.value is not None)
    found, _ = stress_maxima.exponent(sectors((angle, STEEL)), FRAME, held)
    assert found == (None if expected >= stress_maxima.HIGHEST else pytest.approx(expected, abs=1e-4))


@pytest.mark.parametrize("parts, pulls, stress, grows", [
    ([(180, STEEL)], ((1, 0, 0), (0, 0, 0)), None, True), ([(180, STEEL)], ((0, 0, 1), (0, 0, 0)), None, True),
    ([(180, STEEL)], ((0, 1, 0), (0, 0, 0)), None, False),                                 # a pressure that stops: a turn only
    ([(180, STEEL)], ((0, 1, 0), (0, 1, 0)), None, False),
    ([(90, STEEL), (90, STEEL)], None, np.eye(3), False),                                  # unequal expansion at a free face: the same
    ([(180, STEEL)], None, np.eye(3), False)])
def test_a_load_that_leaves_a_logarithm(parts, pulls, stress, grows):
    assert stress_maxima.exponent(sectors(*parts, stress=stress), FRAME, ((), ()), pulls) == (None, grows)


def test_the_corner_of_a_heated_inclusion_of_equal_stiffness_leaves_a_logarithm():
    assert stress_maxima.exponent(sectors((90, STEEL), (270, STEEL), stress=np.eye(3)), FRAME) == (None, True)
    assert stress_maxima.exponent(sectors((180, STEEL), (180, STEEL), stress=np.eye(3)), FRAME) == (None, False)


# ----------------------------------------------------------------------------- documents

HOLE = made.cylinder("hole", 1.5, (0, 5), None)
BAR = (0, 12, 0, 3, 0, 3)


def bar(size=1.0, traction=None, **more):
    return made.elastic([], size, {"x0": "fixed"}, traction or {"x1": ["0 Pa", "0 Pa", "1 MPa"]}, domain=BAR, check=None, **more)


def document(name):
    halves = [made.box("lid", (-5, 5), (-5, 5), (2.5, 5), "soft")]
    return {
        "held end": bar,
        "re-entrant edge": lambda: made.elastic([made.CORNER], 1.5, made.ROLLERS, made.PULL, check=None),
        "two materials": lambda: made.elastic(halves, 1.5, made.ROLLERS, made.PULL, check=None),
        "shear patch": lambda: made.elastic([made.box("pad", (-2, 2), (-5, 5), (3, 5), "steel")], 1.2, made.ROLLERS,
                                            {"pad.z1": ["1 MPa", "0 Pa", "0 Pa"]}, check=None),
        "hole": lambda: made.elastic([HOLE], 1.0, made.ROLLERS, made.PULL, check=None),
        "no edge loaded": lambda: made.elastic([], 1.5, made.ROLLERS, made.PULL, check=None),
        "even stress beside the end of a roller": lambda: made.elastic(
            [made.box("pad", (-5, 0), (-5, 5), (0, 2), "steel")], 1.5, {"pad.z0": "roller", "x0": "roller", "y0": "roller"}, made.PULL, check=None),
        "no contraction": lambda: no_contraction(),
        "one material twice": lambda: made.elastic([made.box("lid", (-5, 5), (-5, 5), (2.5, 5), "steel")], 1.5, made.ROLLERS, made.PULL,
                                                   check=None),
        "hole away from the held end": lambda: made.elastic([made.cylinder("hole", 2.5, (0, 5), None)], 1.0, {"x0": "fixed"}, made.PULL,
                                                            check=None)}[name]()


def no_contraction():
    d = bar()
    d["materials"]["steel"]["poisson_ratio"] = 0.0
    return d


@pytest.mark.parametrize("name, words", [("held end", "the border of a support or a joint, near (0,"),
                                         ("re-entrant edge", "a re-entrant edge, near (0,"),
                                         ("two materials", "the border between two materials"), ("shear patch", "the border of a load")])
def test_it_says_where(name, words):
    (note,) = notes(solved(document(name)))
    assert note.severity == "info" and note.path == "physics.p" and words in note.message
    assert "no upper limit" in note.message and "reaction force" in note.message
    if name == "held end":
        assert "by about 22 % with each halving" in note.message                          # 2^(1 - 0.711)
        assert all(abs(float(v)) <= 3.01 for v in note.message.split("near (")[1].split(")")[0].split(","))


@pytest.mark.parametrize("name", ["hole", "no edge loaded", "even stress beside the end of a roller", "no contraction", "one material twice", "hole away from the held end"])
def test_it_is_silent_where_the_largest_stress_has_a_limit(name):
    assert notes(solved(document(name))) == []


def test_the_value_grows_as_it_says():
    largest = [max(r["value"] for r in solved(bar(size)).summary()["maximum_von_mises_stress_by_region"].values())
               for size in (1.0, 0.5, 0.25)]
    assert largest[1] > 1.1 * largest[0] and largest[2] > 1.1 * largest[1]


def test_the_answer_is_the_same_to_the_bit(monkeypatch):
    with_it = solved(bar())
    monkeypatch.setattr(stress_maxima, "note", lambda *a, **k: None)
    without = solved(bar())
    assert notes(with_it) and not notes(without)
    a, b = with_it.arrays(), without.arrays()
    assert list(a) == list(b) and all(a[k].tobytes() == b[k].tobytes() for k in a)
    one, two = ({k: v for k, v in r.summary().items() if k not in ("diagnostics", "warnings", "timing")} for r in (with_it, without))
    assert json.dumps(one, default=str) == json.dumps(two, default=str)


def test_a_failure_of_the_search_keeps_the_answer(monkeypatch):
    def lost(*args):
        raise RuntimeError("lost")
    monkeypatch.setattr(stress_maxima, "find", lost)
    result = solved(bar(1.5))
    (told,) = [d.message for d in result.doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert result.maximum_displacement > 0 and "Whether the largest stress has an upper limit was not checked" in told and not notes(result)


def test_the_mesh_check_says_it_instead():
    d = bar(1.5)
    d["results"] = {"mesh_check": True}
    assert notes(solved(d)) == []


def test_hexahedra_and_ten_node_tetrahedra():
    d = bar()
    d["mesh"]["element_type"], d["physics"]["p"]["element_order"] = "hexahedron", 2
    assert "a support" in notes(solved(d))[0].message
    heated = json.loads((EXAMPLES / "thermoelastic_bimetal3d.json").read_text(encoding="utf-8"))
    for order in (1, 2):
        d = copy.deepcopy(heated)
        next(iter(d["physics"].values()))["element_order"] = order
        assert len(notes(solved(d))) == 1


@pytest.mark.parametrize("name, words", [
    ("circuit_board_cooling", "two materials"), ("cyclic_fan_blade_force", "re-entrant"), ("hygrothermal_strip3d", "a support"),
    ("random_vibration_cantilever", "a support"), ("response_spectrum_cantilever", "a support"), ("fatigue_power_cycle", None),
    ("multiphysics_joule_thermoelastic_bar3d", None), ("multiphysics_current_pulse3d", None)])
def test_the_kinds_that_give_it(name, words):
    found = notes(solved(json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))))
    assert len(found) == (words is not None) and all(words in d.message for d in found)


def coupled(change=None):
    d = json.loads((EXAMPLES / "multiphysics_joule_thermoelastic_bar3d.json").read_text(encoding="utf-8"))
    d["physics"]["structure"]["supports"] = {"left": "fixed"}
    if change:
        change(d)
    return d


def test_once_in_a_chain_over_time_and_at_each_point_of_a_sweep():
    result = solved(coupled())
    (note,) = notes(result)
    assert note.path == "physics.structure"
    assert "\n".join(result.log).count(CODE) == 1
    pulse = json.loads((EXAMPLES / "multiphysics_current_pulse3d.json").read_text(encoding="utf-8"))
    structure = next(k for k, p in pulse["physics"].items() if p["type"].startswith("mechanics"))
    pulse["physics"][structure]["supports"] = {next(iter(pulse["physics"][structure]["supports"])): "fixed"}
    assert len(notes(solved(pulse))) == 1
    swept = coupled()
    swept["study"] = {"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.left", "values": {"unit": "V", "values": [0.05, 0.1]}}
    points = solved(swept)
    assert [len(notes(points.results[i])) for i in (0, 1)] == [1, 1] and len(notes(points)) <= 1


def test_studio_lists_it_with_the_warnings():
    from simcase.studio import run_warnings
    found = run_warnings.of(solved(bar(1.5)))
    assert CODE in [w["code"] for w in found]
    assert f'"{CODE}":"3D' in run_warnings.WORDS.read_text(encoding="utf-8")


# ----------------------------------------------------------------------------- damaged on purpose

@pytest.mark.parametrize("damage", ["place", "exponent", "supports", "materials"])
def test_damage_is_caught(damage, monkeypatch):
    def wide(patch):
        patch.setattr(stress_maxima, "REACH", 6.0)

    def always(patch):
        patch.setattr(stress_maxima, "exponent", lambda *a, **k: (0.5, False))

    def unheld(patch):
        body = stress_maxima.body
        patch.setattr(stress_maxima, "body", lambda doc, mesh, kwargs, *a, **k: body(doc, mesh, {**kwargs, "prescribed_displacement": {}},
                                                                                     *a, **k))

    def alike(patch):
        patch.setattr(stress_maxima, "tensor", lambda e, nu: STEEL)
    change, check, case = {
        "place": (wide, test_it_is_silent_where_the_largest_stress_has_a_limit, ("hole away from the held end",)),
        "exponent": (always, test_it_is_silent_where_the_largest_stress_has_a_limit, ("no contraction",)),
        "supports": (unheld, test_it_says_where, ("held end", "the border of a support")),
        "materials": (alike, test_it_says_where, ("two materials", "the border between two materials"))}[damage]
    change(monkeypatch)
    with pytest.raises((AssertionError, ValueError)):
        check(*case)
