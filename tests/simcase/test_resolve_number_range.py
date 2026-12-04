# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A geometry parameter that fits no double is a coded refusal at its own path.

A parameter is read exactly, then stored as a double beside its exact value. A ratio of about
1.8e308 or more, a length expression of that many metres, or a range end written as such an
integer raised a bare ``OverflowError`` out of ``Document.from_dict``, and Studio's 3D check
answered 500. Each is ``E-DOMAIN`` here. Nothing that was read is refused: the numbers that round
to the largest double are still read, with the stored values they had.
"""
import json
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
LARGEST = f"{sys.float_info.max:.1e}".replace("e+", "e")
VALUE = f"the value is beyond the largest double (about {LARGEST})"
END = f"the range end is beyond the largest double (about {LARGEST})"
L0 = {"kind": "length", "value": "1 um"}


def card(**parameters) -> dict:
    tree = json.loads(CARD.read_text(encoding="utf-8"))
    tree["geometry"]["parameters"].update(parameters)
    return tree


def errors(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]


def stored(tree, name):
    return Document.from_dict(tree).si["geometry"]["parameters"][name]


@pytest.mark.parametrize("value,ends,message", [
    ("0 um", ["1 um", "20 um"], "value 0 um is outside its range [1 um, 20 um]"),
    ("2 mm", ["50 um", "1 mm"], "value 2 mm is outside its range [50 um, 1 mm]"),
    ("0.4 pm", ["1 pm", "20 pm"], "value 0.4 pm (rounded to 0 pm) is outside its range [1 pm, 20 pm]"),
    ("2 * L0", ["0 um", "1 um"], "value 2e-06 m is outside its range [0 um, 1 um]"),
])
def test_length_range_message_names_its_path_once_and_keeps_the_written_units(value, ends, message):
    path = "geometry.parameters.L.value"
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(card(L0=L0, L={"kind": "length", "value": value, "range": ends}))
    assert str(caught.value) == f"{path}: {message} (E-DOMAIN)"
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", path)


def test_the_words_carry_the_largest_double_of_this_platform():
    assert LARGEST == "1.8e308"


def test_python_fractions_that_fit_no_double_are_refused_at_each_input_path():
    huge = Fraction(10 ** 400)
    tree = card(r={"kind": "ratio", "value": huge, "range": [0, huge]},
                L={"kind": "length", "value": "1 um", "range": [-huge, "2 um"]})
    tree["mesh"]["element_size"] = huge
    found = errors(tree)
    assert {path for code, path, message in found if code == "E-DOMAIN" and "largest double" in message} == {
        "geometry.parameters.r.value", "geometry.parameters.r.range[1]", "geometry.parameters.L.range[0]",
        "mesh.element_size",
    }
    assert len(found) == 4


def test_python_fractions_that_fit_a_double_keep_their_stored_values():
    fraction = Fraction(1, 3)
    upper = Fraction.from_float(sys.float_info.max)
    parameter = stored(card(r={"kind": "ratio", "value": fraction, "range": [0, upper]}), "r")
    assert parameter["value"] == float(fraction)
    assert parameter["range"] == [0.0, sys.float_info.max]


RATIOS = [2 ** 1024, -2 ** 1024, 10 ** 400, "1e400", "-1e400", Decimal("1e400"), "1.8e308", "1e1000", "2 * 1e308",
          "1e300 * 1e300", "1 / 1e-400"]


@pytest.mark.parametrize("value", RATIOS, ids=lambda v: str(v)[:14])
def test_a_ratio_that_fits_no_double_is_refused_at_its_value(value):
    where = "geometry.parameters.r.value"
    assert errors(card(r={"kind": "ratio", "value": value})) == [("E-DOMAIN", where, f"{where}: {VALUE}")]


def test_a_ratio_inside_its_range_that_fits_no_double_is_refused_at_its_value():
    where = "geometry.parameters.r.value"
    tree = card(r={"kind": "ratio", "value": "1e400", "range": ["1e399", "1e401"]})
    assert errors(tree) == [("E-DOMAIN", where, f"{where}: {VALUE}")]


@pytest.mark.parametrize("more, value", [({"r0": {"kind": "ratio", "value": "1e200"}}, "r0 * r0"),
                                         ({"L0": L0}, "L0 / (1e-400 * L0)")], ids=["product", "quotient"])
def test_a_ratio_of_other_parameters_that_fits_no_double_is_refused_at_its_value(more, value):
    where = "geometry.parameters.r.value"
    assert errors(card(r={"kind": "ratio", "value": value}, **more)) == [("E-DOMAIN", where, f"{where}: {VALUE}")]


def test_a_length_expression_of_more_metres_than_a_double_holds_is_refused_at_its_value():
    where = "geometry.parameters.L.value"
    assert errors(card(L0=L0, L={"kind": "length", "value": "1e400 * L0"})) == [("E-DOMAIN", where, f"{where}: {VALUE}")]
    # 1.8e314 um is 1.8e308 m: the refusal is on the stored metres
    assert errors(card(L0=L0, L={"kind": "length", "value": "1.8e314 * L0"})) == [("E-DOMAIN", where, f"{where}: {VALUE}")]


@pytest.mark.parametrize("ends, index", [([0, 2 ** 1024], 1), ([0, 10 ** 400], 1), ([-2 ** 1024, 1], 0),
                                         ([-10 ** 400, 10 ** 400], 0)], ids=["high", "high10", "low", "both"])
def test_an_integer_range_end_that_fits_no_double_is_refused_at_that_end(ends, index):
    """With both ends beyond a double the first is the one named."""
    where = f"geometry.parameters.r.range[{index}]"
    assert errors(card(r={"kind": "ratio", "value": 0.5, "range": ends})) == [("E-DOMAIN", where, f"{where}: {END}")]


def test_two_parameters_beyond_a_double_are_each_refused():
    found = errors(card(a={"kind": "ratio", "value": "1e400"}, b={"kind": "ratio", "value": 2 ** 1024}))
    assert [path for _, path, _ in found] == ["geometry.parameters.a.value", "geometry.parameters.b.value"]


AT_THE_LINE = [(2 ** 1023, float(2 ** 1023)), ("1e308", 1e308), (1.7976931348623157e308, sys.float_info.max),
               ("1.7976931348623158e308", sys.float_info.max), ("1.797693134862315807e308", sys.float_info.max),
               (-2 ** 1023, -float(2 ** 1023)), ("1e-400", 0.0), (Decimal("1e-400"), 0.0)]


@pytest.mark.parametrize("value, si", AT_THE_LINE, ids=lambda v: str(v)[:26])
def test_a_ratio_that_rounds_to_a_double_is_read_as_it_was(value, si):
    document = Document.from_dict(card(r={"kind": "ratio", "value": value}))
    assert document.si["geometry"]["parameters"]["r"]["value"] == si
    assert document.resolved_inputs()["geometry.parameters.r.value"]["value"] == si


def test_the_lengths_and_range_ends_that_were_read_are_read_as_they_were():
    assert stored(card(L0=L0, L={"kind": "length", "value": "1e300 * L0"}), "L")["value"] == 1e294
    assert stored(card(L0=L0, L={"kind": "length", "value": "1e14 * L0"}), "L")["value"] == 1e8
    assert stored(card(r={"kind": "ratio", "value": 0.5, "range": [0, 2 ** 1023]}), "r")["range"] == [0.0, float(2 ** 1023)]
    # a range end beyond a double written as text or as a decimal is read today; it stays so
    assert stored(card(r={"kind": "ratio", "value": 0.5, "range": [0, "1e400"]}), "r")["range"] == [0.0, "1e400"]
    assert stored(card(r={"kind": "ratio", "value": 0.5, "range": [0, "1e300 * 1e300"]}), "r")["range"] == [0.0, "1e300 * 1e300"]
    assert stored(card(r={"kind": "ratio", "value": 0.5, "range": [0, Decimal("1e400")]}), "r")["range"] == [0.0, float("inf")]
    assert stored(card(L0=L0, L={"kind": "length", "value": "1 um", "range": ["0 um", "1e400 * L0"]}), "L")["range"] == [
        0.0, "1e400 * L0"]


def test_the_exact_value_of_a_read_parameter_is_unchanged():
    document = Document.from_dict(card(r={"kind": "ratio", "value": "1e308"}))
    assert document.exact("geometry.parameters.r.value") == Fraction(10) ** 308


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app, raise_server_exceptions=False)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


SHAPES = Path(simcase.__file__).parent / "studio" / "static" / "model3d-via-slab-3d.json"


def tree_of(source: Path, **parameters) -> dict:
    tree = json.loads(source.read_text(encoding="utf-8"))
    tree["geometry"].setdefault("parameters", {}).update(parameters)
    return tree


def _post(client, route: str, tree: dict, literal: str):
    body = json.dumps({"doc": tree}).replace('"@"', literal)
    return client.post(f"/api/model3d/{route}", content=body.encode(), headers={"content-type": "application/json"})


VALUES = [("r", {"r": {"kind": "ratio", "value": "@"}}, "1e400"),
          ("r", {"r": {"kind": "ratio", "value": "@"}}, str(2 ** 1024)),
          ("r", {"r": {"kind": "ratio", "value": "@"}}, '"2 * 1e308"'),
          ("L", {"L0": L0, "L": {"kind": "length", "value": "@"}}, '"1e400 * L0"')]
IDS = ["json", "integer", "expression", "length"]


@pytest.mark.parametrize("source", [CARD, SHAPES], ids=["boxes", "curved"])
@pytest.mark.parametrize("name, parameters, literal", VALUES, ids=IDS)
def test_the_3d_check_answers_the_refusal_of_a_value(client, source, name, parameters, literal):
    """It answered 500 "Internal Server Error"; it answers in the shape it has for a parameter it
    already refuses, a value outside its range. Both forms of the check build the same table: the
    one of boxes and layers and the one of a component with a cylinder or a sphere."""
    from simcase.studio import model3d_api
    assert (model3d_api.shapes_of(tree_of(source)) is not None) == (source is SHAPES)
    known = _post(client, "check", tree_of(source, r={"kind": "ratio", "value": 2, "range": [0, 1]}), "0")
    reply = _post(client, "check", tree_of(source, **parameters), literal)
    assert reply.status_code == known.status_code == 200, reply.text
    where = f"geometry.parameters.{name}.value"
    assert reply.json() == {"ok": False, "refused": f"{where}: {VALUE}", "code": "E-DOMAIN", "path": where,
                            "feature_index": None}
    assert sorted(known.json()) == sorted(reply.json()) and "is outside its range" in known.json()["refused"]


@pytest.mark.parametrize("source", [CARD, SHAPES], ids=["boxes", "curved"])
@pytest.mark.parametrize("name, parameters, literal", VALUES, ids=IDS)
def test_the_3d_check_and_the_reader_refuse_in_the_same_words(client, source, name, parameters, literal):
    """Studio forms this refusal itself (it imports the exported names only): its code, path and
    sentence are the reader's for the same document."""
    with pytest.raises(DocumentError) as caught:
        Document.loads(json.dumps(tree_of(source, **parameters)).replace('"@"', literal))
    read = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    reply = _post(client, "check", tree_of(source, **parameters), literal).json()
    assert (reply["code"], reply["path"], reply["refused"]) == (read.code, read.path, read.message)
    assert read.code == "E-DOMAIN" and read.path == f"geometry.parameters.{name}.value"


def test_the_3d_check_of_an_integer_range_end_carries_the_refusal_of_the_run(client):
    """The check's table reads values, not ranges: the shape is checked, and its ``run`` part says
    what Run would answer. It answered 500."""
    reply = _post(client, "check", card(r={"kind": "ratio", "value": 0.5, "range": [0, "@"]}), str(10 ** 400))
    assert reply.status_code == 200, reply.text
    where = "geometry.parameters.r.range[1]"
    assert reply.json()["ok"] is True
    assert reply.json()["run"]["ok"] is False and reply.json()["run"]["code"] == "E-DOMAIN"
    assert f"{where}: {END}" in reply.json()["run"]["refused"]


@pytest.mark.parametrize("name, parameters, literal", VALUES + [
    ("r", {"r": {"kind": "ratio", "value": 0.5, "range": [0, "@"]}}, str(10 ** 400))], ids=IDS + ["range end"])
def test_the_3d_run_answers_the_refusal(client, name, parameters, literal):
    """It answered 500; it answers 400 with the reader's refusal and starts nothing."""
    reply = _post(client, "run", card(**parameters), literal)
    assert reply.status_code == 400, reply.text
    leaf, said = ("range[1]", END) if "range" in parameters[name] else ("value", VALUE)
    where = f"geometry.parameters.{name}.{leaf}"
    assert reply.json()["code"] == "E-DOMAIN" and f"{where}: {said}" in reply.json()["detail"]


def test_a_check_that_answered_is_answered_as_it_was(client):
    reply = _post(client, "check", card(r={"kind": "ratio", "value": "@"}), "1e308")
    assert reply.status_code == 200 and reply.json()["ok"] is True
    row = [p for p in reply.json()["parameters"] if p["name"] == "r"][0]
    assert (row["value"], row["unit"], row["kind"]) == (1e308, "1", "ratio")
