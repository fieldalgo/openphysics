# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Geometry expressions compute exactly within a bound on the size of their numbers and on their work.

The evaluator keeps every value as an exact fraction and had no bound on how large one grows. A ratio
parameter squared again and again (``s1 = s0 * s0``, ``s2 = s1 * s1``, ...) doubled its digits at each
step: twenty steps from ``"1.0001"`` did not answer within 20 s, nor did the Studio routes that read the
document. A product of 2,000 literals ``1e1000`` took 12 s before its refusal. And a parameter that names
N others was read again from its start after each of them, so N = 4,000 took 26 s.

Now a result of + - * / whose numerator or denominator needs more than ``MAX_EXACT_BITS`` (32,768) bits is
``E-DOMAIN`` at its path, and so is a geometry whose operations, summed, take more than ``MAX_EXACT_WORK``
(2^25) bits of operands. Both are above anything a document of the repository uses (40 operations in three
documents, results of at most 30 bits, at most 703 bits of operands in one geometry). A parameter that
names many others is started again once: the others are read on trial first, and a trial that fails is
dropped, so the refusal reported is the one met when the evaluation reaches that name, as before.
"""
import json
import time
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from physmat import units as qty
from simcase import Document, DocumentError, parse_geometry
from simcase import geometry_document as gd
from simcase.geometry_document import GeometryError

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
XMAX = "geometry.components.stack3d.domain.xmax"
WIDE = (" needs more than 32,768 bits in its numerator or denominator; the reader computes exactly and "
        "stops there")
WORK = "the geometry's expressions need more exact arithmetic than this reader does for one document " \
       "(33,554,432 bits of operands)"


def card(xmax=None, **parameters) -> dict:
    tree = json.loads(CARD.read_text(encoding="utf-8"))
    tree["geometry"]["parameters"] = {**parameters, **tree["geometry"]["parameters"]}
    if xmax is not None:
        tree["geometry"]["components"]["stack3d"]["domain"]["xmax"] = xmax
    return tree


def refusal(tree) -> GeometryError:
    with pytest.raises(GeometryError) as caught:
        parse_geometry(tree)
    return caught.value


def squares(steps: int) -> dict:
    """``s0 = 1.0001`` and ``s_k = s_(k-1) * s_(k-1)`` for k < steps: s_k = 1.0001^(2^k)."""
    out = {"s0": {"kind": "ratio", "value": "1.0001"}}
    out.update({f"s{k}": {"kind": "ratio", "value": f"s{k - 1}*s{k - 1}"} for k in range(1, steps)})
    return out


def test_the_bounds_are_above_every_literal_the_reader_takes():
    assert gd.MAX_EXACT_BITS == 32_768 and gd.MAX_EXACT_WORK == 2 ** 25
    # the widest literal: 4,300 digits on each side of the point, its leading digit at 10^-1000
    digits = qty.MAX_LITERAL_DIGITS
    widest = qty.exact_number("1" * digits + "." + "1" * digits + f"e-{digits - 1 + 1000}")
    assert widest is not None and widest.denominator == 10 ** (2 * digits - 1 + 1000)
    assert max(widest.numerator.bit_length(), widest.denominator.bit_length()) < gd.MAX_EXACT_BITS
    # so adding 0 to it computes; the refusal, if any, is of the value, not of the arithmetic
    text = "1" * digits + "." + "1" * digits + f"e-{digits - 1 + 1000}"
    try:
        parse_geometry(card(r={"kind": "ratio", "value": f"{text} + 0"}))
    except GeometryError as e:
        assert "bits" not in str(e), str(e)[:200]


def test_a_ratio_squared_eleven_times_is_read_and_twelve_times_is_refused_at_that_step():
    model = parse_geometry(card(**squares(12)))                              # s11 = 1.0001^2048
    assert model.parameters["s11"] == (Fraction(10001, 10000) ** 2048, "ratio")
    where = "geometry.parameters.s12.value"
    e = refusal(card(**squares(13)))
    assert (e.code, e.path) == ("E-DOMAIN", where) and str(e) == f'{where}: a value inside "s11*s11"{WIDE}'


@pytest.mark.parametrize("steps", [20, 24, 64])
def test_longer_squaring_is_refused_at_the_same_step_without_computing_further(steps):
    start = time.perf_counter()
    e = refusal(card(**squares(steps)))
    assert e.path == "geometry.parameters.s12.value" and str(e).endswith(WIDE)
    assert time.perf_counter() - start < 10                                 # 20 steps took minutes before


def test_a_product_of_literals_is_refused_at_the_factor_that_passes_the_bound():
    # 1e9000 needs 29,898 bits and comes back to 1; 1e10000 needs 33,220
    nine = " * ".join(["1e1000"] * 9) + " / " + " / ".join(["1e1000"] * 9)
    assert parse_geometry(card(r={"kind": "ratio", "value": nine})).parameters["r"] == (Fraction(1), "ratio")
    ten = " * ".join(["1e1000"] * 10) + " / " + " / ".join(["1e1000"] * 10)
    e = refusal(card(r={"kind": "ratio", "value": ten}))
    assert (e.code, e.path) == ("E-DOMAIN", "geometry.parameters.r.value") and str(e).endswith(WIDE)


def test_the_bound_holds_in_a_component_field_and_at_a_range_end():
    e = refusal(card(" * ".join(["1e1000"] * 10)))
    assert (e.code, e.path) == ("E-DOMAIN", XMAX) and str(e).endswith(WIDE)
    where = "geometry.parameters.r.range[1]"
    e = refusal(card(r={"kind": "ratio", "value": 1, "range": [0, " * ".join(["1e1000"] * 10)]}))
    assert (e.code, e.path) == ("E-DOMAIN", where) and str(e).endswith(WIDE)


def test_many_operations_on_wide_numbers_are_refused_by_the_work_bound():
    e = refusal(card(r={"kind": "ratio", "value": " * ".join(["1.0000001"] * 20000)}))
    assert (e.code, e.path) == ("E-DOMAIN", "geometry.parameters.r.value")
    assert str(e) == f"geometry.parameters.r.value: {WORK}"


def test_the_work_bound_is_shared_by_the_whole_geometry():
    # each parameter alone is within the bound; together they are not
    wide = " * ".join(["1e1000"] * 9)                                       # 9 operands near 30,000 bits
    one = {"w0": {"kind": "ratio", "value": f"({wide}) / ({wide})"}}
    assert parse_geometry(card(**one)).parameters["w0"] == (Fraction(1), "ratio")
    many = {f"w{k}": {"kind": "ratio", "value": f"({wide}) / ({wide})"} for k in range(200)}
    e = refusal(card(**many))
    assert e.code == "E-DOMAIN" and str(e).endswith(WORK) and e.path.startswith("geometry.parameters.w")


def test_a_long_sum_of_small_numbers_is_read_as_before():
    tree = card(r={"kind": "ratio", "value": " + ".join(["1"] * 200_000)})
    assert parse_geometry(tree).parameters["r"] == (Fraction(200_000), "ratio")


def test_a_parameter_that_names_twenty_thousand_others_is_read_in_time_that_grows_with_their_number():
    names = {f"c{i}": {"value": "1 um"} for i in range(20_000)}
    tree = card(p={"value": " + ".join(names)}, **names)
    start = time.perf_counter()
    document = Document.from_dict(tree)
    assert time.perf_counter() - start < 60                                 # 4,000 took 26 s before
    assert document.exact("geometry.parameters.p.value") == Fraction(20_000, 10 ** 6)


def test_the_order_of_values_and_notes_is_that_of_reading_each_name_when_it_is_reached():
    # a reads b and d; b reads c: the values are recorded c, b, d, a, as when each name is read when reached
    model = parse_geometry(card(a={"value": "b + d"}, b={"value": "c"}, c={"value": "0.0000004 um"},
                                d={"value": "0.0000006 um"}))
    assert list(model.parameters)[:4] == ["c", "b", "d", "a"]
    notes = [d.path for d in model.diagnostics if d.path.startswith("geometry.parameters.")]
    assert notes == ["geometry.parameters.c.value", "geometry.parameters.d.value"]


def test_a_refusal_before_a_later_name_is_still_the_one_reported():
    # the later names are read on trial; a trial that fails is dropped, and what the evaluation meets first wins
    e = refusal(card(a={"value": "b + 1/0 * c"}, b={"value": "1 um"}, c={"value": "nowhere"}))
    assert str(e).startswith("geometry.parameters.a.value: division by zero")
    e = refusal(card(a={"value": "b + c"}, b={"value": "1 um"}, c={"value": "nowhere"}))
    assert (e.code, str(e)) == ("E-KEY-UNKNOWN", "geometry.parameters.c.value: unknown parameter 'nowhere'")
    e = refusal(card(a={"value": "b + c"}, b={"value": "1 um"}, c={"value": "a"}))
    assert str(e) == "geometry.parameters.a: cycle a -> c -> a"
    # a trial reading of a later name that is also named by an earlier one is no cycle
    model = parse_geometry(card(a={"value": "b + c + d"}, b={"value": "d"}, c={"value": "d + d"},
                                d={"value": "1 um"}))
    assert model.parameters["a"] == (Fraction(4 * 10 ** 6), "length")


# ---- Studio: the routes answer the refusal ------------------------------------------------------------------

@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app, raise_server_exceptions=False)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


@pytest.mark.parametrize("route", ["/api/geometry-lab/evaluate", "/api/model3d/check"])
def test_the_3d_routes_answer_the_refusal_of_twenty_four_squarings(client, route):
    start = time.perf_counter()
    reply = client.post(route, json={"doc": card(**squares(24)), "component": "stack3d"})
    assert reply.status_code == 200 and time.perf_counter() - start < 20
    body = reply.json()
    assert body["ok"] is False and body["refused"] == f'geometry.parameters.s12.value: a value inside "s11*s11"{WIDE}'
    if route == "/api/model3d/check":                                       # the lab answers its words alone
        assert body["code"] == "E-DOMAIN" and body["path"] == "geometry.parameters.s12.value"


def test_the_multiphysics_validation_answers_the_refusal_of_twenty_four_squarings(client):
    template = client.get("/api/multiphysics/template").json()
    doc = template.get("doc", template)
    doc["geometry"]["parameters"] = {**doc["geometry"].get("parameters", {}), **squares(24)}
    start = time.perf_counter()
    reply = client.post("/api/multiphysics/validate", json={"doc": doc})
    assert reply.status_code == 200 and time.perf_counter() - start < 20
    body = reply.json()
    assert body["ok"] is False
    assert any(d["code"] == "E-DOMAIN" and d["path"] == "geometry.parameters.s12.value" and WIDE in d["message"]
               for d in body["diagnostics"]), body


def test_the_document_reader_names_the_refusal():
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(card(**squares(24)))
    found = [(d.code, d.path) for d in caught.value.diagnostics if d.severity == "error"]
    assert found == [("E-DOMAIN", "geometry.parameters.s12.value")]
