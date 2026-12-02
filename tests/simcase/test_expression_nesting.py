# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A geometry expression nests at most 64 levels, and parameters are read without descending.

The expression parser descends once per open parenthesis and per prefix sign, and it read a
parameter that names another by descending into that one's expression. An expression of 250
parentheses, six parameters each 64 parentheses deep, or 150 parameters each naming the next
(written last first) raised a bare ``RecursionError``; how deep was too deep depended on the
caller's own stack and on the order of the keys.

One expression takes 64 levels of parentheses and prefix signs, counted together; more is
``E-DOMAIN`` at its path. A parameter another one names is read by a loop, not by descent, so a
chain of any length reads, in either key order, to the same values.
"""
import json
import time
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, parse_geometry
from simcase.geometry_document import GeometryError

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
XMAX = "geometry.components.stack3d.domain.xmax"
SAID = "the expression nests more than 64 levels of parentheses and signs"


def card(xmax=None, **parameters) -> dict:
    tree = json.loads(CARD.read_text(encoding="utf-8"))
    tree["geometry"]["parameters"] = {**parameters, **tree["geometry"]["parameters"]}
    if xmax is not None:
        tree["geometry"]["components"]["stack3d"]["domain"]["xmax"] = xmax
    return tree


def errors(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]


def xmax_of(tree) -> Fraction:
    return Document.from_dict(tree).exact(XMAX)


def parentheses(levels: int, inner: str = "200") -> str:
    return "(" * levels + inner + ")" * levels


def signs(levels: int, inner: str = "200") -> str:
    return "-" * levels + inner


def mixed(levels: int, inner: str = "200") -> str:
    """``-(-(... inner ...))``: a sign and a parenthesis by turns, ``levels`` in all."""
    return "-(" * (levels // 2) + ("-" if levels % 2 else "") + inner + ")" * (levels // 2)


FORMS = {"parentheses": parentheses, "signs": signs, "mixed": mixed}


@pytest.mark.parametrize("form", FORMS)
def test_sixty_four_levels_read_and_sixty_five_are_refused(form):
    assert xmax_of(card(FORMS[form](64))) == xmax_of(card("200"))                 # an even count of signs
    assert errors(card(FORMS[form](65))) == [("E-DOMAIN", XMAX, f"{XMAX}: {SAID}")]


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("levels", [66, 250, 400, 5000, 100000])
def test_a_deeper_expression_is_refused_and_does_not_raise(form, levels):
    assert errors(card(FORMS[form](levels))) == [("E-DOMAIN", XMAX, f"{XMAX}: {SAID}")]


@pytest.mark.parametrize("form", FORMS)
def test_the_bound_holds_at_a_parameter_and_at_a_range_end(form):
    where = "geometry.parameters.r.value"
    assert Document.from_dict(card(r={"kind": "ratio", "value": FORMS[form](64, "2")})).exact(where) == 2
    assert errors(card(r={"kind": "ratio", "value": FORMS[form](65, "2")})) == [("E-DOMAIN", where, f"{where}: {SAID}")]
    where = "geometry.parameters.r.range[1]"
    ranged = {"kind": "ratio", "value": 1, "range": [0, FORMS[form](65, "2")]}
    assert errors(card(r=ranged)) == [("E-DOMAIN", where, f"{where}: {SAID}")]


def test_levels_are_those_open_at_once_not_the_count_of_parentheses_or_signs():
    flat = " + ".join(["(1)"] * 500) + " - " + " - ".join(["-1"] * 500)                 # 500 pairs, 500 prefix signs
    assert xmax_of(card(flat)) == xmax_of(card("1000"))
    assert xmax_of(card(" + ".join(["1"] * 20000))) == xmax_of(card("20000"))
    assert xmax_of(card(parentheses(64, parentheses(0, "100")) + " + " + parentheses(64, "100"))) == xmax_of(card("200"))
    assert xmax_of(card("400 - " + signs(64, "200"))) == xmax_of(card("200"))            # the first minus is no prefix
    assert errors(card("400 - " + signs(65, "200"))) == [("E-DOMAIN", XMAX, f"{XMAX}: {SAID}")]


def test_an_unbalanced_expression_keeps_its_words():
    assert errors(card("((200)"))[0][2] == f'{XMAX}: missing \')\' in "((200)"'
    assert errors(card("(200))"))[0][2] == f'{XMAX}: unexpected ")" in expression "(200))"'
    assert "missing ')'" in errors(card("(" * 64 + "200"))[0][2]
    assert errors(card("(" * 65 + "200")) == [("E-DOMAIN", XMAX, f"{XMAX}: {SAID}")]     # the bound is met first


def chain(links: int, descending: bool, wrap=lambda inner: inner) -> dict:
    """``p0 = "1 um"`` and ``p_k = p_(k-1) + p0``, written last first (``descending``) or first last."""
    order = range(links - 1, 0, -1) if descending else range(1, links)
    body = {f"p{k}": {"value": wrap(f"p{k - 1} + p0")} for k in order}
    first = {"p0": {"value": "1 um"}}
    return {**body, **first} if descending else {**first, **body}


@pytest.mark.parametrize("links", [64, 150, 400, 5000])
def test_a_chain_of_parameters_reads_in_either_key_order_to_the_same_values(links):
    documents = [Document.from_dict(card(f"200 + (p{links - 1} - p{links - 1})", **chain(links, descending)))
                 for descending in (True, False)]
    last = f"geometry.parameters.p{links - 1}.value"
    assert documents[0].exact(last) == documents[1].exact(last) == Fraction(links, 10 ** 6)        # metres
    values = [{k: v["value"] for k, v in d.si["geometry"]["parameters"].items()} for d in documents]
    assert values[0] == values[1] and len(values[0]) == links + 2
    assert documents[0].exact(XMAX) == documents[1].exact(XMAX)


def test_six_parameters_each_sixty_four_levels_deep_read():
    tree = card("p5", **chain(6, True, wrap=lambda inner: parentheses(64, inner)))
    assert Document.from_dict(tree).exact("geometry.parameters.p5.value") == Fraction(6, 10 ** 6)


@pytest.mark.parametrize("descending", [True, False], ids=["last first", "first last"])
def test_sixty_five_levels_in_one_link_are_refused_at_that_link(descending):
    parameters = chain(150, descending)
    parameters["p70"] = {"value": parentheses(65, "p69 + p0")}
    where = "geometry.parameters.p70.value"
    assert errors(card("p149", **parameters)) == [("E-DOMAIN", where, f"{where}: {SAID}")]


def geometry_error(tree) -> GeometryError:
    with pytest.raises(GeometryError) as caught:
        parse_geometry(tree)
    return caught.value


def test_a_cycle_keeps_its_words():
    error = geometry_error(card(a={"value": "b"}, b={"value": "a"}))
    assert str(error) == "geometry.parameters.a: cycle a -> b -> a" and error.path == "geometry.parameters.a"
    error = geometry_error(card(a={"value": "a + a"}))
    assert str(error) == "geometry.parameters.a: cycle a -> a"
    error = geometry_error(card(a={"value": "b"}, b={"value": "c + via_w"}, c={"value": "2 * b"}))
    assert str(error) == "geometry.parameters.b: cycle b -> c -> b"
    long = {f"q{k}": {"value": f"q{(k + 1) % 300}"} for k in range(300)}                 # a cycle of 300 names
    assert str(geometry_error(card(**long))) == "geometry.parameters.q0: cycle " + " -> ".join(
        [f"q{k}" for k in range(300)] + ["q0"])


def test_the_refusal_inside_a_named_parameter_is_the_one_reported_and_where_it_was():
    """What is wrong in a parameter is said of that parameter, whoever names it and in whatever order."""
    for descending in (True, False):
        parameters = chain(150, descending)
        parameters["p70"] = {"value": "p69 + nowhere"}
        error = geometry_error(card("p149", **parameters))
        assert (error.code, error.path) == ("E-KEY-UNKNOWN", "geometry.parameters.p70.value")
        assert str(error) == "geometry.parameters.p70.value: unknown parameter 'nowhere'"
    # what stands before the name in the same expression is still judged first
    error = geometry_error(card(a={"value": "(1 + ) + b"}, b={"value": "nowhere"}))
    assert error.path is None and str(error).startswith("geometry.parameters.a.value: ")
    error = geometry_error(card(a={"value": "b + (1 + )"}, b={"value": "nowhere"}))
    assert str(error) == "geometry.parameters.b.value: unknown parameter 'nowhere'"


def test_a_rounding_note_of_a_parameter_is_given_once_however_often_it_is_read_again():
    plain = Document.from_dict(card(a={"value": "0.0000004 um"}, b={"value": "1 um"}))
    renamed = Document.from_dict(card(a={"value": "0.0000004 um", "range": ["0 um", "c + c"]}, c={"value": "b"},
                                      b={"value": "1 um"}))
    def notes(document):
        return [(d.code, d.path) for d in document.diagnostics if d.path.startswith("geometry.parameters.a")]
    assert notes(plain) == notes(renamed) and len(notes(plain)) == 1


def test_five_thousand_parameters_are_read_in_time_that_grows_with_their_number():
    start = time.perf_counter()
    Document.from_dict(card("p4999", **chain(5000, True)))
    assert time.perf_counter() - start < 60


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app, raise_server_exceptions=False)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


@pytest.mark.parametrize("levels", [65, 400])
def test_the_3d_check_answers_the_refusal(client, levels):
    """400 parentheses were a 500 "Internal Server Error"."""
    reply = client.post("/api/model3d/check", json={"doc": card(parentheses(levels))})
    assert reply.status_code == 200
    assert reply.json() == {"ok": False, "refused": f"{XMAX}: {SAID}", "code": "E-DOMAIN", "path": XMAX,
                            "feature_index": None}


def test_the_3d_check_reads_a_long_chain_written_last_first(client):
    reply = client.post("/api/model3d/check", json={"doc": card("200 + (p399 - p399)", **chain(400, True))})
    assert reply.status_code == 200 and reply.json()["ok"] is True
