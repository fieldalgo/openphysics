# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A quantity text of a document is held to the digit bound of a bare number text.

``"0.<320,000 digits> um"`` on a parameter, a mesh size or a physics quantity was converted
exactly and read. That took seconds in ``Document.from_dict`` and grew with the square of the
length where the value was used again (Studio's 3D check: half a minute at 80,000 digits), and
``"<320,000 digits> um"`` was refused in a message that repeated all of it. A text with more than
4,300 digits before or after its point is ``E-DOMAIN`` at its path, named by its counts and never
converted; the checks count conversions and message lengths, not seconds.
"""
import copy
import json
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, examples
from physmat import units

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
LIMIT = units.MAX_LITERAL_DIGITS

T_OX = ("geometry", "parameters", "t_ox", "value")
SIZE = ("mesh", "element_size")
SOURCE = ("physics", "heat", "heat_source_density", "Si (top)")
UNIT = {T_OX: "um", SIZE: "um", SOURCE: "W/m^3"}
PATH = {T_OX: "geometry.parameters.t_ox.value", SIZE: "mesh.element_size",
        SOURCE: 'physics.heat.heat_source_density["Si (top)"]'}


def said(digits: int, side: str) -> str:
    return f"a number with {digits:,} digits {side} its point; at most {LIMIT:,} are read on each side"


def edited(keys, value, tree=None) -> dict:
    tree = json.loads(CARD.read_text(encoding="utf-8")) if tree is None else copy.deepcopy(tree)
    node = tree
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = value
    return tree


def first_error(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    return first.code, first.path, first.message


@pytest.fixture
def conversions(monkeypatch):
    seen = []
    exact = units._decimal_fraction

    def counting(text):
        seen.append(len(text))
        return exact(text)
    monkeypatch.setattr(units, "_decimal_fraction", counting)
    return seen


def test_the_bound():
    assert LIMIT == 4300


@pytest.mark.parametrize("keys", [T_OX, SIZE, SOURCE], ids=["parameter", "mesh size", "heat source"])
@pytest.mark.parametrize("digits", [LIMIT + 1, 320000])
@pytest.mark.parametrize("side", ["after", "before"])
def test_a_quantity_text_over_the_bound_is_refused_at_its_path_unconverted(keys, digits, side, conversions):
    number = "0." + "1" * digits if side == "after" else "1" * digits
    code, path, message = first_error(edited(keys, f"{number} {UNIT[keys]}"))
    assert (code, path) == ("E-DOMAIN", PATH[keys])
    assert message in (said(digits, side), f"{PATH[keys]}: {said(digits, side)}")       # a geometry refusal opens with its path
    assert len(message) < 160
    assert max(conversions, default=0) <= 2 * LIMIT + 20, "a text over the bound was converted"


@pytest.mark.parametrize("keys", [T_OX, SIZE, SOURCE], ids=["parameter", "mesh size", "heat source"])
def test_a_quantity_text_at_the_bound_is_read_as_it_was(keys):
    """4,300 digits after the point read, to the value of the same number written short."""
    long = Document.from_dict(edited(keys, "10." + "0" * LIMIT + " " + UNIT[keys]))
    short = Document.from_dict(edited(keys, "10 " + UNIT[keys]))
    assert long.exact(PATH[keys]) == short.exact(PATH[keys]) and isinstance(long.exact(PATH[keys]), Fraction)


def test_an_optical_document_is_held_to_the_same_bound():
    tree = copy.deepcopy(examples.EXAMPLES["soi_strip"])
    name = next(iter(tree["physics"]))
    tree["physics"][name]["vacuum_wavelength"] = "1." + "5" * (LIMIT + 1) + " um"
    assert first_error(tree) == ("E-DOMAIN", f"physics.{name}.vacuum_wavelength", said(LIMIT + 1, "after"))
    tree["physics"][name]["vacuum_wavelength"] = "1.55" + "0" * (LIMIT - 2) + " um"
    assert Document.from_dict(tree).si["physics"][name]["vacuum_wavelength"] == 1.55e-6


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app, raise_server_exceptions=False)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


@pytest.mark.parametrize("route", ["check", "display", "mesh/estimate"])
def test_the_3d_routes_answer_a_parameter_over_the_bound_with_the_refusal(client, route, conversions):
    reply = client.post(f"/api/model3d/{route}", json={"doc": edited(T_OX, "10." + "1" * 320000 + " um")})
    assert reply.status_code == 200 and reply.json()["ok"] is False
    if route == "check":                                                       # the check's answer carries both
        assert reply.json()["code"] == "E-DOMAIN" and reply.json()["path"] == PATH[T_OX]
    assert reply.json()["refused"] == f"{PATH[T_OX]}: {said(320000, 'after')}"
    assert len(reply.text) < 400 and max(conversions, default=0) <= 2 * LIMIT + 20


def test_the_3d_check_of_a_parameter_at_the_bound_converts_no_text_longer_than_the_bound(client, conversions):
    reply = client.post("/api/model3d/check", json={"doc": edited(T_OX, "10." + "0" * LIMIT + " um")})
    assert reply.status_code == 200 and reply.json()["ok"] is True
    assert max(conversions) <= 2 * LIMIT + 20
