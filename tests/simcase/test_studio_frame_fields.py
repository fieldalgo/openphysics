# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What is typed into a field of the 3D frames page, as the page writes it and the reader reads it.

The page's own functions run in Node (studio_frame_runner.mjs, action "typed") with the form the server describes;
the document they write goes to the check route, so a value of the wrong kind (a coordinate written as text) fails.
"""
import json

import pytest
from fastapi.testclient import TestClient

from simcase.studio import app

import studio_frame_cases as c

BLOCK = ("geometry", "frame")


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


@pytest.fixture(scope="module")
def form(client):
    return client.get("/api/form/mechanics.frame3d").json()


def at(tree, *path):
    for k in path:
        tree = tree[k]
    return tree


def typed(form, doc, path, text):
    return c.page({"action": "typed", "form": form, "doc": doc, "path": path, "text": text})


def checked(client, doc):
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert answer.get("ok"), answer
    return answer


def cantilever() -> dict:
    return c.example("frame_cantilever_tip_load")


def general() -> dict:
    """The cantilever with a general section: its points, two second moments and two shear factors."""
    doc = cantilever()
    doc["geometry"]["frame"]["sections"]["bar"] = {
        "shape": "general", "cross_section_area": "300 cm^2", "second_moment_of_area": ["22500 cm^4", "2500 cm^4"],
        "torsion_constant": "7000 cm^4", "shear_correction_factor": [0.85, 0.85],
        "section_points": [["150 mm", "50 mm"], ["-150 mm", "-50 mm"]]}
    return doc


# ------------------------------------------------------------------ values without a unit are numbers

@pytest.mark.parametrize("path, text, value", [
    ("geometry.frame.nodes.tip", "2, 0.5, -1e-3", [2, 0.5, -1e-3]),
    ("geometry.frame.members.cantilever.orientation", "0, 0, 1", [0, 0, 1]),
    ("geometry.frame.sections.bar.shear_correction_factor", "0.8, 0.9", [0.8, 0.9]),
    ("geometry.frame.subdivision_count", "4", 4)])
def test_a_value_without_a_unit_is_written_as_numbers(client, form, path, text, value):
    base = general()
    doc = typed(form, base, path, text)["doc"]
    assert at(doc, *path.split(".")) == value
    checked(client, doc)


# ------------------------------------------------------------------ the text of a field

def test_the_text_a_field_shows_reads_back_as_its_value(client, form):
    for base in (general(), c.case("points"), c.case("segments"), c.case("springs")):
        checked(client, base)
        fields = c.page({"action": "fields", "form": form, "doc": base})["fields"]
        assert len(fields) > 10
        for f in fields:
            assert f["back"] == f["value"], f


def test_section_points_keep_their_pairs(client, form):
    path = "geometry.frame.sections.bar.section_points"
    answer = typed(form, general(), path, "150 mm, 50 mm; -150 mm, 25 mm;0 mm,0 mm")
    assert answer["before"] == "150 mm, 50 mm; -150 mm, -50 mm"
    assert at(answer["doc"], *path.split(".")) == [["150 mm", "50 mm"], ["-150 mm", "25 mm"], ["0 mm", "0 mm"]]
    checked(client, answer["doc"])
    assert at(typed(form, general(), path, "1 mm, 2 mm")["doc"], *path.split(".")) == [["1 mm", "2 mm"]]


def test_an_object_without_a_text_shows_its_json(form):
    doc = cantilever()
    load = doc["physics"]["frame"]["nodal_loads"][0]
    for value, text in (({"value": "-20 kN", "accept": {"W": "why"}}, '{"value":"-20 kN","accept":{"W":"why"}}'),
                        (["0 kN", {"value": 1}], '0 kN, {"value":1}')):
        load["force"] = value
        assert typed(form, doc, "physics.frame.nodal_loads[0].force", "")["before"] == text


def test_text_that_is_no_number_goes_to_the_reader_as_typed(client, form):
    doc = typed(form, cantilever(), "geometry.frame.nodes.tip", "2 m, 0, 0")["doc"]
    assert at(doc, *BLOCK, "nodes", "tip") == ["2 m", 0, 0]
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert "geometry.frame.nodes.tip[0]" in str(answer)


# ------------------------------------------------------------------ a unit switch rewrites every form of a value

def tagged() -> dict:
    """The case with point loads: every vector as {unit, values}, and the steel's modulus as an accepted value."""
    doc = c.case("points")
    doc["materials"] = {"steel": {"youngs_modulus": {"value": "210 GPa", "accept": {"W-MAGNITUDE": "as measured"}},
                                  "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}}
    for member in doc["geometry"]["frame"]["members"].values():
        member["material"] = "steel"
    entry = next(iter(doc["physics"].values()))
    for load in entry.get("nodal_loads", []) + entry["member_loads"]:
        for key in ("force", "moment"):
            if key in load:
                parts = [text.split(" ", 1) for text in load[key]]
                assert len({unit for _, unit in parts}) == 1
                load[key] = {"unit": parts[0][1], "values": [float(number) for number, _ in parts]}
    return doc


def switch(client, form, doc, group, unit):
    asked = c.page({"action": "units", "form": form, "doc": doc, "group": group, "unit": unit})
    answers = client.post("/api/form/convert", json=asked["request"]).json()["items"]
    return json.loads(c.page({"action": "apply", "doc": doc, "items": asked["items"], "answers": answers})["text"])


def test_a_unit_switch_rewrites_vectors_with_their_unit_apart(client, form):
    base = tagged()
    want = checked(client, base)["loads"]
    groups = c.page({"action": "groups", "form": form, "doc": base})["groups"]
    menus = {name: g["menu"] for g in groups for name in g["names"]}
    for name, key in (("force", "force"), ("applied_moment", "moment")):
        for unit in menus[name]:
            doc = switch(client, form, base, [name], unit)
            loads = next(iter(doc["physics"].values()))["member_loads"]
            values = [load[key] for load in loads if key in load]
            assert values and all(set(v) == {"unit", "values"} and v["unit"] == unit for v in values)
            assert checked(client, doc)["loads"] == want, unit


def test_a_unit_switch_rewrites_an_accepted_value_and_keeps_its_reason(client, form):
    doc = switch(client, form, tagged(), ["youngs_modulus"], "MPa")
    assert doc["materials"]["steel"]["youngs_modulus"] == {"value": "210000 MPa",
                                                           "accept": {"W-MAGNITUDE": "as measured"}}
    checked(client, doc)


# ------------------------------------------------------------------ Apply without a change

FORCE = "physics.frame.nodal_loads[0].force"
KEPT = [(FORCE, {"unit": "kN", "values": [0, 0, -20]}), (FORCE, ["0 kN", "0 kN", "-20 kN"]),
        (FORCE, {"value": "-20 kN", "accept": {"W": "why"}}), (FORCE, ["0 kN", "0 kN", {"value": "-20 kN"}]),
        ("geometry.frame.subdivision_count", 4), ("geometry.frame.nodes.tip", [2, 0, 0]),
        ("geometry.frame.nodes.tip", ["2 m", 0, 0]), ("geometry.frame.sections.bar.width", "100 mm"),
        ("geometry.frame.sections.bar.width", 100), ("physics.frame.held.root", ["clamped"])]
RIGHTED = [("geometry.frame.subdivision_count", "4", 4), ("geometry.frame.nodes.tip", ["2", "0", "0"], [2, 0, 0]),
           ("geometry.frame.nodes.tip", ["2", 0, 0], [2, 0, 0]), ("physics.frame.held.root", "clamped", ["clamped"]),
           (FORCE, "0 kN, 0 kN, -20 kN", ["0 kN", "0 kN", "-20 kN"])]


def test_apply_without_a_change_keeps_the_value_or_puts_its_kind_right(form):
    changes = [[path, value, None] for path, value in KEPT] + [[path, value, None] for path, value, _ in RIGHTED]
    got = c.page({"action": "applied", "form": form, "doc": cantilever(), "changes": changes})["values"]
    assert got == [None] * len(KEPT) + [value for _, _, value in RIGHTED]


@pytest.mark.parametrize("path, value", [(path, value) for path, _, value in RIGHTED])
def test_a_righted_value_is_read(client, form, path, value):
    checked(client, typed(form, cantilever(), path, str(value) if isinstance(value, int) else ", ".join(
        map(str, value)))["doc"])
