# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page: the topology and homogenization adapters (``physics2d_topology``,
``physics2d_homogenization``, ``workspace-physics2d-solids.mjs``).

Criteria ST1-ST7, fixed before the implementation (docs/packages/simcase/workspace.md): the route is ``simcase.run`` bit
for bit; the texts are the record's numbers; painted values against numpy; every warning with its code and path; sessions
come back byte for byte; refusals in the kinds' words at the rows their paths name."""
from __future__ import annotations

import copy
import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_physics2d_cases as c  # noqa: E402
from test_studio_physics2d import direct, route, sha  # noqa: E402

from simcase import Document, DocumentError  # noqa: E402
from simcase.studio import app, physics2d_runs  # noqa: E402

EXAMPLES = {"topology": "topology_cantilever2d", "stiffness": "homogenization_fiber_composite",
            "conductivity": "homogenization_via_sheet"}
ENTRY = {"topology": "design", "stiffness": "composite", "conductivity": "sheet"}


def example(name) -> dict:
    doc = c.example(EXAMPLES[name])
    if name == "topology":
        doc["physics"]["design"]["iteration_limit"] = 12
    return doc


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


@pytest.fixture(scope="module")
def runs(client):
    """{name: (document, route record, the run by simcase.run)}, each document with one accepted and one open warning."""
    out = {}
    for name in EXAMPLES:
        doc = example(name)
        material = next(iter(doc["materials"].values()))
        if name == "conductivity":
            material["thermal_conductivity"] = "5e5 W/(m K)"
        else:
            material["youngs_modulus"] = "200 kPa"
        if name == "stiffness":
            material["youngs_modulus"] = {"value": "200 kPa", "accept": {"W-MAGNITUDE": "a soft gel"}}
        status, record, _seconds = route(client, doc)
        assert status["status"] == "done", status
        out[name] = doc, record, direct(doc)
    return out


def values_of(record) -> dict:
    return {label: value for label, value, _unit in record["values"]}


# --------------------------------------------------------------------------- ST1

@pytest.mark.parametrize("name", EXAMPLES)
def test_st1_the_route_is_simcase_run(runs, name):
    _doc, record, result = runs[name]
    arrays = result.arrays()
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(arrays.items())}
    assert np.array_equal(c.f64(record["mesh"]["nodes"]).reshape(-1, 2), arrays["node_coordinates"])
    assert np.array_equal(c.u32(record["mesh"]["triangles"]).reshape(-1, 3), arrays["triangles"])
    # the outline: every edge of one triangle only
    edges = {}
    for t in arrays["triangles"].tolist():
        for i, j in ((0, 1), (1, 2), (2, 0)):
            edges[tuple(sorted((t[i], t[j])))] = edges.get(tuple(sorted((t[i], t[j]))), 0) + 1
    drawn = [tuple(e) for e in c.u32(record["mesh"]["boundary"]["outline"]).reshape(-1, 2).tolist()]
    assert sorted(drawn) == sorted(e for e, n in edges.items() if n == 1)


def test_st1_topology_fields_values_and_history(runs):
    _doc, record, result = runs["topology"]
    s, a = result.summary(), result.arrays()
    fields = {f["name"]: f for f in record["fields"]}
    assert record["default_field"] == "filtered_density" and fields["filtered_density"]["range"] == [0, 1]
    for name in ("filtered_density", "design_density"):
        assert np.array_equal(c.f32(fields[name]["values"]), a[name].astype("<f4"))
    assert not np.array_equal(a["filtered_density"], a["design_density"])
    assert np.array_equal(c.f32(fields["displacement_magnitude"]["values"]),
                          np.linalg.norm(a["displacement"], axis=1).astype("<f4"))
    assert record["history"] == {"title": "Compliance per depth (J/m)", "values": a["compliance_per_depth"].tolist(),
                                 "log": False, "start": 0}
    shown = values_of(record)
    for label, value in (("Updates", s["iteration_count"]),
                         ("Compliance per depth, start", s["initial_compliance_per_depth"]["value"]),
                         ("Compliance per depth, final", s["compliance_per_depth"]["value"]),
                         ("Compliance, start", s["initial_compliance"]["value"]),
                         ("Compliance, final", s["compliance"]["value"]),
                         ("Volume fraction, final", s["final_volume_fraction"]),
                         ("Largest design change of the last update", s["last_relative_update"]),
                         ("Optimality residual, final", s["optimality_residual"]["value"]),
                         ("Largest displacement", s["maximum_displacement"]["value"])):
        assert shown[label] == value, label
    # the plate is 5 mm deep, so the two compliances differ
    assert shown["Compliance, final"] == pytest.approx(0.005 * shown["Compliance per depth, final"], rel=1e-14)
    assert shown["Stopped"].endswith("(iteration_limit)")
    assert s["optimality_residual"]["meaning"] in record["values_note"]


@pytest.mark.parametrize("name", ["stiffness", "conductivity"])
def test_st1_homogenization_table_regions_and_fields(runs, name):
    _doc, record, result = runs[name]
    s, a = result.summary(), result.arrays()
    table, = record["tables"]
    tensor = np.asarray(result.tensor)
    assert [r["name"] for r in table["rows"]] == table["columns"] == s["component_order"]
    assert np.array_equal([r["values"] for r in table["rows"]], tensor)
    fields = {f["name"]: f for f in record["fields"]}
    assert np.array_equal(c.f32(fields["region"]["values"]), a["triangle_regions"])
    assert [label.split(" (")[0] for label in fields["region"]["labels"]] == s["region_names"]
    for region, label in zip(s["region_names"], fields["region"]["labels"]):
        assert s["regions"][region]["material"] in label
        assert values_of(record)[f"Area share of {region}"] == s["regions"][region]["fraction"]
    assert values_of(record)["Cell width"] == s["cell_size"]["values"][0]
    if name == "stiffness":
        for i, case in enumerate(("xx", "yy", "xy")):
            for j, k in enumerate(("xx", "yy", "xy")):
                assert np.array_equal(c.f32(fields[f"stress_{k}_for_{case}"]["values"]), a["stress"][i, :, j].astype("<f4"))
    else:
        for i, axis in enumerate("xy"):
            assert np.array_equal(c.f32(fields[f"heat_flux_for_{axis}"]["values"]),
                                  np.linalg.norm(a["heat_flux"][i], axis=1).astype("<f4"))
            assert np.array_equal(c.f32(fields[f"temperature_for_{axis}"]["values"]), a["temperature"][i].astype("<f4"))


def test_st1_rows_and_columns_are_not_exchanged(client):
    """A tensor that is not symmetric to the last bit shows a transposed table."""
    a = physics2d_runs.adapter("homogenization2d")
    doc = example("stiffness")
    result = direct(doc)
    tensor = np.asarray(result.tensor)
    assert not np.array_equal(tensor, tensor.T)
    assert np.array_equal([r["values"] for r in a.record(result)["tables"][0]["rows"]], tensor)


# --------------------------------------------------------------------------- ST2, ST3, ST4: what the page shows

@pytest.mark.parametrize("name", EXAMPLES)
def test_st2_st4_the_shown_texts(runs, name):
    _doc, record, result = runs[name]
    shown = c.page({"action": "tables", "record": record})
    for (label, value, unit), (got_label, text) in zip(record["values"], shown["values"], strict=True):
        assert label == got_label
        if isinstance(value, str):
            assert text == value
        else:
            number, _, rest = text.partition(" ")
            assert float(number) == float(f"{value:.6g}") and rest == (unit or ""), label
    for table, drawn in zip(record.get("tables", []), shown["tensors"], strict=True):
        assert drawn["title"] == f"{table['title']} ({table['unit']})" and drawn["head"][1:] == table["columns"]
        for row, texts in zip(table["rows"], drawn["rows"], strict=True):
            assert texts[0] == row["name"] and [float(t) for t in texts[1:]] == [float(f"{v:.6g}") for v in row["values"]]
    if name == "topology":
        assert shown["history"]["points"] == [[i, v] for i, v in enumerate(result.arrays()["compliance_per_depth"].tolist())]
    # ST4: every warning of the document and the run, in order, with its code, place and message
    found = [d for d in result.doc.diagnostics if d.severity == "warning"]
    assert found and [w["code"] for w in record["warnings"]] == [d.code for d in found]
    assert len(shown["warnings"]) == len(found)
    for d, line in zip(found, shown["warnings"], strict=True):
        said = d.message                                # an accepted warning is shown without how to accept it
        if d.acknowledged is not None:
            said, how, _ = d.message.partition(" If the value is right, acknowledge it")
            assert how and how not in line
        assert line.startswith(f"{d.code} at {d.path}: {said}")
        assert ("a soft gel" in line) == (d.acknowledged is not None) == (name == "stiffness")


@pytest.mark.parametrize("name, field", [("topology", "filtered_density"), ("stiffness", "region"),
                                         ("stiffness", "stress_xx_for_xx"), ("conductivity", "temperature_for_x")])
def test_st3_painted_values(runs, name, field):
    _doc, record, result = runs[name]
    width, height = 160, 120
    drawn = c.page({"action": "drawn", "record": record, "field": field, "width": width, "height": height})
    x, tris = result.arrays()["node_coordinates"], result.arrays()["triangles"]
    spec = next(f for f in record["fields"] if f["name"] == field)
    stored = c.f32(spec["values"]).astype(float)
    corners = x[tris]
    inverse = np.linalg.inv(np.concatenate([corners, np.ones((len(tris), 3, 1))], axis=2))
    checked = 0
    for i in range(0, width * height, 37):
        value = drawn["values"][i]
        if value is None:
            continue
        px, py = i % width + 0.5, i // width + 0.5
        point = np.array([drawn["center"][0] + (px - width / 2) / drawn["scale"],
                          drawn["center"][1] - (py - height / 2) / drawn["scale"], 1.0])
        weights = np.einsum("j,tjk->tk", point, inverse)
        inside = np.flatnonzero(weights.min(axis=1) >= -1e-9)
        wanted = stored[inside] if spec["where"] == "triangles" else np.einsum("tk,tk->t", weights[inside],
                                                                                stored[tris[inside]])
        assert np.abs(wanted - value).min() <= (0 if field == "region" else 1e-6 * np.abs(stored).max())
        checked += 1
    assert checked > 200
    if field == "filtered_density":
        assert (drawn["min"], drawn["max"]) == (0, 1)
    if field == "region":
        assert drawn["colours"] == 2
        text = c.page({"action": "probe", "record": record, "field": "region",
                       "points": [x.mean(axis=0).tolist()]})["texts"][0]
        assert text.startswith("region = fiber (glass) at x = ")


# --------------------------------------------------------------------------- ST5

@pytest.mark.parametrize("name", EXAMPLES)
def test_st5_sessions_come_back_byte_for_byte(runs, name):
    doc, record, _result = runs[name]
    text = c.page({"action": "session", "doc": doc, "runs": [record]})["text"]
    read = c.page({"action": "read", "text": text})
    assert c.page({"action": "session", "doc": read["document"], "runs": read["runs"]})["text"] == text
    broken = copy.deepcopy(record)
    broken["warnings"][0].pop("path")
    assert "warnings" in c.page({"action": "session", "doc": doc, "runs": [broken]})["error"]


# --------------------------------------------------------------------------- ST6: refusals, setters

REFUSED = [
    ("topology", ["physics.design.volume_fraction"], 1.5, "design"),
    ("topology", ["physics.design.relative_tolerance"], 0.3, "design"),
    ("topology", ["physics.design.filter_radius"], "-1 mm", "design"),
    ("topology", ["physics.design.prescribed_displacement.left.x"], "1 mm", "boundaries.left"),
    ("topology", ["physics.design.traction.left"], ["1 MPa", "0 MPa"], "boundaries.left"),
    ("topology", ["materials.steel.poisson_ratio"], 0.7, "materials.steel"),
    ("stiffness", ["physics.composite.cell"], "half", "cell"),
    ("stiffness", ["physics.composite.plane"], "both", "cell"),
    ("stiffness", ["materials.epoxy.poisson_ratio"], 0.5, "materials.epoxy"),
    ("stiffness", ["materials.glass.youngs_modulus"], "-3 GPa", "materials.glass"),
    ("stiffness", ["mesh.element_size"], "0 um", "element_size"),
    ("conductivity", ["physics.sheet.cell"], 3, "cell"),
    ("conductivity", ["physics.sheet.plane"], "strain", "cell"),
    ("conductivity", ["materials.copper.thermal_conductivity"], "0 W/(m K)", "materials.copper"),
    ("conductivity", ["materials.glass.thermal_conductivity"], None, "materials.glass"),
    ("conductivity", ["mesh.element_size"], "4", "element_size"),
]


@pytest.mark.parametrize("name, where, value, row", REFUSED, ids=[f"{n}-{w[0]}" for n, w, _v, _r in REFUSED])
def test_st6_refusals_in_the_kinds_words_at_their_row(client, name, where, value, row):
    doc = example(name)
    *parents, last = where[0].split(".")
    node = doc
    for key in parents:
        node = node[key]
    if value is None:
        del node[last]
    else:
        node[last] = value
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(copy.deepcopy(doc)).validate()
    reply = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert reply["ok"] is False and reply["detail"] == str(refused.value) and reply["code"] == refused.value.code
    assert c.page({"action": "solid_paths", "doc": doc, "paths": [reply["path"]]}) == [row]


def test_st6_a_mesh_above_the_pages_bound_is_refused_before_the_solve(client):
    doc = example("topology")
    doc["mesh"]["element_size"] = "1.2 mm"
    status, record, _seconds = route(client, doc)
    assert record is None and status["error"]["code"] == "E-MESH-COUNT"
    assert re.search(r"the mesh has \d+ triangles; Studio's 2D page solves at most 40000", status["error"]["detail"])


def test_the_setters_write_what_the_reader_takes():
    doc = example("topology")
    ops = [["setMaterial", "steel", {"youngs_modulus": "70000 MPa", "poisson_ratio": "0.33"}],
           ["setDesign", {"volume_fraction": "0.5", "filter_radius": "10 mm", "iteration_limit": "30", "move_limit": "",
                          "plane": "strain"}],
           ["setBoundary", "top", {"held": "y", "traction": ["2 MPa", "0 MPa"]}],
           ["setBoundary", "right", {"held": "", "traction": ["", ""]}],
           ["setBodyForce", ["0 N/m^3", "-77 kN/m^3"]], ["setElementSize", "5 mm"]]
    out = c.page({"action": "solid_edit", "doc": doc, "ops": ops})["doc"]
    read = Document.from_dict(copy.deepcopy(out))
    read.validate()
    p = read.si["physics"]["design"]
    assert (p["volume_fraction"], p["filter_radius"], p["iteration_limit"], p["plane"]) == (0.5, 0.01, 30, "strain")
    assert p["prescribed_displacement"] == {"left": {"x": 0.0, "y": 0.0}, "top": {"y": 0.0}}
    assert list(p["traction"]) == ["top"] and np.array_equal(p["traction"]["top"], [2e6, 0.0])
    assert np.array_equal(p["body_force_density"], [0.0, -77e3]) and read.si["materials"]["steel"]["youngs_modulus"] == 7e10
    cell = c.page({"action": "solid_edit", "doc": example("stiffness"), "ops": [["setCell", {"cell": "whole", "plane": "stress"}]]})
    assert cell["doc"]["physics"]["composite"] == {"type": "mechanics.homogenization2d", "plane": "stress", "cell": "whole"}


def test_an_input_left_alone_keeps_the_documents_value():
    """A form writes all its inputs; an accepted warning or a tagged value must not be lost with them."""
    doc = example("stiffness")
    kept = {"value": "200 kPa", "accept": {"W-MAGNITUDE": "a soft gel"}}
    doc["materials"]["epoxy"]["youngs_modulus"] = kept
    out = c.page({"action": "solid_edit", "doc": doc,
                  "ops": [["setMaterial", "epoxy", {"youngs_modulus": "200 kPa", "poisson_ratio": "0.4"}]]})["doc"]
    assert out["materials"]["epoxy"] == {"youngs_modulus": kept, "poisson_ratio": 0.4}


@pytest.mark.parametrize("op, message", [
    (["setMaterial", "steel", {"youngs_modulus": "70"}], "Give Young's modulus a unit"),
    (["setMaterial", "steel", {"youngs_modulus": "-1 GPa"}], "must be above 0"),
    (["setDesign", {"volume_fraction": ""}], "Enter the volume fraction"),
    (["setDesign", {"iteration_limit": "2.5"}], "whole number"),
    (["setBoundary", "right", {"held": "", "traction": ["1 MPa", ""]}], "y component as a number"),
    (["setBodyForce", ["1 N", "0 N/m^3"]], "N is not a unit"),
])
def test_the_setters_refuse_in_words(op, message):
    assert message in c.page({"action": "solid_edit", "doc": example("topology"), "ops": [op]})["error"]


def test_every_unit_the_setters_accept_is_the_readers():
    quantity = {"youngs_modulus": ("topology", ["materials", "steel", "youngs_modulus"], "200e9"),
                "thermal_conductivity": ("conductivity", ["materials", "glass", "thermal_conductivity"], None),
                "traction": ("topology", ["physics", "design", "traction", "right"], None),
                "body_force_density": ("topology", ["physics", "design", "body_force_density"], None),
                "length": ("topology", ["physics", "design", "filter_radius"], "0.008")}
    for key, units in c.page({"action": "solid_units"}).items():
        name, path, si = quantity[key]
        for unit, factor in units.items():
            doc = example(name)
            node = doc
            for part in path[:-1]:
                node = node[part]
            text = f"{float(si or 1) / factor!r} {unit}"
            node[path[-1]] = [text, text] if key in ("traction", "body_force_density") else text
            read = Document.from_dict(doc)
            read.validate()
            got = read.si
            for part in path:
                got = got[part]
            assert np.allclose(got, float(si or 1), rtol=1e-12), (key, unit)


# --------------------------------------------------------------------------- the shipped examples

def test_the_shipped_examples_are_the_example_files():
    for file, names in (("topology", ["topology"]), ("homogenization", ["stiffness", "conductivity"])):
        shipped = json.loads((c.STATIC / f"physics2d-{file}-examples.json").read_text(encoding="utf-8"))
        assert [(x["name"], x["document"]) for x in shipped] == [(EXAMPLES[n], c.example(EXAMPLES[n])) for n in names]
