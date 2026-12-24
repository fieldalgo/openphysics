# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D frames: the routes (form_api.py, frame_runs.py), their records and the page's answers
(workspace-frame.mjs).

Pre-registered (fixed before implementation, 2026-12-22; never loosened; amendment 1):
- F1: for eight edit scripts (a node and a member, a section, a point load, a partial line load, a spring, a release, a
  count, a unit switch), the document text the page saves equals, byte for byte, this test's own edits written by the
  registered serializer (studio_shell_cases.js_json); an unedited example saves as its file.
- F2: for the four frame examples and three documents with point loads, segments and springs, the run route's arrays
  equal simcase.run's (SHA-256 of every array); the record's float64 arrays equal the result's bitwise (float32 shapes
  equal the result cast to float32).
- F3: every number the page shows (values, reactions and springs, end forces, stresses, the mode list, the probe at
  every station of every diagram, the scale labels and the jump markers' spacing) equals the record value it names,
  written to the digits shown by an ECMAScript toPrecision written here; on all seven documents; and on the records a
  saved session gives back (amendment 7).
- F4: every unit of every menu the page offers, on three documents: results within 1e-10 of the original; the shown
  numbers are the same text.
- F5: drawn diagram ordinates equal value × stated scale along the registered local axis at every station (1e-12 of
  the model's extent); deformed stations equal x + s u; arrows equal |load| × stated scale with the document's loads
  in SI and global axes (computed here); local axes equal member_axes; every point load is marked at its position
  (amendment 4); mode shapes are x + s φ.
- F6: at least 20 refusals (the check's, the run's, Studio's size bound) shown with the kind's message at the field
  its path names; W-NODE-ON-MEMBER shown on its node; a one-part member of a modes document gives the information
  line (amendment 5).
- F7: the five record fixtures (studio_frame_fixtures.py) under Haswell and SkylakeX.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import time

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document
from simcase.studio import app, frame_runs as fr

import studio_frame_cases as c

STATIC, MODES, BUCKLING = fr.STATIC, fr.MODES, fr.BUCKLING
DIAGRAMS = [("N", "normal_force", None, 1, "N"), ("Vy", "shear_force", 0, 1, "N"), ("Vz", "shear_force", 1, 2, "N"),
            ("T", "torsional_moment", None, 1, "N m"), ("My", "bending_moment", 0, 2, "N m"),
            ("Mz", "bending_moment", 1, 1, "N m")]
KILO = {"N": "kN", "N m": "kN m", "N/m": "kN/m"}


@pytest.fixture(scope="module")
def client():
    fr.runs.runs.clear()
    with TestClient(app) as cl:
        yield cl
    fr.runs.runs.clear()


@pytest.fixture(scope="module")
def solved(client):
    """Each registered document run through the route once: (record, direct result)."""
    out = {}
    for name in c.DOCS:
        doc = c.case(name)
        run_id, status = c.done(client, doc)
        assert status["status"] == "done", (name, status)
        record = client.get(f"/api/frame/runs/{run_id}/record").json()
        out[name] = (record, direct(doc))
    return out


def direct(doc):
    return simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def at(tree, path):
    for k in path:
        tree = tree[k]
    return tree


P = c.js_precision


# ----------------------------------------------------------------------------- F1

@pytest.mark.parametrize("name", list(c.SCRIPTS))
def test_f1_the_page_saves_the_documents_this_test_writes(name):
    base, ops = c.SCRIPTS[name]
    mine = c.document_text(c.apply_ops(c.case(base), ops))
    theirs = c.page({"action": "edit", "doc": c.case(base), "ops": ops})["text"]
    assert theirs == mine
    Document.from_dict(json.loads(theirs)).validate()


def test_f1_a_unit_switch_saves_the_texts_physmat_writes(client):
    from physmat import units
    base, group, unit = c.UNIT_SCRIPT
    doc = c.case(base)
    form = client.get(f"/api/form/{STATIC}").json()
    asked = c.page({"action": "units", "form": form, "doc": doc, "group": group, "unit": unit})
    answers = client.post("/api/form/convert", json=asked["request"]).json()["items"]
    theirs = c.page({"action": "apply", "doc": doc, "items": asked["items"], "answers": answers})["text"]
    mine = copy.deepcopy(doc)                 # this test's own edit: every force text of the document in N
    for load in mine["physics"]["frame"]["nodal_loads"]:
        load["force"] = [units.format(units.convert(t, "force").value, "force", unit) for t in load["force"]]
    assert theirs == c.document_text(mine)
    assert len(asked["items"]) == 6


def test_f1_a_unit_switch_takes_values_in_the_readers_other_notations(client):
    """A load written {"unit", "values"} and a modulus with an accepted warning had no unit menu and stayed in their units."""
    base, _group, _unit = c.UNIT_SCRIPT
    plain = c.case(base)
    plain["materials"] = {"own_steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}}
    plain["geometry"]["frame"]["members"]["top"]["material"] = "own_steel"
    doc, loads = copy.deepcopy(plain), plain["physics"]["frame"]["nodal_loads"]
    for load in doc["physics"]["frame"]["nodal_loads"]:
        numbers, given = zip(*(text.split(" ", 1) for text in load["force"]), strict=True)
        assert len(set(given)) == 1
        load["force"] = {"unit": given[0], "values": [json.loads(n) for n in numbers]}
    reason = {"W-MAGNITUDE": "checked"}
    doc["materials"]["own_steel"]["youngs_modulus"] = {"value": "210 GPa", "accept": reason}
    form = client.get(f"/api/form/{STATIC}").json()
    menus = c.page({"action": "groups", "form": form, "doc": doc})["groups"]
    assert menus == c.page({"action": "groups", "form": form, "doc": plain})["groups"]
    out = doc
    for group, unit in (("force", "N"), ("youngs_modulus", "MPa")):
        asked = c.page({"action": "units", "form": form, "doc": out, "group": [group], "unit": unit})
        answers = client.post("/api/form/convert", json=asked["request"]).json()["items"]
        out = json.loads(c.page({"action": "apply", "doc": out, "items": asked["items"], "answers": answers})["text"])
    assert [load["force"]["unit"] for load in out["physics"]["frame"]["nodal_loads"]] == ["N"] * len(loads)
    assert out["materials"]["own_steel"]["youngs_modulus"] == {"value": "210000 MPa", "accept": reason}
    assert Document.from_dict(out).si == Document.from_dict(plain).si


def test_f1_an_unedited_example_saves_as_its_file():
    for name in c.NAMES:
        text = (c.EXAMPLES / f"{name}.json").read_text(encoding="utf-8")
        got = c.page({"action": "saved", "doc": json.loads(text), "source": text})["text"]
        assert got == text
    shipped = json.loads((c.STATIC / "frame-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == list(c.NAMES)
    for x in shipped:
        assert x["text"] == (c.EXAMPLES / f"{x['name']}.json").read_text(encoding="utf-8")
        assert x["document"] == json.loads(x["text"])


# ----------------------------------------------------------------------------- F2

@pytest.mark.parametrize("name", list(c.DOCS))
def test_f2_the_route_is_simcase_run_and_its_record_the_result(solved, name):
    record, result = solved[name]
    arrays = result.arrays()
    assert record["result_sha256"] == {k: sha(v) for k, v in arrays.items()}
    got = c.record_arrays(record)
    for k, v in got.items():
        want = np.asarray(arrays[k])
        if v.dtype == np.float32:
            assert np.array_equal(v, want.astype(np.float32).ravel()), k
        elif v.dtype == np.float64:
            assert np.array_equal(v, want.astype(np.float64).reshape(v.shape)), k
        else:
            assert np.array_equal(v, want.reshape(v.shape)), k
    if record["kind"] == STATIC:
        for k in fr.STATION + fr.NODAL:
            assert got[k].dtype == np.float64, k


# ----------------------------------------------------------------------------- F3

def _diagram_value(arrays, array, comp, i, k):
    a = arrays[array]
    return float(a[i, k] if comp is None else a[i, k, comp])


def _shown_checks(record, shown, summary, arrays):
    """Every shown number against the value it names."""
    count = 0
    for row in shown["values"]:
        value = at(record, row["at"])
        unit = row["text"].split(" ", 1)[1] if " " in row["text"] else ""
        assert row["text"] == (P(value) + (" " + unit if unit else "")), row
        count += 1
    for row in shown["nodes"]:
        tagged = record["values"][row["table"]][row["node"]][row["what"]]
        assert row["texts"] == [P(v) for v in tagged["values"]], row
        assert row["unit"] == tagged["unit"]
        count += 3
    if record["kind"] == STATIC:
        names = ("normal_force", "shear_force_y", "shear_force_z", "torsional_moment", "bending_moment_y",
                 "bending_moment_z")
        for row in shown["ends"]:
            want = [summary["end_forces"][row["member"]][row["end"]][n]["value"] for n in names]
            assert row["values"] == want, row
            assert row["texts"] == [P(v) for v in want], row
            count += 6
        for row in shown["stresses"]:
            s = summary["maximum_normal_stress"].get(row["member"])
            if s is None:
                assert row["text"] in ("not available", "없음") and row["member"] in summary.get(
                    "maximum_normal_stress_not_available", [])
            else:
                assert row["text"] == f"{P(s['value']['value'])} {s['value']['unit']}", row
                assert row["at"] == f"{P(s['position']['value'])} {s['position']['unit']}", row
                count += 2
        model = record["model"]
        nodes = c.b64(model["nodes"], "<f8").reshape(-1, 3)
        conn = c.b64(model["connectivity"], "<i4").reshape(-1, 2)
        member_of = c.b64(model["member_of_element"], "<i4")
        ends = c.b64(model["member_ends"], "<i4").reshape(-1, 2)
        for d_id, array, comp, _axis, unit in DIAGRAMS:
            for row in shown["probes"][d_id]:
                i, k = row["i"], row["k"]
                assert row["station"] == k                       # the probe snaps to the station it is on
                value = _diagram_value(arrays, array, comp, i, k)
                distance = float(np.linalg.norm(nodes[conn[i, 0]] - nodes[ends[member_of[i], 0]])
                                 + arrays["position"][i, k])
                assert row["value"] == value
                assert abs(row["distance"] - distance) <= 1e-12 * max(1.0, distance)
                assert f": {P(value)} {unit} " in row["text"] and f" {P(row['distance'])} m " in row["text"], row
                count += 2
            s = shown["scales"][d_id]
            if s["scale"]:
                assert s["text"] == f"1 {KILO[unit]} = {P(s['scale'] * 1000)} m"
                count += 1
        assert shown["scales"]["deformed"]["text"] == f"× {P(shown['scales']['deformed']['scale'])}"
        for j in shown["jumps"]:
            block = record["document"]["geometry"]["frame"]
            name = model["member_names"][j["member"]]
            member = block["members"][name]
            a, b = (np.asarray(block["nodes"][member[e]], float) for e in ("start", "end"))
            parts = member.get("subdivision_count", block.get("subdivision_count", 1))
            stations = next(iter(record["document"]["physics"].values())).get("station_count", 11)
            scale = {"m": 1.0, "mm": 1e-3}[block["length_unit"]]
            spacing = float(np.linalg.norm(b - a)) * scale / parts / (stations - 1)
            assert abs(j["spacing"] - spacing) <= 1e-12 * spacing
            assert j["text"] == f"jump at this load; stations are {P(j['spacing'])} m apart"
            count += 1
    else:
        factor = "frequency" if record["kind"] == MODES else "load_factor"
        for j, row in enumerate(shown["modes"]):
            v = float(arrays[factor][j])
            assert row["factor"] == v
            assert row["text"] == (f"{P(v)} Hz" if record["kind"] == MODES else P(v))
            assert row["torsion"] == P(arrays["torsion_energy_fraction"][j])
            if record["kind"] == MODES:
                assert row["mass"] == f"{P(arrays['modal_mass'][j])} kg"
            count += 3
    return count


@pytest.mark.parametrize("name", list(c.DOCS))
def test_f3_every_shown_number_is_the_record_value_to_the_digits_shown(solved, name):
    record, result = solved[name]
    shown = c.page({"action": "shown", "record": record})
    count = _shown_checks(record, shown, result.summary(), result.arrays())
    assert count > 0
    print(f"F3 {name}: {count} shown numbers")
    # amendment 7: the records a saved session gives back show the same numbers
    back = c.page({"action": "session", "doc": record["document"], "records": [record], "source": None})["records"][0]
    assert back == record
    assert c.page({"action": "shown", "record": back}) == shown


# ----------------------------------------------------------------------------- F4

def _rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    scale = float(np.max(np.abs(b))) if b.size else 0.0
    return float(np.max(np.abs(a - b)) / scale) if scale > 0 else float(np.max(np.abs(a)) if a.size else 0.0)


@pytest.mark.parametrize("name", c.UNIT_DOCS)
def test_f4_every_unit_of_every_menu_keeps_the_solved_case(client, name):
    doc = c.case(name)
    kind = next(iter(doc["physics"].values()))["type"]
    form = client.get(f"/api/form/{kind}").json()
    ref = direct(doc)
    ref_record = json.loads(json.dumps(fr.record_of("f4", doc, fr.record_body(ref))))
    ref_shown = c.page({"action": "shown", "record": ref_record})
    groups = c.page({"action": "groups", "form": form, "doc": doc})["groups"]
    switched = 0
    for g in groups:
        for unit in g["menu"]:
            asked = c.page({"action": "units", "form": form, "doc": doc, "group": g["names"], "unit": unit})
            answers = client.post("/api/form/convert", json=asked["request"]).json()["items"]
            text = c.page({"action": "apply", "doc": doc, "items": asked["items"], "answers": answers})["text"]
            new = json.loads(text)
            result = direct(new)
            a, b = result.arrays(), ref.arrays()
            worst = max(_rel(a[k], b[k]) for k in b)
            assert worst <= 1e-10, (g["names"], unit, worst)
            rec = json.loads(json.dumps(fr.record_of("f4", new, fr.record_body(result))))
            shown = c.page({"action": "shown", "record": rec})
            assert shown["values"] == ref_shown["values"] and shown.get("ends") == ref_shown.get("ends"), (g, unit)
            switched += 1
    print(f"F4 {name}: {len(groups)} menus, {switched} unit switches")
    assert switched >= 10


# ----------------------------------------------------------------------------- F5

def _si_loads(doc, axes, member_names):
    """The document's loads in SI and global axes, written here from the read document."""
    d = Document.from_dict(copy.deepcopy(doc))
    d.validate()
    p = next(iter(d.si["physics"].values()))
    out = []
    for load in p.get("nodal_loads") or []:
        for key in ("force", "moment"):
            if key in load:
                out.append((key, np.asarray(load[key], float)))
    for load in p.get("member_loads") or []:
        k = member_names.index(load["member"])
        turn = (lambda v: axes[k].T @ np.asarray(v, float)) if load.get("axes") == "local" else (
            lambda v: np.asarray(v, float))
        if "distance" in load:
            for key in ("force", "moment"):
                if key in load:
                    out.append((key, turn(load[key])))
        elif "from" in load or "line_force_density_end" in load:
            out.append(("line", turn(load["line_force_density"])))
            out.append(("line", turn(load.get("line_force_density_end", load["line_force_density"]))))
        elif "line_force_density" in load:
            out += [("line", turn(load["line_force_density"]))] * 3
    return out, p.get("gravitational_acceleration")


@pytest.mark.parametrize("name", list(c.DOCS))
def test_f5_the_drawn_geometry_is_numpys(solved, name):
    from galerkin.frame3d import member_axes
    record, result = solved[name]
    drawn = c.page({"action": "drawn", "record": record})
    arrays = result.arrays()
    model = result.model
    nodes = np.asarray(model.nodes)
    extent = float(np.linalg.norm(nodes.max(0) - nodes.min(0)))
    first = [model.elements_of[n][0] for n in model.member_names]
    axes = np.asarray(member_axes(nodes, [model.members[i] for i in first]))
    assert np.array_equal(np.asarray(drawn["axes"]).reshape(-1, 3, 3), axes)
    for k, i in enumerate(first):                          # x̂ along the member, ŷ and ẑ across it, right-handed
        d = nodes[model.members[i].end] - nodes[model.members[i].start]
        assert np.allclose(axes[k, 0], d / np.linalg.norm(d), rtol=0, atol=1e-14)
        assert np.allclose(np.cross(axes[k, 0], axes[k, 1]), axes[k, 2], rtol=0, atol=1e-14)
    scales = drawn["scales"]
    checked = 0
    if record["kind"] == STATIC:
        S = arrays["position"].shape[1]
        conn = arrays["member_connectivity"]
        member_of = arrays["member_of_element"]
        base = np.empty((len(conn), S, 3))
        for i in range(len(conn)):
            base[i] = nodes[conn[i, 0]] + arrays["position"][i][:, None] * axes[member_of[i], 0][None, :]
        for d_id, array, comp, axis, _unit in DIAGRAMS:
            g = drawn["diagrams"][d_id]
            values = arrays[array] if comp is None else arrays[array][..., comp]
            want_tip = base + values[..., None] * scales[d_id] * axes[member_of][:, None, axis, :]
            assert np.max(np.abs(np.asarray(g["base"]).reshape(base.shape) - base)) <= 1e-12 * extent
            assert np.max(np.abs(np.asarray(g["tip"]).reshape(base.shape) - want_tip)) <= 1e-12 * extent, d_id
            checked += values.size
        want = base + scales["deformed"] * arrays["station_displacement"]
        assert np.max(np.abs(np.asarray(drawn["deformed"]).reshape(base.shape) - want)) <= 1e-12 * extent
        checked += base.size // 3
        # amendment 4: every point load is marked at its position
        block = record["document"]["geometry"]["frame"]
        si = Document.from_dict(copy.deepcopy(record["document"]))
        si.validate()
        loads = [x for x in next(iter(si.si["physics"].values())).get("member_loads") or [] if "distance" in x]
        marks = drawn["jumps"]
        assert len(marks) == sum(("force" in x) + ("moment" in x) for x in loads)
        for mark in marks:
            name_k = model.member_names[mark["member"]]
            start = nodes[model.members[first[mark["member"]]].start]
            want_at = start + mark["distance"] * axes[mark["member"], 0]
            assert np.max(np.abs(np.asarray(mark["at"]) - want_at)) <= 1e-12 * extent
            assert any(x["member"] == name_k and x["distance"] == mark["distance"] for x in loads)
        del block
    else:
        key = "mode_displacement" if record["kind"] == MODES else "buckling_displacement"
        phi = arrays[key].astype(np.float32)
        for j, shape in enumerate(drawn["modes"]):
            assert np.max(np.abs(np.asarray(shape).reshape(-1, 3) - (nodes + phi[j]))) <= 1e-12 * extent
            checked += len(nodes)
    loads, gravity = _si_loads(record["document"], axes, list(model.member_names))
    # line loads are drawn as glyphs (arrows along [from, to] with an envelope), checked against the engine's segments
    # in test_studio_frame_glyphs.py (G4); the arrows here are the nodal and point loads and gravity
    loads = [x for x in loads if x[0] != "line"]
    arrows = [a for a in drawn["arrows"] if a["what"] != "gravity"]
    assert len(arrows) == len([x for x in loads if np.linalg.norm(x[1]) > 0])
    want = sorted((round(float(np.linalg.norm(v)), 9), what) for what, v in loads if np.linalg.norm(v) > 0)
    got = sorted((round(float(np.linalg.norm(a["value"])), 9), "line" if a["what"] == "line" else a["what"])
                 for a in arrows)
    assert got == want
    for a in drawn["arrows"]:
        if a["what"] != "gravity":
            scale = scales["force" if a["what"] == "force" else "moment" if a["what"] == "moment" else "line"]
            assert a["scale"] == scale
            assert abs(a["length"] - np.linalg.norm(a["value"]) * scale) <= 1e-12 * extent
            checked += 1
    if gravity is not None:
        g = [a for a in drawn["arrows"] if a["what"] == "gravity"]
        assert len(g) == 1 and np.array_equal(g[0]["value"], np.asarray(gravity, float))
    print(f"F5 {name}: {checked} drawn values")


# ----------------------------------------------------------------------------- F6

def _m(base, fn):
    d = c.case(base)
    fn(d)
    return d


Pe = lambda d: d["physics"]["frame"]            # noqa: E731
Gb = lambda d: d["geometry"]["frame"]           # noqa: E731
#: (label, document, code, path): the check's refusals
REFUSALS = [
    ("unknown key", _m("portal", lambda d: Pe(d).__setitem__("loads", [])), "E-KEY-UNKNOWN", "physics.frame.loads"),
    ("start node unknown", _m("portal", lambda d: Gb(d)["members"]["top"].__setitem__("start", "Q")),
     "E-SELECTION-UNKNOWN", "geometry.frame.members.top.start"),
    ("section unknown", _m("portal", lambda d: Gb(d)["members"]["top"].__setitem__("section", "none")),
     "E-SELECTION-UNKNOWN", "geometry.frame.members.top.section"),
    ("force in metres", _m("portal", lambda d: Pe(d)["nodal_loads"][0].__setitem__("force", ["10 m", "0 kN", "0 kN"])),
     "E-UNIT-DIMENSION", "physics.frame.nodal_loads[0].force[0]"),
    ("negative width", _m("portal", lambda d: Gb(d)["sections"]["beam"].__setitem__("width", "-200 mm")),
     "E-DOMAIN", "geometry.frame.sections.beam.width"),
    ("missing mode_count", _m("beam_modes", lambda d: Pe(d).pop("mode_count")), "E-KEY-MISSING",
     "physics.frame.mode_count"),
    ("modes without parts", _m("beam_modes", lambda d: Gb(d).pop("subdivision_count")), "E-KEY-MISSING",
     "geometry.frame.subdivision_count"),
    ("load on unknown member", _m("portal", lambda d: Pe(d).__setitem__("member_loads", [
        {"member": "zz", "distance": "1 m", "force": ["0 kN", "0 kN", "1 kN"]}])),
     "E-SELECTION-UNKNOWN", "physics.frame.member_loads[0].member"),
    ("distance past the end", _m("portal", lambda d: Pe(d).__setitem__("member_loads", [
        {"member": "top", "distance": "9 m", "force": ["0 kN", "0 kN", "1 kN"]}])),
     "E-DOMAIN", "physics.frame.member_loads[0].distance"),
    ("from after to", _m("portal", lambda d: Pe(d).__setitem__("member_loads", [
        {"member": "top", "from": "4 m", "to": "1 m", "line_force_density": ["0 kN/m", "0 kN/m", "-1 kN/m"]}])),
     "E-DOMAIN", "physics.frame.member_loads[0].to"),
    ("release of uy", _m("portal", lambda d: Gb(d)["members"]["top"].__setitem__("released", {"start": ["uy"]})),
     "E-VALUE-FORM", "geometry.frame.members.top.released.start[0]"),
    ("held component", _m("portal", lambda d: Pe(d)["held"].__setitem__("A", ["clamp"])), "E-VALUE-FORM",
     "physics.frame.held.A[0]"),
    ("spring in N", _m("springs", lambda d: Pe(d)["springs"]["D"].__setitem__("ux", "5 N")), "E-UNIT-DIMENSION",
     "physics.frame.springs.D.ux"),
    ("loads in modes", _m("beam_modes", lambda d: Pe(d).__setitem__("nodal_loads", [])), "E-CONTRACT",
     "physics.frame.nodal_loads"),
    ("stations in buckling", _m("column_buckling", lambda d: Pe(d).__setitem__("station_count", 11)), "E-CONTRACT",
     "physics.frame.station_count"),
    ("mode_count in static", _m("portal", lambda d: Pe(d).__setitem__("mode_count", 2)), "E-CONTRACT",
     "physics.frame.mode_count"),
    ("orientation along the member", _m("portal", lambda d: Gb(d)["members"]["left"].__setitem__(
        "orientation", [0, 0, 1])), "E-CONTRACT", "geometry.frame.members.left"),
    ("zero length", _m("portal", lambda d: Gb(d)["members"]["top"].__setitem__("end", "B")), "E-DOMAIN",
     "geometry.frame.members.top.end"),
    ("tube inside out", _m("segments", lambda d: Gb(d)["sections"]["pipe"].__setitem__("tube_inner_radius", "70 mm")),
     "E-DOMAIN", "geometry.frame.sections.pipe"),
    ("zero parts", _m("portal", lambda d: Gb(d).__setitem__("subdivision_count", 0)), "E-DOMAIN",
     "geometry.frame.subdivision_count"),
    ("over the kind's bound", _m("portal", lambda d: Gb(d).__setitem__("subdivision_count", 70000)), "E-DOMAIN",
     "geometry.frame.subdivision_count"),
    ("unknown material", _m("portal", lambda d: Gb(d)["members"]["top"].__setitem__("material", "physmat:unobtainium")),
     "E-LIBRARY-UNKNOWN", "geometry.frame.members.top.material"),
    ("length unit", _m("portal", lambda d: Gb(d).__setitem__("length_unit", "furlong")), "E-UNIT-NOT-ACCEPTED",
     "geometry.frame.length_unit"),
    ("node not a triple", _m("portal", lambda d: Gb(d)["nodes"].__setitem__("A", [0, 0])), "E-CONTRACT",
     "geometry.frame.nodes.A"),
    ("unused node", _m("portal", lambda d: Gb(d)["nodes"].__setitem__("Z", [9, 9, 9])), "E-CONTRACT",
     "geometry.frame.nodes.Z"),
    ("torsional_buckling text", _m("column_buckling", lambda d: Pe(d).__setitem__("torsional_buckling", "yes")),
     "E-VALUE-FORM", "physics.frame.torsional_buckling"),
    ("gravity not a vector", _m("segments", lambda d: Pe(d).__setitem__("gravitational_acceleration", "9.81 m/s^2")),
     "E-VALUE-FORM", "physics.frame.gravitational_acceleration"),
]


def _field(doc, path):
    return c.page({"action": "refusal", "doc": doc, "path": path})


@pytest.mark.parametrize("case", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_f6_the_checks_refusal_is_shown_at_its_field(client, case):
    label, doc, code, path = case
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert not answer["ok"] and answer["code"] == code and answer["path"] == path, answer
    where = _field(doc, path)
    # the field the path names, or (a key the page does not show, an unknown key) its nearest shown ancestor; never
    # a field outside the path
    assert where["field"] is not None and (path == where["field"] or path.startswith(where["field"])), where
    exact = {p for p in where["shown"] if path.startswith(p)}
    assert where["field"] == max(exact, key=len)
    assert where["group"] != "document" or path.startswith("physics.frame.loads")


def test_f6_the_run_refuses_a_mechanism_at_its_entry(client):
    doc = _m("portal", lambda d: Pe(d).__setitem__("held", {}))
    run_id, status = c.done(client, doc)
    assert status["status"] == "failed"
    err = status["error"]
    assert err["code"] == "E-CONTRACT" and err["path"] == "physics.frame" and "mechanism" in err["detail"]
    assert "node" in err["detail"]                       # the free motions are named by node
    where = _field(doc, err["path"])
    assert where["field"] == "physics.frame" and where["group"] == "study"


def test_f6_studios_size_bound_is_refused_before_solving(client):
    doc = _m("portal", lambda d: Gb(d).__setitem__("subdivision_count", fr.N_RUN // 3 + 1))
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert answer["ok"] and not answer["runnable"]
    refusal = answer["run_refusal"]
    assert refusal["path"] == "geometry.frame.subdivision_count" and f"at most {fr.N_RUN}" in refusal["detail"]
    assert "simcase.run" in refusal["detail"] and "python -m simcase run" in refusal["detail"]
    run_id, status = c.done(client, doc)
    assert status["status"] == "failed" and status["error"]["path"] == refusal["path"]
    assert status["error"]["detail"] == refusal["detail"]
    assert _field(doc, refusal["path"])["field"] == refusal["path"]


def test_f6_a_node_on_a_member_is_shown_as_information_on_the_node(client):
    def add(d):
        Gb(d)["nodes"]["M"] = [3, 0, 4]
        Gb(d)["nodes"]["T"] = [3, 0, 6]
        Gb(d)["members"]["post"] = {"start": "M", "end": "T", "section": "beam", "material": c.STEEL,
                                    "orientation": [1, 0, 0]}
    doc = _m("portal", add)
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert answer["ok"], answer
    info = [i for i in answer["information"] if i["code"] == "W-NODE-ON-MEMBER"]
    assert info and info[0]["path"] == "geometry.frame.nodes.M" and "lies on member top" in info[0]["message"]
    lines = c.page({"action": "info", "check": answer})["lines"]
    assert any(x["path"] == "geometry.frame.nodes.M" and x["text"] == info[0]["message"] for x in lines)
    assert "geometry.frame.nodes.M" in _field(doc, "geometry.frame.nodes.M")["shown"]


def test_f6_a_one_part_member_of_a_modes_document_gives_the_information_line(client):
    doc = _m("beam_modes", lambda d: Gb(d)["members"][next(iter(Gb(d)["members"]))].__setitem__("subdivision_count", 1))
    member = next(iter(Gb(doc)["members"]))
    answer = client.post("/api/frame/check", json={"doc": doc}).json()
    assert answer["ok"] and answer["one_part_members"] == [member]
    lines = c.page({"action": "info", "check": answer})["lines"]
    line = [x for x in lines if x["code"] == "one-part"]
    assert line and line[0]["path"] == f"geometry.frame.members.{member}"
    assert f"Member {member} is solved in one part" in line[0]["text"] and "at least 16 parts" in line[0]["text"]
    ok = client.post("/api/frame/check", json={"doc": c.case("beam_modes")}).json()
    assert ok["one_part_members"] == []
    static = client.post("/api/frame/check", json={"doc": c.case("cantilever")}).json()
    assert static["one_part_members"] == []                       # a static member of one part is exact at its ends


def test_a_runs_warnings_are_in_its_record():
    doc = _m("beam_modes", lambda d: Gb(d).__setitem__("subdivision_count", 1))
    entry = next(iter(doc["physics"].values()))
    found, = json.loads(json.dumps(fr.record_of("w1", doc, fr.record_body(direct(doc)))))["warnings"]
    assert found["code"] == "W-FRAME-SUBDIVISION" and "too high" in found["message"] and found["acknowledged"] is None
    entry["accept"] = {"W-FRAME-SUBDIVISION": "a rough look"}
    found, = fr.record_of("w2", doc, fr.record_body(direct(doc)))["warnings"]
    assert found["acknowledged"] == "a rough look"


def test_f6_counts_at_least_twenty_refusals():
    assert len(REFUSALS) + 2 >= 20


# ----------------------------------------------------------------------------- routes

def test_the_form_route_answers_any_registered_type(client):
    for kind in (STATIC, MODES, BUCKLING, "mechanics.plate2d", "thermal.steady2d"):
        form = client.get(f"/api/form/{kind}").json()
        assert form["type"] == kind and form["fields"]
    frame = client.get(f"/api/form/{STATIC}").json()
    patterns = {f["pattern"]: f for f in frame["fields"]}
    assert patterns["physics.*.springs.*.ux"]["quantity"] == "translational_spring_stiffness"
    assert frame["quantities"]["force"]["menu"] == ["mN", "N", "kN"]
    assert "physics.*.mode_count" in patterns and patterns["physics.*.mode_count"]["kind"] == "refused"
    modes = {f["pattern"] for f in client.get(f"/api/form/{MODES}").json()["fields"]}
    assert "geometry.frame.members.*.released.start[]" in modes
    assert client.get("/api/form/no.such_type").status_code == 404


def test_the_convert_route_keeps_si_values_exactly(client):
    items = [{"text": "10 kN", "quantity": "force", "unit": "N"}, {"text": "0.3 m", "quantity": "height", "unit": "mm"},
             {"text": "x", "quantity": "force", "unit": "N"}, {"text": "1 N", "quantity": "force", "unit": "furlong"}]
    got = client.post("/api/form/convert", json={"items": items}).json()["items"]
    assert got[0] == {"text": "10000 N", "si": 10000.0} and got[1] == {"text": "300 mm", "si": 0.3}
    assert "error" in got[2] and "error" in got[3]
    assert client.post("/api/form/convert", json={"items": "x"}).status_code == 400


def test_cancel_ends_a_run(client):
    doc = _m("portal", lambda d: Gb(d).__setitem__("subdivision_count", 3000))
    reply = client.post("/api/frame/run", json={"doc": doc}).json()
    cancelled = client.post(f"/api/frame/runs/{reply['run']}/cancel").json()
    assert cancelled["status"] in ("cancelled", "done", "failed")
    if cancelled["status"] == "cancelled":
        status = client.get(f"/api/frame/runs/{reply['run']}").json()
        assert status["status"] == "cancelled"
        assert client.get(f"/api/frame/runs/{reply['run']}/record").status_code == 409


def test_finished_runs_are_held_within_their_byte_cap(monkeypatch):
    runs = fr.FrameRuns()
    monkeypatch.setattr(fr, "HELD_BYTES", 250)
    for k in range(4):
        r = fr.Run(f"r{k}", {})
        r.status, r.nbytes = "done", 100
        runs.runs[r.id] = r
    runs._prune()
    assert list(runs.runs) == ["r2", "r3"]


def test_the_estimate_is_the_registered_fit():
    assert math.isclose(fr.estimate(STATIC, 8330), 7.01) and fr.estimate(STATIC, 0) is None
    assert math.isclose(fr.estimate(BUCKLING, 8330), 7.01 + 9.38)


# ----------------------------------------------------------------------------- F7

@pytest.mark.parametrize("name", c.FIXTURES)
def test_f7_the_record_fixtures_hold(name):
    import studio_frame_fixtures as fx
    want = json.loads(fx.record_path(name).read_text(encoding="utf-8"))
    problems, w64, w32 = fx.compare(fx.fresh_record(name), want)
    print(f"F7 {name}: float64 {w64:.2e}, float32 {w32:.2e}")
    assert not problems, problems


def test_f7_the_comparison_catches_a_changed_value():
    import studio_frame_fixtures as fx
    want = json.loads(fx.record_path("portal").read_text(encoding="utf-8"))
    got = copy.deepcopy(want)
    got["values"]["strain_energy"]["value"] *= 1 + 1e-6
    assert fx.compare(got, want)[0] == ["values.strain_energy.value (1.00e-06)"]
    a = c.b64(want["stations"]["bending_moment"]["values"], "<f8").copy()
    a[int(np.argmax(np.abs(a)))] *= 1 + 1e-6
    got = copy.deepcopy(want)
    got["stations"]["bending_moment"]["values"] = __import__("base64").b64encode(a.tobytes()).decode()
    assert any(p.startswith("stations.bending_moment.values") for p in fx.compare(got, want)[0])


def test_a_refusal_comes_with_the_korean_sentence_of_its_code(client):
    """The page shows it before the reader's English; a refused word that is not ASCII is quoted as it was typed."""
    from physmat.units import DIAGNOSTIC_CODES
    doc = c.case("portal")
    next(iter(doc["physics"].values()))["held"]["A"] = ["고정"]
    checked = client.post("/api/frame/check", json={"doc": doc}).json()
    run, end = client.post("/api/frame/run", json={"doc": doc}).json()["run"], time.monotonic() + 60
    while (status := client.get(f"/api/frame/runs/{run}").json())["status"] == "running" and time.monotonic() < end:
        time.sleep(0.05)
    for answer in (checked, status["error"]):
        assert answer["code"] == "E-VALUE-FORM"
        assert answer["korean"] == DIAGNOSTIC_CODES["E-VALUE-FORM"]["ko"]
        assert '"고정" is not one of' in answer["detail"] and "\\u" not in answer["detail"]
