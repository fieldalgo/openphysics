# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's plates and shells: the route (shell_runs.py), its records and the page's answers (workspace-shell.mjs).

Pre-registered (fixed before implementation, 2026-12-22; never loosened; amendment A1):
- P1: for each edit script (one per case, and the section switch), the document text the page saves equals, byte
  for byte, this test's own edits written with the registered serializer (studio_shell_cases.js_json); the document
  validates.
- P2: the route's solve equals simcase.run of the same document: SHA-256 of every result array; the record's arrays
  equal the result's (vertex rows, float32 where stored so).
- P3: every number the page shows (values, laminate tables, probes, colour bars) equals the engine value rounded to
  the digits shown (ECMAScript toPrecision, written here independently), in the unit shown.
- P4: every unit choice of every unit menu rewrites the document; each document solves to arrays with rel <= 1e-10
  of the original; the shown numbers are the same text.
- P5: the drawn values against numpy on the result arrays, rel <= 1e-6 (float32): nodal values, magnitudes and
  components, per-triangle components, the deformed positions; ε(z) = ε⁰ + z κ at each ply interface of a laminated
  plate. A1: at a shell facet whose frame is not the global axes, the shown moments are the facet-frame ones, the
  global-axes moment differs by more than 1e-3 of max|M|, and the drawn e1 is the frame's e1 (cosine >= 0.999).
- P6: at least 15 refusals the kind documents: the page shows the check's (or the run's) message unchanged at the
  field its path names; no record is written.
- P: route runs of (p1), (s1) <= 5 s, (p2), (s2) <= 20 s; a grid over 8,192 triangles refused before solving.
"""
from __future__ import annotations

import copy
import hashlib
import json
import time

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document, DocumentError
from simcase.studio import app, shell_runs as s

import studio_shell_cases as c

BUDGET = {"p1": 5.0, "s1": 5.0, "p2": 20.0, "s2": 20.0}


@pytest.fixture
def client():
    s.runs.runs.clear()                      # order-independent: no run of another test file
    with TestClient(app) as cl:
        yield cl
    s.runs.runs.clear()


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def direct(doc):
    return simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


# ----------------------------------------------------------------------------- P1

@pytest.mark.parametrize("name", list(c.SCRIPTS))
def test_p1_the_page_saves_the_documents_this_test_writes(name):
    base, ops = c.SCRIPTS[name]
    mine = c.document_text(c.apply_ops(c.example(base), ops))
    theirs = c.page({"action": "edit", "doc": c.example(base), "ops": ops})["text"]
    assert theirs == mine
    Document.from_dict(json.loads(theirs)).validate()


def test_p1_an_unedited_example_saves_as_its_file():
    for name in c.NAMES:
        text = (c.EXAMPLES / f"{c.NAMES[name]}.json").read_text(encoding="utf-8")
        assert c.page({"action": "edit", "doc": json.loads(text), "ops": []})["text"] == text


# ----------------------------------------------------------------------------- P2 and P

@pytest.mark.parametrize("name", c.CASES)
def test_p2_p_the_route_is_simcase_run_and_its_record_the_result(client, name):
    doc = c.case(name)
    t0 = time.monotonic()
    run_id, status = c.done(client, doc)
    seconds = time.monotonic() - t0
    assert status["status"] == "done", status
    route = s.runs.get(run_id).result
    ref = direct(doc)
    a, b = route.arrays(), ref.arrays()
    assert a.keys() == b.keys()
    assert {k: sha(v) for k, v in a.items()} == {k: sha(v) for k, v in b.items()}
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    got = c.record_arrays(record)
    n = len(b["node_coordinates"])
    assert np.array_equal(got["node_coordinates"], b["node_coordinates"])
    assert np.array_equal(got["triangles"], b["triangles"])
    for k in record["nodal"]:
        assert np.array_equal(got[k], np.asarray(b[k])[:n].astype(np.float32)), k
    for k in record["triangle"]:
        assert np.array_equal(got[k], np.asarray(b[k]).astype(np.float32)), k
    if "frame_transform" in b:
        assert np.array_equal(got["frame_transform"], np.asarray(b["frame_transform"]).astype(np.float32))
    assert record["values"]["strain_energy"] == ref.summary()["strain_energy"]
    if name in BUDGET:
        print(f"P {name}: {seconds:.2f} s, record {len(json.dumps(record))} bytes")
        assert seconds <= BUDGET[name], seconds


def test_p_a_grid_over_the_bound_is_refused_before_solving(client):
    doc = c.example("s1")
    doc["mesh"]["subdivision_count"] = [65, 64]
    answer = client.post("/api/shell/check", json={"doc": doc}).json()
    assert not answer["ok"] and answer["path"] == "mesh.subdivision_count" and answer["code"] == "E-MESH-COUNT"
    assert "8320 triangles" in answer["detail"] and "at most 8192" in answer["detail"]
    reply = client.post("/api/shell/run", json={"doc": doc})
    assert reply.status_code == 400 and not s.runs.runs


# ----------------------------------------------------------------------------- P3

def _value_rows(record):
    return {k: v for k, v in c.page({"action": "shown", "record": record, "vertices": [0], "triangles": [0]})
            ["values"]}


@pytest.mark.parametrize("name", c.CASES)
def test_p3_every_shown_number_is_the_engine_value_to_the_digits_shown(client, name):
    doc = c.case(name)
    run_id, _ = c.done(client, doc)
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    result = s.runs.get(run_id).result
    a, summary = result.arrays(), result.summary()
    n, t = len(a["node_coordinates"]), len(a["triangles"])
    vertices, triangles = [0, n // 2, n - 1], [0, t // 2, t - 1]
    answer = c.page({"action": "shown", "record": record, "vertices": vertices, "triangles": triangles})
    p = c.js_precision
    values = dict(answer["values"])
    assert values["Strain energy"] == f"{p(summary['strain_energy']['value'])} J"
    assert values["Largest displacement"] == f"{p(summary['maximum_displacement']['value'])} m"
    total = summary["reaction_force_total"]
    assert values["Summed reaction"] == (f"{p(total[0])} N" if len(total) == 1 else f"[{', '.join(map(p, total))}] N")
    if "laminate" in summary:
        for key, matrix in summary["laminate"].items():
            assert answer["laminate"][key]["rows"] == [[p(v) for v in row] for row in matrix], key
    else:
        assert answer["laminate"] is None
    count = 0
    for key, texts in answer["probes"].items():
        field, comp = key.split("|")
        spec = record["nodal"].get(field) or record["triangle"][field]
        engine = np.asarray(a[field], float)
        where = vertices if field in record["nodal"] else triangles
        rows = engine[:n] if field in record["nodal"] else engine
        if comp == "magnitude":
            vals = np.linalg.norm(rows, axis=1)
        elif comp == "value":
            vals = rows
        else:
            vals = rows[:, spec["components"].index(comp)]
        label = "vertex" if field in record["nodal"] else "triangle"
        for i, text in zip(where, texts):
            shown = text.split(" = ")[1].rsplit(f" at {label} ", 1)
            assert shown[1] == str(i)
            assert shown[0] == f"{p(vals[i])} {spec['unit']}", (key, i, text)
            count += 1
        bar = answer["bars"][key]
        assert bar == {"min": f"{p(vals_all(rows, comp, spec).min())} {spec['unit']}",
                       "max": f"{p(vals_all(rows, comp, spec).max())} {spec['unit']}"}, key
    print(f"P3 {name}: {count} probe texts, {len(answer['bars'])} colour bars")


def vals_all(rows, comp, spec):
    """Every value of a field and component, the engine's (the colour bar's range)."""
    r = np.asarray(rows, float)
    if comp == "magnitude":
        return np.sqrt(np.sum(r ** 2, axis=1))
    if comp == "value":
        return r
    return r[:, spec["components"].index(comp)]


# ----------------------------------------------------------------------------- P4

_MENUS = {"length_unit": ["m", "cm", "mm", "um"], "modulus": ["Pa", "kPa", "MPa", "GPa"],
          "length": ["m", "cm", "mm", "um"], "pressure": ["Pa", "kPa", "MPa"], "force": ["N", "mN", "kN"],
          "angle": ["deg", "rad"], "temperature_gradient": ["K/m", "K/mm"], "expansion": ["1/K", "ppm/K"]}


@pytest.mark.parametrize("name", c.CASES)
def test_p4_unit_switching_keeps_the_solved_case(name):
    """Each unit choice of each menu appears in one of four documents (the k-th document takes each menu's k-th unit,
    cycling), each written by the page's switches in turn and solved."""
    doc = c.case(name)
    ref = direct(doc)
    b = ref.arrays()
    shown_ref = None
    worst = 0.0
    for k in range(4):
        switched = doc
        for kind, units in _MENUS.items():
            switched = c.page({"action": "switch", "doc": switched, "kind": kind, "unit": units[k % len(units)]})["doc"]
        assert switched != doc or k == 0
        result = direct(switched)
        a = result.arrays()
        for key in b:
            worst = max(worst, rel(a[key], b[key]) if np.max(np.abs(b[key])) > 0 else float(np.max(np.abs(a[key]))))
        record = s.record_of("p4", switched, result)
        rows = _value_rows(record)
        shown_ref = shown_ref or rows
        assert rows == shown_ref, (k, rows, shown_ref)
    print(f"P4 {name}: worst rel {worst:.2e}")
    assert worst <= 1e-10, worst


# ----------------------------------------------------------------------------- P5 and A1

@pytest.mark.parametrize("name", c.CASES)
def test_p5_the_drawn_values_are_numpys(client, name):
    doc = c.case(name)
    run_id, _ = c.done(client, doc)
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    a = s.runs.get(run_id).result.arrays()
    n, t = len(a["node_coordinates"]), len(a["triangles"])
    scale, tri = 123.0, t // 3
    answer = c.page({"action": "drawn", "record": record, "doc": doc, "scale": scale, "triangle": tri})
    worst = 0.0
    for key, values in answer["fields"].items():
        field, comp = key.split("|")
        spec = record["nodal"].get(field) or record["triangle"][field]
        rows = np.asarray(a[field], float)[:n] if field in record["nodal"] else np.asarray(a[field], float)
        expect = (np.linalg.norm(rows, axis=1) if comp == "magnitude" else rows if comp == "value"
                  else rows[:, spec["components"].index(comp)])
        if np.max(np.abs(expect)) > 0:
            worst = max(worst, rel(values, expect))
            assert rel(values, expect) <= 1e-6, key
        else:
            assert np.max(np.abs(values)) <= 1e-30, key
    xyz = np.zeros((n, 3))
    xyz[:, :a["node_coordinates"].shape[1]] = a["node_coordinates"]
    if record["kind"] == "mechanics.plate2d":
        xyz[:, 2] += scale * a["deflection"][:n]
        if "displacement" in a:
            xyz[:, :2] += scale * np.asarray(a["displacement"])[:n]
    else:
        xyz += scale * np.asarray(a["displacement"])[:n]
    assert rel(np.reshape(answer["positions"], (n, 3)), xyz) <= 1e-6
    if "through" in answer:
        layers = next(iter(doc["physics"].values()))["layers"]
        z = np.concatenate([[0.0], np.cumsum([c._si(layer["thickness"], "length") for layer in layers])])
        z -= z[-1] / 2
        assert np.allclose(answer["interfaces"], z, rtol=0, atol=1e-15)
        eps = np.array([a["strain"][tri] + zk * a["curvature"][tri] for zk in z])
        got = np.array([p["strain"] for p in answer["through"]])
        assert rel(got, eps) <= 1e-6
        print(f"P5 {name}: ε(z) at {len(z)} interfaces of triangle {tri}, rel {rel(got, eps):.2e}")
    if record["kind"] == "mechanics.shell3d":
        p = a["node_coordinates"][a["triangles"]].mean(axis=1)
        facet = int(np.argmax(np.abs(p[:, 1])))
        assert answer["facet"] == facet
        r = np.asarray(a["frame_transform"][facet])
        aligned = abs(abs(r[0] @ [1, 0, 0]) - 1) < 1e-3 and abs(abs(r[1] @ [0, 1, 0]) - 1) < 1e-3 \
            and abs(abs(r[2] @ [0, 0, 1]) - 1) < 1e-3
        assert not aligned, r
        m = np.asarray(a["moment_per_width"][facet], float)
        assert rel(answer["facet_moment"], m) <= 1e-6
        local = np.array([[m[0], m[2], 0.0], [m[2], m[1], 0.0], [0.0, 0.0, 0.0]])
        glob = r.T @ local @ r
        shown_as_global = np.array([glob[0, 0], glob[1, 1], glob[0, 1]])
        difference = float(np.max(np.abs(shown_as_global - m)) / np.max(np.abs(m)))
        e1 = np.asarray(answer["frame"]["e1"], float)
        cosine = float(e1 @ r[0] / np.linalg.norm(e1) / np.linalg.norm(r[0]))
        print(f"A1 {name}: facet {facet}, global-axes moment differs by {difference:.3e} of max|M|, e1 cosine "
              f"{cosine:.6f}")
        assert difference > 1e-3 and cosine >= 0.999
    print(f"P5 {name}: worst rel {worst:.2e}")


# ----------------------------------------------------------------------------- P6

@pytest.mark.parametrize("name, drop, path", [
    ("plate_laminate_reserve", (), "laminate"), ("shell_laminate_cylinder", ("laminate",), "failure"),
    ("shell_ply_discount_panel", ("laminate", "failure"), "study.type")])
def test_laminate_documents_are_refused_by_name(client, name, drop, path):
    """Studio does not show named laminates or ply failure: the route and the page refuse them, naming the key."""
    doc = json.loads((c.ROOT / "examples/simcase" / f"{name}.json").read_text(encoding="utf-8"))
    (key, e), = doc["physics"].items()
    for k in drop:
        del e[k]
    for route in ("check", "run"):
        r = client.post(f"/api/shell/{route}", json={"doc": doc}).json()
        assert "does not show named laminates or ply failure" in r["detail"]
        assert r["path"] == (path if path == "study.type" else f"physics.{key}.{path}")
    assert not s.runs.runs


# ----------------------------------------------------------------------------- the mesh check (registered 2026-12-23)

def _checked(name, cells=None):
    doc = c.example(name)
    doc["results"] = {"mesh_check": True}
    if cells:
        doc["mesh"]["subdivision_count"] = list(cells)
    return doc


#: case, cells, the second grid, whether its change is within the limit (None: not said here)
MESH_CHECKS = {"an isotropic plate": ("p1", None, "half", None), "a ply-stack plate": ("p2", (8, 8), "half", None),
               "a shell above the limit": ("s2", (8, 8), "half", False),
               "a shell far above it": ("s2", (4, 4), "half", False), "a shell below it": ("s2", (16, 16), "half", True),
               "twice the cells": ("s2", (3, 3), "twice", False), "twice, below it": ("s2", (5, 5), "twice", True)}


@pytest.mark.parametrize("label", list(MESH_CHECKS))
def test_the_mesh_check_shown_is_the_engines(client, label):
    """M1, M3: the record's entry is the summary's of a direct run, every shown number the entry's, the drawn arrays
    the same bits as without the check."""
    name, cells, second, within = MESH_CHECKS[label]
    doc = _checked(name, cells)
    run_id, status = c.done(client, doc)
    assert status["status"] == "done", status
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    entry = record["values"]["mesh_check"]
    want = json.loads(json.dumps(direct(doc).summary()["mesh_check"]))
    assert {k: v for k, v in entry.items() if k != "solve_seconds"} == \
        {k: v for k, v in want.items() if k != "solve_seconds"}
    plain = copy.deepcopy(doc)
    del plain["results"]
    off = json.loads(json.dumps(s.record_of("off", plain, direct(plain))))
    assert all(record[k] == off[k] for k in ("mesh", "nodal", "triangle", "frame"))
    assert entry["second_grid"] == second
    shown = c.page({"action": "mesh", "record": record})
    percent, total = (f"{100 * entry[k]:.3g} %" for k in ("displacement_change", "displacement_change_with_rigid_motion"))
    assert percent in entry["statement"] and total in entry["statement"]
    if within is not None:
        assert shown["en"]["shown"] is within
    assert shown["en"]["shown"] == ("next_step" not in entry)
    own = " × ".join(map(str, entry["cells"]))
    for lang, unproven in (("en", "is not shown to be right"), ("ko", "옳다고 확인되지 않았")):
        view = shown[lang]
        grids, change, stress = (row[1] for row in view["rows"])
        assert own in grids and " × ".join(map(str, entry["second_cells"])) in grids
        assert percent in change and total in change
        assert (unproven in view["verdict"]) == ("not shown to be right" in entry["statement"])
        if "von_mises_stress_change" in entry:
            assert stress.startswith(f"{100 * entry['von_mises_stress_change']:.3g} %")
        else:
            assert "layers" in next(iter(doc["physics"].values())) and "von Mises" in stress and "%" not in stress
        if "next_step" in entry:
            assert " × ".join(map(str, entry["next_step"]["cells"])) in view["next"]
        else:
            assert view["next"] is None
    if entry["verdict"] == "too_coarse":
        assert "too coarse to judge" in shown["en"]["verdict"] and "good enough" not in json.dumps(shown["en"])
    if entry["verdict"] == "speaks_for_displacement":
        assert "speaks for the displacement on the" in shown["en"]["verdict"]
        assert "tress" in shown["en"]["verdict"] and "응력" in shown["ko"]["verdict"]
    if "next_step" in entry:                                      # the engine's own words for the estimate
        time_and_memory = entry["statement"].split("(estimated ")[1].split(" for its solve")[0]
        assert time_and_memory in shown["en"]["next"]


def test_a_heated_laminate_that_does_not_move_has_nothing_to_compare(client):
    doc = _checked("p2", (8, 8))
    entry = next(iter(doc["physics"].values()))
    del entry["gauge_pressure"]
    entry["temperature_change"] = "100 K"
    run_id, status = c.done(client, doc)
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    check, shown = record["values"]["mesh_check"], c.page({"action": "mesh", "record": record})
    assert status["status"] == "done" and check["verdict"] == "rounding"
    assert shown["en"]["shown"] is None and "No displacement to compare" in shown["en"]["verdict"]
    assert f"{c.js_precision(check['largest_displacement'])} m" in shown["en"]["verdict"]


def test_the_mesh_checks_estimate_and_refusals(client):
    """M2, M6: the switch is accepted and its second solve estimated; a refusal is shown at the switch, before a solve."""
    check = lambda doc: client.post("/api/shell/check", json={"doc": doc}).json()      # noqa: E731
    answer, plain = check(_checked("s2", (32, 32))), check({**c.example("s2"), "mesh": {"subdivision_count": [32, 32]}})
    assert answer["ok"] and (answer["triangles"], answer["second_triangles"]) == (2048, 512)
    assert "second_triangles" not in plain
    assert answer["estimated_seconds"] == pytest.approx(
        plain["estimated_seconds"] + s.solve_estimate("shell", 512)[0], rel=1e-12)
    odd = check(_checked("s2", (33, 33)))                          # 66 x 66 cells: above Studio's bound, not simcase's
    assert odd["code"] == "E-MESH-COUNT" and "66 x 66 cells, 8712 triangles" in odd["detail"] and "8192" in odd["detail"]
    off_vertex = _checked("p1", (16, 16))
    entry = next(iter(off_vertex["physics"].values()))
    entry["point_forces"] = [{"position": ["0.0625 m", "0.0625 m"], "force": "1 N"}]
    twice = check(off_vertex)                                      # on no vertex of 8 x 8 cells, so 32 x 32
    assert twice["ok"] and twice["second_triangles"] == 2048
    neither = check(_checked("s2", (301, 301)))                    # simcase's own refusal, in its words
    assert neither["path"] == "results.mesh_check" and "there is no second grid" in neither["detail"]
    reply = client.post("/api/shell/run", json={"doc": _checked("s2", (33, 33))})
    assert reply.status_code == 400 and reply.json()["path"] == "results.mesh_check"
    at = c.page({"action": "paths", "doc": off_vertex, "paths": [odd["path"]]})["fields"]
    assert at == [{"row": "cells", "input": "mesh_check"}]
    assert not s.runs.runs


def _refusals():
    """(label, document, expected tree row, expected input, where: 'check' or 'run')."""
    p1, p2, s1, s2 = (c.example(k) for k in ("p1", "p2", "s1", "s2"))
    out = []

    def add(label, base, edit, row, field, where="check"):
        d = copy.deepcopy(base)
        edit(d, next(iter(d["physics"].values())))
        out.append((label, d, row, field, where))
    add("layers with an isotropic key", p2, lambda d, e: e.update(thickness="1 mm"), "section", "thickness")
    add("an empty ply stack", p2, lambda d, e: e.update(layers=[]), "section", "layers")
    add("an unknown ply material", p2, lambda d, e: e["layers"][0].update(material="nope"), "ply.0", "layer")
    add("an orthotropic record galerkin refuses", p2,
        lambda d, e: d["materials"]["m1"]["orthotropic"].update(poisson_ratio=6), "material.m1", "material")
    add("a ply material with no section values", p2,
        lambda d, e: d["materials"].update(m1={"linear_expansion_coefficient": "1e-6 1/K"}), "material.m1", "material")
    add("a temperature without plies", p1, lambda d, e: e.update(temperature_change="5 K"), "loads",
        "temperature_change")
    add("membrane supports without plies", p1, lambda d, e: e.update(membrane_supports={"left": "fixed"}),
        "membrane", "membrane_supports")
    add("an unknown side", p1, lambda d, e: e["supports"].update(front="clamped"), "supports", "supports")
    add("an unknown held component", s2, lambda d, e: e["held"].update(left=["uw"]), "held", "held")
    add("a repeated held component", s2, lambda d, e: e["held"].update(left=["uy", "uy"]), "held", "held")
    add("clamped mixed with components", s2, lambda d, e: e["held"].update(left=["clamped", "ux"]), "held", "held")
    add("a cylinder without its radius", s2, lambda d, e: e.update(surface={"type": "cylinder"}), "surface", "surface")
    add("a plane with a radius", s2, lambda d, e: e.update(surface={"type": "plane", "radius": "1 m"}), "surface",
        "surface")
    add("a range beyond the cylinder", s2, lambda d, e: e["surface"].update(radius="1 m"), "surface", "surface")
    add("a material axis on an isotropic shell", s2, lambda d, e: e.update(material_axis=[1, 0, 0]), "axis",
        "material_axis")
    add("a laminated shell without its axis", s1, lambda d, e: e.pop("material_axis"), "axis", "material_axis")
    add("a point force off the grid", p1,
        lambda d, e: e.update(point_forces=[{"position": ["0.33 m", "0.5 m"], "force": "1 N"}]), "loads",
        "point_forces", "run")
    add("two point forces at one vertex", p1,
        lambda d, e: e.update(point_forces=[{"position": ["0.5 m", "0.5 m"], "force": "1 N"}] * 2), "loads",
        "point_forces", "run")
    add("an unsupported plate", p1, lambda d, e: e.update(supports={}), "kind", "type", "run")
    add("a grid over Studio's bound", p1, lambda d, e: d["mesh"].update(subdivision_count=[64, 65]), "cells",
        "subdivision_count")
    return out


def test_p6_refusals_are_shown_at_their_field_in_the_kinds_words(client):
    cases = _refusals()
    assert len(cases) >= 15
    shown = []
    for label, doc, row, field, where in cases:
        if where == "check":
            answer = client.post("/api/shell/check", json={"doc": doc}).json()
            assert not answer["ok"], label
            if answer["code"] != "E-MESH-COUNT":
                with pytest.raises(DocumentError) as raised:
                    Document.from_dict(copy.deepcopy(doc)).validate()
                assert answer["detail"] == str(raised.value) and answer["path"] == raised.value.path, label
        else:
            assert client.post("/api/shell/check", json={"doc": doc}).json()["ok"], label
            run_id, status = c.done(client, doc)
            assert status["status"] == "failed", label
            answer = status["error"]
            with pytest.raises(DocumentError) as raised:
                simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
            assert answer["detail"] == str(raised.value) and answer["path"] == raised.value.path, label
            assert s.runs.get(run_id).record is None
        shown.append((label, doc, answer["path"], answer["code"], row, field))
    for label, doc, path, code, row, field in shown:
        got = c.page({"action": "paths", "doc": doc, "paths": [path]})["fields"][0]
        assert got == {"row": row, "input": field}, (label, path, got)
        print(f"P6 {label}: {code} at {path} -> {got['row']} / {got['input']}")


def test_the_shipped_examples_are_the_example_files():
    import simcase.studio
    from pathlib import Path
    shipped = json.loads((Path(simcase.studio.__file__).parent / "static" / "shell-examples.json")
                         .read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == list(c.NAMES.values())
    for x in shipped:
        assert x["document"] == json.loads((c.EXAMPLES / f"{x['name']}.json").read_text(encoding="utf-8"))
