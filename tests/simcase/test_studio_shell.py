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

import base64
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


#: case -> (record, result) of its first finished route run; P3 and P5 read the run that P2 checks
FINISHED = {}


def finished(client, name):
    """The record and the result of the route's run of a case, solved once in this file."""
    if name not in FINISHED:
        run_id, _ = c.done(client, c.case(name))
        FINISHED[name] = client.get(f"/api/shell/runs/{run_id}/record").json(), s.runs.get(run_id).result
    return FINISHED[name]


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
    FINISHED.setdefault(name, (record, route))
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
    record, result = finished(client, name)
    a, summary = result.arrays(), result.summary()
    n, t = len(a["node_coordinates"]), len(a["triangles"])
    vertices, triangles = [0, n // 2, n - 1], [0, t // 2, t - 1]
    answer = c.page({"action": "shown", "record": record, "vertices": vertices, "triangles": triangles})
    p = c.js_precision
    values = dict(answer["values"])
    assert values["Strain energy"] == f"{p(summary['strain_energy']['value'])} J"
    assert values["Largest displacement"] == f"{p(summary['maximum_displacement']['value'])} m"
    total = summary["reaction_force_total"]
    assert values["Summed reaction"] == (f"{p(total[0])} N" if len(total) == 1 else f"[{', '.join(p(v) if abs(v) > side_rounding(result)[0] else p(0) for v in total)}] N")
    rows = side_rows(record["document"], result, p)
    assert [r for r in answer["values"] if "from its support" in r[0]] == rows and len(rows) == 2 * len(summary.get("supports", {}))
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


def side_rounding(result):
    """The force (N) below which a component of a shell's supports is rounding, written here from the result; and the size."""
    sides = result.summary().get("supports", {})
    size = float(np.ptp(np.asarray(result.mesh.nodes), axis=0).max())
    most = [max((abs(v) for s_ in sides.values() for v in s_[k]["values"]), default=0) for k in ("support_force", "support_moment")]
    return 1e-9 * max(most[0], most[1] / size), size


def side_rows(doc, result, p):
    """The rows of the forces and moments that each side's support exerts on a shell, written here from the summary."""
    sides, out = result.summary().get("supports", {}), []
    held = next(iter(doc["physics"].values())).get("held", {})
    least, size = side_rounding(result)
    for side in ("left", "right", "bottom", "top"):
        if side not in sides:
            continue
        values = held[side] if isinstance(held[side], dict) else {}
        given = [f"{k} = {v}" for k, v in values.items() if float(v.split()[0]) != 0]
        moved = f" (moved: {', '.join(given)})" if given else ""
        for key, words, unit, floor in (("support_force", f"Force on the shell from its support, side {side}", "N", least),
                                        ("support_moment", f"Moment on the shell from its support about the origin, side {side}",
                                         "N m", least * size)):
            texts = [p(v) if abs(v) > floor else p(0) for v in sides[side][key]["values"]]
            out.append([words + moved, f"[{', '.join(texts)}] {unit}"])
    return out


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
    record, result = finished(client, name)
    a = result.arrays()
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


def test_a_side_moved_by_values_runs_and_a_refused_value_is_shown_at_the_held_row(client):
    doc = copy.deepcopy(c.case("s2"))
    ((name, entry),) = doc["physics"].items()
    entry.pop("traction")
    entry["held"]["left"] = {"uy": "0 mm", "uz": "-0.5 mm"}
    entry["held"]["right"] = ["ux", "uz", "ry", "rz"]             # else the roof would move down as a whole, without a force
    doc["mesh"]["subdivision_count"] = [8, 8]
    run_id, status = c.done(client, doc)
    assert status["status"] == "done", status
    record = client.get(f"/api/shell/runs/{run_id}/record").json()
    assert record["document"] == doc
    want = np.asarray(direct(doc).arrays()["displacement"])[:record["mesh"]["node_count"]]
    got = np.frombuffer(base64.b64decode(record["nodal"]["displacement"]["values"]), "<f4").reshape(-1, 3)
    assert np.array_equal(got, want.astype("f4"))
    left = np.isclose(np.asarray(s.runs.get(run_id).result.mesh.nodes)[:, 0], 0.0)
    assert np.allclose(got[left, 2], -5e-4, rtol=1e-6) and np.abs(got).max() > 4e-4
    summary = direct(doc).summary()
    shown = c.page({"action": "shown", "record": record, "vertices": [0], "triangles": [0]})["values"]
    rows = [r for r in shown if "from its support" in r[0]]
    assert rows == side_rows(doc, direct(doc), c.js_precision)
    assert rows[0][0] == "Force on the shell from its support, side left (moved: uz = -0.5 mm)"
    # the left side pushes the shell down and the right one holds it up, so that the sum alone shows nothing
    down = summary["supports"]["left"]["support_force"]["values"][2]
    assert down < 0 and abs(summary["reaction_force_total"][2]) < 1e-6 * abs(down)
    # a pure moment has no force: what is left of it is rounding, also in the sum
    turned = copy.deepcopy(doc)
    next(iter(turned["physics"].values()))["held"] = {"left": ["clamped"], "right": {"ry": "1 mrad"}}
    run_id, _ = c.done(client, turned)
    shown = c.page({"action": "shown", "record": client.get(f"/api/shell/runs/{run_id}/record").json(), "vertices": [0], "triangles": [0]})
    forces = [text for label, text in shown["values"] if label.startswith("Force on") or label == "Summed reaction"]
    assert forces == ["[0.000, 0.000, 0.000] N"] * 3
    entry["held"]["left"]["uz"] = "-0.5 kg"
    answer = client.post("/api/shell/check", json={"doc": doc}).json()
    assert not answer["ok"] and answer["path"] == f"physics.{name}.held.left.uz"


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


def test_a_mesh_check_is_refused_by_name(client):
    """Studio does not show the second solve of results.mesh_check: refused, not run and left out."""
    doc = json.loads((c.ROOT / "examples/simcase/shell_scordelis_lo_roof.json").read_text(encoding="utf-8"))
    doc.setdefault("results", {})["mesh_check"] = True
    for route in ("check", "run"):
        r = client.post(f"/api/shell/{route}", json={"doc": doc}).json()
        assert "does not show the mesh check" in r["detail"] and r["path"] == "results.mesh_check"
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


def test_the_modes_and_buckling_types_are_refused_in_words(client):
    """The page runs the two static types and the large deflection path; the modes and buckling are documents for the command line and the API."""
    for name in ("plate_modes_square", "plate_shear_buckling", "shell_modes_panel", "shell_cylinder_buckling"):
        doc = json.loads((c.ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))
        answer = client.post("/api/shell/check", json={"doc": doc}).json()
        assert not answer["ok"] and next(iter(doc["physics"].values()))["type"] in answer["detail"]
        assert "mechanics.plate2d, mechanics.shell3d and mechanics.shell_large_displacement3d" in answer["detail"]


def test_the_shipped_examples_are_the_example_files():
    import simcase.studio
    from pathlib import Path
    shipped = json.loads((Path(simcase.studio.__file__).parent / "static" / "shell-examples.json")
                         .read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == [*c.NAMES.values(), "shell_roof_snap_through"]
    assert "quarter" in shipped[-1]["note"]["en"] and "4분의 1" in shipped[-1]["note"]["ko"]
    for x in shipped:
        assert x["document"] == json.loads((c.EXAMPLES / f"{x['name']}.json").read_text(encoding="utf-8"))
