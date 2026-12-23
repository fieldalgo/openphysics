# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the porous-media adapter (``physics2d_porous`` and its page module): ``flow.darcy2d``
(the T tests) ``flow.darcy_transient2d`` and (the C tests) ``mechanics.poroelasticity2d``.

Pre-registered (2026-12-22, before implementation; thresholds never loosened). Cases: the shipped sheet-pile seepage
(regions, gravity, P2), the same at P1, and a rectangle built in the test (properties on the entry, a pressure, an
inward flux and a fluid source).

- A: the adapter runs through the server shell unchanged.
- N1: the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).arrays()``.
- N2: every number of the record's values, boundary rows and balance is the summary's own (float equality), or the
  result array's where the summary has none (the pressure's range, the largest |q|); the fields and the per-triangle
  vector are the arrays in float32.
- N3: the page shows them to six digits; the balance with a source reads the sum, the source and the net.
- R: refusals in the kind's words and paths, at the check route, before anything runs.
- L: the mesh bound refuses after meshing and before solving.
- K: every unit the setters accept is the reader's; the setters refuse in named words; both document forms.
- P: the sheet pile runs to its record within 20 s (one thread).
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from simcase import Document, run  # noqa: E402
from simcase.studio import app, physics2d_porous, physics2d_runs  # noqa: E402

RUNNER = HERE / "studio_physics2d_porous_runner.mjs"
STATIC = Path(physics2d_porous.__file__).parent / "static"
TIME_BOUND = 20.0


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True, text=True,
                         timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def sheet() -> dict:
    return example("porous_sheet_pile_seepage")


def rectangle() -> dict:
    return {"openphysics": "0.3", "name": "A rectangle with a source",
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}},
            "materials": {},
            "physics": {"d": {"type": "flow.darcy2d", "permeability": "1e-12 m^2", "dynamic_viscosity": "0.001 Pa s",
                              "prescribed_pore_pressure": {"left": "10 kPa", "right": "0 Pa"},
                              "inward_volumetric_flux": {"bottom": "1e-7 m/s"}, "fluid_source_density": "1e-6 1/s"}},
            "mesh": {"subdivision_count": [8, 4]}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


def with_entry(doc, **values) -> dict:
    out = copy.deepcopy(doc)
    entry(out).update(values)
    return out


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0):
    start = time.monotonic()
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout, "the run did not finish"
        time.sleep(0.02)
    seconds = time.monotonic() - start
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record, seconds


CASES = {"sheet": sheet, "sheet_p1": lambda: with_entry(sheet(), element_order=1), "rectangle": rectangle}
_ROUTED, _DIRECT = {}, {}


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]()
        _ROUTED[name] = (doc, *route(client, doc))
    return _ROUTED[name]


def direct(name):
    if name not in _DIRECT:
        _DIRECT[name] = run(Document.from_dict(CASES[name]()), verbose=False)
    return _DIRECT[name]


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4")


# --------------------------------------------------------------------------- the adapter and its example

def test_the_types_route_names_the_porous_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "porous2d", "title": physics2d_porous.TITLE, "types": ["flow.darcy2d", "flow.darcy_transient2d",
                                                                        "mechanics.poroelasticity2d"],
            "max_triangles": 100_000} in got
    assert physics2d_runs.ADAPTERS["porous2d"] == "simcase.studio.physics2d_porous"


def test_the_shipped_example_is_the_example_file():
    shipped = json.loads((STATIC / "physics2d-porous-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["porous_sheet_pile_seepage", "porous_drained_layer", "porous_terzaghi_column"]
    assert shipped[2]["document"] == example("porous_terzaghi_column")
    assert shipped[0]["document"] == sheet()
    assert shipped[1]["document"] == example("porous_drained_layer")


# --------------------------------------------------------------------------- N1, N2, P

@pytest.mark.parametrize("name", ["sheet", "sheet_p1", "rectangle"])
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, seconds = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["adapter"] == "porous2d" and record["kind"] == "flow.darcy2d"
    if name == "sheet":
        print(f"P sheet: {seconds:.1f} s")
        assert seconds <= TIME_BOUND


@pytest.mark.parametrize("name", ["sheet", "sheet_p1", "rectangle"])
def test_n2_every_number_is_the_summarys_or_the_arrays(client, name):
    _doc, _status, record, _ = routed(client, name)
    result = direct(name)
    s, a = result.summary(), result.arrays()
    n = len(a["node_coordinates"])
    q = a["darcy_velocity"]
    want = {"Pore pressure minimum": float(a["pore_pressure"][:n].min()),
            "Pore pressure maximum": float(a["pore_pressure"][:n].max()),
            "Largest Darcy flux |q|": float(np.hypot(q[:, 0], q[:, 1]).max()),
            "Fluid source rate per depth": s["fluid_source_rate_per_depth"]["value"],
            "Balance residual (engine)": s["balance_residual"]["value"]}
    got = {label: value for label, value, _unit in record["values"] if isinstance(value, float)}
    assert got == want
    rates = s["outward_volumetric_flow_rate_per_depth"]
    assert record["boundary"]["rows"] == [{"name": t, "flow_rate": v["value"]} for t, v in rates.items()]
    total = float(sum(v["value"] for v in rates.values()))
    source = s["fluid_source_rate_per_depth"]["value"]
    inflow = max([-v["value"] for v in rates.values()] + [0.0])
    want_balance = {"what": "flow", "sum": total, "largest_inflow": inflow, "ratio": (total - source) / inflow,
                    "unit": "m^2/s"}
    if source:
        want_balance.update({"source": source, "net": total - source})
    assert record["balance"] == want_balance
    assert (name == "rectangle") == bool(source)


def test_n2_the_fields_and_the_vector_are_the_arrays_in_float32(client):
    for name in ("sheet", "rectangle"):
        _doc, _status, record, _ = routed(client, name)
        a = direct(name).arrays()
        n = len(a["node_coordinates"])
        q = a["darcy_velocity"]
        fields = {f["name"]: f for f in record["fields"]}
        assert list(fields) == ["pore_pressure", "darcy_flux", "darcy_flux_x", "darcy_flux_y"]
        assert np.array_equal(f32(fields["pore_pressure"]["values"]), a["pore_pressure"][:n].astype(np.float32))
        assert np.array_equal(f32(fields["darcy_flux"]["values"]), np.hypot(q[:, 0], q[:, 1]).astype(np.float32))
        assert np.array_equal(f32(fields["darcy_flux_y"]["values"]), q[:, 1].astype(np.float32))
        assert record["vector"]["interpolation"] == "p0"
        assert np.array_equal(f32(record["vector"]["values"]).reshape(-1, 2), q.astype(np.float32))


# --------------------------------------------------------------------------- N3

@pytest.mark.parametrize("name", ["sheet", "rectangle"])
def test_n3_the_page_shows_the_records_numbers_to_six_digits(client, name):
    _doc, _status, record, _ = routed(client, name)
    assert page({"action": "check", "record": record}) == {"ok": True}
    got = page({"action": "tables", "record": record})
    rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
    for r in record["boundary"]["rows"]:
        assert float(rows[r["name"]][0]) == float(f"{r['flow_rate']:.6g}")
    shown = dict(got["values"])
    for label, value, unit in record["values"]:
        if isinstance(value, float):
            number = shown[label].removesuffix(f" {unit}") if unit else shown[label]
            assert float(number) == float(f"{value:.6g}"), (label, shown[label], value)
    b = record["balance"]
    line = got["balance"]
    if "source" in b:
        assert line == (f"sum of the outward flow rates {_six(b['sum'])} m²/s − source {_six(b['source'])} m²/s = "
                        f"{_six(b['net'])} m²/s; {_six(b['ratio'], 3)} of the largest inflow "
                        f"({_six(b['largest_inflow'])} m²/s)")
    else:
        assert line == (f"sum of the outward flow rates {_six(b['sum'])} m²/s; {_six(b['ratio'], 3)} of the largest "
                        f"inflow ({_six(b['largest_inflow'])} m²/s)")
    for fname, lo, hi, _flat, _note in got["bars"]:
        v = f32(next(f for f in record["fields"] if f["name"] == fname)["values"])
        assert lo == float(v.min()) and hi == float(v.max())


def test_n3_the_probe_reads_each_triangles_darcy_flux(client):
    _doc, _status, record, _ = routed(client, "sheet")
    a = direct("sheet").arrays()
    x, t = a["node_coordinates"], a["triangles"]
    q = f32(record["vector"]["values"]).reshape(-1, 2)
    picks = [0, 17, len(t) // 3, len(t) // 2, len(t) - 1]
    centroids = [x[t[k]].mean(axis=0).tolist() for k in picks]
    texts = page({"action": "probe", "record": record, "field": "darcy_flux", "points": centroids})
    for k, text in zip(picks, texts):
        qx, qy = (float(v) for v in q[k])
        assert f"; q = ({_six(qx)}, {_six(qy)}) m/s at" in text, (k, text)
        size = float(f32(record["fields"][1]["values"])[k])          # |q| of triangle k, as stored
        assert text.startswith(f"|q| = {_six(size)} m/s;"), (k, text)


def _six(v, digits=6) -> str:
    """ECMAScript String(Number(v.toPrecision(digits))) for the numbers of these records."""
    x = float(f"{v:.{digits}g}")
    if x == int(x) and abs(x) < 1e21:
        return str(int(x))
    text = repr(x)
    if "e" in text:
        mantissa, exponent = text.split("e")
        exponent = int(exponent)
        if -7 < exponent < 21:
            from decimal import Decimal
            return format(Decimal(text), "f")
        return f"{mantissa.removesuffix('.0')}e{'+' if exponent > 0 else '-'}{abs(exponent)}"
    return text


# --------------------------------------------------------------------------- R

def _check(client, doc):
    return client.post("/api/physics2d/check", json={"doc": doc}).json()


def _no_viscosity():
    d = sheet()
    del d["materials"]["sand"]["dynamic_viscosity"]
    return d


def _negative_k():
    d = sheet()
    d["materials"]["sand"]["permeability"] = "-1e-11 m^2"
    return d


@pytest.mark.parametrize("make, path, words", [
    (_no_viscosity, "materials.sand", "dynamic_viscosity"),
    (_negative_k, "materials.sand.permeability", ""),
    (lambda: with_entry(sheet(), storage_coefficient="1e-9 1/Pa"), "physics.seepage.storage_coefficient", "steady"),
    (lambda: with_entry(sheet(), prescribed_pore_pressure={"nowhere": "0 Pa"}), "physics.seepage.prescribed_pore_pressure",
     "nowhere"),
    (lambda: with_entry(sheet(), element_order=3), "physics.seepage.element_order", ""),
    (lambda: with_entry(rectangle(), permeability=["1e-12 m^2", "1e-12 m^2"]), "physics.d.permeability", "")])
def test_r_refusals_name_the_kinds_path_before_anything_runs(client, make, path, words):
    got = _check(client, make())
    assert got["ok"] is False, got
    assert str(got["path"]).startswith(path), got
    assert words in got["detail"], got
    reply = client.post("/api/physics2d/run", json={"doc": make()})
    assert reply.status_code == 400


def test_r_a_refusals_path_names_a_tree_row():
    paths = ["materials.sand.permeability", "physics.seepage.prescribed_pore_pressure.upstream",
             "physics.seepage.gravitational_acceleration", "physics.seepage.element_order", "mesh.element_size"]
    assert page({"action": "paths", "doc": sheet(), "paths": paths}) == [
        "media.sand", "boundaries.upstream", "gravity", "element_order", "mesh"]
    rect = ["physics.d.permeability", "physics.d.fluid_source_density", "mesh.subdivision_count"]
    assert page({"action": "paths", "doc": rectangle(), "paths": rect}) == ["media.entry", "source.domain", "mesh"]
    rows = [r[0] for r in page({"action": "rows", "doc": sheet()})]
    assert {"media.sand", "boundaries.upstream", "boundaries.downstream", "gravity", "element_order", "mesh"} <= set(rows)


# --------------------------------------------------------------------------- L

def test_l_the_mesh_bound_refuses_before_solving(client):
    doc = sheet()
    doc["mesh"]["element_size"] = "0.14 m"
    checked = _check(client, doc)
    assert checked["ok"] is True and checked["estimated_triangles"] > physics2d_porous.MAX_TRIANGLES
    status, record, seconds = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-MESH-COUNT" and status["error"]["path"] == "mesh.element_size"
    assert "Studio's 2D page solves at most 100000" in status["error"]["detail"]
    print(f"L bound refused in {seconds:.1f} s")
    assert seconds < 30.0


def test_l_the_estimate_is_given_before_the_run(client):
    got = _check(client, sheet())
    assert got["estimated_triangles"] == round(4 * 60 * 10 / 0.5 ** 2)
    assert got["estimated_seconds"] == pytest.approx(physics2d_porous.SECONDS_PER_TRIANGLE[2] * 9600 + physics2d_runs.CHILD_SECONDS)
    got = _check(client, rectangle())
    assert got["estimated_triangles"] == 2 * 8 * 4


# --------------------------------------------------------------------------- K

def test_k_every_unit_the_setters_accept_is_the_readers():
    units = page({"action": "units"})
    put = {"permeability": lambda d, u: d["materials"]["sand"].update({"permeability": f"1e-11 {u}"}),
           "viscosity": lambda d, u: d["materials"]["sand"].update({"dynamic_viscosity": f"1e-3 {u}"}),
           "pressure": lambda d, u: entry(d)["prescribed_pore_pressure"].update({"upstream": f"30 {u}"}),
           "flux": lambda d, u: entry(d).update({"inward_volumetric_flux": {"left": f"1e-6 {u}"}}),
           "source": lambda d, u: entry(d).update({"fluid_source_density": {"background": f"1e-6 {u}"}}),
           "length": lambda d, u: d["mesh"].update({"element_size": f"{ {'m': 0.5, 'mm': 500, 'cm': 50}[u]} {u}"})}
    assert set(units) == set(put) | {"storage", "time", "modulus", "displacement", "traction"}   # the rest in T and C
    for kind, spellings in units.items():
        if kind not in put:
            continue
        for u in spellings:
            d = sheet()
            put[kind](d, u)
            Document.from_dict(d).validate()


def test_k_the_setters_write_documents_the_reader_accepts():
    ops = [["setMedium", "sand", {"permeability": "2e-11 m^2", "dynamic_viscosity": "0.0011 Pa s"}],
           ["setBoundary", "upstream", {"condition": "pressure", "value": "20 kPa"}],
           ["setBoundary", "left", {"condition": "flux", "value": "1e-6 m/s"}],
           ["setSource", "background", "1e-7 1/s"], ["setElementOrder", 1], ["setElementSize", "0.6 m"]]
    d = page({"action": "edit", "doc": sheet(), "ops": ops})["doc"]
    Document.from_dict(d).validate()
    e = entry(d)
    assert d["materials"]["sand"]["permeability"] == "2e-11 m^2" and e["element_order"] == 1
    assert e["prescribed_pore_pressure"]["upstream"] == "20 kPa" and e["inward_volumetric_flux"] == {"left": "1e-6 m/s"}
    assert e["fluid_source_density"] == {"background": "1e-7 1/s"} and d["mesh"]["element_size"] == "0.6 m"
    ops = [["setMedium", "entry", {"permeability": "3e-12 m^2", "dynamic_viscosity": "0.001 Pa s"}],
           ["setSource", "domain", ""], ["setSubdivisions", 10, 5], ["setBoundary", "bottom", {"condition": "impermeable"}]]
    d = page({"action": "edit", "doc": rectangle(), "ops": ops})["doc"]
    Document.from_dict(d).validate()
    e = entry(d)
    assert e["permeability"] == "3e-12 m^2" and "fluid_source_density" not in e and "inward_volumetric_flux" not in e
    assert d["mesh"]["subdivision_count"] == [10, 5]


@pytest.mark.parametrize("doc, ops, words", [
    ("sheet", [["setMedium", "sand", {"permeability": "1e-11 m2", "dynamic_viscosity": "1e-3 Pa s"}]],
     "m2 is not a unit of the permeability"),
    ("sheet", [["setMedium", "sand", {"permeability": "0 m^2", "dynamic_viscosity": "1e-3 Pa s"}]],
     "The permeability must be above 0."),
    ("sheet", [["setBoundary", "upstream", {"condition": "pressure", "value": "3 m"}]], "m is not a unit of the pore pressure"),
    ("sheet", [["setBoundary", "upstream", {"condition": "head", "value": "3 m"}]], "a pore pressure, an inward volumetric flux"),
    ("sheet", [["setSource", "nowhere", "1 1/s"]], "No region named nowhere."),
    ("sheet", [["setSubdivisions", 4, 4]], "A region document is meshed by its element size."),
    ("rectangle", [["setElementSize", "0.1 m"]], "A rectangle is meshed by its subdivision count."),
    ("rectangle", [["setSubdivisions", 0, 4]], "whole numbers of at least 1"),
    ("sheet", [["setElementOrder", 3]], "The element order is 1 or 2.")])
def test_k_the_setters_refuse_in_named_words(doc, ops, words):
    got = page({"action": "edit", "doc": CASES[doc](), "ops": ops})
    assert words in got["error"], got


def test_k_a_boundary_that_keeps_its_condition_keeps_its_place():
    d = page({"action": "edit", "doc": sheet(), "ops": [["setBoundary", "upstream", {"condition": "pressure",
                                                                                      "value": "30 kPa"}]]})["doc"]
    assert list(entry(d)["prescribed_pore_pressure"].items()) == [("upstream", "30 kPa"), ("downstream", "0 kPa")]
    d = page({"action": "edit", "doc": d, "ops": [["setBoundary", "upstream", {"condition": "flux", "value": "1e-6 m/s"}],
                                                   ["setBoundary", "upstream", {"condition": "pressure", "value": "1 kPa"}]]})["doc"]
    assert list(entry(d)["prescribed_pore_pressure"]) == ["downstream", "upstream"] and "inward_volumetric_flux" not in entry(d)


def test_k_a_tensor_permeability_is_kept_as_written():
    tensor = {"unit": "m^2", "values": [1e-12, 2e-12, 1e-13]}
    d = with_entry(rectangle(), permeability=tensor)
    Document.from_dict(d).validate()
    rows = dict((r[0], r[2]) for r in page({"action": "rows", "doc": d}))
    assert rows["media.entry"].startswith("k [1e-12, 2e-12, 1e-13] m^2")
    kept = page({"action": "edit", "doc": d, "ops": [["setMedium", "entry", {
        "permeability": "[1e-12, 2e-12, 1e-13] m^2", "dynamic_viscosity": "0.002 Pa s"}]]})["doc"]
    assert entry(kept)["permeability"] == tensor
    assert entry(kept)["dynamic_viscosity"] == "0.002 Pa s"
    refused = page({"action": "edit", "doc": d, "ops": [["setMedium", "entry", {"permeability": "1e-12 m^2",
                                                                                "dynamic_viscosity": "0.001 Pa s"}]]})
    assert "a tensor permeability is edited in the document" in refused["error"]


# --------------------------------------------------------------------------- the session

def test_a_session_keeps_a_porous_run(client):
    doc, _status, record, _ = routed(client, "sheet")
    text = page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]


# --------------------------------------------------------------------------- T: flow.darcy_transient2d
# Cases: the shipped drained layer (a rectangle, a falling top pressure as a time table, 400 steps: 101 of its 401
# instants kept), the same at P2 with backward Euler and 40 steps (every instant kept), and a refined layer that the
# record's size refuses before the solve.

def layer() -> dict:
    return example("porous_drained_layer")


def layer_short() -> dict:
    d = with_entry(layer(), element_order=2, time_integration="backward_euler")
    d["study"]["time"]["values"] = [0.5 * k for k in range(41)]
    return d


CASES.update(layer=layer, layer_short=layer_short)


def test_t_the_kept_instants():
    assert physics2d_porous.kept_instants(41) == list(range(41))
    kept = physics2d_porous.kept_instants(401)
    assert len(kept) == 101 and kept[0] == 0 and kept[-1] == 400 and kept == sorted(set(kept))
    assert kept == [4 * i for i in range(101)]


@pytest.mark.parametrize("name", ["layer", "layer_short"])
def test_t_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, seconds = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["kind"] == "flow.darcy_transient2d" and record["balance"] is None
    if name == "layer":
        print(f"P layer: {seconds:.1f} s")
        assert seconds <= TIME_BOUND


@pytest.mark.parametrize("name", ["layer", "layer_short"])
def test_t_n2_every_kept_instant_is_the_results(client, name):
    _doc, _status, record, _ = routed(client, name)
    result = direct(name)
    s, a = result.summary(), result.arrays()
    n = len(a["node_coordinates"])
    times = a["time"]
    kept = physics2d_porous.kept_instants(len(times))
    assert {k_: v for k_, v in record["time"].items() if k_ != "note"} == {
        "values": [float(times[k]) for k in kept], "unit": "s", "of": len(times)}
    steps = record["steps"]
    rates = s["outward_volumetric_flow_rate_per_depth"]
    for j, k in enumerate(kept):
        assert np.array_equal(f32(steps["fields"]["pore_pressure"][j]), a["pore_pressure"][k][:n].astype(np.float32))
        q = a["darcy_velocity"][k]
        assert np.array_equal(f32(steps["vector"][j]).reshape(-1, 2), q.astype(np.float32))
        assert steps["boundary_rows"][j] == [{"name": t, "flow_rate": v["values"][k]} for t, v in rates.items()]
        got = {label: value for label, value, _u in steps["values"][j] if isinstance(value, float)}
        assert got == {"Pore pressure minimum": float(a["pore_pressure"][k][:n].min()),
                       "Pore pressure maximum": float(a["pore_pressure"][k][:n].max()),
                       "Largest Darcy flux |q|": float(np.hypot(q[:, 0], q[:, 1]).max()),
                       "Fluid source rate per depth": s["fluid_source_rate_per_depth"]["values"][k],
                       "Fluid volume per depth": s["fluid_volume_per_depth"]["values"][k],
                       "Fluid balance residual (engine)": s["fluid_balance_residual"]["values"][k]}
    assert record["values"] == steps["values"][-1] and record["boundary"]["rows"] == steps["boundary_rows"][-1]
    assert record["fields"][0]["values"] == steps["fields"]["pore_pressure"][-1]
    assert record["vector"]["values"] == steps["vector"][-1]
    assert [f.get("of_vector") for f in record["fields"]] == [None, "magnitude", "x", "y"]
    h = record["history"]
    assert h["x"] == {"values": [float(t) for t in times], "unit": "s"}
    assert h["series"] == [{"name": t, "values": v["values"]} for t, v in rates.items()]
    shown = dict((r[0], r[1]) for r in record["values"])
    assert shown["Instants"] == (f"Instants shown: all {len(times)}" if len(kept) == len(times) else
                                 f"Instants shown: {len(kept)} of {len(times)}, evenly spaced (the history has every instant)")


def test_t_n3_the_page_shows_an_instant(client):
    _doc, _status, record, _ = routed(client, "layer")
    assert page({"action": "check", "record": record}) == {"ok": True}
    k = 37
    got = page({"action": "tables", "record": record, "instant": k, "range": "instant"})
    assert got["instants"] == 101
    t = record["time"]["values"][k]
    assert got["time"] == f"t = {_six(t)} s (instant {k + 1} of 101)"
    rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
    for r in record["steps"]["boundary_rows"][k]:
        assert float(rows[r["name"]][0]) == float(f"{r['flow_rate']:.6g}")
    shown = dict(got["values"])
    for label, value, unit in record["steps"]["values"][k]:
        if isinstance(value, float):
            number = shown[label].removesuffix(f" {unit}") if unit else shown[label]
            assert float(number) == float(f"{value:.6g}"), (label, shown[label], value)
    # |q| at the instant is computed from the instant's vector, bit for bit the float32 of the arrays' magnitude
    q = f32(record["steps"]["vector"][k]).reshape(-1, 2).astype(np.float64)
    bars = {name: (lo, hi) for name, lo, hi, _flat, _note in got["bars"]}
    p_k = f32(record["steps"]["fields"]["pore_pressure"][k])
    assert bars["pore_pressure"] == (float(p_k.min()), float(p_k.max()))
    assert bars["pore_pressure"] != (float(f32(record["fields"][0]["values"]).min()), float(f32(record["fields"][0]["values"]).max()))
    size = np.hypot(q[:, 0], q[:, 1]).astype(np.float32)
    assert bars["darcy_flux"] == (float(size.min()), float(size.max()))
    assert bars["darcy_flux_y"] == (float(q[:, 1].astype(np.float32).min()), float(q[:, 1].astype(np.float32).max()))
    assert got["history"]["series"][0]["points"][:3] == [[t_, v] for t_, v in zip(record["history"]["x"]["values"][:3],
                                                                                    record["history"]["series"][0]["values"][:3])]


def test_t_l_the_records_size_refuses_before_solving(client):
    doc = layer()
    doc["mesh"]["subdivision_count"] = [16, 256]
    status, record, seconds = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-MESH-COUNT" and status["error"]["path"] == "study.time.values"
    assert "the record of 101 instants on this mesh (8192 triangles) would hold about" in status["error"]["detail"]
    assert "triangles" not in status
    print(f"L record refused in {seconds:.1f} s")
    assert seconds < 30.0


def test_t_l_the_estimate_is_never_below_the_record(client):
    from simcase.studio.physics2d_runs import text_of
    for name in ("layer", "layer_short"):
        doc, _status, record, _ = routed(client, name)
        result = direct(name)
        estimate = physics2d_porous.record_bytes(len(result.mesh.nodes), len(result.mesh.triangles),
                                                 len(record["time"]["values"]), names=len(record["boundary"]["rows"]))
        assert len(text_of(record)) <= estimate <= 1.1 * len(text_of(record)), name


def test_t_the_estimate_is_given_before_the_run(client):
    got = _check(client, layer())
    assert got["estimated_triangles"] == 2 * 2 * 32
    # the first solve, then (per step + per triangle and step) x steps, and the child's own seconds
    assert got["estimated_seconds"] == pytest.approx(physics2d_porous.SECONDS_PER_TRIANGLE[1] * 128 + (
        physics2d_porous.SECONDS_PER_STEP + physics2d_porous.SECONDS_PER_TRIANGLE_STEP[1] * 128) * 400 + physics2d_runs.CHILD_SECONDS)


def test_t_k_the_setters_in_time():
    ops = [["setMedium", "entry", {"permeability": "2e-13 m^2", "dynamic_viscosity": "0.001 Pa s",
                                   "storage_coefficient": "3e-8 1/Pa"}],
           ["setInitialPressure", "5 kPa"], ["setIntegration", "backward_euler"], ["setStudyTimes", "8 s", 16]]
    d = page({"action": "edit", "doc": layer(), "ops": ops})["doc"]
    Document.from_dict(d).validate()
    e = entry(d)
    assert e["storage_coefficient"] == "3e-8 1/Pa" and e["initial_pore_pressure"] == "5 kPa"
    assert e["time_integration"] == "backward_euler"
    assert d["study"] == {"type": "transient", "time": {"unit": "s", "values": [0.5 * k for k in range(17)]}}
    assert isinstance(e["prescribed_pore_pressure"]["top"], dict)            # the time table kept as written
    rows = dict((r[0], r[2]) for r in page({"action": "rows", "doc": d}))
    assert rows["times"] == "17 times, 0 to 8 s" and rows["integration"] == "Backward Euler"
    assert rows["boundaries.top"] == "Pore pressure a time table is edited in the document"


@pytest.mark.parametrize("ops, words", [
    ([["setBoundary", "top", {"condition": "pressure", "value": "1 kPa"}]], "top: a time table is edited in the document."),
    ([["setStudyTimes", "8 s", 0]], "The time steps are a whole number from 1 to 20000."),
    ([["setStudyTimes", "8 min", 4]], "min is not a unit of the end time"),
    ([["setIntegration", "rk4"]], "The time integration is bdf2 or backward_euler."),
    ([["setType", "flow.darcy2d"]], "opens from its shipped example")])
def test_t_k_the_setters_refuse_in_named_words(ops, words):
    got = page({"action": "edit", "doc": layer(), "ops": ops})
    assert words in got["error"], got


def test_t_k_a_steady_document_has_no_time():
    for ops in ([["setInitialPressure", "1 kPa"]], [["setIntegration", "bdf2"]], [["setStudyTimes", "1 s", 2]],
                [["setMedium", "sand", {"permeability": "1e-11 m^2", "dynamic_viscosity": "1e-3 Pa s",
                                        "storage_coefficient": "1e-9 1/Pa"}]]):
        assert "A steady Darcy document has no" in page({"action": "edit", "doc": sheet(), "ops": ops})["error"]


def test_t_k_the_time_units_are_the_readers():
    units = page({"action": "units"})
    for u in units["storage"]:
        Document.from_dict(with_entry(layer(), storage_coefficient=f"2e-8 {u}")).validate()
    for u in units["time"]:
        d = layer()
        d["study"]["time"]["unit"] = u
        Document.from_dict(d).validate()


# --------------------------------------------------------------------------- C: mechanics.poroelasticity2d
# Cases: the shipped Terzaghi column (2 x 16, 208 steps: 101 of its 209 instants kept) and the column at 4 x 32 with 40
# steps (every instant kept).

def terzaghi() -> dict:
    return example("porous_terzaghi_column")


def terzaghi_fine() -> dict:
    d = terzaghi()
    d["mesh"]["subdivision_count"] = [4, 32]
    d["study"]["time"]["values"] = [5.0 * k for k in range(41)]
    return d


CASES.update(terzaghi=terzaghi, terzaghi_fine=terzaghi_fine)
BIOT_FIELDS = ["pore_pressure", "darcy_flux", "darcy_flux_x", "darcy_flux_y", "displacement", "displacement_x",
               "displacement_y", "volumetric_strain", "fluid_content", "effective_stress_xx", "effective_stress_yy",
               "effective_stress_xy"]


@pytest.mark.parametrize("name", ["terzaghi", "terzaghi_fine"])
def test_c_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, seconds = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["kind"] == "mechanics.poroelasticity2d" and [f["name"] for f in record["fields"]] == BIOT_FIELDS
    if name == "terzaghi":
        print(f"P terzaghi: {seconds:.1f} s")
        assert seconds <= TIME_BOUND


@pytest.mark.parametrize("name", ["terzaghi", "terzaghi_fine"])
def test_c_n2_every_kept_instant_is_the_results(client, name):
    _doc, _status, record, _ = routed(client, name)
    result = direct(name)
    s, a = result.summary(), result.arrays()
    n = len(a["node_coordinates"])
    kept = physics2d_porous.kept_instants(len(a["time"]))
    steps = record["steps"]
    assert record["time"]["values"] == [float(a["time"][k]) for k in kept]
    tags = sorted(result.mesh.boundary_edges)

    def pair(key, tag, k):
        v = s[key].get(tag)
        return (None, None) if v is None else tuple(v["values"][k])
    for j, k in enumerate(kept):
        u = a["displacement"][k][:n]
        stress = a["effective_stress"][k]
        want = {"pore_pressure": a["pore_pressure"][k][:n], "displacement": np.hypot(u[:, 0], u[:, 1]),
                "displacement_x": u[:, 0], "displacement_y": u[:, 1], "volumetric_strain": a["volumetric_strain"][k],
                "fluid_content": a["fluid_content"][k], "effective_stress_xx": stress[:, 0],
                "effective_stress_yy": stress[:, 1], "effective_stress_xy": stress[:, 2]}
        for fname, v in want.items():
            assert np.array_equal(f32(steps["fields"][fname][j]), v.astype(np.float32)), (fname, k)
        assert np.array_equal(f32(steps["vector"][j]).reshape(-1, 2), a["darcy_velocity"][k].astype(np.float32))
        rows = []
        for tag in tags:
            flow = s["outward_volumetric_flow_rate_per_depth"].get(tag)
            (rx, ry), (ax, ay), (ux, uy) = (pair("reaction_force_per_depth", tag, k), pair("applied_force_per_depth", tag, k),
                                            pair("mean_displacement", tag, k))
            rows.append({"name": tag, "flow_rate": None if flow is None else flow["values"][k], "reaction_x": rx,
                         "reaction_y": ry, "applied_x": ax, "applied_y": ay, "mean_u_x": ux, "mean_u_y": uy})
        assert steps["boundary_rows"][j] == rows
        got = {label: value for label, value, _u in steps["values"][j] if isinstance(value, float)}
        assert got["Largest displacement |u|"] == s["maximum_displacement"]["values"][k]
        assert got["Force balance residual (engine)"] == s["force_balance_residual"]["values"][k]
        assert got["Fluid balance residual (engine)"] == s["fluid_balance_residual"]["values"][k]
        assert got["Pore pressure maximum"] == float(a["pore_pressure"][k][:n].max())
    assert record["history"]["series"] == [{"name": "largest |u|", "values": s["maximum_displacement"]["values"]}]
    assert record["values"] == steps["values"][-1] and record["boundary"]["rows"] == steps["boundary_rows"][-1]


def test_c_n3_the_page_shows_an_instant_of_the_column(client):
    _doc, _status, record, _ = routed(client, "terzaghi")
    assert page({"action": "check", "record": record}) == {"ok": True}
    k = 20
    got = page({"action": "tables", "record": record, "instant": k, "range": "instant"})
    assert got["boundary"]["head"][:3] == ["Boundary", "outward flow rate per depth (m²/s)", "reaction force x per depth (N/m)"]
    rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
    for r in record["steps"]["boundary_rows"][k]:
        for i, col in enumerate(record["boundary"]["columns"]):
            v = r[col["key"]]
            assert rows[r["name"]][i] == "—" if v is None else float(rows[r["name"]][i]) == float(f"{v:.6g}")
    bars = {name: (lo, hi) for name, lo, hi, _flat, _note in got["bars"]}
    for fname in ("displacement_y", "effective_stress_yy", "pore_pressure"):
        v = f32(record["steps"]["fields"][fname][k])
        assert bars[fname] == (float(v.min()), float(v.max())), fname


def test_c_l_the_records_size_refuses_before_solving(client):
    doc = terzaghi()
    doc["mesh"]["subdivision_count"] = [16, 128]
    status, record, seconds = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["path"] == "study.time.values" and "4096 triangles" in status["error"]["detail"]
    print(f"L column refused in {seconds:.1f} s")
    assert seconds < 30.0


def test_c_l_the_estimate_is_never_below_the_record(client):
    from simcase.studio.physics2d_runs import text_of
    for name in ("terzaghi", "terzaghi_fine"):
        _doc, _status, record, _ = routed(client, name)
        result = direct(name)
        estimate = physics2d_porous.record_bytes(len(result.mesh.nodes), len(result.mesh.triangles),
                                                 len(record["time"]["values"]), physics2d_porous.BIOT,
                                                 len(result.mesh.boundary_edges))
        assert len(text_of(record)) <= estimate <= 1.15 * len(text_of(record)), (name, len(text_of(record)), estimate)


def test_c_k_the_setters_of_the_skeleton():
    ops = [["setSkeleton", "entry", {"youngs_modulus": "12 MPa", "poisson_ratio": "0.3", "biot_coefficient": "0.9"}],
           ["setMechanics", "top", {"condition": "traction", "x": "", "y": "-20 kPa"}],
           ["setMechanics", "right", {"condition": "support", "x": "0 m", "y": ""}],
           ["setMechanics", "left", {"condition": "free"}],
           ["setBoundary", "top", {"condition": "pressure", "value": "0 Pa"}], ["setStudyTimes", "100 s", 20]]
    d = page({"action": "edit", "doc": terzaghi(), "ops": ops})["doc"]
    Document.from_dict(d).validate()
    e = entry(d)
    assert e["youngs_modulus"] == "12 MPa" and e["poisson_ratio"] == 0.3 and e["biot_coefficient"] == 0.9
    assert e["traction"] == {"top": {"x": "0 Pa", "y": "-20 kPa"}} and e["prescribed_displacement"]["right"] == {"x": "0 m"}
    assert "left" not in e["prescribed_displacement"]
    rows = dict((r[0], r[2]) for r in page({"action": "rows", "doc": d}))
    assert rows["mechanics.right"] == "Support (x 0 m, y free)" and rows["skeleton.entry"] == "E 12 MPa, ν 0.3, α 0.9"
    assert "element_order" not in rows


@pytest.mark.parametrize("ops, words", [
    ([["setSkeleton", "entry", {"youngs_modulus": "10 MPa", "poisson_ratio": "0.5", "biot_coefficient": "1"}]],
     "Poisson's ratio is from 0 up to (not including) 0.5."),
    ([["setSkeleton", "entry", {"youngs_modulus": "10 MPa", "poisson_ratio": "0.25", "biot_coefficient": "1.2"}]],
     "The Biot coefficient is above 0 and at most 1."),
    ([["setSkeleton", "entry", {"youngs_modulus": "10 N", "poisson_ratio": "0.25", "biot_coefficient": "1"}]],
     "N is not a unit of Young's modulus"),
    ([["setMechanics", "top", {"condition": "support", "x": "", "y": ""}]], "A support fixes x, y or both"),
    ([["setMechanics", "top", {"condition": "clamp"}]], "a support, a traction or neither"),
    ([["setElementOrder", 2]], "Taylor–Hood"),
    ([["setType", "flow.darcy2d"]], "opens from its shipped example")])
def test_c_k_the_setters_refuse_in_named_words(ops, words):
    got = page({"action": "edit", "doc": terzaghi(), "ops": ops})
    assert words in got["error"], got


def test_c_k_the_skeleton_units_are_the_readers():
    units = page({"action": "units"})
    for u in units["modulus"]:
        Document.from_dict(with_entry(terzaghi(), youngs_modulus=f"{ {'Pa': 1e7, 'kPa': 1e4, 'MPa': 10, 'GPa': 0.01}[u]} {u}")).validate()
    for u in units["displacement"]:
        d = terzaghi()
        entry(d)["prescribed_displacement"]["bottom"] = {"x": f"0 {u}", "y": f"0 {u}"}
        Document.from_dict(d).validate()
    for u in units["traction"]:
        d = terzaghi()
        entry(d)["traction"]["top"] = {"x": f"0 {u}", "y": f"-10 {u}"}
        Document.from_dict(d).validate()
    Document.from_dict(with_entry(terzaghi(), poisson_ratio=0.0)).validate()


def test_c_a_refusal_names_the_skeletons_row():
    assert page({"action": "paths", "doc": terzaghi(), "paths": [
        "physics.column.youngs_modulus", "physics.column.traction.top", "physics.column.prescribed_displacement.bottom.y"]}) == [
        "skeleton.entry", "mechanics.top", "mechanics.bottom"]


# --------------------------------------------------------------------------- S4 follow-ups (2026-12-22)

@pytest.mark.parametrize("name", ["layer", "terzaghi"])
def test_s4_the_default_colour_range_is_over_all_kept_instants(client, name):
    _doc, _status, record, _ = routed(client, name)
    k = 10
    got = page({"action": "tables", "record": record, "instant": k})
    steps = record["steps"]["fields"]["pore_pressure"]
    every = np.concatenate([f32(v) for v in steps])
    lo, hi, note = next((lo, hi, note) for f, lo, hi, _flat, note in got["bars"] if f == "pore_pressure")
    assert (lo, hi) == (float(every.min()), float(every.max()))
    assert note.startswith(f"Colour range over all {len(steps)} instants: ")
    q = np.concatenate([f32(v).reshape(-1, 2) for v in record["steps"]["vector"]])
    size = np.hypot(q[:, 0].astype(np.float64), q[:, 1].astype(np.float64)).astype(np.float32)
    assert next((lo, hi) for f, lo, hi, _flat, _note in got["bars"] if f == "darcy_flux") == (float(size.min()), float(size.max()))
    one = page({"action": "tables", "record": record, "instant": k, "range": "instant"})
    assert next(n for f, _lo, _hi, _flat, n in one["bars"] if f == "pore_pressure").startswith("Colour range at this instant: ")


def test_s4_a_static_record_has_no_time_and_no_range_note(client):
    _doc, _status, record, _ = routed(client, "sheet")
    assert "time" not in record and "steps" not in record
    got = page({"action": "tables", "record": record})
    assert all(note is None for *_rest, note in got["bars"]) and got["kept"] == ""


def test_s4_the_kept_instants_are_said_beside_the_slider_and_in_the_record(client):
    _doc, _status, record, _ = routed(client, "layer")
    assert record["time"]["of"] == 401
    assert record["time"]["note"] == ("fields, boundary rows and values kept at 101 of 401 instants (evenly spaced); "
                                      "the Over time history has every instant")
    # what the note says is what the record holds (review B1): the values and the boundary rows at the kept
    # instants only, the history at every instant
    assert len(record["steps"]["values"]) == len(record["steps"]["boundary_rows"]) == len(record["time"]["values"]) == 101
    assert len(record["history"]["x"]["values"]) == 401
    assert page({"action": "tables", "record": record, "instant": 0})["kept"] == record["time"]["note"]
    _doc, _status, short, _ = routed(client, "layer_short")
    assert short["time"]["of"] == 41 and "note" not in short["time"]
    assert page({"action": "tables", "record": short, "instant": 0})["kept"] == ""


def test_s4_the_size_refusal_says_what_to_change(client):
    doc = layer()
    doc["mesh"]["subdivision_count"] = [16, 256]
    status, _record, _ = route(client, doc)
    detail = status["error"]["detail"]
    assert "(fewer study times or a coarser mesh)" in detail
    assert detail.endswith("the document still runs in full from Python and the command line")
