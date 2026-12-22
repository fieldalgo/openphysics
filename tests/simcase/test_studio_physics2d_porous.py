# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the porous-media adapter (``physics2d_porous`` and its page module): ``flow.darcy2d``.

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
    assert {"adapter": "porous2d", "title": physics2d_porous.TITLE, "types": ["flow.darcy2d"],
            "max_triangles": 100_000} in got
    assert physics2d_runs.ADAPTERS["porous2d"] == "simcase.studio.physics2d_porous"


def test_the_shipped_example_is_the_example_file():
    shipped = json.loads((STATIC / "physics2d-porous-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped][:1] == ["porous_sheet_pile_seepage"]
    assert shipped[0]["document"] == sheet()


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
    for fname, lo, hi, _flat in got["bars"]:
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
    assert got["estimated_seconds"] == pytest.approx(physics2d_porous.SECONDS_PER_TRIANGLE[2] * 9600)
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
    assert set(units) == set(put)
    for kind, spellings in units.items():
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
