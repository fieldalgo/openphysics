# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the variably saturated flow adapter (``physics2d_richards`` and its page module):
``flow.richards2d``, the Richards equation in pressure head.

Pre-registered (2026-12-23, before any code; the additions at approval and amendment 1, with its approval notes;
thresholds never loosened). The bounds and the time fit were measured before the code and fixed in the results' dated
note. Cases: the shipped example (``richards_rain_ditch``), the kind's free-drainage strip (steady), the region
document with every key (the page's ``richards_lens_box``), the kind's ponding column and C's pond column (chosen
before measuring).

- N1, N2: the route's record against ``simcase.run`` (``result_sha256`` of every array; every shown number the
  summary's to six digits, the zero-crossing rows against their own scale); rows at every time with fewer kept fields.
- B: ΔW − Σ inflow recomputed from the record against ``fluid_balance_residual`` to 1e-12 at every time; the page's
  inflow and stored water the summary's bit for bit; the balance line's residuals the summary's.
- S, S′: θ(h), K(h) at 40 heads against galerkin.richards to 1e-12 relative (both laws, the domain ends, the air-entry
  form at −0.02 and −0.1 m), the air-entry K factor against the engine's K ratio; one edited key; the words where a
  curve cannot be evaluated.
- C, C′, F: the resolution check (the record against run, the block's numbers, the meaning sentence byte for byte, the
  estimate counting the second solve; "not applicable" with the reason and one solve); the front note in the same row
  as the inflow it qualifies.
- P3: the boundary forms, the read-only time table, the no-flow rows, the rain share in words, the condition table.
- W, R: each warning forced by a document at its row; the refusals the page's edits reach in their forms, the kind's
  K7 refusals through the route at their rows (``RICHARDS_K7_ROWS``), nothing recorded.
- U, L, K: the reader's units and spellings, ``d`` refused; the bounds before the solve; the words.

An estimate the tests pin is the adapter's own with the shell's child start (``CHILD_SECONDS``) added.

Added with the field export (the adapter's ``EXPORT``, the shell's export routes): X, the exported arrays are the
run's own at every instant, the record's instants and those without kept fields included, with their units; read
by the tests' own VTU and CSV readers against ``simcase.run``, independent of the adapter's table.

Added with the kind's atmospheric boundaries and water levels: L, a document with ``atmospheric_boundary`` or
``water_level_elevation`` is refused at the type row before meshing, nothing solved or recorded, in the page's words
(EN and KO); the page's three examples still open and run.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import io
import json
import math
import re
import subprocess
import sys
import threading
import time
import zipfile
from multiprocessing import Pipe
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from simcase import Document, run  # noqa: E402
from simcase.studio import app, physics2d_export as X, physics2d_richards as A, physics2d_runs  # noqa: E402
import cad_export_readers as reader  # noqa: E402
from galerkin.richards import ExponentialGardner, VanGenuchtenMualem  # noqa: E402
from test_richards2d import (PRE_SOLVE, fd_document, g2_document, ponding_column, vg2d_document,  # noqa: E402
                             rectangle, CELIA_DOC)
from test_richards2d_resolution import column as silt_column  # noqa: E402

RUNNER = HERE / "studio_physics2d_richards_runner.mjs"
STATIC = Path(A.__file__).parent / "static"
SHIPPED = {x["name"]: x["document"] for x in json.loads((STATIC / "physics2d-richards-examples.json").read_text(encoding="utf-8"))}
EXAMPLE = ROOT / "examples" / "simcase" / "richards_rain_ditch.json"
DAM = ROOT / "examples" / "simcase" / "richards_dam_rain.json"
#: the shell's child start, added to every estimate the page shows
CHILD = physics2d_runs.CHILD_SECONDS
A_ACCEPTABLE = ("W-RICHARDS-PONDING", "W-RICHARDS-HEAD-NOT-LEVEL", "W-RICHARDS-RESOLUTION")


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def shipped(name) -> dict:
    return copy.deepcopy(SHIPPED[name])


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


CASES = {"example": lambda: shipped("richards_rain_ditch"), "fd_strip": lambda: fd_document(10),
         "region": lambda: shipped("richards_lens_box"), "ponding": ponding_column}
TRANSIENT = ("example", "region", "ponding")
_ROUTED, _DIRECT = {}, {}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


@pytest.fixture(scope="module")
def menus(client):
    return client.get("/api/quantities").json()["quantities"]


def route(client, doc, timeout=300.0, meanwhile=None):
    """The route's answer for doc (its own spawned process); ``meanwhile()`` runs while it solves."""
    start = time.monotonic()
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    if meanwhile is not None:
        meanwhile()
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout, "the run did not finish"
        time.sleep(0.02)
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record, time.monotonic() - start


def direct(key, doc):
    if key not in _DIRECT:
        _DIRECT[key] = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return _DIRECT[key]


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]() if name in CASES else shipped(name)
        status, record, seconds = route(client, doc, meanwhile=lambda: direct(name, doc))
        _ROUTED[name] = (doc, status, record, seconds)
    return _ROUTED[name]


def child_answer(doc):
    """The route's child (``physics2d_runs.child``) in this process: its messages, in order."""
    reader, writer = Pipe(duplex=False)
    out = []
    worker = threading.Thread(target=physics2d_runs.child, args=(A.__name__, doc, writer))
    worker.start()
    try:
        while True:
            out.append(reader.recv())
    except EOFError:
        pass
    worker.join()
    return out


def f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4")


_six = A._six


def shown_number(text):
    return float(str(text).split()[0])


# ----------------------------------------------------------------------------- the shell, the types, the examples

def test_the_types_route_names_the_richards_adapter_and_its_bound(client):
    adapters = {a["adapter"]: a for a in client.get("/api/physics2d/types").json()["adapters"]}
    assert adapters["richards2d"]["types"] == ["flow.richards2d"] and adapters["richards2d"]["max_triangles"] == 50_000


def test_p1_the_shipped_example_is_the_kinds_example():
    assert SHIPPED["richards_rain_ditch"] == json.loads(EXAMPLE.read_text(encoding="utf-8"))


def test_p1_the_tree_has_a_row_per_soil_boundary_gravity_initial_state_and_study():
    rows = [r[0] for r in page({"action": "rows", "doc": shipped("richards_rain_ditch")})]
    assert rows == ["type", "soil", "boundary.top", "boundary.right", "boundary.left", "boundary.bottom",
                    "add_condition", "gravity", "initial", "study", "mesh"]
    rows = [r[0] for r in page({"action": "rows", "doc": shipped("richards_lens_box")})]
    assert rows[:3] == ["type", "soil.ground_soil", "soil.lens_soil"]
    assert {"boundary.pond", "boundary.inlet", "boundary.bottom", "boundary.outer", "boundary.left"} <= set(rows)
    assert {"gravity", "initial", "study", "mesh"} <= set(rows)


# ----------------------------------------------------------------------------- N1, N2

def _shown_numbers(rec, s):
    """(label, shown number, the summary's number, the row's scale or None) for every number the record shows."""
    out = []
    steady = s["study_type"] == "single"
    count = 1 if steady else len(s["time"]["values"])
    values = [rec["values"]] if steady else rec["steps"]["values"]
    rows = [rec["boundary"]["rows"]] if steady else rec["steps"]["boundary_rows"]
    rates = s["outward_volumetric_flow_rate_per_depth"]
    for k in range(count):
        v = {r[0]: r[1] for r in values[k]}
        if steady:
            out.append(("stored", v["Stored water per depth"], s["fluid_volume_per_depth"]["value"], None))
            out.append(("balance residual", v["Balance residual (engine)"], s["balance_residual"]["value"], 1.0))
        else:
            out.append(("stored", v["Stored water per depth"], s["fluid_volume_per_depth"]["values"][k], None))
            out.append(("run residual", v["Fluid balance residual (engine, run scale)"],
                        s["fluid_balance_residual"]["values"][k], 1.0))
            out.append(("step residual", v["Fluid balance step residual (engine, step scale)"],
                        s["fluid_balance_step_residual"]["values"][k], 1.0))
            w = s["fluid_volume_per_depth"]["values"]
            out.append(("stored change", v["Stored-water change since t₀"], w[k] - w[0], max(abs(w[k]), abs(w[0]))))
        for row in rows[k]:
            t = row["name"]
            if t in rates:
                q = rates[t]["value"] if steady else rates[t]["values"][k]
                scale = max(abs(x) for x in ([q] if steady else rates[t]["values"]))
                out.append((f"rate {t}", row["flow_rate"], q, scale or 1.0))
            if not steady and t in s["cumulative_inflow_per_depth"]:
                c = s["cumulative_inflow_per_depth"][t]["values"]
                out.append((f"inflow {t}", row["inflow"], c[k], max(abs(x) for x in c) or 1.0))
    return out


#: the rows judged against the scale of their own terms (they pass through zero): the two balance residuals (scale 1:
#: they are already relative), the stored-water change since t0 (the stored water), each name's flow rate (its largest
#: over the run) and its cumulative inflow (its largest)
ZERO_CROSSING = ("run residual", "step residual", "balance residual", "stored change", "rate ", "inflow ")


@pytest.mark.parametrize("name", list(CASES))
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    doc, status, rec, _seconds = routed(client, name)
    assert status["status"] == "done", status
    r = direct(name, doc)
    arrays = r.arrays()
    assert rec["result_sha256"] == {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()
                                    for k, v in sorted(arrays.items())}
    s = json.loads(json.dumps(r.summary(), default=float))
    judged = []
    for label, shown, want, scale in _shown_numbers(rec, s):
        got = shown if isinstance(shown, (int, float)) else shown_number(shown)
        if label.startswith(ZERO_CROSSING):
            assert abs(got - want) <= 1e-6 * scale, (label, got, want, scale)
            judged.append(label)
        else:
            assert _six(got) == _six(want), (label, got, want)
    assert judged
    for f in rec["fields"]:
        if f["name"] in ("pressure_head", "water_content", "degree_of_saturation"):
            last = arrays[f["name"]] if arrays[f["name"]].ndim == 1 else arrays[f["name"]][-1]
            assert np.array_equal(f32(f["values"]), last.astype(np.float32)), f["name"]


def test_n1_n2_the_shown_text_is_the_summarys_at_every_instant(client):
    doc, _status, rec, _seconds = routed(client, "example")
    s = json.loads(json.dumps(direct("example", doc).summary(), default=float))
    every = page({"action": "tables_every", "record": rec})
    assert len(every) == len(s["time"]["values"]) == 73
    for k, t in enumerate(every):
        v = dict(t["values"])
        assert v["Stored water per depth"] == f"{_six(s['fluid_volume_per_depth']['values'][k])} m²", k
        assert v["Fluid balance residual (engine, run scale)"] == _six(s["fluid_balance_residual"]["values"][k]), k
        top = next(r for r in t["boundary"]["rows"] if r[0] == "top")
        assert top[2] == _six(s["cumulative_inflow_per_depth"]["top"]["values"][k]), k


def test_n2_rows_values_and_balance_at_every_time_with_fewer_kept_fields(monkeypatch):
    """The record bound lowered in process: fields at evenly spaced instants, every row at every instant."""
    doc = shipped("richards_rain_ditch")
    result = direct("example", doc)
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 400_000)
    rec = A.record(result)
    s = json.loads(json.dumps(result.summary(), default=float))
    kept = rec["steps"]["fields_at"]
    assert 1 < len(kept) < 73 and kept[0] == 0 and kept[-1] == 72
    assert len(rec["steps"]["fields"]["pressure_head"]) == len(kept)
    assert len(rec["steps"]["values"]) == len(rec["steps"]["boundary_rows"]) == 73
    for k in range(73):
        rows = {r["name"]: r for r in rec["steps"]["boundary_rows"][k]}
        assert rows["top"]["inflow"] == s["cumulative_inflow_per_depth"]["top"]["values"][k]
        assert rows["right"]["flow_rate"] == s["outward_volumetric_flow_rate_per_depth"]["right"]["values"][k]
        values = {r[0]: r[1] for r in rec["steps"]["values"][k]}
        assert values["Stored water per depth"] == s["fluid_volume_per_depth"]["values"][k]
        assert values["Fluid balance residual (engine, run scale)"] == s["fluid_balance_residual"]["values"][k]
    missing = next(k for k in range(73) if k not in kept)
    rec = json.loads(json.dumps({**rec, "result": physics2d_runs.RECORD, "adapter": A.ID, "document": doc}))
    shown = page({"action": "tables", "record": rec, "instant": missing})
    assert all(shown["absent"])                       # the map is empty there; its rows are the instant's own
    assert next(r for r in shown["boundary"]["rows"] if r[0] == "top")[2] == \
        _six(s["cumulative_inflow_per_depth"]["top"]["values"][missing])
    assert page({"action": "check_record", "record": rec})["ok"]


# ----------------------------------------------------------------------------- B: the water balance

@pytest.mark.parametrize("name", TRANSIENT)
def test_b_the_water_balance_from_the_record(client, name):
    doc, _status, rec, _seconds = routed(client, name)
    s = json.loads(json.dumps(direct(name, doc).summary(), default=float))
    times = rec["time"]["values"]
    series = {x["name"]: x["values"] for x in rec["history"]["series"]}
    stored = series["stored water"]
    assert stored == s["fluid_volume_per_depth"]["values"]                                     # bit for bit
    for t, c in s["cumulative_inflow_per_depth"].items():
        assert series[f"inflow {t}"] == c["values"], t
        assert [next(r for r in rows if r["name"] == t)["inflow"] for rows in rec["steps"]["boundary_rows"]] == \
            c["values"], t
    rates = [{r["name"]: r["flow_rate"] for r in rows} for rows in rec["steps"]["boundary_rows"]]
    defects, scales = [0.0], [0.0]
    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        dw = stored[k] - stored[k - 1]
        defects.append(dw + dt * math.fsum(rates[k].values()))
        scales.append(abs(dw) + dt * sum(abs(q) for q in rates[k].values()))
    largest = max(max(scales[1:]), 1e-6 * max(abs(w) for w in stored))
    for k in range(len(times)):
        assert abs(defects[k] / largest - s["fluid_balance_residual"]["values"][k]) <= 1e-12, k
    last = {r[0]: r[1] for r in rec["values"]}
    total = sum(c["values"][-1] for c in s["cumulative_inflow_per_depth"].values())
    change = s["fluid_volume_per_depth"]["values"][-1] - s["fluid_volume_per_depth"]["values"][0]
    assert last["Water balance"] == (f"inflow {_six(total)} m², stored-water change {_six(change)} m², residual "
                                     f"{_six(s['fluid_balance_residual']['values'][-1])} of the step scale "
                                     f"({_six(s['fluid_balance_step_residual']['values'][-1])} of this step's own)")


# ----------------------------------------------------------------------------- S, S′: the soils

def _engine_soil(model):
    d = shipped("richards_rain_ditch")
    entry(d)["soil_model"] = model
    si = Document.from_dict(d).si["physics"]["flow"]["soil_model"]
    keys = {k: float(v) for k, v in si.items() if k != "type"}
    return (VanGenuchtenMualem(**keys) if si["type"] == "van_genuchten_mualem" else ExponentialGardner(**keys)), keys


def _close(got, want, rel=1e-12):
    got, want = np.asarray(got, dtype=float), np.asarray(want, dtype=float)
    return bool(np.all(np.abs(got - want) <= rel * np.abs(want)))


SOILS = {"example": dict(CELIA_DOC),
         "n near 1, theta_r 0, l negative": {**CELIA_DOC, "residual_water_content": 0, "van_genuchten_exponent": 1.05,
                                              "pore_connectivity": -1.5, "van_genuchten_alpha": "0.0335 1/cm"},
         "n large, l 0": {**CELIA_DOC, "van_genuchten_exponent": 6, "pore_connectivity": 0,
                          "saturated_hydraulic_conductivity": "8 cm/day"},
         "gardner": {"type": "exponential_gardner", "residual_water_content": 0.05, "saturated_water_content": 0.40,
                     "gardner_alpha": "0.5 1/m", "saturated_hydraulic_conductivity": "2e-6 m/s"},
         "gardner, theta_r 0": {"type": "exponential_gardner", "residual_water_content": 0, "saturated_water_content": 0.5,
                                "gardner_alpha": "0.02 1/cm", "saturated_hydraulic_conductivity": "1 m/day"}}


@pytest.mark.parametrize("name", list(SOILS))
def test_s_the_curves_are_the_engines_at_40_heads(name):
    model = SOILS[name]
    soil, _keys = _engine_soil(model)
    got = page({"action": "curves", "model": model})
    heads = np.asarray(got["heads"])
    assert len(heads) == 40 and math.isclose(heads[0], -1e4) and math.isclose(heads[-1], -1e-3)
    assert _close(got["theta"], soil.water_content(pressure_head=heads)), name
    assert _close(got["k"], soil.conductivity(pressure_head=heads)), name
    underflow = bool(np.any(soil.conductivity(pressure_head=heads) == 0))     # the engine's own underflow
    assert bool(got["notes"]) == underflow and len(got["paths"]) == 2, got["notes"]


@pytest.mark.parametrize("hs", ["-0.02 m", "-10 cm"])
def test_s_prime_the_air_entry_curves_and_factor_are_the_engines(hs):
    model = {**CELIA_DOC, "van_genuchten_exponent": 1.3, "air_entry_head": hs}
    soil, keys = _engine_soil(model)
    plain = VanGenuchtenMualem(**{k: v for k, v in keys.items() if k != "air_entry_head"})
    got = page({"action": "curves", "model": model})
    heads = np.asarray(got["heads"])
    h_s = keys["air_entry_head"]
    assert np.any((heads >= h_s) & (heads < 0))                    # heads in [h_s, 0) are among the 40
    assert _close(got["theta"], soil.water_content(pressure_head=heads))
    assert _close(got["k"], soil.conductivity(pressure_head=heads))
    below = heads[heads < h_s]
    ratio = soil.conductivity(pressure_head=below) / plain.conductivity(pressure_head=below)
    assert _close(np.full(len(below), got["factor"]), ratio)
    html = page({"action": "settings", "doc": _with_soil(model), "row": "soil"}).replace("&#39;", "'")
    assert f"K is {float(f'{got["factor"]:.3g}'):g} times the law without it" in html


def _with_soil(model):
    d = shipped("richards_rain_ditch")
    entry(d)["soil_model"] = model
    return d


@pytest.mark.parametrize("hs, code", [("-0.2 m", "E-DOMAIN"), ("0.01 m", "E-DOMAIN"), ("1e999 m", None)])
def test_s_prime_an_air_entry_head_out_of_the_domain_is_refused_at_the_soil_row(client, hs, code):
    d = page({"action": "edit", "doc": shipped("richards_rain_ditch"), "ops": [["setRow", "soil", {
        "h_s, air-entry head (blank: none)": hs}]]})["doc"]
    answer = client.post("/api/physics2d/check", json={"doc": d}).json()
    assert not answer["ok"] and answer["path"] == "physics.flow.soil_model.air_entry_head", answer
    if code:
        assert answer["code"] == code
    assert page({"action": "paths", "doc": d, "paths": [answer["path"]]}) == ["soil"]
    html = page({"action": "settings", "doc": d, "row": "soil", "refusal": answer})
    assert 'data-p2d-refused="soil"' in html


def test_s_editing_one_parameter_writes_only_that_key():
    d = shipped("richards_rain_ditch")
    out = page({"action": "edit", "doc": d, "ops": [["setRow", "soil", {"n, van Genuchten exponent": "2.5",
                                                                         "θr, residual water content": "0.102",
                                                                         "α, van Genuchten alpha": "3.35 1/m"}]]})["doc"]
    want = copy.deepcopy(d)
    entry(want)["soil_model"]["van_genuchten_exponent"] = 2.5
    assert json.dumps(out) == json.dumps(want)


def test_added_at_approval_a_curve_that_cannot_be_evaluated_says_so_and_draws_no_broken_line():
    model = {"type": "exponential_gardner", "residual_water_content": 0.05, "saturated_water_content": 0.40,
             "gardner_alpha": "10 1/m", "saturated_hydraulic_conductivity": "2e-6 m/s"}
    got = page({"action": "curves", "model": model})
    assert any(n.startswith("K(h) cannot be evaluated at heads from -10000 m to") and "gardner_alpha 10 1/m" in n
               for n in got["notes"]), got["notes"]
    for points in got["paths"]:
        for pair in points.split():
            assert all(math.isfinite(float(x)) for x in pair.split(",")), pair
    soil, _ = _engine_soil(model)
    assert np.any(soil.conductivity(pressure_head=np.asarray(got["heads"])) == 0)     # the engine underflows there


# ----------------------------------------------------------------------------- P3: boundaries

def test_p3_the_condition_types_come_from_one_table():
    got = page({"action": "conditions", "doc": shipped("richards_rain_ditch"), "row": "boundary.top"})
    keys = [c["key"] for c in got["conditions"]]
    assert keys == ["rainfall_rate", "inward_volumetric_flux", "prescribed_pressure_head", "seepage_face",
                    "free_drainage"]
    assert re.findall(r'<option value="([^"]+)"', got["options"]) == keys + ["no_flow"]


def test_p3_a_time_table_is_read_only_and_kept_and_rain_shows_the_rule_in_words():
    d = shipped("richards_rain_ditch")
    html = page({"action": "settings", "doc": d, "row": "boundary.top"})
    assert "data-r2d-table-read-only" in html and "<li>0 min: 10 mm/h</li>" in html and "data-r2d-table-graph" in html
    assert 'name="value"' not in html
    share = re.search(r"data-r2d-rain-share>([^<]*)<", html).group(1)
    assert "R times its horizontal extent" in share and "no number" in share and "length of" not in share
    assert page({"action": "edit", "doc": d, "ops": [["setBoundary", "top", "rainfall_rate", None]]})["doc"] == d


def test_p3_a_name_without_a_condition_reads_no_flow_on_its_own_row(client):
    doc, _status, rec, _seconds = routed(client, "example")
    rows = {k: t for k, _l, t in page({"action": "rows", "doc": doc, "record": rec})}
    assert rows["boundary.left"] == rows["boundary.bottom"] == "no flow (no condition)"
    html = page({"action": "settings", "doc": doc, "row": "boundary.left", "record": rec}).replace("&#39;", "'")
    assert "boundary 'left' has no condition: it carries no flow" in html


@pytest.mark.parametrize("key, raw", [("rainfall_rate", "2 mm/day"), ("inward_volumetric_flux", "1 mm/day"),
                                      ("prescribed_pressure_head", "-50 cm"), ("seepage_face", None),
                                      ("no_flow", None)])
def test_p3_each_condition_is_set_on_a_row_and_leaves_the_others(client, key, raw):
    d = shipped("richards_rain_ditch")
    out = page({"action": "edit", "doc": d, "ops": [["setBoundary", "left", key, raw]]})["doc"]
    e = entry(out)
    if key == "seepage_face":
        assert "left" in e[key]
    elif key != "no_flow":
        assert e[key]["left"] == raw
    assert e["rainfall_rate"]["top"] == entry(d)["rainfall_rate"]["top"] and e["seepage_face"][0] == "right"
    answer = client.post("/api/physics2d/check", json={"doc": out}).json()
    assert answer["ok"], answer


def test_p3_free_drainage_is_set_the_same_way():
    d = fd_document(10)
    out = page({"action": "edit", "doc": d, "ops": [["setBoundary", "bottom", "no_flow", None],
                                                    ["setBoundary", "bottom", "free_drainage", None]]})["doc"]
    assert out == d


# ----------------------------------------------------------------------------- C, C′, F: the resolution check

def test_c_the_resolution_check_on_the_pond_column(client):
    doc, status, rec, _seconds = routed(client, "richards_pond_column")
    assert status["status"] == "done", status
    r = direct("richards_pond_column", doc)
    assert rec["result_sha256"] == {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()
                                    for k, v in sorted(r.arrays().items())}
    s = json.loads(json.dumps(r.summary(), default=float))
    rc = s["resolution_check"]
    assert rc["applicable"] is True and rec["richards"]["resolution_check"] == rc
    v = dict(page({"action": "tables", "record": rec})["values"])
    assert v["Resolution check: coarse"] == f"{_six(rc['coarse']['value'])} m²"
    assert v["Resolution check: refined"] == f"{_six(rc['refined']['value'])} m²"
    change = v["Resolution check: relative change"]
    assert change.startswith(f"{_six(rc['relative_change'])} ({_six(100 * rc['relative_change'])} %): ")
    assert change.endswith(": " + rc["meaning"])                                          # byte for byte
    assert rc["meaning"] == "the run on this mesh may be off by about 2 to 3 times this change"
    assert v["Resolution check: verdict"] == s["front_resolution_note"]
    assert "the change stayed below 5 %" in v["Resolution check: verdict"]
    check = client.post("/api/physics2d/check", json={"doc": doc}).json()
    single = A.seconds_for(160, 20)
    assert check["resolution_check"] == {"applies": True, "factor": 9.0, "single_seconds": single,
                                         "refined_triangles": 656}
    assert math.isclose(check["estimated_seconds"], 9.0 * single + CHILD, rel_tol=1e-12)   # it counts the second solve
    lines = page({"action": "confirm", "doc": doc, "check": check})["lines"]
    assert lines and "about 9 times the run" in lines[0]


def test_c_prime_a_document_whose_inflow_is_all_rain_is_not_applicable_and_solves_once(client):
    doc = shipped("richards_rain_ditch")
    entry(doc)["resolution_check"] = True
    kind, body = child_answer(doc)[-1]
    assert kind == "done", body
    rc = body["record"]["richards"]["resolution_check"]
    assert rc == {"applicable": False, "reason": "the inflow is prescribed (fluxes and rain), so the infiltrated "
                                                 "amount does not depend on the mesh; no prescribed head, water level "
                                                 "or atmospheric name takes water in, and no evaporation is held at "
                                                 "its critical head"}
    v = dict(page({"action": "tables", "record": body["record"]})["values"])
    assert v["Resolution check"] == f"not applicable: {rc['reason']}"
    check = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert check["resolution_check"]["applies"] is False
    assert math.isclose(check["estimated_seconds"], A.seconds_for(400, 72) + CHILD, rel_tol=1e-12)
    assert "solves once" in page({"action": "confirm", "doc": doc, "check": check})["lines"][0]


def _tr(html, name):
    return re.search(rf'<tr data-p2d-row="{name}"[^>]*>(.*?)</tr>', html, re.S).group(1)


def test_f_the_front_note_is_in_the_same_row_as_the_inflow_it_qualifies(client):
    doc, _status, rec, _seconds = routed(client, "example")
    note = next(w["message"] for w in rec["warnings"] if w["code"] == "I-RICHARDS-FRONT-NOT-JUDGED")
    html = page({"action": "render", "doc": doc, "record": rec})["results"].replace("&#39;", "'")
    cells = re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", _tr(html, "top"), re.S)
    inflow = cells.index(_six(rec["boundary"]["rows"][0]["inflow"]))
    assert any(note in c for c in cells[inflow + 1:]), cells                 # after the inflow, in its row
    stored = re.search(r"<tr><th>Stored-water change since t₀</th><td>(.*?)</td></tr>", html).group(1)
    assert note in stored
    assert note not in _tr(html, "right")                                     # the seepage face takes no water in


def test_f_the_note_is_absent_with_the_resolution_check(client):
    doc, _status, rec, _seconds = routed(client, "richards_pond_column")
    assert not [w for w in rec["warnings"] if w["code"] == "I-RICHARDS-FRONT-NOT-JUDGED"]
    html = page({"action": "render", "doc": doc, "record": rec})["results"]
    assert "Front resolution not judged" not in html and "Resolution check: relative change" in html


# ----------------------------------------------------------------------------- W: warnings at their rows

def _rain_on_left():
    d = shipped("richards_rain_ditch")
    entry(d)["rainfall_rate"]["left"] = "1 mm/h"
    return d


WARNED = [("ponding", ponding_column, "W-RICHARDS-PONDING", "boundary.top"),
          ("head not level", lambda: shipped("richards_lens_box"), "W-RICHARDS-HEAD-NOT-LEVEL", "boundary.pond"),
          ("substeps", vg2d_document, "I-RICHARDS-SUBSTEPS", "type"),
          ("default boundary", lambda: shipped("richards_rain_ditch"), "I-DEFAULT-BOUNDARY", "boundary.left"),
          ("resolution", lambda: silt_column("silt", -5, 10, 4), "W-RICHARDS-RESOLUTION", "study"),
          ("front not judged", lambda: shipped("richards_rain_ditch"), "I-RICHARDS-FRONT-NOT-JUDGED", "type"),
          ("rain sideways", _rain_on_left, "I-RICHARDS-RAIN-SIDEWAYS", "boundary.left")]


@pytest.mark.parametrize("what, make, code, row", WARNED, ids=[w for w, *_ in WARNED])
def test_w_each_warning_lands_at_its_row(what, make, code, row):
    doc = make()
    kind, body = child_answer(doc)[-1]
    assert kind == "done", body
    rec = {**body["record"], "document": doc}
    warned = [w for w in rec["warnings"] if w["code"] == code]
    assert warned, rec["warnings"]
    assert row in page({"action": "paths", "doc": doc, "paths": [w["path"] for w in warned]})
    html = page({"action": "settings", "doc": doc, "row": row, "record": rec}).replace("&#39;", "'")
    if code in A_ACCEPTABLE:
        assert f'data-r2d-accept="{code}"' in html                              # the accept slot at its row
    if code == "I-RICHARDS-RAIN-SIDEWAYS":
        assert warned[0]["message"] in html and "Those edges take no rain." in html


def test_w_an_accept_reason_is_shown_with_its_warning_and_written_only_when_asked():
    doc = ponding_column()
    entry(doc)["accept"] = {"W-RICHARDS-PONDING": "the column is meant to pond"}
    _kind, body = child_answer(doc)[-1]
    w = next(w for w in body["record"]["warnings"] if w["code"] == "W-RICHARDS-PONDING")
    assert w["message"].endswith("(acknowledged: the column is meant to pond)")
    plain = ponding_column()
    assert page({"action": "edit", "doc": plain, "ops": [["setAccept", "W-RICHARDS-PONDING", ""]]})["doc"] == plain
    wrote = page({"action": "edit", "doc": plain, "ops": [["setAccept", "W-RICHARDS-PONDING", "meant to pond"]]})
    assert entry(wrote["doc"])["accept"] == {"W-RICHARDS-PONDING": "meant to pond"}
    assert "takes no accept reason" in page({"action": "edit", "doc": plain,
                                             "ops": [["setAccept", "I-RICHARDS-SUBSTEPS", "x"]]})["error"]


# ----------------------------------------------------------------------------- R: refusals at their rows

def _ex_edit(op):
    return page({"action": "edit", "doc": shipped("richards_rain_ditch"), "ops": [op]})["doc"]


PAGE_EDITS = [("a unit error in a soil parameter", ["setRow", "soil", {"α, van Genuchten alpha": "3.35 1/s"}], "soil"),
              ("a domain error in a soil parameter", ["setRow", "soil", {"n, van Genuchten exponent": "1"}], "soil"),
              ("negative rain", ["setBoundary", "left", "rainfall_rate", "-1 mm/h"], "boundary.left"),
              ("a seepage and a head on one name", ["addCondition", "right", "prescribed_pressure_head", "0 m"],
               "boundary.right"),
              ("rain without gravity", ["setGravity", "0", "0"], "gravity")]


@pytest.mark.parametrize("what, op, row", PAGE_EDITS, ids=[w for w, *_ in PAGE_EDITS])
def test_r_the_refusals_the_page_edits_reach_are_refused_in_their_forms(client, what, op, row):
    d = _ex_edit(op)
    answer = client.post("/api/physics2d/check", json={"doc": d}).json()
    assert not answer["ok"], answer
    assert page({"action": "paths", "doc": d, "paths": [answer["path"]]}) == [row], answer
    assert f'data-p2d-refused="{row}"' in page({"action": "settings", "doc": d, "row": row, "refusal": answer})


def _overhang():
    d = shipped("richards_rain_ditch")
    entry(d)["gravity_direction"] = [0, 1]
    return d


def _saturated():
    d = shipped("richards_rain_ditch")
    e = entry(d)
    del e["initial_water_table"], e["seepage_face"]
    e["initial_pressure_head"] = "0 m"
    return d


def _evaporation():
    silt = {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
            "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
            "saturated_hydraulic_conductivity": "6.944444444444445e-7 m/s", "pore_connectivity": 0.5}
    return rectangle("Evaporation from silt", 0.01, 0.5, (1, 50),
                     {"soil_model": silt, "gravity_direction": [0, -1], "initial_pressure_head": "-1 m",
                      "inward_volumetric_flux": {"top": "-5.787037037037037e-8 m/s"}},
                     [5 * 86400 * k / 120 for k in range(121)])


AT_RUN = [("an overhang under rain", _overhang, "boundary.top", "E-CONTRACT"),
          ("a saturated start with nowhere for water to go", _saturated, "initial", "E-CONTRACT"),
          ("a solve that does not converge (Picard)", lambda: g2_document(nonlinear_solver="picard"), "type", "E-DOMAIN"),
          ("an outward flux below -150 m", _evaporation, "boundary.top", "E-DOMAIN")]


@pytest.mark.parametrize("what, make, row, code", AT_RUN, ids=[w for w, *_ in AT_RUN])
def test_r_refusals_that_need_the_mesh_or_the_solve_arrive_at_run_at_their_rows(what, make, row, code):
    doc = make()
    answers = child_answer(doc)
    kind, body = answers[-1]
    assert kind == "refused" and not any(k == "done" for k, _ in answers), answers
    assert body["code"] == code
    assert page({"action": "paths", "doc": doc, "paths": [body["path"]]}) == [row], body
    if "Picard" in what:
        assert 'nonlinear_solver="newton" may converge' in body["detail"]


def test_r_a_late_refusal_does_not_land_on_an_edited_document():
    out = page({"action": "late", "doc": shipped("richards_rain_ditch"),
                "op": ["setRow", "soil", {"n, van Genuchten exponent": "2.5"}], "path": "physics.flow.soil_model"})
    assert out["refusal"] is None and "before your last edit" in out["status"]
    assert not any(t.endswith("⚠") for _k, _l, t in out["rows"])


#: every K7 refusal R1-R50 of the kind: the row its path names on the page; "boundary": the name's row (its path names
#: it), "soil": the soil row (a region document's materials.<m>: that material's row); None: no page document holds it
RICHARDS_K7_ROWS = {
    "R1": "type", "R2": "mesh", "R3": "mesh", "R4": "mesh", "R5": "mesh", "R6": "mesh", "R7": "type",
    "R8": "soil", "R9": "type", "R10": "mesh", "R11": "mesh", "R12": "mesh", "R13": "soil", "R14": "soil",
    "R15": "soil", "R16": "soil", "R17": "soil", "R18": "soil", "R19": "soil", "R20": "soil", "R21": "gravity",
    "R22": "gravity", "R23": "gravity", "R24": "type", "R25": "type", "R26": "boundary", "R27": "boundary",
    "R28": "boundary", "R29": "boundary", "R30": "boundary", "R31": "boundary", "R32": "boundary",
    "R33": "boundary", "R34": "boundary", "R35": "gravity", "R36": "boundary", "R37": "boundary",
    "R38": "initial", "R39": "initial", "R40": "type", "R41": "type", "R42": "type", "R43": "study", "R44": "study",
    "R45": "study", "R46": "type", "R47": "type", "R48": "type", "R49": None, "R50": "type"}


def _k7_row(rid, path):
    want = RICHARDS_K7_ROWS[rid]
    if want == "boundary":
        parts = path.split(".")
        name = parts[3] if len(parts) > 3 else None
        return f"boundary.{name}" if name else None
    if want == "soil" and path.startswith("materials."):
        return f"soil.{path.split('.')[1]}"
    return want


def _k7_expected(rid, doc, path):
    row = _k7_row(rid, path)
    if row is None:                       # a list key's index: the name it holds
        key, index = re.match(r"physics\.\w+\.(\w+)\[(\d+)\]", path).groups()
        row = f"boundary.{entry(doc)[key][int(index)]}"
    return row


@pytest.mark.parametrize("name, build, codes, path", PRE_SOLVE, ids=[n for n, *_ in PRE_SOLVE])
def test_r_every_other_k7_refusal_is_refused_through_the_route_at_its_row(client, name, build, codes, path):
    doc = build()
    rid = name.split()[0]
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    if RICHARDS_K7_ROWS[rid] is None:                    # two physics entries: the page does not hold it
        assert not answer["ok"] and answer["path"] == "physics"
        return
    if answer["ok"]:                                     # after meshing: at Run, nothing recorded
        answers = child_answer(doc)
        kind, answer = answers[-1]
        assert kind == "refused" and not any(k == "done" for k, _ in answers), (name, kind)
    got = answer["path"] or ""
    assert answer["code"] in codes and (got == path or got.startswith((path + ".", path + "["))), (name, answer)
    row = page({"action": "paths", "doc": doc, "paths": [got]})[0]
    want = _k7_expected(rid, doc, got)
    assert row == want, (name, got, row)


@pytest.mark.parametrize("rid, make", [("R40", lambda: g2_document(nonlinear_solver="picard")),
                                       ("R50", lambda: rectangle("Two heads at a corner", 0.2, 2, (1, 10), {
                                           "soil_model": {"type": "exponential_gardner", "residual_water_content": 0.06,
                                                          "saturated_water_content": 0.40, "gardner_alpha": "1 1/m",
                                                          "saturated_hydraulic_conductivity": "1e-5 m/s"},
                                           "gravity_direction": [0, -1],
                                           "prescribed_pressure_head": {"bottom": "0 m", "left": "-1 m"}}))])
def test_r_the_engines_refusals_at_the_physics_entry(rid, make):
    doc = make()
    kind, body = child_answer(doc)[-1]
    assert kind == "refused" and body["path"] == f"physics.{next(iter(doc['physics']))}", body
    assert page({"action": "paths", "doc": doc, "paths": [body["path"]]}) == [RICHARDS_K7_ROWS[rid]]


# ----------------------------------------------------------------------------- X: the field export

#: what the export holds of a Richards run, from the kind's arrays: at the nodes, per triangle (the Darcy velocity's
#: two components), and the units the run's summary gives
X_NODES = ("pressure_head", "water_content", "degree_of_saturation", "seepage_active")
X_UNITS = {"pressure_head": "m", "water_content": "1", "degree_of_saturation": "1", "darcy_velocity": "m/s"}


def _bits(a):
    a = np.asarray(a)
    return np.ascontiguousarray(a, dtype=np.float64).view(np.uint64) if a.dtype.kind == "f" else a.astype(np.int64)


def _x_instant(vtu_bytes, arrays, k):
    """One exported VTU against the run's arrays at result instant k (None: a steady run), bit for bit."""
    got = reader.read_vtu(vtu_bytes.decode("utf-8"))
    n, m = len(arrays["node_coordinates"]), len(arrays["triangles"])
    assert np.array_equal(_bits(got["points"][:n, :2]), _bits(arrays["node_coordinates"]))
    for name in X_NODES:
        want = arrays[name] if k is None else arrays[name][k]
        assert np.array_equal(_bits(got["point_data"][name][:n]), _bits(want)), (name, k)
    q = arrays["darcy_velocity"] if k is None else arrays["darcy_velocity"][k]
    cell = np.asarray(got["cell_data"]["darcy_velocity"])[:m]
    assert np.array_equal(_bits(cell[:, :2]), _bits(q)) and not cell[:, 2].any(), k
    field = got["field_data"]
    return (json.loads(bytes(field["units"].astype(np.uint8)).decode("utf-8")),
            json.loads(bytes(field["conventions"].astype(np.uint8)).decode("utf-8")))


def _x_csv(data, arrays, k):
    header, rows = reader.read_csv(data)
    for name in X_NODES:
        unit = X_UNITS.get(name)
        i = header.index(f"{name} [{unit}]" if unit else name)
        want = np.asarray(arrays[name] if k is None else arrays[name][k])
        got = np.array([float(r[i]) for r in rows])           # the CSV's numbers as float() reads them back
        assert np.array_equal(_bits(got if want.dtype.kind == "f" else got.astype(np.int64)), _bits(want)), (name, k)


def test_x_the_export_route_gives_the_runs_arrays_at_every_instant_with_their_units(client):
    doc = shipped("richards_rain_ditch")
    status, rec, _seconds = route(client, doc)
    assert status["status"] == "done", status
    arrays = direct("example", doc).arrays()
    base = f"/api/physics2d/runs/{rec['run']}/export"
    reply = client.get(f"{base}/vtu")
    assert reply.status_code == 200, reply.text
    with zipfile.ZipFile(io.BytesIO(reply.content)) as z:
        files = {n: z.read(n) for n in z.namelist()}
    count = len(arrays["time"])
    assert count == len(rec["time"]["values"]) == 73
    assert list(files) == [f"fields_{k}.vtu" for k in range(count)] + ["fields.pvd"]
    for k in range(count):
        units, conventions = _x_instant(files[f"fields_{k}.vtu"], arrays, k)
        assert {n: units[n] for n in X_UNITS} == X_UNITS
        assert conventions["instant"]["value"] == rec["time"]["values"][k] == arrays["time"][k]
    for k in (0, 1, 36, 72):                 # one instant by the record's index: the same bytes as the series' member
        one = client.get(f"{base}/vtu?time_index={k}")
        assert one.status_code == 200 and one.content == files[f"fields_{k}.vtu"], k
        _x_csv(client.get(f"{base}/csv?table=nodes&time_index={k}").content, arrays, k)
        header, rows = reader.read_csv(client.get(f"{base}/csv?table=triangles&time_index={k}").content)
        for c, axis in enumerate(("x", "y")):
            i = header.index(f"darcy_velocity_{axis} [m/s]")
            assert np.array_equal(_bits(np.array([float(r[i]) for r in rows])),
                                  _bits(arrays["darcy_velocity"][k][:, c])), (k, axis)


def test_x_an_instant_without_kept_fields_exports_its_own_arrays(monkeypatch):
    """The record keeps fields at fewer instants (its 8 MB bound lowered): the export still gives every instant's
    arrays at full precision, from the run's arrays, never the record's float32 fields."""
    doc = shipped("richards_rain_ditch")
    result = direct("example", doc)
    arrays = result.arrays()
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 400_000)
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-0123456789ab", "adapter": A.ID, "kind": A.TYPE,
           "document": doc, "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}
    kept = rec["steps"]["fields_at"]
    missing = [k for k in range(73) if k not in kept]
    assert missing and 1 < len(kept) < 73
    for k in (missing[0], missing[-1], kept[1]):
        _units, conventions = _x_instant(X.vtu(result, rec, k)[2], arrays, k)
        assert conventions["instant"]["value"] == arrays["time"][k]
        _x_csv(X.csv(result, rec, "nodes", k)[2], arrays, k)


def test_x_a_steady_run_and_a_region_run_export_their_arrays():
    doc = fd_document(10)
    result = direct("fd_strip", doc)
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-0123456789ab", "adapter": A.ID, "kind": A.TYPE,
           "document": doc, "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}
    X.check_table(X.table_of(rec), list(result.arrays()), result.summary())
    name, media, data = X.vtu(result, rec)
    assert media == "application/octet-stream" and name.endswith(".vtu")
    units, _conventions = _x_instant(data, result.arrays(), None)
    assert {n: units[n] for n in X_UNITS} == X_UNITS
    _x_csv(X.csv(result, rec, "nodes")[2], result.arrays(), None)
    doc = shipped("richards_lens_box")
    result = direct("region", doc)
    arrays = result.arrays()
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-0123456789ab", "adapter": A.ID, "kind": A.TYPE,
           "document": doc, "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}
    X.check_table(X.table_of(rec), list(arrays), result.summary())
    last = len(arrays["time"]) - 1
    data = X.vtu(result, rec, last)[2]
    _x_instant(data, arrays, last)
    regions = reader.read_vtu(data.decode("utf-8"))["cell_data"]["region"][:len(arrays["triangles"])]
    assert np.array_equal(regions, arrays["triangle_regions"])


# ----------------------------------------------------------------------------- U, L, K

def test_u_every_field_is_the_readers_quantity_and_its_label_the_readers_menu(menus):
    doc = shipped("richards_lens_box")
    seen = {}
    for f in page({"action": "fields", "doc": doc}):
        assert f["quantity"] in menus, f
        if f["kind"] != "number":
            if f["row"] not in seen:
                seen[f["row"]] = page({"action": "settings", "doc": doc, "row": f["row"], "menus": menus})
            assert f"({', '.join(menus[f['quantity']]['menu'])})" in seen[f["row"]], f


def test_u_the_page_unit_factors_are_the_registrys(menus):
    from physmat import units
    table = json.loads(subprocess.run(["node", "-e", f"import('{(STATIC / 'workspace-physics2d-richards.mjs').as_uri()}')"
                                       ".then(m=>process.stdout.write(JSON.stringify(m.SI_FACTORS)))"],
                                      capture_output=True, text=True, timeout=60).stdout)
    for q in ("van_genuchten_alpha", "gardner_alpha", "saturated_hydraulic_conductivity", "air_entry_head"):
        for u in menus[q]["menu"]:
            assert u in table, (q, u)
            sign = -1 if q == "air_entry_head" else 1                      # its domain is h_s <= 0
            assert math.isclose(sign * table[u], units.convert(f"{sign} {u}", q).value, rel_tol=1e-15), (q, u)


@pytest.mark.parametrize("op, path", [
    (["setRow", "soil", {"Ks, saturated hydraulic conductivity": "797 cm/day"}], None),
    (["setBoundary", "left", "rainfall_rate", "10 mm/h"], None),
    (["setBoundary", "left", "prescribed_pressure_head", "-50 cm"], None),
    (["setBoundary", "left", "inward_volumetric_flux", "1 mm/d"], "physics.flow.inward_volumetric_flux.left")])
def test_u_the_spellings_the_kind_accepts_are_accepted_and_d_is_refused(client, op, path):
    d = _ex_edit(op)
    answer = client.post("/api/physics2d/check", json={"doc": d}).json()
    if path is None:
        assert answer["ok"], answer
    else:
        assert not answer["ok"] and answer["path"] == path and "write mm/day" in answer["detail"], answer


def test_u_a_document_in_days_and_centimetres_opens_and_applies_unchanged(client):
    d = shipped("richards_rain_ditch")
    d["study"]["time"] = {"unit": "day", "values": [0, 0.125, 0.25]}
    entry(d)["initial_water_table"] = ["0 cm", "40 cm"]
    assert client.post("/api/physics2d/check", json={"doc": d}).json()["ok"]
    assert page({"action": "edit", "doc": d, "ops": [["setWaterTable", "0 cm", "40 cm"]]})["doc"] == d


def test_l_the_triangle_bound_refuses_after_meshing_before_the_solve():
    d = shipped("richards_rain_ditch")
    d["mesh"]["subdivision_count"] = [200, 200]
    answers = child_answer(d)
    assert [k for k, _ in answers] == ["refused"]
    assert "80000 triangles" in answers[0][1]["detail"] and "at most 50000" in answers[0][1]["detail"]


def test_l_the_resolution_checks_refined_mesh_counts_against_the_bound():
    d = shipped("richards_pond_column")
    d["mesh"]["subdivision_count"] = [60, 120]
    kind, body = child_answer(d)[0]
    assert kind == "refused" and body["path"] == "physics.column.resolution_check"
    assert "about 59040 triangles" in body["detail"] and "runs in full from Python and the command line" in body["detail"]


def test_l_a_record_whose_one_instant_does_not_fit_is_refused_before_the_solve_with_its_estimate(monkeypatch):
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 20_000)
    answers = child_answer(shipped("richards_rain_ditch"))
    assert [k for k, _ in answers] == ["refused"]
    detail = answers[0][1]["detail"]
    assert answers[0][1]["path"] == "mesh" and "would hold about" in detail and "MB" in detail
    assert detail.endswith("the document still runs in full from Python and the command line")


def _water_level_only():
    d = shipped("richards_rain_ditch")
    e = entry(d)
    del e["seepage_face"]
    e["water_level_elevation"] = {"right": "0.2 m"}
    return d


NOT_SHOWN = [("the kind's dam example", lambda: json.loads(DAM.read_text(encoding="utf-8")), "atmospheric_boundary"),
             ("a water level alone", _water_level_only, "water_level_elevation")]


@pytest.mark.parametrize("what, make, key", NOT_SHOWN, ids=[w for w, *_ in NOT_SHOWN])
def test_l_atmospheric_boundaries_and_water_levels_are_refused_at_the_type_row_before_meshing(client, what, make, key):
    doc = make()
    name = next(iter(doc["physics"]))
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert answer == {"ok": False, "detail": A.NOT_SHOWN, "code": "E-CONTRACT", "path": f"physics.{name}.{key}"}
    assert "run from the command line and Python" in A.NOT_SHOWN and "does not show them yet" in A.NOT_SHOWN
    assert page({"action": "paths", "doc": doc, "paths": [answer["path"]]}) == ["type"]
    html = page({"action": "settings", "doc": doc, "row": "type", "refusal": answer}).replace("&#39;", "'")
    assert f'data-p2d-refused="type">{A.NOT_SHOWN}<' in html and "data-r2d-not-shown" not in html
    assert A.NOT_SHOWN in page({"action": "settings", "doc": doc, "row": "type"}).replace("&#39;", "'")
    before = set(physics2d_runs.runs.runs)
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 400 and reply.json()["detail"] == A.NOT_SHOWN
    assert set(physics2d_runs.runs.runs) == before                                  # nothing recorded
    assert child_answer(doc) == [("refused", {"detail": A.NOT_SHOWN, "code": "E-CONTRACT",
                                              "path": f"physics.{name}.{key}"})]      # never meshed, never solved


def test_l_the_not_shown_words_are_the_readers_sentence_and_the_page_examples_still_run(client):
    shell, words = page({"action": "strings"})
    assert words["en"]["not_shown"] == A.NOT_SHOWN
    assert "atmospheric_boundary" in words["ko"]["not_shown"] and "water_level_elevation" in words["ko"]["not_shown"]
    for name in SHIPPED:
        assert client.post("/api/physics2d/check", json={"doc": shipped(name)}).json()["ok"] is True, name
    for key in ("example", "richards_pond_column", "region"):
        _doc, status, rec, _seconds = routed(client, key)
        assert status["status"] == "done" and rec["kind"] == "flow.richards2d", key


def test_l_the_record_estimate_holds_the_measured_record():
    rec = A.record(direct("example", shipped("richards_rain_ditch")))
    per, fixed = A.record_layout(231, 400, 73, 2)
    size = len(physics2d_runs.text_of(rec))
    assert size <= per * 73 + fixed <= 1.3 * size, (size, per * 73 + fixed)


def test_l_the_example_runs_within_30_s_and_a_longer_run_asks_first(client):
    _doc, status, _rec, seconds = routed(client, "example")
    assert status["seconds"] < 30 and seconds < 30
    check = client.post("/api/physics2d/check", json={"doc": shipped("richards_rain_ditch")}).json()
    assert check["estimated_seconds"] < 30
    assert page({"action": "confirm", "doc": shipped("richards_rain_ditch"), "check": check})["asked"] is False
    assert page({"action": "confirm", "doc": shipped("richards_rain_ditch"),
                 "check": {**check, "estimated_seconds": 45.0}})["asked"] is True


def test_k_the_words_in_english_and_korean_have_equal_keys_the_korean_in_hangul():
    _shell, words = page({"action": "strings"})
    assert set(words["en"]) == set(words["ko"])
    for k, v in words["ko"].items():
        assert re.search(r"[\uac00-\ud7a3]", v), k


def test_k_every_label_of_the_forms_goes_through_the_words():
    text = (STATIC / "workspace-physics2d-richards.mjs").read_text(encoding="utf-8")
    calls = re.findall(r"h\.(input|select|form)\(([^;]*?)\)(?=[+;)])", text)
    assert len(calls) > 10
    for kind, call in calls:
        args = [a.strip() for a in call.split(",")]
        label = args[1] if len(args) > 1 else ""
        assert re.match(r"(W\.|words\(|labelOf\(|row\[1\]|f\.label)", label), (kind, call)
    shipped_text = (STATIC / "physics2d-richards-examples.json").read_text(encoding="utf-8")
    for t in (text, shipped_text):                                              # no soil is named on the page
        assert not re.search(r"\b(sand|loam|silt|clay)\b", t, re.I)
