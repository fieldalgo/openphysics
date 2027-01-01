# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the acoustics adapter (``physics2d_acoustics`` and its page module):
``acoustics.thermoviscous2d`` with ``wall_model: "boundary_layer"``, with or without porous absorbers.

Pre-registered (2026-12-23, before implementation, with the two additions at approval; thresholds never loosened).
Cases: the three shipped page examples (the lined duct, the resonator, the foam layer) and an edited lined duct.

- N1: the route solves what ``simcase.run`` solves: every summary number the record shows is the summary's (exact),
  the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).arrays()``, and the record's
  fields are the kind's |p|, phase and SPL in float32.
- N2: every row, value, balance and graph point is the summary's at every frequency, shown to six digits.
- N3: SPL = 20 log10(|p| / (√2 · 20 µPa)) and the phase = atan2 in degrees, each equal to float32, the phase NaN exactly
  where |p| < 1e-6 of the frequency's largest; the P2 values at the six nodes of every triangle are the kind's.
- B: the balance line says "balances" at a closure ≤ 1e-9; above, a W-POWER-BALANCE warning with the number.
- A: the late-answer rule for this adapter (a refusal after an edit lands on nothing; Run runs the edited text).
- W: each warning, forced by a document, lands at its row; W-TRANSMISSION-END beside the transmission loss.
- R: the kind's refusals the edits can reach, at their rows in the kind's words (a second drive with absorption among
  them: injection 13); a resolved document refused at the type row.
- L: the bounds before the solve (the kind's unknowns, unknowns × frequencies, the record kept at fewer frequencies).
- K1: a singular factorisation: no document found that reaches it (recorded in the results).
- K2 and U: the words in English and Korean; every field's quantity is the reader's, its label the reader's menu.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import math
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
from simcase.studio import app, physics2d_acoustics as A, physics2d_child, physics2d_runs  # noqa: E402
from acoustics2d_runs import run_once  # noqa: E402

RUNNER = HERE / "studio_physics2d_acoustics_runner.mjs"
STATIC = Path(A.__file__).parent / "static"
SHIPPED = {x["name"]: x["document"] for x in json.loads((STATIC / "physics2d-acoustics-examples.json").read_text(encoding="utf-8"))}


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def shipped(name) -> dict:
    return copy.deepcopy(SHIPPED[name])


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


def duct_edited() -> dict:
    d = shipped("porous_lined_duct")
    entry(d)["frequency"] = {"unit": "Hz", "values": [300, 700, 1500]}
    entry(d)["specific_acoustic_impedance"]["right"] = "413.31576 Pa s/m"
    d["materials"]["foam"]["airflow_resistivity"] = "25000 Pa s/m^2"
    d["mesh"]["element_size"] = "5 mm"
    return d


def cavity_sweep() -> dict:
    """Post hoc (added after injection 11, the phase floor at 1e-3, was not caught by the four cases): 54 mm of air on
    a rigid end at 100 frequencies, whose pressure node crosses the mesh's node rows, so 64 node-frequency pairs have
    |p| between 1e-6 and 1e-3 of the largest."""
    d = shipped("porous_layer_absorption")
    e = entry(d)
    e.pop("porous_regions")
    e.pop("absorption")
    d["geometry"]["components"]["layer"]["features"] = []
    e["frequency"] = {"unit": "Hz", "values": [1600 + 14 * i for i in range(100)]}
    return d


CASES = {"duct": lambda: shipped("porous_lined_duct"), "resonator": lambda: shipped("thermoviscous_resonator"),
         "layer": lambda: shipped("porous_layer_absorption"), "duct_edited": duct_edited, "cavity_sweep": cavity_sweep}
MAIN = ["duct", "resonator", "layer", "duct_edited"]
_ROUTED, _DIRECT, _SOLVED = {}, {}, {}


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0, meanwhile=None):
    """The route's answer for doc; ``meanwhile()`` (the in-process solve a test compares with) runs while the route's
    own process solves."""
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


def solved(client, doc, meanwhile=None):
    """The route's answer for a document that runs, solved once per document across the module's tests (the record
    is only read)."""
    key = json.dumps(doc, sort_keys=True)
    if key not in _SOLVED:
        _SOLVED[key] = route(client, doc, meanwhile=meanwhile)
    return _SOLVED[key]


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]()
        _ROUTED[name] = (doc, *solved(client, doc, meanwhile=lambda: direct(name)))
    return _ROUTED[name]


def direct(name):
    if name not in _DIRECT:
        _DIRECT[name] = run_once(CASES[name]())
    return _DIRECT[name]


def f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4")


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


# ----------------------------------------------------------------------------- A: the shell and the types

def test_the_types_route_names_the_acoustics_adapter(client):
    adapters = {a["adapter"]: a for a in client.get("/api/physics2d/types").json()["adapters"]}
    assert adapters["acoustics2d"]["types"] == ["acoustics.thermoviscous2d"]
    assert "acoustics2d" in physics2d_runs.ADAPTERS


def test_the_check_route_reads_a_boundary_layer_document_and_refuses_a_resolved_one_at_the_type_row(client):
    ok = client.post("/api/physics2d/check", json={"doc": shipped("porous_lined_duct")}).json()
    assert ok["ok"] is True and ok["adapter"] == "acoustics2d" and ok["estimated_triangles"] > 0
    slit = json.loads((ROOT / "examples" / "simcase" / "thermoviscous_slit.json").read_text(encoding="utf-8"))
    no = client.post("/api/physics2d/check", json={"doc": slit}).json()
    assert no["ok"] is False and no["code"] == "E-CONTRACT" and no["path"].endswith(".wall_model"), no
    assert "stays Python and the command line" in no["detail"]
    assert page({"action": "paths", "doc": slit, "paths": [no["path"]]}) == ["type"]
    assert "read-only" in page({"action": "settings", "doc": slit, "row": "type"})


# ----------------------------------------------------------------------------- N1, N2, N3

@pytest.mark.parametrize("name", list(CASES))
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, rec, _s = routed(client, name)
    assert status["status"] == "done", status
    want = A.digests(direct(name))
    assert rec["result_sha256"] == want


@pytest.mark.parametrize("name", list(CASES))
def test_n1_n3_the_fields_are_the_kinds_pressure_in_float32(client, name):
    _doc, _status, rec, _s = routed(client, name)
    p = np.asarray(direct(name).arrays()["acoustic_pressure"])
    assert rec["frequency"]["values"] == [float(f) for f in direct(name).arrays()["frequency"]]   # every frequency
    kept = rec["steps"].get("fields_at", list(range(len(rec["frequency"]["values"]))))           # those with fields
    for j, k in enumerate(kept):
        magnitude = np.abs(p[k])
        level = 20 * np.log10(magnitude / (math.sqrt(2) * 20e-6))
        phase = np.degrees(np.arctan2(p[k].imag, p[k].real))
        phase[magnitude < 1e-6 * magnitude.max()] = np.nan
        got = {f: f32(rec["steps"]["fields"][f][j]) for f in rec["steps"]["fields"]}
        assert np.array_equal(got["acoustic_pressure_magnitude"], magnitude.astype(np.float32))
        assert np.array_equal(got["sound_pressure_level"], level.astype(np.float32), equal_nan=True)
        assert np.array_equal(got["acoustic_pressure_phase"], phase.astype(np.float32), equal_nan=True)
        assert np.array_equal(np.isnan(got["acoustic_pressure_phase"]), magnitude < 1e-6 * magnitude.max())


def test_n3_the_p2_values_at_the_six_nodes_of_every_triangle_are_the_kinds(client):
    _doc, _status, rec, _s = routed(client, "layer")
    a = direct("layer").arrays()
    x, tri, edges = a["node_coordinates"], a["triangles"], a["edges"]
    k = len(rec["frequency"]["values"]) - 1
    want = np.abs(np.asarray(a["acoustic_pressure"])[k]).astype(np.float32)
    n, index = len(x), {tuple(sorted(e)): i for i, e in enumerate(edges.tolist())}
    points, expected = [], []
    for t in tri.tolist():
        for i in range(3):
            points.append(x[t[i]].tolist())
            expected.append(want[t[i]])
        for i, j in ((0, 1), (1, 2), (2, 0)):
            points.append(((x[t[i]] + x[t[j]]) / 2).tolist())
            expected.append(want[n + index[tuple(sorted((t[i], t[j])))]])
    got = page({"action": "values", "record": rec, "field": "acoustic_pressure_magnitude", "points": points})
    assert np.allclose(np.array(got, dtype=float), np.array(expected, dtype=float), rtol=2e-6, atol=0), "six nodes"


@pytest.mark.parametrize("name", MAIN)
def test_n2_every_row_value_balance_and_graph_point_is_the_summarys_at_every_frequency(client, name):
    _doc, _status, rec, _s = routed(client, name)
    _n2(rec, direct(name).summary())


def _n2(rec, s):
    axis = rec["frequency"]["values"]
    assert axis == [r["frequency"]["value"] for r in s["frequencies"]]          # the rows at every solved frequency
    every = page({"action": "tables_every", "record": rec})                       # one page call, every frequency
    rows = {r["frequency"]["value"]: r for r in s["frequencies"]}
    axisymmetric = False             # every case here is planar: powers per metre of depth
    for j, f in enumerate(axis):
        row = rows[f]
        values = {label: (v, u) for label, v, u in rec["steps"]["values"][j]}
        end = "" if axisymmetric else "_per_depth"
        assert values["Frequency"] == (f, "Hz")
        assert values["Acoustic input power per metre of depth"][1] == "W/m"          # planar: per metre of depth
        assert values["Acoustic input power per metre of depth"][0] == row["acoustic_input_power" + end]["value"]
        assert values["Viscous dissipation per metre of depth"][0] == row["viscous_dissipation" + end]["value"]
        assert values["Absorbed at the impedances per metre of depth"][0] == row["impedance_absorbed_power" + end]["value"]
        if "transmission_loss" in row:
            assert values["Transmission loss"] == (row["transmission_loss"]["value"], "dB")
        if "sound_absorption_coefficient" in row:
            a = row["sound_absorption_coefficient"]
            label = next(k for k in values if k.startswith("Sound absorption coefficient at"))
            assert values[label][0] == (A.NO_ABSORPTION if a is None else a["value"])
        for b in rec["steps"]["boundary_rows"][j]:
            m = row["boundaries"][b["name"]]
            assert (b["p_re"], b["p_im"]) == (m["mean_acoustic_pressure"]["re"], m["mean_acoustic_pressure"]["im"])
            assert (b["z_re"], b["z_im"]) == (m["specific_acoustic_impedance"]["re"], m["specific_acoustic_impedance"]["im"])
        bal = rec["steps"]["balance"][j]
        assert bal["input"] == row["acoustic_input_power" + end]["value"] and bal["what"] == "power"
        shown = every[j]
        for label, text in shown["values"]:
            v, u = values[label]
            if isinstance(v, float):
                assert text == (f"{_six(v)} {u}" if u else _six(v)), (label, text)
        assert shown["point"] == f"f = {_six(f)} Hz (frequency {j + 1} of {len(axis)})"
    h = rec["history"]
    if h:
        assert h["x"]["values"] == [r["frequency"]["value"] for r in s["frequencies"]]
        for series in h["series"]:
            if series["name"] == "Transmission loss":
                assert series["values"] == [r["transmission_loss"]["value"] for r in s["frequencies"]]


# ----------------------------------------------------------------------------- B: the balance

def test_b_the_balance_balances_at_or_below_1e_9_and_warns_above(client):
    _doc, _status, rec, _s = routed(client, "duct")
    text = page({"action": "tables", "record": rec})["balance"]
    assert text.endswith(": balances (at most 1e-9)") and "+ porous" in text, text
    assert not any(w["code"] == "W-POWER-BALANCE" for w in rec["warnings"])
    s = direct("duct").summary()
    bad = [{**A._balance(r, False), "ratio": 2e-9} for r in s["frequencies"]]
    warned = A._warnings({"diagnostics": []}, "physics.sound", list(zip(bad, [250.0, 500.0, 1000.0, 2000.0])))
    assert warned == [{"code": "W-POWER-BALANCE", "path": "physics.sound",
                       "message": "the power balance closes to 2e-09 at 2000 Hz, above 1e-09"}]
    off = page({"action": "tables", "record": {**rec, "balance": bad[0]}})["balance"]
    assert off.endswith(", above 1e-9: it does not balance"), off


# ----------------------------------------------------------------------------- A: a late refusal after an edit

def test_a_a_refusal_after_an_edit_marks_nothing_and_run_runs_the_edited_text():
    doc = shipped("porous_layer_absorption")
    got = page({"action": "late_refusal", "doc": doc, "op": ["setRow", "temperature", {"Ambient temperature": "300 K"}],
                "path": "physics.sound.absorption.at"})
    assert got["refusal"] is None and got["selectionKept"]
    assert got["status"].startswith("The run of this document before your last edit was refused")
    assert not any(text.endswith("⚠") for _k, _l, text in got["rows"])
    assert got["ran"] == 2 and entry(got["second"])["ambient_temperature"] == "300 K"


# ----------------------------------------------------------------------------- W: the warnings at their rows

def _dbm_low():
    d = shipped("porous_lined_duct")
    entry(d)["porous_regions"]["lining"] = {"model": "delany_bazley_miki", "gas": "air"}
    d["materials"]["foam"] = {"airflow_resistivity": "20 kPa s/m^2"}
    entry(d)["frequency"] = {"unit": "Hz", "values": [150, 250]}
    return d


def _uneven():
    d = shipped("porous_layer_absorption")
    c = d["geometry"]["components"]["layer"]
    c["domain"]["xmax"], c["features"][0]["w"] = 60, 30
    entry(d)["frequency"], d["mesh"]["element_size"] = "2 kHz", "4 mm"
    return d


def _celsius():
    d = shipped("thermoviscous_resonator")
    entry(d)["ambient_temperature"] = "20 K"
    d["materials"]["air"]["isobaric_expansion_coefficient"] = "3.41e-3 1/K"
    d["mesh"]["element_size"] = "1 mm"           # the test checks the warning's row, not numbers: a coarser mesh
    return d


def _duct_warned():
    """One lined duct that forces four warnings in one run (merged for the fast tier from three documents): Miki below
    its range at 150 Hz, a 12 mm mesh at 8000 Hz (the porous mesh and the boundary-layer range), an end of 800 Pa s/m
    that is not anechoic; the porous mesh warning acknowledged in the document."""
    d = _dbm_low()
    entry(d)["frequency"] = {"unit": "Hz", "values": [150, 250, 8000]}
    d["mesh"]["element_size"] = "12 mm"
    entry(d)["specific_acoustic_impedance"]["right"] = "800 Pa s/m"
    entry(d)["porous_regions"]["lining"]["accept"] = {"W-POROUS-MESH": "coarse on purpose"}
    return d


WARNED = [(_duct_warned, "W-POROUS-RANGE", "porous.lining"), (_duct_warned, "W-POROUS-MESH", "mesh"),
          (_duct_warned, "W-BOUNDARY-LAYER-RANGE", "type"), (_duct_warned, "W-TRANSMISSION-END", "transmission"),
          (_uneven, "W-ABSORPTION-PLANE-WAVE", "absorption"), (_celsius, "W-CELSIUS-AS-KELVIN", "temperature"),
          (lambda: shipped("thermoviscous_resonator"), "I-DEFAULT-BOUNDARY", "type")]


@pytest.mark.parametrize("make,code,row", WARNED, ids=[c for _m, c, _r in WARNED])
def test_w_each_warning_lands_at_its_row(client, make, code, row):
    doc = make()
    status, rec, _s = solved(client, doc)
    assert status["status"] == "done", status
    found = [w for w in rec["warnings"] if w["code"] == code]
    assert found, rec["warnings"]
    assert set(page({"action": "paths", "doc": doc, "paths": [w["path"] for w in found]})) == {row}


def test_w_the_transmission_end_warning_is_beside_the_transmission_loss_and_the_null_coefficient_is_not_0(client):
    status, rec, _s = solved(client, _duct_warned())
    labels = [label for label, _v, _u in rec["values"]]
    i = labels.index("Transmission loss")
    assert labels[i + 1] == "Transmission loss: W-TRANSMISSION-END"
    status, rec, _s = solved(client, _uneven())
    value = next(v for label, v, _u in rec["values"] if label.startswith("Sound absorption coefficient"))
    assert value == A.NO_ABSORPTION
    assert rec["history"]["series"][0]["values"] == [None]


def test_w_an_acknowledged_warning_is_listed_with_its_reason(client):
    doc = _duct_warned()
    status, rec, _s = solved(client, doc)
    (w,) = [w for w in rec["warnings"] if w["code"] == "W-POROUS-MESH"]
    assert w["acknowledged"] == "coarse on purpose"                 # the run's warnings as every page keeps them
    assert "coarse on purpose" in page({"action": "settings", "doc": doc, "row": "porous.lining"})


# ----------------------------------------------------------------------------- R: refusals at their rows

def _second_drive(doc):
    return page({"action": "edit", "doc": doc, "ops": [["setBoundary", "top", "outward_normal_velocity", "1 mm/s"]]})["doc"]


REFUSED = [
    ("repeated frequency", lambda: page({"action": "edit", "doc": shipped("porous_layer_absorption"),
                                         "ops": [["setFrequencies", "250, 250", "Hz"]]})["doc"], "E-DOMAIN", "frequency"),
    ("a frequency of 0", lambda: page({"action": "edit", "doc": shipped("porous_layer_absorption"),
                                       "ops": [["setFrequencies", "0, 250", "Hz"]]})["doc"], "E-DOMAIN", "frequency"),
    ("a second drive with absorption (injection 13)", lambda: _second_drive(shipped("porous_layer_absorption")), "E-CONTRACT", "absorption"),
    ("Miki below its range", lambda: {**_dbm_low(), "physics": {"sound": {**entry(_dbm_low()), "frequency": {"unit": "Hz", "values": [50]}}}},
     "E-DOMAIN", "porous.lining"),
    ("the impedance's real part", lambda: page({"action": "edit", "doc": shipped("porous_lined_duct"),
                                                "ops": [["setBoundary", "right", "specific_acoustic_impedance", "0 Pa s/m"]]})["doc"], "E-DOMAIN", "boundary.right"),
]


@pytest.mark.parametrize("what,make,code,row", REFUSED, ids=[w for w, *_ in REFUSED])
def test_r_the_kinds_refusals_at_the_check_route_land_at_their_rows(client, what, make, code, row):
    doc = make()
    reply = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert reply["ok"] is False and reply["code"] == code, reply
    assert page({"action": "paths", "doc": doc, "paths": [reply["path"]]}) == [row], (reply["path"], what)


def test_r_after_meshing_the_clearance_refusal_is_at_the_type_row(client):
    doc = shipped("thermoviscous_resonator")
    entry(doc)["frequency"] = {"unit": "Hz", "values": [5]}
    status, _rec, _s = route(client, doc)
    assert status["status"] == "failed" and status["error"]["code"] == "E-DOMAIN", status
    assert page({"action": "paths", "doc": doc, "paths": [status["error"]["path"]]}) == ["type"]


def _accepted_and_written():
    """The forms of the review rule: a quantity written {value, accept}, a frequency as one text, odd spacing."""
    d = shipped("porous_lined_duct")
    e = entry(d)
    e["ambient_temperature"] = {"value": "293.15  K", "accept": {"W-MAGNITUDE": "a test of the form"}}
    e["specific_acoustic_impedance"]["right"] = {"value": "413.31576 Pa s/m", "accept": {"W-MAGNITUDE": "the same"}}
    e["frequency"] = "2 kHz"
    d["materials"]["air"]["mass_density"] = {"value": "1.2043 kg/m^3", "accept": {"W-MAGNITUDE": "dry air"}}
    d["materials"]["foam"]["porosity"] = 1
    return d


@pytest.mark.parametrize("name", [*SHIPPED, "accepted_and_written"])
def test_r_k_apply_without_an_edit_leaves_the_document_byte_identical(client, name):
    doc = _accepted_and_written() if name == "accepted_and_written" else shipped(name)
    if name == "accepted_and_written":
        assert client.post("/api/physics2d/check", json={"doc": doc}).json()["ok"] is True
    menus = client.get("/api/quantities").json()["quantities"]
    forms = page({"action": "apply_unchanged", "doc": doc, "menus": menus})
    assert forms and all(f.get("same") is True for f in forms), [f for f in forms if not f.get("same")]
    rows = {f["row"] for f in forms}
    assert {"gas", "temperature", "frequency", "walls", "transmission", "absorption", "mesh"} <= rows


def test_r_k_an_edit_of_an_accepted_quantity_goes_into_its_value_and_keeps_accept():
    doc = _accepted_and_written()
    got = page({"action": "edit", "doc": doc, "ops": [["setRow", "temperature", {"Ambient temperature": "300 K"}],
                                                      ["setBoundary", "right", "specific_acoustic_impedance", "400 Pa s/m"]]})["doc"]
    assert entry(got)["ambient_temperature"] == {"value": "300 K", "accept": {"W-MAGNITUDE": "a test of the form"}}
    assert entry(got)["specific_acoustic_impedance"]["right"] == {"value": "400 Pa s/m", "accept": {"W-MAGNITUDE": "the same"}}


def test_u_spellings_the_reader_accepts_are_accepted(client):
    for op in (["setRow", "temperature", {"Ambient temperature": "20 degC"}],
               ["setBoundary", "left", "prescribed_acoustic_pressure", "1 Pa"],
               ["setBoundary", "left", "prescribed_acoustic_pressure", "0.5e-3 kPa"],
               ["setRow", "porous.lining", {"Airflow resistivity": "18.709 kPa s/m^2"}],
               ["setRow", "porous.lining", {"Viscous characteristic length": "0.07093 mm"}],
               ["setFrequencies", "0.25, 0.5", "kHz"]):
        got = page({"action": "edit", "doc": shipped("porous_lined_duct"), "ops": [op]})
        assert "doc" in got, (op, got)
        reply = client.post("/api/physics2d/check", json={"doc": got["doc"]}).json()
        assert reply["ok"] is True, (op, reply)


def test_r_k_the_setters_refuse_in_named_words():
    for op, words in ((["setBoundary", "left", "prescribed_acoustic_pressure", "1"], "a unit"),
                      (["setBoundary", "", "prescribed_acoustic_pressure", "1 Pa"], "Name the boundary"),
                      (["addBoundary", "", "prescribed_acoustic_pressure", "1 Pa"], "Name the boundary"),
                      (["setFrequencies", "a, b", "Hz"], "a is not a number"),
                      (["setTransmission", "left", ""], "both ends, or neither"),
                      (["setPorousModel", "lining", "biot", "air"], "A porous model is")):
        got = page({"action": "edit", "doc": shipped("porous_lined_duct"), "ops": [op]})
        assert words in got["error"], (op, got)


# ----------------------------------------------------------------------------- L: the bounds before the solve

def test_l_the_kinds_unknowns_bound_refuses_after_meshing_before_solving(client):
    doc = shipped("porous_lined_duct")
    doc["mesh"]["element_size"] = "0.52 mm"      # just above the kind's bound (0.45 mm before the trim: 473897)
    # the record bound's mesh (test_l_a_record_that_does_not_hold_one_frequency_…) is made while the route meshes
    status, _rec, seconds = route(client, doc, meanwhile=_record_refusal)
    assert status["status"] == "failed" and status["error"]["code"] == "E-MESH-COUNT", status
    # the count is the mesh's: 317502 on Linux, 317590 where Qhull (macOS, fused multiply-adds) meshes otherwise
    import re
    found = re.search(r"the mesh gives (\d+) complex unknowns, above 300000", status["error"]["detail"])
    assert found and int(found.group(1)) > 300000, status["error"]["detail"]
    assert seconds < 30


def test_l_unknowns_times_frequencies_refuses_before_solving_with_the_estimate():
    doc = A.read(shipped("porous_lined_duct"))
    meshed = A.mesh(doc)
    unknowns = len(meshed[0].nodes) + A.edge_count(meshed[0].triangles)
    count = A.MAX_UNKNOWN_FREQUENCIES // unknowns + 1
    many = shipped("porous_lined_duct")
    entry(many)["frequency"] = {"unit": "Hz", "values": [100 + 10 * i for i in range(count)]} if count <= 100 else None
    if count > 100:      # the shipped mesh needs more than 100 frequencies: a finer mesh at 100
        many["mesh"]["element_size"] = "1 mm"
        entry(many)["frequency"] = {"unit": "Hz", "values": [100 + 10 * i for i in range(100)]}
    d = A.read(many)
    refusal = A.bound(d, A.mesh(d))
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "physics.sound.frequency", refusal
    assert "Studio's 2D page solves at most 2000000" in refusal["detail"] and " s here; fewer frequencies" in refusal["detail"]
    assert refusal["detail"].endswith("the document still runs in full from Python and the command line")


def test_l_the_record_keeps_fields_at_evenly_spaced_frequencies_when_all_do_not_fit():
    # a mesh of 20,000 vertices at 10 frequencies: some frequencies' fields fit, not all
    n, t, e = 20_000, 39_000, 59_000
    keep = A.keep_count(n, t, e, 10, 2)
    assert 1 <= keep < 10
    assert A.record_bytes(n, t, e, keep, 10, 2) <= physics2d_child.RECORD_BYTES < A.record_bytes(n, t, e, keep + 1, 10, 2)
    assert A.kept_frequencies(4, 2) == [0, 3] and A.kept_frequencies(10, 4) == [0, 3, 6, 9]
    assert A.keep_count(600_000, 1_200_000, 1_800_000, 1, 2) == 0


_REFUSALS = {}


def _record_refusal():
    """The adapter's bound on the resonator at 0.1 mm, meshed once."""
    if "record" not in _REFUSALS:
        doc = shipped("thermoviscous_resonator")
        doc["mesh"]["element_size"] = "0.1 mm"
        d = A.read(doc)
        mesh = A.mesh(d)
        _REFUSALS["record"] = A.bound(d, mesh)
        _REFUSALS["triangles"] = _triangles(mesh)
    return _REFUSALS["record"]


def _triangles(meshed):
    """The triangle count of the adapter's mesh (a galerkin mesh, or a tuple that holds one)."""
    for item in (meshed if isinstance(meshed, tuple) else (meshed,)):
        if hasattr(item, "triangles"):
            return len(item.triangles)
    raise AssertionError(f"no triangles in {type(meshed).__name__}")


def test_l_a_record_that_does_not_hold_one_frequency_is_refused_before_solving():
    """The resonator at 0.1 mm (157,693 unknowns): its record with one frequency's fields measured 8.42 MB (post hoc:
    the registration expected it to run after the confirmation; the record binds first). The estimate rose from
    8.93 MB to 9.37 MB, post hoc, when the record gained one region number per triangle (4 bytes) for the cut line."""
    refusal = _record_refusal()
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "mesh.element_size", refusal
    # the triangles are this mesh's (78386 on Linux, 78060 on macOS), and the record's size scales with them
    triangles = _REFUSALS["triangles"]
    size = 9.37 * triangles / 78386
    assert (f"the record of one frequency's fields on this mesh ({triangles} triangles) would hold about {size:.3g} MB"
            in refusal["detail"]), refusal["detail"]
    assert refusal["detail"].endswith("MB (a larger element_size); the document still runs in full from Python and the "
                                      "command line"), refusal["detail"]
    assert refusal["detail"].count(". ") == 0          # one sentence, as the other bounds' refusals


# ----------------------------------------------------------------------------- K2, U: words, units, S9

def test_k2_the_words_in_english_and_korean_have_equal_keys_the_korean_in_hangul():
    shell, adapter = page({"action": "strings"})
    for strings in (shell, adapter):
        assert sorted(strings["ko"]) == sorted(strings["en"])
        for k, v in strings["ko"].items():
            assert any("\uac00" <= ch <= "\ud7a3" for ch in v), k


def test_u_every_field_is_the_readers_quantity_and_its_label_the_readers_menu(client):
    from simcase import quantities
    menus = client.get("/api/quantities").json()["quantities"]
    for name in SHIPPED:
        doc = shipped(name)
        for f in page({"action": "fields", "doc": doc}):
            if f["kind"] == "number":
                continue
            assert f["quantity"] in menus, f
            assert list(quantities.menu(f["quantity"])) == menus[f["quantity"]]["menu"]
        text = page({"action": "settings", "doc": doc, "row": "temperature", "menus": menus})
        assert f"({', '.join(menus['ambient_temperature']['menu'])})" in text


def test_s9_a_run_estimated_over_30_s_asks_first():
    doc = shipped("porous_lined_duct")
    assert page({"action": "confirm", "doc": doc, "estimate": 45}) == {"asked": True, "ran": 0, "records": 0}
    assert page({"action": "confirm", "doc": doc, "estimate": 45, "confirm": True})["ran"] == 1
    assert page({"action": "confirm", "doc": doc, "estimate": 5})["ran"] == 1


def test_r_k_the_empty_form_for_another_boundary_changes_nothing():
    """The form that puts a condition on another boundary, submitted as it opens (no name, no value), is no edit (the
    shared Apply check refused it before: "Name the boundary")."""
    for name in SHIPPED:
        doc = shipped(name)
        got = page({"action": "edit", "doc": doc, "ops": [["addBoundary", "", "outward_normal_velocity", ""]]})
        assert got.get("doc") == doc, (name, got)


# ----------------------------------------------------------------------------- post hoc: perforated plates

PERFORATED = ("perforated_absorber", "perforated_lined_duct")


def _example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("name", PERFORATED)
def test_post_hoc_a_document_with_perforated_plates_opens_shows_them_read_only_runs_and_applies_unchanged(client, name):
    """Post hoc (not registered; asked for when the page moved onto the absorber commits): the page does not edit
    perforated plates. A document with them opens, shows each as a read-only row, runs what simcase.run runs (N1),
    closes its power balance with the plates' dissipation at or below 1e-9 (B), and Apply leaves it byte-identical."""
    doc = _example(name)
    plates = entry(doc)["perforated_plates"]
    ok = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert ok["ok"] is True and ok["adapter"] == "acoustics2d", ok
    rows = {key: text for key, _label, text in page({"action": "rows", "doc": doc})}
    for plate, p in plates.items():
        assert f"plate.{plate}" in rows and p["hole_diameter"] in rows[f"plate.{plate}"]
        html = page({"action": "settings", "doc": doc, "row": f"plate.{plate}"})
        assert "data-ac-plate" in html and "[" not in html, html          # a note and a list: no input, no form
        assert page({"action": "paths", "doc": doc, "paths": [f"physics.sound.perforated_plates.{plate}.hole_diameter"]}) \
            == [f"plate.{plate}"]
    menus = client.get("/api/quantities").json()["quantities"]
    forms = page({"action": "apply_unchanged", "doc": doc, "menus": menus})
    assert forms and all(f.get("same") is True for f in forms), [f for f in forms if not f.get("same")]
    assert not any(f["row"].startswith("plate.") for f in forms)
    status, rec, _s = route(client, doc, meanwhile=lambda: run_once(_example(name)))
    assert status["status"] == "done", status
    result = run_once(_example(name))
    assert rec["result_sha256"] == A.digests(result)
    rows_by_frequency = {r["frequency"]["value"]: r for r in result.summary()["frequencies"]}
    for j, f in enumerate(rec["frequency"]["values"]):
        bal = rec["steps"]["balance"][j]
        want = sum(p["interior_impedance_dissipation_per_depth"]["value"] for p in rows_by_frequency[f]["perforated_plates"].values())
        assert bal["plates"] == want and bal["ratio"] <= A.CLOSURE_BOUND, bal
        values = {label: v for label, v, _u in rec["steps"]["values"][j]}
        for plate in plates:
            got = values[f"Dissipation in the perforated plate {plate} per metre of depth"]
            assert got == rows_by_frequency[f]["perforated_plates"][plate]["interior_impedance_dissipation_per_depth"]["value"]
    assert "balances" in page({"action": "tables", "record": rec})["balance"]
    assert not any(w["code"] == "W-POWER-BALANCE" for w in rec["warnings"])


def test_n2_fields_kept_at_fewer_frequencies_than_solved_leave_the_rows_at_every_frequency(client, monkeypatch):
    """Fixed after review (first status: registered, not met): when the fields are kept at fewer frequencies than
    solved, the record still carries the values, boundary rows and balance at every frequency, equal to the summary's
    (N2 at every frequency); a frequency without fields says so and draws nothing. The cavity sweep's run (100
    frequencies) is recorded under a bound lowered to hold its fields at 10 of them, the record the route would build
    from that run; its size stays within the estimate that counts the fields at the kept frequencies and the rows at
    every one."""
    result = direct("cavity_sweep")
    a = result.arrays()
    n, t, e = len(a["node_coordinates"]), len(a["triangles"]), len(a["edges"])
    boundaries = len(A.tagged(entry(CASES["cavity_sweep"]())))
    monkeypatch.setattr(physics2d_child, "RECORD_BYTES", A.record_bytes(n, t, e, 10, 100, boundaries))
    doc = CASES["cavity_sweep"]()
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-test", "adapter": A.ID, "kind": physics2d_runs.kind_of(doc),
           "document": doc, "document_sha256": hashlib.sha256(physics2d_runs.text_of(doc).encode("utf-8")).hexdigest(),
           "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}    # as the route wraps it
    kept = rec["steps"]["fields_at"]
    assert kept == A.kept_frequencies(100, 10) and len(rec["steps"]["fields"]["sound_pressure_level"]) == 10
    assert len(physics2d_runs.text_of(rec)) <= A.record_bytes(n, t, e, 10, 100, boundaries)
    checked = page({"action": "check_record", "record": rec})
    assert checked["ok"] is True, checked
    _n2(rec, result.summary())
    dropped = next(k for k in range(100) if k not in kept)
    shown = page({"action": "dropped", "record": rec, "instant": dropped})
    assert shown["painted"] == 0 and shown["note"] == "the fields of this frequency were not kept", shown
    assert shown["probe"].startswith("the fields of this frequency were not kept"), shown
    assert shown["kept"] == "fields kept at 10 of 100 frequencies; the rows, the balance and the graph have every frequency"


# ----------------------------------------------------------------------------- screens and bonded sheets (review, 12-24)

def _example(name):
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def _row_at(doc, rows):
    """The summary row of simcase.run at the frequency of the record's first values."""
    f = next(r[1] for r in rows if r[0] == "Frequency")
    return next(r for r in run(Document.from_dict(doc), verbose=False).summary()["frequencies"]
                if r["frequency"]["value"] == f)


def test_a_screen_s_dissipation_is_in_the_balance_and_the_values(client):
    """screen_absorber: the input goes into the cloth screen; before, the balance left it out ("closure 1, above
    1e-9: it does not balance") and the page warned of a balance the run had right."""
    doc = _example("screen_absorber")
    status, record, _ = solved(client, doc)
    assert status["status"] == "done", status
    rows = record["values"][0] if isinstance(record["values"][0][0], list) else record["values"]
    row = _row_at(doc, rows)
    screen = row["acoustic_screens"]["cloth"]["interior_impedance_dissipation_per_depth"]["value"]
    b = record["balances"][0] if "balances" in record else record["balance"]
    assert b["screens"] == pytest.approx(screen, rel=1e-6)
    assert b["ratio"] <= b["bound"]
    assert "W-POWER-BALANCE" not in [w["code"] for w in record.get("warnings", [])]
    rows = record["values"][0] if isinstance(record["values"][0][0], list) else record["values"]
    named = {r[0]: r[1] for r in rows}
    assert named["Dissipation in the screen cloth per metre of depth"] == pytest.approx(screen, rel=1e-6)
    assert "Transfer impedance of cloth" in named


def test_a_porous_frame_s_share_is_shown_and_not_counted_twice(client):
    """bonded_film_absorber: the frame's dissipation is part of the porous dissipation; it is a value row, and the
    balance closes without it."""
    doc = _example("bonded_film_absorber")
    status, record, _ = solved(client, doc)
    assert status["status"] == "done", status
    rows = record["values"][0] if isinstance(record["values"][0][0], list) else record["values"]
    row = _row_at(doc, rows)
    frame = row["frame_dissipation_per_depth"]["value"]
    b = record["balances"][0] if "balances" in record else record["balance"]
    assert b["ratio"] <= b["bound"] and "screens" not in b
    rows = record["values"][0] if isinstance(record["values"][0][0], list) else record["values"]
    named = {r[0]: r[1] for r in rows}
    assert named["Of the porous dissipation, in the porous frame per metre of depth"] == pytest.approx(frame, rel=1e-6)
