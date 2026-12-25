# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the semiconductor adapter (``physics2d_semiconductor`` and its page module):
``semiconductor.steady2d``, a bias sweep on the kind's tensor grid.

Pre-registered (2026-12-22, before implementation, with amendment 1; thresholds never loosened). Cases: the shipped pn
diode and MOS capacitor, the MOS capacitor on a coarser grid, and an edited pn diode (the doping in 1/m^3, another
sweep, a coarser grid). The shipped MOS capacitor (about 45 s a run) and the sweep that stops (about 100 s) are tests of
their own, in tools/shards/slow_tests.json; the others share the coarse cases and stay quick.

- A: the adapter runs through the server shell unchanged; the types route names it.
- N1: the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).arrays()``.
- N2: every number of the record's contact rows, values, balance and I–V history is the summary's own (float
  equality), at every point; the fields are the arrays in float32, 0 at the insulator nodes of a masked field.
- N3: the page shows them to six digits; a current flagged below rounding reads "below rounding (scale …)" (A2); the
  probe of a log field reads the true value, not the floored one.
- S5–S8: the sweep axis, the log colour scale with its floor, the insulator mask and the I–V model (A1).
- W: ``W-DEGENERATE`` at the doping row; a summary warning naming a contact is on that contact's row; a row below
  rounding is marked.
- R: the kind's refusals at the check route; ``E-SOLVE-STOPPED`` with the failed and the last converged points (A3).
- L: the node, node-step and record bounds refuse after meshing and before the solve.
- K: every unit the setters accept is the reader's; the setters refuse in named words; the doping is written as typed.
- U: the adapter's words in English and Korean.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import math
import re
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

from physmat import units as registry  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.studio import app, physics2d_child, physics2d_runs, physics2d_semiconductor as A  # noqa: E402

RUNNER = HERE / "studio_physics2d_semiconductor_runner.mjs"
STATIC = Path(A.__file__).parent / "static"
TYPE = "semiconductor.steady2d"


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def diode() -> dict:
    return example("semiconductor_pn_diode")


def mos() -> dict:
    return example("semiconductor_mos_capacitor")


def mos_coarse() -> dict:
    """The MOS capacitor on a coarser grid (0.05 um, the oxide at 0.002 um): 676 nodes, a few seconds."""
    d = mos()
    d["mesh"]["element_size"] = "0.05 um"
    d["geometry"]["components"]["mos"]["features"][0]["element_size"] = "0.002 um"
    return d


def edited() -> dict:
    """The pn diode with its doping in 1/m^3, a forward sweep of its own and a coarser grid."""
    d = diode()
    e = d["physics"]["diode"]
    e["doping"] = {"background": {"donor_concentration": "0 1/m^3", "acceptor_concentration": "2e22 1/m^3"},
                   "n_side": {"donor_concentration": "5e21 1/m^3", "acceptor_concentration": "0 1/m^3"}}
    e["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [0.1, 0.3, 0.5]}
    d["mesh"]["element_size"] = "0.02 um"
    return d


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=600.0):
    start = time.monotonic()
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout, "the run did not finish"
        time.sleep(0.05)
    seconds = time.monotonic() - start
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record, seconds


CASES = {"diode": diode, "mos": mos_coarse, "edited": edited}
_ROUTED, _DIRECT = {}, {}


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]()
        _ROUTED[name] = (doc, *route(client, doc))
        print(f"P {name}: {_ROUTED[name][3]:.1f} s to the record")
    return _ROUTED[name]


def direct(name):
    if name not in _DIRECT:
        _DIRECT[name] = run(Document.from_dict(CASES[name]()), verbose=False)
    return _DIRECT[name]


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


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


# --------------------------------------------------------------------------- A

def test_the_types_route_names_the_semiconductor_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "semiconductor2d", "title": A.TITLE, "types": [TYPE], "max_triangles": A.MAX_TRIANGLES} in got
    assert physics2d_runs.ADAPTERS["semiconductor2d"] == "simcase.studio.physics2d_semiconductor"


def test_the_shipped_examples_are_the_example_files():
    shipped = json.loads((STATIC / "physics2d-semiconductor-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["semiconductor_pn_diode", "semiconductor_mos_capacitor"]
    assert shipped[0]["document"] == diode() and shipped[1]["document"] == mos()


def test_the_check_route_reads_a_semiconductor_document(client):
    reply = client.post("/api/physics2d/check", json={"doc": diode()}).json()
    assert reply["ok"] and reply["adapter"] == "semiconductor2d"
    assert reply["nodes"] == 2211 and reply["node_steps"] == 2211 * 33 and reply["estimated_triangles"] == 4000


# --------------------------------------------------------------------------- N1, N2

@pytest.mark.parametrize("name", ["diode", "mos", "edited"])
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, _seconds = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["adapter"] == "semiconductor2d" and record["kind"] == TYPE


def test_n1_n2_the_shipped_mos_capacitor(client):
    """The shipped example itself, alone (no shared cache): the route's arrays and rows are simcase.run's."""
    status, record, _ = route(client, mos())
    assert status["status"] == "done", status
    result = run(Document.from_dict(mos()), verbose=False)
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(result.arrays().items())}
    s = result.summary()
    for k in range(s["points"]):
        for r in record["steps"]["boundary_rows"][k]:
            e = s["contacts"][r["name"]]
            assert (r["current"], r["rounding_bound"], r["below_rounding"]) == (
                e["inward_current_per_depth"]["values"][k], e["rounding_bound"]["values"][k], e["below_rounding"][k])
    assert all(r["below_rounding"] for rows in record["steps"]["boundary_rows"] for r in rows)


def test_the_mos_capacitor_at_equilibrium_draws_its_quasi_fermi_potentials_and_recombination_flat(client):
    """The quasi-Fermi potentials and the recombination rate of the MOS capacitor are zero in theory at every gate
    voltage (no current flows): their scale is at least kT/q and n_i / (tau_n + tau_p), so their round-off range is
    below the page's flat share (1e-12) of it and the page draws them in one colour. The diode's are not flat."""
    flat = 1e-12
    for name, want_flat in (("mos", True), ("diode", False)):
        _doc, _status, record, _ = routed(client, name)
        for f in record["fields"]:
            if f["name"] not in ("electron_quasi_fermi_potential", "hole_quasi_fermi_potential", "recombination_rate"):
                continue
            steps = [np.frombuffer(base64.b64decode(v), "<f4").astype(float) for v in record["steps"]["fields"][f["name"]]]
            semi = np.frombuffer(base64.b64decode(record["masks"]["insulator"]["nodes"]), "u1") == 0 \
                if "masks" in record else np.ones(len(steps[0]), bool)
            span = max(float(v[semi].max() - v[semi].min()) for v in steps)
            print(f"{name} {f['name']}: range {span:.3g}, scale {f['scale']:.3g}")
            assert (span <= flat * f["scale"]) is want_flat, (name, f["name"], span, f["scale"])
    _doc, _status, mos_record, _ = routed(client, "mos")
    scales = {f["name"]: f["scale"] for f in mos_record["fields"]}
    assert scales["electron_quasi_fermi_potential"] == pytest.approx(1.380649e-23 * 300 / 1.602176634e-19, rel=1e-12)
    assert scales["recombination_rate"] == pytest.approx(1e16 / 2e-6, rel=1e-12)


@pytest.mark.parametrize("name", ["diode", "mos", "edited"])
def test_n2_every_row_value_and_balance_is_the_summarys_at_every_point(client, name):
    _doc, _status, record, _ = routed(client, name)
    s = direct(name).summary()
    per = "_per_depth"
    points = s["points"]
    assert record["sweep"]["of"] == points and [p["index"] for p in record["sweep"]["points"]] == list(range(points))
    for k in range(points):
        rows = record["steps"]["boundary_rows"][k]
        assert [r["name"] for r in rows] == list(s["contacts"])
        for r in rows:
            e = s["contacts"][r["name"]]
            assert (r["type"], r["boundary"]) == (e["type"], e["boundary"])
            assert r["voltage"] == e["voltage"]["values"][k]
            assert r["current"] == e[f"inward_current{per}"]["values"][k]
            assert r["electron_current"] == e[f"inward_electron_current{per}"]["values"][k]
            assert r["hole_current"] == e[f"inward_hole_current{per}"]["values"][k]
            assert r["rounding_bound"] == e["rounding_bound"]["values"][k]
            assert r["below_rounding"] is e["below_rounding"][k]
            assert r["under"] == ("yes" if e["below_rounding"][k] else "no")
        assert record["steps"]["balance"][k] == {"what": "current", "imbalance": s[f"current_imbalance{per}"]["values"][k],
                                                 "bound": s["current_imbalance_bound"]["values"][k], "unit": "A/m"}
        values = {label: value for label, value, _unit in record["steps"]["values"][k]}
        assert values["Newton iterations at this point"] == s["iterations"][k]
        assert values["Electric potential maximum (every point)"] == s["maximum_electric_potential"]["value"]
        assert values["Electric potential minimum (every point)"] == s["minimum_electric_potential"]["value"]
        assert record["sweep"]["points"][k]["voltages"] == {c: e["voltage"]["values"][k] for c, e in s["contacts"].items()}
    h = record["history"]
    assert h["form"] == "iv" and h["unit"] == "A/m"
    for series in h["series"]:
        e = s["contacts"][series["name"]]
        assert series["values"] == e[f"inward_current{per}"]["values"]
        assert series["rounding"] == e["rounding_bound"]["values"] and series["below"] == e["below_rounding"]
    swept = [c for c, e in s["contacts"].items() if len(set(e["voltage"]["values"])) > 1]
    assert len(swept) == 1 and h["x"] == {"values": s["contacts"][swept[0]]["voltage"]["values"], "unit": "V",
                                          "label": f"{swept[0]} voltage"}
    assert record["steps"]["boundary_rows"][-1] == record["boundary"]["rows"]


@pytest.mark.parametrize("name", ["diode", "mos"])
def test_n2_the_fields_are_the_arrays_in_float32_masked_at_the_insulators(client, name):
    _doc, _status, record, _ = routed(client, name)
    a = direct(name).arrays()
    insulator = ~a["semiconductor_nodes"]
    assert (name == "mos") == bool(insulator.any()) == ("masks" in record)
    if insulator.any():
        mask = np.frombuffer(base64.b64decode(record["masks"]["insulator"]["nodes"]), dtype=np.uint8)
        assert np.array_equal(mask.astype(bool), insulator) and record["masks"]["insulator"]["note"] == A.INSULATOR_NOTE
    fields = {f["name"]: f for f in record["fields"]}
    assert list(fields) == ["electric_potential", "electron_concentration", "hole_concentration",
                            "electron_quasi_fermi_potential", "hole_quasi_fermi_potential", "recombination_rate"]
    for key, f in fields.items():
        for k, b64 in enumerate(record["steps"]["fields"][key]):
            want = np.array(a[key][k], dtype=np.float64)
            if f.get("mask"):
                assert np.isnan(want[insulator]).all()
                want[insulator] = 0.0
            assert np.isfinite(want).all(), key
            assert np.array_equal(f32(b64), want.astype(np.float32)), (key, k)
        assert (f.get("mask") == "insulator") == (key != "electric_potential" and name == "mos")
        assert (f.get("colour"), f.get("floor")) == (("log", 1.0) if key.endswith("_concentration") else (None, None))
    n = a["electron_concentration"][:, ~insulator]
    p = a["hole_concentration"][:, ~insulator]
    assert n.min() > A.DENSITY_FLOOR and p.min() > A.DENSITY_FLOOR       # nothing of a shipped example is floored


# --------------------------------------------------------------------------- N3, S5–S8

@pytest.mark.parametrize("name", ["diode", "mos", "edited"])
def test_n3_the_page_shows_the_records_numbers_to_six_digits(client, name):
    _doc, _status, record, _ = routed(client, name)
    assert page({"action": "check", "record": record}) == {"ok": True}
    for k in range(len(record["sweep"]["points"])):
        got = page({"action": "tables", "record": record, "instant": k})
        rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
        head = got["boundary"]["head"]
        for r in record["steps"]["boundary_rows"][k]:
            shown = dict(zip(head[1:], rows[r["name"]]))
            assert shown["voltage (V)"] == _six(r["voltage"])
            if r["below_rounding"]:                                   # A2: the words, not the number
                assert shown["inward current (A/m)"] == f"below rounding (scale {_six(r['rounding_bound'], 3)} A/m)"
                assert A.BELOW_MARK in shown["Notes"]
            else:
                assert shown["inward current (A/m)"] == _six(r["current"])
            assert shown["electron part (A/m)"] == _six(r["electron_current"])
            assert shown["rounding bound (A/m)"] == _six(r["rounding_bound"])
        b = record["steps"]["balance"][k]
        assert got["balance"] == f"currents balance to {_six(b['imbalance'], 3)} A/m; bound {_six(b['bound'], 3)} A/m"
        voltages = ", ".join(f"{c} {_six(v)} V" for c, v in record["sweep"]["points"][k]["voltages"].items())
        assert got["point"] == ("equilibrium (every contact at 0 V)" if k == 0 else
                                f"bias point {k} of {record['sweep']['of'] - 1}: {voltages}")
        assert got["kept"] == ""


def test_s6_the_log_scale_its_floor_and_the_probe_reading_the_true_value(client):
    _doc, _status, record, _ = routed(client, "diode")
    got = page({"action": "tables", "record": record, "instant": 1})
    bars = {b["name"]: b for b in got["bars"]}
    for key in ("electron_concentration", "hole_concentration"):
        assert bars[key]["log"] and bars[key]["floor"] == 1.0
        assert bars[key]["logNote"] == ("Log scale; values below 1 m^-3 are drawn at the floor (the probe reads the "
                                        "true value).")
        values = np.concatenate([f32(b) for b in record["steps"]["fields"][key]])
        assert bars[key]["min"] == float(values.min()) and bars[key]["max"] == float(values.max())
    assert not bars["electric_potential"]["log"] and bars["electric_potential"]["logNote"] is None
    # the probe at a node reads that node's value (no floor, no log)
    a = direct("diode").arrays()
    x = a["node_coordinates"]
    n1 = f32(record["steps"]["fields"]["electron_concentration"][1])
    picks = [0, 17, len(x) // 2, len(x) - 1]
    texts = page({"action": "probe", "record": record, "instant": 1, "field": "electron_concentration",
                  "points": [x[i].tolist() for i in picks]})
    for i, text in zip(picks, texts):
        assert text.startswith(f"n = {_six(float(n1[i]))} m^-3 at"), (i, text)


def test_s6_the_floor_is_drawn_and_the_probe_is_not_floored():
    """A record of its own, a unit square in two triangles: three corners at 1e-3 m^-3 (under the floor) and one at
    1e20. The first triangle is below the floor everywhere and takes the lowest colour; in the second the colour is of
    log10 of the value (a linear scale would draw it the lowest colour nearly everywhere); the probe reads the true
    value."""
    rec = _toy_record(n=[1e-3, 1e-3, 1e-3, 1e20])
    w = h = 40
    got = page({"action": "paint", "record": rec, "field": "n", "width": w, "height": h,
                "pixels": [[3, 30], [30, 3], [20, 19]]})
    assert got["colours"][0] == [0x30, 0x54, 0xbf]                     # under the floor: the lowest colour
    value = got["sample"][3 * w + 30]                                   # near (1, 1): about 1e20 → near the top
    assert value > 1e19 and got["colours"][1][0] > 0xc0
    mid = got["sample"][19 * w + 20]
    assert 1e18 < mid < 1e20                                            # linear interpolation of the values
    texts = page({"action": "probe", "record": rec, "field": "n", "points": [[0, 0], [1, 1]]})
    assert texts[0].startswith("n = 0.001 m^-3") and texts[1].startswith(f"n = {_six(float(np.float32(1e20)))} m^-3")
    bar = page({"action": "tables", "record": rec})["bars"][0]
    assert bar["log"] and bar["min"] == float(np.float32(1e-3)) and float(bar["max"]) == float(np.float32(1e20))


def _toy_record(n, mask=None):
    b = lambda dtype, values: base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode()
    rec = {"result": "studio-physics2d-run-v1", "run": "p2d-toy", "adapter": "semiconductor2d", "kind": TYPE,
           "document": diode(), "mesh": {"nodes": b("<f8", [0, 0, 1, 0, 0, 1, 1, 1][:2 * len(n)]),
                                         "node_count": len(n),
                                         "triangles": b("<u4", [0, 1, 2, 1, 3, 2][:3 * (len(n) - 2)]),
                                         "triangle_count": len(n) - 2, "boundary": {}},
           "fields": [{"name": "n", "title": "n", "unit": "m^-3", "where": "nodes", "values": b("<f4", n),
                       "colour": "log", "floor": 1.0}], "default_field": "n", "values": []}
    if mask is not None:
        rec["masks"] = {"insulator": {"nodes": b("u1", mask), "note": "insulator: no carriers"}}
        rec["fields"][0]["mask"] = "insulator"
    return rec


def test_s7_a_masked_triangle_is_grey_has_no_value_and_leaves_the_range():
    rec = _toy_record(n=[0.0, 1e20, 1e10], mask=[1, 0, 0])
    got = page({"action": "paint", "record": rec, "field": "n", "width": 40, "height": 40, "pixels": [[5, 34]]})
    assert got["colours"] == [[0xd1, 0xd5, 0xdb]]
    assert {v for v in got["sample"] if v is not None} == {"nan"}
    texts = page({"action": "probe", "record": rec, "field": "n", "points": [[0.2, 0.2]]})
    assert texts[0].startswith("n: no value (insulator: no carriers) at")
    bar = page({"action": "tables", "record": rec})["bars"][0]
    assert bar["min"] == float(np.float32(1e10)) and bar["maskNote"] == "insulator: no carriers"
    assert page({"action": "check", "record": {**rec, "masks": {"insulator": {"nodes": "AAA=", "note": ""}}}})["error"]


def test_s7_a_masked_linear_field_leaves_its_masked_nodes_out_of_the_range():
    rec = _toy_record(n=[0.0, 1.0, 2.0], mask=[1, 0, 0])
    rec["fields"][0].pop("colour")
    rec["fields"][0].pop("floor")
    bar = page({"action": "tables", "record": rec})["bars"][0]
    assert (bar["min"], bar["max"], bar["log"]) == (1.0, 2.0, False)


def test_s7_the_mos_oxide_is_masked_and_probed_as_no_value(client):
    _doc, _status, record, _ = routed(client, "mos")
    a = direct("mos").arrays()
    x, t, regions = a["node_coordinates"], a["triangles"], a["triangle_regions"]
    oxide = int(np.flatnonzero(regions == list(direct("mos").summary()["region_names"]).index("oxide"))[0])
    silicon = int(np.flatnonzero(regions != regions[oxide])[0])
    points = [x[t[oxide]].mean(axis=0).tolist(), x[t[silicon]].mean(axis=0).tolist()]
    texts = page({"action": "probe", "record": record, "instant": 1, "field": "electron_concentration", "points": points})
    assert texts[0].startswith("n: no value (insulator: no carriers)") and texts[1].startswith("n = ")
    psi = page({"action": "probe", "record": record, "instant": 1, "field": "electric_potential", "points": points[:1]})
    assert psi[0].startswith("ψ = ")                                   # ψ has a value in the oxide


def test_a1_the_iv_range_is_the_points_above_their_scale_only(client):
    _doc, _status, record, _ = routed(client, "diode")
    got = page({"action": "iv", "record": record, "instant": 2})
    h = got["history"]
    above = [abs(v) for s in record["history"]["series"] for v, r, below in zip(s["values"], s["rounding"], s["below"])
             if not below and abs(v) > r]
    assert h["range"] == {"lo": math.log10(min(above)), "hi": math.log10(max(above))}
    svg = got["svg"]
    for s in record["history"]["series"]:
        for i, below in enumerate(s["below"]):
            marker = f'data-p2d-iv-point="{s["name"]}:{i}" data-below="{"true" if below else "false"}"'
            assert marker in svg, marker
    assert 'data-negative="true"' in svg and "data-p2d-iv-dashed" in svg          # the reverse bias: hollow, dashed
    assert "data-p2d-history-at" in svg and "data-p2d-iv-none" not in svg


def test_a1_no_curve_when_every_current_is_below_its_scale(client):
    _doc, _status, record, _ = routed(client, "mos")
    got = page({"action": "iv", "record": record, "instant": 1})
    assert got["history"]["none"] and got["history"]["range"] is None
    assert got["svg"] == ('<p class="note" data-p2d-iv-none>every current is below its rounding scale</p>'
                          '<p class="note" data-p2d-iv-legend>gate: 0 A/m at every point</p>')
    assert got["history"]["zeros"] == ["gate: 0 A/m at every point"]


def test_s5_a_record_has_a_time_axis_or_a_sweep_not_both_and_older_records_read_as_before(client):
    _doc, _status, record, _ = routed(client, "edited")
    assert page({"action": "check", "record": {**record, "time": {"values": [0, 1, 2, 3], "unit": "s"}}})["error"] == \
        "The record has a time axis or a sweep, not both."
    bad = copy.deepcopy(record)
    bad["steps"]["balance"] = bad["steps"]["balance"][:-1]
    assert "balance has 3 instants, not 4" in page({"action": "check", "record": bad})["error"]
    rec = _toy_record(n=[1, 2, 3])
    rec["fields"][0].pop("colour")
    rec["fields"][0].pop("floor")
    got = page({"action": "tables", "record": rec})
    assert got["instants"] == 0 and got["point"] is None and got["kept"] == ""
    assert got["bars"][0]["log"] is False and got["bars"][0]["maskNote"] is None


# --------------------------------------------------------------------------- W

def test_w_the_degenerate_doping_warning_is_at_the_doping_row(client):
    doc = edited()
    entry(doc)["doping"]["n_side"]["donor_concentration"] = "1e19 1/cm^3"
    entry(doc)["contacts"]["anode"]["voltage"] = "0 V"
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    # 1e25 m^-3 (L_D = 1.3 nm) on a 0.02 um grid also gives W-DEBYE-MESH on that region, at the element size
    assert [w["code"] for w in record["warnings"]] == ["W-DEGENERATE", "W-DEBYE-MESH"]
    assert record["warnings"][0]["path"] == "physics.diode.doping"
    assert record["warnings"][1]["path"] == "mesh.element_size" and "'n_side'" in record["warnings"][1]["message"]
    assert page({"action": "paths", "doc": doc, "paths": ["physics.diode.doping"]}) == ["doping.background"]
    assert page({"action": "tables", "record": record})["warnings"] == record["warnings"]


class _Patched:
    """A result whose summary carries extra diagnostics (the engine's coming warning, synthetic until it lands)."""

    def __init__(self, result, extra):
        self.result, self.extra = result, extra

    def __getattr__(self, name):
        return getattr(self.result, name)

    def summary(self):
        s = self.result.summary()
        s["diagnostics"] = list(s["diagnostics"]) + self.extra
        return s


def test_w_a_warning_naming_a_contact_is_on_that_contacts_row():
    result = direct("edited")
    extra = [{"code": "W-SMALL-CURRENT", "severity": "warning", "path": "physics.diode.contacts.cathode.voltage",
              "message": "a synthetic contact warning", "fix": None, "suggestions": [], "acknowledged": None},
             {"code": "W-ELSEWHERE", "severity": "warning", "path": "physics.diode.temperature",
              "message": "a synthetic warning elsewhere", "fix": None, "suggestions": [], "acknowledged": None}]
    rec = A.record(_Patched(result, extra))
    assert [w["code"] for w in rec["warnings"]] == ["W-ELSEWHERE"]
    for rows in rec["steps"]["boundary_rows"]:
        by = {r["name"]: r for r in rows}
        assert by["cathode"]["warnings"] == [{"code": "W-SMALL-CURRENT", "message": "a synthetic contact warning"}]
        assert "warnings" not in by["anode"]
    full = {"result": "studio-physics2d-run-v1", "run": "p2d-w", "adapter": "semiconductor2d", "kind": TYPE,
            "document": edited(), **rec}
    got = page({"action": "tables", "record": full, "instant": 2})
    marks = dict(zip([r[0] for r in got["boundary"]["rows"]], got["boundary"]["marks"]))
    assert "W-SMALL-CURRENT: a synthetic contact warning" in marks["cathode"]
    assert not any("W-SMALL-CURRENT" in m for m in marks["anode"])
    assert [w["code"] for w in got["warnings"]] == ["W-ELSEWHERE"]


def test_w_the_mos_body_contact_under_its_rounding_bound_is_marked(client):
    _doc, _status, record, _ = routed(client, "mos")
    got = page({"action": "tables", "record": record, "instant": 2})
    marks = dict(zip([r[0] for r in got["boundary"]["rows"]], got["boundary"]["marks"]))
    assert marks["body"] == [A.BELOW_MARK]


# --------------------------------------------------------------------------- R

@pytest.mark.parametrize("edit, code, path", [
    (lambda e: e["contacts"]["cathode"].update(voltage={"unit": "V", "values": [0, 0]}), "E-BIAS-LENGTHS",
     "physics.diode.contacts"),
    (lambda e: e.update(statistics="fermi_dirac"), "E-STATISTICS", "physics.diode.statistics"),
])
def test_r_the_kinds_refusals_at_the_check_route(client, edit, code, path):
    doc = diode()
    edit(entry(doc))
    reply = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert reply["ok"] is False and reply["code"] == code and reply["path"].startswith(path), reply
    with pytest.raises(Exception) as caught:
        A.read(doc)
    assert str(caught.value) == reply["detail"]


def test_r_an_ohmic_contact_on_the_oxide_is_refused_by_the_kind(client):
    doc = mos()
    entry(doc)["contacts"]["gate"]["type"] = "ohmic"
    entry(doc)["contacts"]["gate"].pop("gate_work_function_from_midgap")
    reply = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert reply["ok"] is False and reply["code"] == "E-CONTACT-MATERIAL", reply


def test_r_a_sweep_that_stops_names_the_failed_and_the_last_converged_points(client, monkeypatch):
    """The gate at 2 V stopped the engine until its Newton solve took the symmetric elimination order, and the
    document now converges (to 50 V and -20 V too). The trigger is a stand-in adapter that limits the engine to one
    Newton iteration on the ramp to point 2 (as simcase's H3); Studio's spawn child imports it by name."""
    monkeypatch.setattr(physics2d_runs, "ADAPTERS",
                        {"stopping": "studio_semiconductor_stopping_adapter", **physics2d_runs.ADAPTERS})
    doc = mos()
    doc["mesh"]["element_size"] = "0.02 um"
    entry(doc)["contacts"]["gate"]["voltage"] = {"unit": "V", "values": [0.3, 2]}
    status, record, _ = route(client, doc)
    assert status["status"] == "failed" and record is None
    e = status["error"]
    assert e["code"] == "E-SOLVE-STOPPED" and e["path"] == "physics.mos.contacts"
    assert e["stopped"] == {"failed_index": 2, "last_index": 1, "points": 2, "failed": {"gate": 2.0, "body": 0.0},
                            "last": {"gate": 0.3, "body": 0.0}, "contact": "gate", "gate": True}
    assert "bias point 2 of 2 (gate 2 V, body 0 V)" in e["detail"]
    assert page({"action": "paths", "doc": doc, "paths": [f"{e['path']}.{e['stopped']['contact']}"]}) == ["contacts.gate"]


def test_r_the_stopped_words_take_the_last_point_from_the_refusal():
    doc = Document.from_dict(diode())
    doc.validate()
    st = A.stopped(doc, "the bias sweep stopped: bias point 4 of 5 (anode 0.4 V, cathode 0 V) did not converge")
    assert st == {"failed_index": 4, "last_index": 3, "points": 5, "failed": {"anode": 0.4, "cathode": 0.0},
                  "last": {"anode": 0.2, "cathode": 0.0}, "contact": "anode", "gate": False}
    first = A.stopped(doc, "the bias sweep stopped: bias point 1 of 5 (anode -0.5 V, cathode 0 V) did not converge")
    assert first["last_index"] == 0 and first["last"] == {"anode": 0.0, "cathode": 0.0}
    assert A.stopped(doc, "the engine did not name the point") is None


# --------------------------------------------------------------------------- L

def test_l_the_continuation_steps_and_the_estimate():
    doc = Document.from_dict(diode())
    doc.validate()
    assert A.continuation_steps(doc) == 33
    m = Document.from_dict(mos())
    m.validate()
    assert A.continuation_steps(m) == 47


def test_l_the_node_bound_refuses_after_meshing_and_before_solving(client):
    doc = diode()
    doc["mesh"]["element_size"] = "0.003 um"               # 23,415 nodes: over Studio's bound, under the kind's
    status, record, _ = route(client, doc, timeout=60)
    assert status["status"] == "failed" and record is None and "triangles" not in status
    e = status["error"]
    assert e["code"] == "E-MESH-COUNT" and e["path"] == "mesh.element_size"
    assert e["detail"].startswith("the grid has 23415 nodes; Studio's 2D page solves at most 20000")
    assert e["detail"].endswith("the document still runs in full from Python and the command line")


def test_l_the_node_step_bound_refuses_after_meshing_and_before_solving(client):
    doc = diode()
    entry(doc)["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [round(-0.5 + 0.01 * k, 2) for k in range(200)]}
    started = time.monotonic()
    status, _record, _ = route(client, doc, timeout=60)
    assert time.monotonic() - started < 30                  # refused, not solved
    e = status["error"]
    d = Document.from_dict(doc)
    d.validate()
    steps = A.continuation_steps(d)
    assert e["code"] == "E-MESH-COUNT" and e["path"] == "physics.diode.contacts" and 2211 * steps > A.MAX_NODE_STEPS
    assert e["detail"].startswith(f"the sweep takes about {steps} continuation steps on 2211 nodes ({2211 * steps} "
                                  "node-steps); Studio's 2D page solves at most 400000 (fewer bias points, a larger "
                                  "bias step, or a coarser element_size)")
    assert e["detail"].endswith("the document still runs in full from Python and the command line")


def test_l_the_record_bound_and_its_estimate(client, monkeypatch):
    _doc, _status, record, _ = routed(client, "mos")
    size = len(physics2d_runs.text_of(record))
    m = direct("mos").mesh
    # the coarse MOS grid (0.05 um against L_D = 12.9 nm) carries the doping's W-DEBYE-MESH warning, counted by
    # warning_bytes, and the solve adds the one from the solved densities (the accumulation layer at -1 V), within
    # warning_bytes' SOLVE_WARNING_BYTES
    assert [w["code"] for w in record["warnings"]] == ["W-DEBYE-MESH", "W-DEBYE-MESH"]
    added = record["warnings"][1]
    assert "the bias makes" in added["message"]
    assert len(json.dumps(added, separators=(",", ":"))) + 1 <= A.SOLVE_WARNING_BYTES
    checked = Document.from_dict(mos_coarse())
    checked.validate()
    estimate = A.record_bytes(len(m.nodes), len(m.triangles), len(record["sweep"]["points"]), 2,
                              A.warning_bytes(checked))
    assert size <= estimate <= 1.1 * size, (size, estimate)
    doc = Document.from_dict(mos())
    doc.validate()
    meshed = A.mesh(doc)
    assert A.bound(doc, meshed) is None
    monkeypatch.setattr(physics2d_child, "RECORD_BYTES", estimate - 1)
    refusal = A.bound(doc, meshed)
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "physics.mos.contacts"
    assert refusal["detail"].endswith("(fewer bias points or a coarser element_size); the document still runs in full "
                                      "from Python and the command line")


# --------------------------------------------------------------------------- K: setters and units

def test_k_every_unit_the_setters_accept_is_the_readers():
    units = page({"action": "units"})
    base = diode()
    for unit in units["concentration"]:
        doc = page({"action": "edit", "doc": base, "ops": [["setDoping", "n_side", {"donors": f"1e16 {unit}",
                                                                                     "acceptors": f"0 {unit}"}]]})["doc"]
        assert entry(doc)["doping"]["n_side"]["donor_concentration"] == f"1e16 {unit}"
        A.read(doc)
    for unit in units["temperature"]:
        A.read(page({"action": "edit", "doc": base, "ops": [["setTemperature", f"300 {unit}"]]})["doc"])
    for unit in units["voltage"]:
        A.read(page({"action": "edit", "doc": base, "ops": [["setVoltage", "cathode", f"0 {unit}"]]})["doc"])
        A.read(page({"action": "edit", "doc": mos(), "ops": [["setWorkFunction", "gate", f"1 {unit}"]]})["doc"])
        A.read(page({"action": "edit", "doc": base, "ops": [["setMethod", "newton", f"50 {unit}"]]})["doc"])
    for unit in units["length"]:
        A.read(page({"action": "edit", "doc": base, "ops": [["setElementSize", f"{2e-8 / float(registry._UNITS[unit].factor):.15g} {unit}"]]})["doc"])
    for kind, key in (("mobility", "electron_mobility"), ("lifetime", "electron_lifetime"),
                      ("concentration", "intrinsic_carrier_concentration")):
        for unit in units[kind]:
            A.read(page({"action": "edit", "doc": base, "ops": [["setMaterial", "si", {key: f"1 {unit}"}]]})["doc"])


def test_k_the_doping_is_written_as_typed_and_shown_in_the_other_unit():
    doc = page({"action": "edit", "doc": diode(), "ops": [["setDoping", "background", {"donors": "0 1/m^3",
                                                                                         "acceptors": "2e22 1/m^3"}]]})["doc"]
    assert entry(doc)["doping"]["background"] == {"donor_concentration": "0 1/m^3", "acceptor_concentration": "2e22 1/m^3"}
    rows = dict((k, t) for k, _label, t in page({"action": "rows", "doc": mos()}))
    assert rows["doping.background"] == "Nd 0 1/cm^3, Na 1e17 1/cm^3"
    out = subprocess.run(["node", "-e", f"import('{(STATIC / 'workspace-physics2d-semiconductor.mjs').as_uri()}')"
                                        ".then(m=>console.log(m.otherUnit('1e17 1/cm^3'),'|',m.otherUnit('2e22 1/m^3')))"],
                         capture_output=True, text=True, timeout=60)
    assert out.stdout.strip() == "1e+23 m⁻³ | 2e+16 cm⁻³", out.stderr


@pytest.mark.parametrize("spellings", [("1/cm^3", "1/m^3"), ("m^-3", "1/cm^3"), ("cm^-3", "m^-3")])
def test_k_apply_without_an_edit_leaves_the_document_byte_identical(spellings):
    """Review A1: the doping form kept one unit for both fields (the donor's), so Apply alone changed a doping by 1e6
    when the two were written in different units, or in a spelling the form did not list."""
    doc = diode()
    donor, acceptor = spellings
    entry(doc)["doping"]["background"] = {"donor_concentration": f"0 {donor}",
                                          "acceptor_concentration": f"1e{16 if 'cm' in acceptor else 22} {acceptor}"}
    entry(doc)["doping"]["n_side"] = {"donor_concentration": f"1e{16 if 'cm' in donor else 22} {donor}",
                                      "acceptor_concentration": f"0 {acceptor}"}
    got = page({"action": "apply_unchanged", "doc": doc})
    assert [r[0] for r in got["rows"]] == ["doping.background", "doping.n_side"]
    assert all(r[2] for r in got["rows"]) and got["same"], got


def test_k_apply_without_an_edit_leaves_a_profile_document_byte_identical():
    doc = diode()
    e = entry(doc)
    e.pop("doping")
    e["doping_profile"] = {"type": "erf_junction", "peak_net_concentration": "1e22 m^-3", "junction": "1 um",
                           "transition_length": "0.05 um", "axis": "x", "donors": "above"}
    A.read(doc)
    got = page({"action": "apply_unchanged", "doc": doc})
    assert [r[0] for r in got["rows"]] == ["profile"] and got["same"], got


@pytest.mark.parametrize("op, words", [
    (["setDoping", "n_side", {"donors": "", "acceptors": "0 1/cm^3"}],
     "Enter the donor concentration of n_side as a number and a unit"),
    (["setDoping", "n_side", {"donors": "1e16", "acceptors": "0 1/cm^3"}],
     "Give the donor concentration of n_side a unit (1/cm^3, 1/m^3, cm^-3, m^-3)."),
])
def test_k_the_doping_refusals_name_the_field(op, words):
    got = page({"action": "edit", "doc": diode(), "ops": [op]})
    assert "error" in got and got["error"].startswith(words), got


@pytest.mark.parametrize("op, words", [
    (["setDoping", "oxide", {"donors": "0 1/cm^3", "acceptors": "1 1/cm^3"}], "oxide is not a semiconductor region"),
    (["setDoping", "background", {"donors": "-1 1/cm^3", "acceptors": "1 1/cm^3"}], "must be 0 or above"),
    (["setDoping", "background", {"donors": "1 1/um^3", "acceptors": "1 1/cm^3"}], "1/um^3 is not a unit of the donor"),
    (["setVoltage", "gate", "0, x, 1"], "Enter the sweep as numbers in V"),
    (["setVoltage", "nobody", "1 V"], "No contact named nobody."),
    (["setWorkFunction", "body", "0 V"], "only a gate has a work function"),
    (["setTemperature", "-3 K"], "must be above 0"),
    (["setMethod", "newton", "0 V"], "must be above 0"),
    (["setRecombination", ["srh", "radiative"]], "The recombination mechanisms are srh and auger."),
    (["setMaterial", "sio2", {"electron_mobility": "1 m^2/(V s)"}], "sio2 gives no electron_mobility"),
])
def test_k_the_setters_refuse_in_named_words(op, words):
    got = page({"action": "edit", "doc": mos(), "ops": [op]})
    assert "error" in got and words in got["error"], got


def test_k_the_sweep_setter_writes_the_contact_named_and_the_reader_takes_it():
    doc = page({"action": "edit", "doc": mos(), "ops": [["setVoltage", "gate", "-1, 0, 0.5"],
                                                        ["setWorkFunction", "gate", "0.1 V"]]})["doc"]
    assert entry(doc)["contacts"]["gate"]["voltage"] == {"unit": "V", "values": [-1, 0, 0.5]}
    assert entry(doc)["contacts"]["gate"]["gate_work_function_from_midgap"] == "0.1 V"
    assert entry(doc)["contacts"]["body"] == entry(mos())["contacts"]["body"]
    A.read(doc)
    one = page({"action": "edit", "doc": mos(), "ops": [["setVoltage", "body", "0.2"]]})["doc"]
    assert entry(one)["contacts"]["body"]["voltage"] == "0.2 V"


def test_k_the_tree_rows_and_paths():
    rows = [k for k, *_ in page({"action": "rows", "doc": mos()})]
    # the shipped MOS example's 20 nm surface layer (resolving its accumulation layer) adds the row doping.surface
    assert rows == ["type", "temperature", "recombination", "method", "doping.background", "doping.surface",
                    "contacts.gate", "contacts.body", "materials.si", "materials.sio2", "mesh"]
    paths = ["physics.mos.contacts", "physics.mos.contacts.body.voltage", "materials.sio2.relative_permittivity",
             "physics.mos.bias_step", "mesh.element_size", "physics.mos.doping.background", "physics.mos.statistics"]
    assert page({"action": "paths", "doc": mos(), "paths": paths}) == [
        "contacts.gate", "contacts.body", "materials.sio2", "method", "mesh", "doping.background", "temperature"]


# --------------------------------------------------------------------------- sessions, words

def test_a_session_keeps_the_sweep_record(client):
    doc, _status, record, _ = routed(client, "edited")
    text = page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]


def test_u_the_words_in_english_and_korean():
    out = subprocess.run(["node", "-e", "Promise.all(['workspace-physics2d.mjs','workspace-physics2d-semiconductor.mjs']"
                                        f".map(f=>import('{STATIC.as_uri()}/'+f))).then(ms=>console.log(JSON.stringify(ms.map(m=>m.STRINGS))))"],
                         capture_output=True, text=True, timeout=60)
    for strings in json.loads(out.stdout):
        assert sorted(strings["ko"]) == sorted(strings["en"])
        for k, v in strings["ko"].items():
            if re.search(r"[A-Za-z]{2,}", re.sub(r"\{\w+\}", "", strings["en"][k])):    # words, not symbols
                assert any("\uac00" <= c <= "\ud7a3" for c in v), (k, v)


def test_r_the_earlier_work_function_key_is_refused_at_the_gate_with_the_conversion(client):
    doc = mos()
    gate = entry(doc)["contacts"]["gate"]
    gate["work_function_difference"] = gate.pop("gate_work_function_from_midgap")
    reply = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert reply["ok"] is False and reply["code"] == "E-KEY-UNKNOWN", reply
    assert "gate_work_function_from_midgap = phi_ms - psi_bulk" in reply["detail"], reply
    assert page({"action": "paths", "doc": doc, "paths": [reply["path"]]}) == ["contacts.gate"], reply
