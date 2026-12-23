# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the electrochemistry adapter (``physics2d_electrochem`` and its page module):
``electrochemistry.secondary2d`` and ``electrochemistry.tertiary2d``.

Pre-registered (2026-12-23, before implementation, with amendment 1; thresholds never loosened). Cases: the three
shipped examples (the secondary cell, the binary layer, the porous transient) and one edited document per type.

- A: the adapter runs through the server shell unchanged; the types route names it.
- N1: the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).arrays()``.
- N2: every row, value and balance number is the summary's own (float equality) at every state; the fields are the
  arrays in float32, 0 at the masked nodes of φ₁.
- N3: the page shows them to six digits; the current's sign convention is in the column's title.
- S9: Run asks first above the adapter's 30 s, and not below; the other adapters never ask.
- W: the kind's warnings with their paths (a synthetic W-NEGATIVE-CONCENTRATION: no shipped or edited document
  undershoots; registered, not met for a real one).
- R: refusals at the check route; E-SOLVE-STOPPED through the route; the triangle and record bounds before any solve.
- K: every unit the setters accept is the reader's; refusals in named words; a setter writes the row it names.
- U: the words in English and Korean.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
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

from simcase import Document, run  # noqa: E402
from simcase.studio import app, physics2d_electrochem as A, physics2d_runs  # noqa: E402

RUNNER = HERE / "studio_physics2d_electrochem_runner.mjs"
STATIC = Path(A.__file__).parent / "static"


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


def secondary_edited() -> dict:
    d = example("electrochemistry_secondary_cell")
    entry(d)["electrodes"]["left"].update(kinetics="linear", exchange_current_density="0.2 mA/cm^2",
                                          electrode_potential="80 mV")
    d["mesh"]["element_size"] = "0.08 mm"
    return d


def transient_edited() -> dict:
    d = example("electrochemistry_porous_transient")
    entry(d)["prescribed_electrode_potential"]["right"] = "-80 mV"
    d["study"]["time"]["values"] = [0, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2]
    return d


CASES = {"secondary": lambda: example("electrochemistry_secondary_cell"),
         "binary": lambda: example("electrochemistry_binary_layer"),
         "transient": lambda: example("electrochemistry_porous_transient"),
         "secondary_edited": secondary_edited, "transient_edited": transient_edited}
_ROUTED, _DIRECT = {}, {}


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
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record, time.monotonic() - start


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


def solved_states(s):
    """The summary's state at each record state: None at a transient run's initial state."""
    return [None, *s["steps"]] if "steps" in s else [s]


# --------------------------------------------------------------------------- A

def test_the_types_route_names_the_electrochemistry_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "electrochem2d", "title": A.TITLE, "types": list(A.TYPES), "max_triangles": A.MAX_TRIANGLES} in got
    assert physics2d_runs.ADAPTERS["electrochem2d"] == "simcase.studio.physics2d_electrochem"


def test_the_shipped_examples_are_the_example_files():
    shipped = json.loads((STATIC / "physics2d-electrochem-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["electrochemistry_secondary_cell", "electrochemistry_binary_layer",
                                            "electrochemistry_porous_transient"]
    for x in shipped:
        assert x["document"] == example(x["name"])


# --------------------------------------------------------------------------- N1, N2

@pytest.mark.parametrize("name", list(CASES))
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, _ = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["adapter"] == "electrochem2d"


@pytest.mark.parametrize("name", list(CASES))
def test_n2_every_row_value_and_balance_is_the_summarys_at_every_state(client, name):
    doc, _status, record, _ = routed(client, name)
    s = direct(name).summary()
    states = solved_states(s)
    transient = "steps" in s
    rows = record["steps"]["boundary_rows"] if transient else [record["boundary"]["rows"]]
    values = record["steps"]["values"] if transient else [record["values"]]
    balances = record["steps"]["balance"] if transient else [record["balance"]]
    assert len(rows) == len(states)
    species = s.get("species") or []
    for k, state in enumerate(states):
        if state is None:
            assert all(set(r) == {"name", "condition"} for r in rows[k])
            assert values[k][0] == ["State", "initial state: nothing solved yet", None] and balances[k] is None
            continue
        for r in rows[k]:
            cur = state["inward_current_per_depth"].get(r["name"])
            assert r["current"] == (None if cur is None else cur["value"])
            if "inward_current" in s:
                tot = state["inward_current"].get(r["name"])
                assert r["total"] == (None if tot is None else tot["value"])
            eta = (state.get("maximum_overpotential") or {}).get(r["name"])
            assert r["overpotential"] == (None if eta is None else eta["value"])
            for sp in species:
                rate = (state.get("inward_species_rate_per_depth") or {}).get(r["name"], {}).get(sp)
                assert r[f"rate_{sp}"] == (None if rate is None else rate["value"])
        assert balances[k] == {"what": "charge", "ratio": state["relative_charge_balance"]["value"], "unit": "A/m",
                               "sum": float(sum(v["value"] for v in state["inward_current_per_depth"].values()))}
        got = {label: value for label, value, _u in values[k]}
        assert got["Newton iterations"] == state["iteration_count"]
        assert got["Final relative residual"] == state["relative_residual"]["value"]
        assert got["Relative charge balance"] == state["relative_charge_balance"]["value"]
        for sp in species:
            if "minimum_concentration" in state:
                assert got[f"Minimum concentration of {sp}"] == state["minimum_concentration"][sp]["value"]
    assert [r["name"] for r in rows[-1]] == A.tagged(Document.from_dict(doc).si["physics"][next(iter(doc["physics"]))])
    if transient:
        h = record["history"]
        assert h["x"]["values"] == [float(t) for t in direct(name).arrays()["time"][1:]]
        for series in h["series"]:
            assert series["values"] == [st["inward_current_per_depth"][series["name"]]["value"] for st in s["steps"]]


@pytest.mark.parametrize("name", ["secondary", "binary", "transient"])
def test_n2_the_fields_are_the_arrays_in_float32_masked_outside_the_porous_electrode(client, name):
    _doc, _status, record, _ = routed(client, name)
    a = direct(name).arrays()
    transient = "time" in a
    fields = {f["name"]: f for f in record["fields"]}
    species = direct(name).summary().get("species") or []
    assert list(fields) == ["electric_potential", *(["electrode_potential"] if "electrode_potential" in a else []),
                            *[f"concentration_{sp}" for sp in species]]
    if "electrode_potential" in a:
        phi1 = np.asarray(a["electrode_potential"])
        no_solid = ~np.isfinite(phi1).all(axis=0)
        mask = np.frombuffer(base64.b64decode(record["masks"]["no_solid"]["nodes"]), dtype=np.uint8).astype(bool)
        assert np.array_equal(mask, no_solid) and no_solid.sum() == 72 and fields["electrode_potential"]["mask"] == "no_solid"
    for key, f in fields.items():
        data = (np.asarray(a["concentration"])[..., species.index(key.split("_", 1)[1]), :] if key.startswith("concentration_")
                else np.array(a[key], dtype=np.float64))
        data = np.array(data, dtype=np.float64)
        if key == "electrode_potential":
            data[..., no_solid] = 0.0
        stack = [f32(b) for b in record["steps"]["fields"][key]] if transient else [f32(f["values"])]
        want = data if transient else data[None]
        for k, got in enumerate(stack):
            assert np.array_equal(got, want[k].astype(np.float32)), (key, k)


# --------------------------------------------------------------------------- N3

@pytest.mark.parametrize("name", ["secondary", "binary", "transient"])
def test_n3_the_page_shows_the_records_numbers_and_the_sign_convention(client, name):
    _doc, _status, record, _ = routed(client, name)
    assert page({"action": "check", "record": record}) == {"ok": True}
    count = len(record.get("time", {}).get("values", [None]))
    for k in range(count):
        got = page({"action": "tables", "record": record, **({"instant": k} if "time" in record else {})})
        head = got["boundary"]["head"]
        assert "inward current per depth (+ into the electrolyte) (A/m)" in head
        rows = record["steps"]["boundary_rows"][k] if "time" in record else record["boundary"]["rows"]
        for r, shown in zip(rows, got["boundary"]["rows"]):
            cells = dict(zip(head[1:], shown[1:]))
            want = r.get("current")
            assert cells["inward current per depth (+ into the electrolyte) (A/m)"] == ("—" if want is None else _six(want))
        b = record["steps"]["balance"][k] if "time" in record else record["balance"]
        assert got["balance"] == ("" if b is None else
                                  f"inward currents sum to {_six(b['sum'], 3)} A/m; relative charge balance {_six(b['ratio'], 3)}")


def test_n3_the_probe_reads_no_solid_phase_outside_the_porous_electrode(client):
    _doc, _status, record, _ = routed(client, "transient")
    a = direct("transient").arrays()
    x, t, reg = a["node_coordinates"], a["triangles"], a["triangle_regions"]
    names = direct("transient").summary()["region_names"]
    sep = int(np.flatnonzero(reg == names.index("separator"))[0])
    ele = int(np.flatnonzero(np.array([(reg[i] == names.index("electrode")) for i in range(len(t))]))[len(t) // 4])
    texts = page({"action": "probe", "record": record, "instant": 4, "field": "electrode_potential",
                  "points": [x[t[sep]].mean(axis=0).tolist(), x[t[ele]].mean(axis=0).tolist()]})
    assert texts[0].startswith("φ₁: no value (outside the porous electrodes: no solid phase)")
    assert re.match(r"φ₁ = -?[\d.e+-]+ V at", texts[1]), texts[1]


def thin_separator() -> dict:
    """Two porous electrodes with a separator 0.02 mm wide between them, under the 0.05 mm element size: every
    separator triangle has its three nodes on the electrodes (each node has a solid potential)."""
    doc = example("electrochemistry_porous_transient")
    p = entry(doc)
    doc["geometry"]["components"]["cell"]["features"] = [
        {"type": "rect", "name": "left_electrode", "material": "electrolyte", "x": 0, "y": 0, "w": 0.45, "h": 0.2},
        {"type": "rect", "name": "separator", "material": "electrolyte", "x": 0.45, "y": 0, "w": 0.02, "h": 0.2},
        {"type": "rect", "name": "electrode", "material": "electrolyte", "x": 0.47, "y": 0, "w": 0.53, "h": 0.2}]
    p["porous_electrodes"]["left_electrode"] = copy.deepcopy(p["porous_electrodes"]["electrode"])
    p["prescribed_electrode_potential"] = {"right": "-50 mV", "left": "0 V"}
    p.pop("bulk")
    doc["study"]["time"]["values"] = [0, 0.25]
    return doc


def test_n3_a_separator_one_element_thick_has_no_solid_phase_by_triangle(client):
    """Review fix: the solid was masked by node, so a separator whose triangles all lie on electrode nodes was drawn
    and probed with a solid potential. The mask is by triangle (triangle_regions) and the page follows it."""
    doc = thin_separator()
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    result = run(Document.from_dict(doc), verbose=False)
    a = result.arrays()
    x, t, reg = np.asarray(a["node_coordinates"]), np.asarray(a["triangles"]), np.asarray(a["triangle_regions"])
    sep = list(result.mesh.region_names).index("separator")
    inside = np.flatnonzero(reg == sep)
    assert len(inside) and np.isfinite(np.asarray(a["electrode_potential"])[-1][t[inside]]).all()   # the case
    mask = np.frombuffer(base64.b64decode(record["masks"]["no_solid"]["triangles"]), dtype=np.uint8).astype(bool)
    assert np.array_equal(mask, reg == sep)
    texts = page({"action": "probe", "record": record, "instant": 1, "field": "electrode_potential",
                  "points": [x[t[i]].mean(axis=0).tolist() for i in inside[:3]]})
    assert all(x.startswith("φ₁: no value (outside the porous electrodes: no solid phase)") for x in texts), texts
    assert page({"action": "check", "record": record}) == {"ok": True}


def test_n3_an_older_mask_without_triangles_reads_as_before(client):
    _doc, _status, record, _ = routed(client, "transient")
    older = copy.deepcopy(record)
    older["masks"]["no_solid"].pop("triangles")
    assert page({"action": "check", "record": older}) == {"ok": True}
    a = direct("transient").arrays()
    x, t, reg = a["node_coordinates"], a["triangles"], a["triangle_regions"]
    names = direct("transient").summary()["region_names"]
    sep = int(np.flatnonzero(reg == names.index("separator"))[0])
    texts = page({"action": "probe", "record": older, "instant": 4, "field": "electrode_potential",
                  "points": [x[t[sep]].mean(axis=0).tolist()]})
    assert texts[0].startswith("φ₁: no value (outside the porous electrodes: no solid phase)")


def test_n3_the_potentials_at_t0_are_no_value_and_out_of_the_colour_range(client):
    """Review fix: state 0 of a transient holds the solver's start for the potentials (0 V), not a solution; it was
    drawn and spoiled the range over instants. It is no value at t = 0 and the range is over the solved states."""
    _doc, _status, record, _ = routed(client, "transient")
    a = direct("transient").arrays()
    x, t = np.asarray(a["node_coordinates"]), np.asarray(a["triangles"])
    fields = {f["name"]: f for f in record["fields"]}
    assert fields["electric_potential"]["no_value_at"] == [0] and fields["electrode_potential"]["no_value_at"] == [0]
    assert "no_value_at" not in fields["concentration_M"]
    centre = x[t[len(t) // 2]].mean(axis=0).tolist()
    text = page({"action": "probe", "record": record, "instant": 0, "field": "electric_potential", "points": [centre]})
    assert text[0].startswith("φ: no value (at t = 0 the potential is the solver's start, not a solution)"), text
    assert re.match(r"φ = -?[\d.e+-]+ V at", page({"action": "probe", "record": record, "instant": 1,
                                                  "field": "electric_potential", "points": [centre]})[0])
    got = page({"action": "tables", "record": record, "instant": 2})
    bar = next(b for b in got["bars"] if b["name"] == "electric_potential")
    phi = np.asarray(a["electric_potential"], dtype=np.float64)[1:].astype(np.float32)
    assert (bar["min"], bar["max"]) == (float(phi.min()), float(phi.max())), (bar, phi.min(), phi.max())
    assert page({"action": "check", "record": record}) == {"ok": True}


def test_r_a_refusal_after_an_edit_marks_nothing_and_run_runs_the_edited_document():
    """Review item 4 (fixed in the shared view, tests T5-T7 there): on the electrochemistry page, a run refused after
    an edit marks no row of the edited document, and the next Run runs the edited document."""
    doc = example("electrochemistry_secondary_cell")
    got = page({"action": "late_refusal", "doc": doc, "row": "electrode.left",
                "values": {"Exchange current density": "20 A/m^2"}, "path": "physics.cell.electrodes.left"})
    assert got["refusal"] is None and got["selectionKept"], got
    assert not any(text.endswith(" ⚠") for _key, _label, text in got["rows"]), got["rows"]
    assert got["status"].startswith("The run of this document before your last edit was refused: refused for the earlier"), got
    assert got["ran"] == 2 and got["records"] == 1, got
    assert entry(got["second"])["electrodes"]["left"]["exchange_current_density"] == "20 A/m^2"


# --------------------------------------------------------------------------- S9

@pytest.mark.parametrize("estimate, confirm, want", [(45.0, False, {"asked": True, "ran": 0, "records": 0}),
                                                     (45.0, True, {"asked": True, "ran": 1, "records": 1}),
                                                     (12.0, False, {"asked": False, "ran": 1, "records": 1})])
def test_s9_a_run_estimated_over_30_s_asks_first(estimate, confirm, want):
    doc = example("electrochemistry_porous_transient")
    assert page({"action": "confirm", "doc": doc, "estimate": estimate, "confirm": confirm}) == want


def test_s9_the_other_adapters_never_ask():
    doc = example("semiconductor_mos_capacitor")
    assert page({"action": "confirm", "doc": doc, "estimate": 500.0})["asked"] is False


def test_s9_the_estimate_comes_from_the_check(client):
    doc = example("electrochemistry_porous_transient")
    doc["study"]["time"]["values"] = [k * 0.01 for k in range(401)]
    doc["mesh"]["element_size"] = "0.01 mm"
    got = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert got["ok"] and got["estimated_seconds"] > 30 and got["estimated_triangles"] == 8000


# --------------------------------------------------------------------------- W

def test_w_a_real_warning_with_its_path():
    d = example("electrochemistry_binary_layer")
    d["mesh"]["element_size"] = "0.25 mm"
    rec = A.record(run(Document.from_dict(d), verbose=False))
    codes = {w["code"]: w["path"] for w in rec["warnings"]}
    assert codes["W-GEOMETRY-SCALE"] == "geometry.components.layer"
    assert codes["I-DEFAULT-BOUNDARY"].startswith("physics.layer.electrodes.")
    assert page({"action": "paths", "doc": d, "paths": ["geometry.components.layer"]}) == ["mesh"]


class _Patched:
    def __init__(self, result, extra):
        self.result, self.extra = result, extra

    def __getattr__(self, name):
        return getattr(self.result, name)

    def summary(self):
        s = self.result.summary()
        s["diagnostics"] = list(s["diagnostics"]) + self.extra
        return s


def test_w_a_negative_concentration_marks_its_species_row():
    extra = [{"code": "W-NEGATIVE-CONCENTRATION", "severity": "warning", "path": "physics.layer.species.M",
              "message": "a synthetic undershoot", "fix": None, "suggestions": [], "acknowledged": None}]
    rec = A.record(_Patched(direct("binary"), extra))
    assert {"code": "W-NEGATIVE-CONCENTRATION", "path": "physics.layer.species.M", "message": "a synthetic undershoot"} \
        in rec["warnings"]
    assert page({"action": "paths", "doc": example("electrochemistry_binary_layer"),
                 "paths": ["physics.layer.species.M"]}) == ["species.M"]


# --------------------------------------------------------------------------- R

def test_r_a_solve_that_does_not_converge_is_refused_through_the_route(client):
    doc = example("electrochemistry_secondary_cell")
    entry(doc)["electrodes"]["left"].update(electrode_potential="10 V", exchange_current_density="1e6 A/m^2")
    status, record, _ = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-SOLVE-STOPPED" and status["error"]["path"] == "physics.cell"
    assert "Newton did not reach 1e-10 in 50 iterations" in status["error"]["detail"]


@pytest.mark.parametrize("edit, code", [
    (lambda d: entry(d).pop("temperature"), "E-KEY-MISSING"),
    (lambda d: entry(d)["prescribed_electric_potential"].update(nowhere="0 V"), "E-SELECTION-UNKNOWN"),
])
def test_r_the_kinds_refusals_at_the_check_route(client, edit, code):
    doc = example("electrochemistry_secondary_cell")
    edit(doc)
    got = client.post("/api/physics2d/check", json={"doc": doc}).json()
    if got["ok"]:              # a selection the reader cannot see before meshing is refused by the run
        status, _record, _ = route(client, doc)
        got = status["error"]
    assert got["code"] == code, got


def test_l_the_triangle_bound_refuses_after_meshing_and_before_solving(client):
    doc = example("electrochemistry_secondary_cell")
    doc["mesh"]["element_size"] = "0.006 mm"
    status, record, _ = route(client, doc, timeout=120)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-MESH-COUNT" and status["error"]["path"] == "mesh.element_size"
    assert "Studio's 2D page solves at most 100000" in status["error"]["detail"]


def test_l_the_record_bound_and_its_estimate(client, monkeypatch):
    for name in ("secondary", "transient"):
        _doc, _status, record, _ = routed(client, name)
        size = len(physics2d_runs.text_of(record))
        m = direct(name).mesh
        e = direct(name).doc.si["physics"][next(iter(direct(name).doc.si["physics"]))]
        states = len(record.get("time", {}).get("values", [None]))
        estimate = A.record_bytes(len(m.nodes), len(m.triangles), A.field_count(e), states, len(A.tagged(e)))
        assert size <= estimate <= 1.6 * size, (name, size, estimate)
    doc = Document.from_dict(example("electrochemistry_porous_transient"))
    doc.validate()
    meshed = A.mesh(doc)
    assert A.bound(doc, meshed) is None
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 1000)
    refusal = A.bound(doc, meshed)
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "study.time"
    assert refusal["detail"].endswith("(fewer study times or a coarser mesh); the document still runs in full from "
                                      "Python and the command line")


# --------------------------------------------------------------------------- K, U

def _menus():
    from simcase.studio.server import quantity_menus
    return quantity_menus()["quantities"]


def _slot_quantity(doc, path):
    """The quantity the kind's reader reads at a document path (simcase's slots, first matching pattern)."""
    import fnmatch

    from simcase.electrochemistry2d import electrochemistry_slots
    kind = entry(doc)["type"]
    for slot in electrochemistry_slots():
        pattern = slot["pattern"].replace("{" + kind + "}", "")
        if "{" in pattern or slot.get("kind") != "quantity":
            continue
        if fnmatch.fnmatchcase(path, pattern) and pattern.count(".") == path.count("."):
            return slot["quantity"]
    return {"mesh.element_size": "element_size", "materials.electrolyte.electrical_conductivity":
            "electrical_conductivity"}.get(path)


@pytest.mark.parametrize("name", ["electrochemistry_secondary_cell", "electrochemistry_binary_layer",
                                  "electrochemistry_porous_transient"])
def test_k_every_field_names_the_readers_quantity_and_lists_its_menu(name):
    """Review fix: the forms kept their own unit lists. Each field now names the quantity the reader reads at its
    path, and its label lists that quantity's menu from /api/quantities, nothing else."""
    doc, menus = example(name), _menus()
    fields = page({"action": "fields", "doc": doc})
    assert fields
    for f in fields:
        if f["kind"] == "choice":
            continue
        assert f["quantity"] == _slot_quantity(doc, f["path"]), f
        text = page({"action": "settings", "doc": doc, "row": f["row"], "menus": menus})
        want = f"[{f['label']} ({', '.join(menus[f['quantity']]['menu'])})=" if f["kind"] != "number" else f"[{f['label']}="
        assert want in text, (f, text)


@pytest.mark.parametrize("name, row, values", [
    ("electrochemistry_secondary_cell", "electrode.left", {"Anodic transfer coefficient": "1.5"}),
    ("electrochemistry_porous_transient", "porous_electrode.electrode", {"Porosity": "1"}),
    ("electrochemistry_porous_transient", "porous_medium.separator", {"Porosity": "1"}),
    ("electrochemistry_porous_transient", "bulk.left", {"Electric potential": ""}),
    ("electrochemistry_secondary_cell", "temperature", {"Temperature": "25 degC"}),
    ("electrochemistry_secondary_cell", "electrode.left", {"Exchange current density": "1 A/m²"}),
    ("electrochemistry_secondary_cell", "electrode.left", {"Exchange current density": "1 A m^-2"}),
])
def test_k_the_forms_take_what_the_reader_takes(name, row, values):
    """Review fix: the forms refused a transfer coefficient of 1.5, a porosity of 1, a bulk without a potential, degC
    and A/m² written with a superscript, all of which the reader accepts. The setter writes them and the reader
    reads the document."""
    got = page({"action": "edit", "doc": example(name), "ops": [["setRow", row, values]]})
    assert "doc" in got, got
    A.read(got["doc"])


def test_k_the_reader_still_refuses_at_the_row(client):
    """What the reader refuses (a unit off the menu: mA/cm^2 for an inward current, which the forms offered) is
    written by the setter and refused by the check route at its row."""
    doc = example("electrochemistry_binary_layer")
    p = entry(doc)
    p["transport"] = "supporting-electrolyte"
    p.pop("eliminated_species")
    p["inward_current_density"] = {"top": "10 A/m^2"}
    got = page({"action": "edit", "doc": doc, "ops": [["setRow", "current_density.top", {"Value": "1 mA/cm^2"}]]})
    assert "doc" in got and entry(got["doc"])["inward_current_density"]["top"] == "1 mA/cm^2", got
    reply = client.post("/api/physics2d/check", json={"doc": got["doc"]}).json()
    assert reply["ok"] is False and "not on the inward_current_density menu" in reply["detail"], reply
    menu = _menus()["inward_current_density"]["menu"]
    assert "mA/cm^2" not in menu
    text = page({"action": "settings", "doc": got["doc"], "row": "current_density.top", "menus": _menus()})
    label = text.split("=", 1)[0]
    assert f"({', '.join(menu)})" in label and "mA/cm^2" not in label, text


@pytest.mark.parametrize("row, values, words", [
    ("electrode.left", {"Exchange current density": "1"}, "Give the exchange current density a unit"),
    ("electrode.left", {"Exchange current density": "fast"}, "Enter the exchange current density as a number and a unit"),
    ("electrode.left", {"Kinetics": "tafel"}, "Kinetics is Butler–Volmer or Linear."),
    ("electrode.left", {"Anodic transfer coefficient": "half"}, "Enter the anodic transfer coefficient as a number."),
    ("nowhere", {}, "No row nowhere."),
])
def test_k_the_setters_refuse_in_named_words(row, values, words):
    got = page({"action": "edit", "doc": example("electrochemistry_secondary_cell"), "ops": [["setRow", row, values]]})
    assert "error" in got and words in got["error"], got


def test_k_a_setter_writes_the_row_it_names_as_typed():
    doc = page({"action": "edit", "doc": example("electrochemistry_porous_transient"),
                "ops": [["setRow", "porous_electrode.electrode", {"Exchange current density": "0.2 mA/cm^2",
                                                                   "Porosity": "0.5"}],
                        ["setStudyTimes", "2 s", 8]]})["doc"]
    p = entry(doc)["porous_electrodes"]["electrode"]
    assert p["reaction"]["exchange_current_density"] == "0.2 mA/cm^2" and p["porosity"] == 0.5
    assert entry(doc)["prescribed_electrode_potential"] == entry(example("electrochemistry_porous_transient"))["prescribed_electrode_potential"]
    assert doc["study"]["time"]["values"] == [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2]
    A.read(doc)


def test_k_the_tree_rows_and_paths():
    doc = example("electrochemistry_porous_transient")
    assert [k for k, *_ in page({"action": "rows", "doc": doc})] == [
        "type", "temperature", "collector.right", "bulk.left", "porous_electrode.electrode", "porous_medium.separator",
        "species.M", "species.A", "initial", "times", "mesh"]
    paths = ["physics.cell.prescribed_electrode_potential.right", "physics.cell.porous_electrodes.electrode.reaction",
             "physics.cell.species.A.charge_number", "study.time", "mesh.element_size", "physics.cell.temperature"]
    assert page({"action": "paths", "doc": doc, "paths": paths}) == [
        "collector.right", "porous_electrode.electrode", "species.A", "times", "mesh", "temperature"]


def test_a_session_keeps_the_transient_record(client):
    doc, _status, record, _ = routed(client, "transient")
    text = page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]


def test_u_the_words_in_english_and_korean():
    for strings in page({"action": "strings"}):
        assert sorted(strings["ko"]) == sorted(strings["en"])
        for k, v in strings["ko"].items():
            if re.search(r"[A-Za-z]{2,}", re.sub(r"\{\w+\}", "", strings["en"][k])):
                assert any("\uac00" <= c <= "\ud7a3" for c in v), (k, v)


# --------------------------------------------------------------------------- the engine's reports (registered 2026-12-23)
# The engine and kind may report the rounding floor of each current row over its scale (rounding_floor_excess, with
# W-ROUNDING-RESOLUTION above its warning level) and a first time step solved again from the steady start
# (first_step_restarted, I-FIRST-STEP-RESTARTED). These tests hold with and without those reports: toy summaries for
# the rows and paths, and the end-to-end cases judged against what the kind itself reports for the same document.

TOY_STATE = {"iteration_count": 4, "relative_residual": {"value": 1e-12, "unit": "1"},
             "relative_charge_balance": {"value": 1e-13, "unit": "1"}}


def _labels(rows):
    return [r[0] for r in rows]


def test_e_the_floor_excess_and_the_restart_are_value_rows_when_the_summary_has_them():
    entry_ = {"porous_electrodes": {}}
    plain = A._values(TOY_STATE, {"distribution": "secondary"}, entry_, [], "9 nodes")
    state = {**TOY_STATE, "rounding_floor_excess": {"electric_potential": {"value": 0.08, "unit": "1"},
                                                    "electrode_potential": {"value": 1.9e6, "unit": "1"},
                                                    "electrode_potential:electrode": {"value": 1.9e6, "unit": "1"}}}
    first = {"distribution": "secondary", "first_step_restarted": True, "first_attempt": "Factor is exactly singular"}
    rows = A._values(state, first, entry_, [], "9 nodes", first=True)
    assert rows[:len(plain)] == plain
    assert rows[len(plain):] == [
        ["Rounding floor over scale, electrolyte current rows", 0.08, None],
        ["Rounding floor over scale, solid (electrode) current rows", 1.9e6, None],
        ["Rounding floor over scale, solid (electrode) current rows of electrode", 1.9e6, None],
        ["First time step", A.RESTARTED_NOTE + "; the first attempt: Factor is exactly singular", None]]
    # the first step's rows are the first solved state's only (the transient record asks for them there)
    assert A._values(state, first, entry_, [], "9 nodes")[len(plain):] == rows[len(plain):-1]
    # an older engine's summary (neither key), and a run that was not restarted: the rows as before
    assert A._values(TOY_STATE, {"distribution": "secondary", "first_step_restarted": False}, entry_, [], "9 nodes",
                     first=True) == plain


def test_e_the_rounding_warning_marks_the_electrode_it_names():
    entry_ = {"porous_electrodes": {"electrode": {}, "left_electrode": {}}}
    words = ("rounding limits the resolution: solid (electrode) potential differences of 6.1e-11 V in 'electrode' at a "
             "level of 3.99 V are below the rounding of its current rows")
    d = {"code": "W-ROUNDING-RESOLUTION", "path": "physics.cell.porous_electrodes", "message": words}
    assert A.warning_path(d, entry_) == "physics.cell.porous_electrodes.electrode"
    assert A.warning_path({**d, "message": "rounding limits the resolution of the electrolyte"}, entry_) == \
        "physics.cell.porous_electrodes"
    other = {"code": "I-FIRST-STEP-RESTARTED", "path": "physics.cell", "message": "the first time step ..."}
    assert A.warning_path(other, entry_) == "physics.cell"
    assert A.warning_path({"code": "I-DEFAULT-BOUNDARY", "path": None, "message": "x"}, entry_) is None


def test_e_the_page_lists_both_codes_at_their_rows(client):
    doc, _status, record, _ = routed(client, "transient")
    toy = copy.deepcopy(record)
    toy["warnings"] = record["warnings"] + [
        {"code": "W-ROUNDING-RESOLUTION", "path": "physics.cell.porous_electrodes.electrode", "message": "rounding ..."},
        {"code": "I-FIRST-STEP-RESTARTED", "path": "physics.cell", "message": "the first time step ..."}]
    assert page({"action": "check", "record": toy}) == {"ok": True}
    shown = page({"action": "tables", "record": toy, "instant": 4})["warnings"]
    assert [w["code"] for w in shown][-2:] == ["W-ROUNDING-RESOLUTION", "I-FIRST-STEP-RESTARTED"]
    assert page({"action": "paths", "doc": doc, "paths": ["physics.cell.porous_electrodes.electrode", "physics.cell"]}) == [
        "porous_electrode.electrode", "type"]


def _two_electrodes(u_right, v_right, conductivity, steady):
    """Two porous electrodes (0.4 mm each) behind a 0.2 mm separator, each held by its collector (left 0 V)."""
    doc = example("electrochemistry_porous_transient")
    p = entry(doc)
    doc["geometry"]["components"]["cell"]["features"] = [
        {"type": "rect", "name": "left_electrode", "material": "electrolyte", "x": 0, "y": 0, "w": 0.4, "h": 0.2},
        {"type": "rect", "name": "separator", "material": "electrolyte", "x": 0.4, "y": 0, "w": 0.2, "h": 0.2},
        {"type": "rect", "name": "electrode", "material": "electrolyte", "x": 0.6, "y": 0, "w": 0.4, "h": 0.2}]
    p["porous_electrodes"]["left_electrode"] = copy.deepcopy(p["porous_electrodes"]["electrode"])
    p["porous_electrodes"]["left_electrode"]["reaction"]["equilibrium_potential"] = "0.1 V"
    p["porous_electrodes"]["electrode"]["reaction"]["equilibrium_potential"] = u_right
    for pe in p["porous_electrodes"].values():
        pe["electrical_conductivity"] = conductivity
    p["prescribed_electrode_potential"] = {"left": "0 V", "right": v_right}
    p.pop("bulk")
    if steady:
        doc["study"] = {"type": "single"}
        for key in ("transport", "species", "eliminated_species", "porous_media", "initial_concentration"):
            p.pop(key, None)
        p["type"] = "electrochemistry.secondary2d"
        for pe in p["porous_electrodes"].values():
            pe.pop("porosity", None)
            pe.pop("effective_transport_factor", None)
            for key in ("stoichiometry", "cathodic_orders", "anodic_orders", "reference_concentration", "electrons"):
                pe["reaction"].pop(key, None)
        doc["materials"] = {"electrolyte": {"electrical_conductivity": "1 S/m"}}
    else:
        doc["study"]["time"]["values"] = [0, 0.25, 0.5, 0.75]
    return doc


@pytest.mark.parametrize("name, doc", [
    ("stiff solid, steady (warns with the floor report)", lambda: _two_electrodes("3.9 V", "3.6 V", "1e6 S/m", True)),
    ("far cell in time (restarted with the transient start)", lambda: _two_electrodes("3.9 V", "3.6 V", "100 S/m", False)),
    ("shipped porous transient", lambda: example("electrochemistry_porous_transient")),
])
def test_e_end_to_end_the_page_shows_what_the_kind_reports(client, name, doc):
    """Through the route, judged against simcase.run on the same document: every warning and info diagnostic in the
    warnings list at its row (the rounding warning at its electrode), the floor excess as value rows exactly when the
    summary has them, and the restart as a value row of the first solved state. With the engine's transient start
    the far cell in time converges restarted, so the test no longer has a refusal arm: each case must run."""
    doc = doc()
    result = run(Document.from_dict(doc), verbose=False)
    s = result.summary()
    if name.startswith("far cell"):
        assert s["first_step_restarted"] is True, "the far cell in time converges restarted"
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    entry_ = entry(doc)
    want = [(d["code"], A.warning_path(d, entry_)) for d in s.get("diagnostics") or []
            if d.get("severity") in ("warning", "info")]
    assert [(w["code"], w["path"]) for w in record["warnings"]] == want
    for code, path in want:
        if code == "W-ROUNDING-RESOLUTION" and path.endswith(".electrode"):
            assert page({"action": "paths", "doc": doc, "paths": [path]}) == ["porous_electrode.electrode"]
    last = s["steps"][-1] if "steps" in s else s
    values = record["steps"]["values"][-1] if "steps" in record else record["values"]
    labels = _labels(values)
    excess = last.get("rounding_floor_excess") or {}
    assert [x for x in labels if x.startswith("Rounding floor over scale")] == [
        f"Rounding floor over scale, {A.excess_label(k)}" for k in excess]
    first = _labels(record["steps"]["values"][1]) if "steps" in record else labels
    assert ("First time step" in first) == (s.get("first_step_restarted") is True)
    assert page({"action": "check", "record": record}) == {"ok": True}
    shown = page({"action": "tables", "record": record, **({"instant": len(record["time"]["values"]) - 1}
                                                          if "time" in record else {})})
    assert [w["code"] for w in shown["warnings"]] == [c for c, _ in want]
