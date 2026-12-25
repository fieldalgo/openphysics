# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the conjugate heat adapter (``physics2d_conjugate`` and its page module); the shell's
record warnings and energy balance alone (S1, S2) are in ``studio_physics2d_record_words.cjs``.

Pre-registered (2026-12-22, before implementation; thresholds never loosened). The chip in a channel is the
shipped example; the warning cases are the chip at P1 with SUPG and without stabilization.

- A: the adapter runs through the server shell unchanged (start, poll, record; the busy refusal; Cancel).
- N1: the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).arrays()``.
- N2: every number of the record's values, boundary rows and balance is the summary's own (float equality).
- N3: the page shows them to six digits; the colour bars span the stored fields.
- W: the kind's warnings are in the record with their paths, and their paths name a tree row.
- R: refusals in the kind's words and paths, at the check route, before anything runs.
- L: the mesh bound refuses after meshing and before solving, at ``mesh.element_size``.
- K: every unit the setters accept is the reader's; the setters refuse in named words.
- P: the chip runs to its record within 30 s (one thread).
"""
from __future__ import annotations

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
sys.path.insert(0, str(HERE))

from physmat import units as registry  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.examples import EXAMPLES  # noqa: E402
from simcase.studio import app, physics2d_conjugate, physics2d_runs  # noqa: E402

RUNNER = HERE / "studio_physics2d_conjugate_runner.mjs"
STATIC = Path(physics2d_conjugate.__file__).parent / "static"
TIME_BOUND = 30.0


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True, text=True,
                         timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def chip() -> dict:
    return copy.deepcopy(EXAMPLES["conjugate_chip_channel"])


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
    """(status, record or None, wall seconds) of one route run."""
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


def coarse() -> dict:
    d = chip()
    d["mesh"]["element_size"] = "1 mm"            # P2 at 1 mm: relative energy balance 0.074, above 1e-2
    return d


CASES = {"chip": chip, "coarse": coarse,
         "p1": lambda: with_entry(chip(), element_order=1),
         "unstabilized": lambda: with_entry(chip(), stabilization="none")}
_ROUTED = {}


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]()
        _ROUTED[name] = (doc, *route(client, doc))
    return _ROUTED[name]


_DIRECT = {}


def direct(name):
    if name not in _DIRECT:
        _DIRECT[name] = run(Document.from_dict(CASES[name]()), verbose=False)
    return _DIRECT[name]


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def f32(b64):
    import base64
    return np.frombuffer(base64.b64decode(b64), dtype="<f4")


# --------------------------------------------------------------------------- the adapter and its examples

def test_the_types_route_names_the_conjugate_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "conjugate2d", "title": physics2d_conjugate.TITLE, "types": ["thermal.conjugate2d"],
            "max_triangles": 20_000} in got
    assert physics2d_runs.ADAPTERS["conjugate2d"] == "simcase.studio.physics2d_conjugate"


def test_the_shipped_example_is_the_kinds_example():
    shipped = json.loads((STATIC / "physics2d-conjugate-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["conjugate_chip_channel"]
    assert shipped[0]["document"] == EXAMPLES["conjugate_chip_channel"]
    assert shipped[0]["document"] == json.loads((HERE.parents[1] / "examples" / "simcase" / "conjugate_chip_channel.json")
                                                .read_text(encoding="utf-8"))


# --------------------------------------------------------------------------- N1, N2, P

@pytest.mark.parametrize("name", ["chip", "p1", "unstabilized"])
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, seconds = routed(client, name)
    assert status["status"] == "done", status
    result = direct(name)
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(result.arrays().items())}
    assert record["adapter"] == "conjugate2d" and record["kind"] == "thermal.conjugate2d"
    if name == "chip":
        print(f"P chip: {seconds:.1f} s")
        assert seconds <= TIME_BOUND


@pytest.mark.parametrize("name", ["chip", "p1"])
def test_n2_every_number_is_the_summarys(client, name):
    _doc, _status, record, _ = routed(client, name)
    s = direct(name).summary()
    want = {"Pressure drop": s["pressure_drop"]["value"],
            "Relative energy balance": s["energy_balance"]["relative_energy_balance"],
            "Largest cell Peclet number": s["maximum_cell_peclet_number"]}
    for r, t in s["temperature_by_region"].items():
        role = s["regions"][r]["role"]
        for k in ("minimum", "maximum", "mean"):
            want[f"Temperature {k}, {r} ({role})"] = t[k]["value"]
    for tag, v in s["mixing_cup_temperature"].items():
        want[f"Mixing-cup temperature, {tag}"] = v["value"]
    for r, v in s["solid_to_fluid_heat_rate_per_depth"].items():
        want[f"Heat from {r} to the fluid per depth"] = v["value"]
    got = {label: value for label, value, _unit in record["values"] if isinstance(value, float)}
    assert got == want
    assert sum(isinstance(v, float) for _l, v, _u in record["values"]) == len(want)
    keys = {"inward_heat_rate": "inward_heat_rate_per_depth", "enthalpy_outflow": "outward_enthalpy_flow_per_depth",
            "flow_rate": "volumetric_flow_rate_per_depth"}
    assert [r["name"] for r in record["boundary"]["rows"]] == sorted(t for t in s["mesh"]["boundary_tags"]
                                                                     if t != "interface")
    for row in record["boundary"]["rows"]:
        for key, summary_key in keys.items():
            v = s[summary_key].get(row["name"])
            assert row[key] == (None if v is None else v["value"]), (row["name"], key)
    e = s["energy_balance"]
    b = record["balance"]
    assert b == {"what": "energy", "source": e["source_per_depth"]["value"],
                 "conductive_in": e["conductive_in_per_depth"]["value"],
                 "enthalpy_outflow": e["enthalpy_outflow_per_depth"]["value"],
                 "sum": e["source_per_depth"]["value"] + e["conductive_in_per_depth"]["value"]
                 - e["enthalpy_outflow_per_depth"]["value"],
                 "ratio": e["relative_energy_balance"], "unit": "W/m"}


def test_n2_the_fields_are_the_results_arrays_in_float32(client):
    _doc, _status, record, _ = routed(client, "chip")
    result = direct("chip")
    a = result.arrays()
    n = len(a["node_coordinates"])
    fields = {f["name"]: f for f in record["fields"]}
    assert list(fields) == ["temperature", "speed", "velocity_x", "velocity_y", "heat_flux", "cell_peclet_number"]
    assert np.array_equal(f32(fields["temperature"]["values"]), a["temperature"][:n].astype(np.float32))
    assert np.array_equal(f32(fields["heat_flux"]["values"]),
                          np.hypot(a["heat_flux"][:, 0], a["heat_flux"][:, 1]).astype(np.float32))
    assert np.array_equal(f32(fields["cell_peclet_number"]["values"]), a["cell_peclet_number"].astype(np.float32))
    # the velocity: the flow's at the fluid's vertices (through the flow-to-region node map), zero elsewhere
    u = np.zeros((n, 2))
    u[a["flow_node_to_node"]] = a["velocity"][:len(a["flow_node_to_node"])]
    assert np.array_equal(f32(fields["velocity_x"]["values"]), u[:, 0].astype(np.float32))
    assert np.array_equal(f32(fields["speed"]["values"]), np.hypot(u[:, 0], u[:, 1]).astype(np.float32))
    solid = np.setdiff1d(np.arange(n), a["flow_node_to_node"])
    assert len(solid) and not np.any(f32(fields["speed"]["values"])[solid])


def test_n2_the_vector_is_the_flows_p2_velocity_on_the_region_mesh(client):
    _doc, _status, record, _ = routed(client, "chip")
    a = direct("chip").arrays()
    import base64
    n = record["mesh"]["node_count"]
    edges = np.frombuffer(base64.b64decode(record["mesh"]["edges"]), dtype="<u4").reshape(-1, 2)
    v = f32(record["vector"]["values"]).reshape(-1, 2)
    assert record["vector"]["interpolation"] == "p2" and len(v) == n + len(edges)
    node = a["flow_node_to_node"]
    fn = len(node)
    index = {(int(p), int(q)): i for i, (p, q) in enumerate(edges.tolist())}
    for k, (p, q) in enumerate(a["flow_edges"].tolist()):
        pa, pb = sorted((int(node[p]), int(node[q])))
        assert np.array_equal(v[n + index[(pa, pb)]], a["velocity"][fn + k].astype(np.float32))
    assert len(index) > len(a["flow_edges"])          # solid edges too, at zero


# --------------------------------------------------------------------------- N3 (the shown numbers)

def test_n3_the_page_shows_the_records_numbers_to_six_digits(client):
    _doc, _status, record, _ = routed(client, "chip")
    assert page({"action": "check", "record": record}) == {"ok": True}
    got = page({"action": "tables", "record": record})
    rows = {r[0]: r[1:] for r in got["boundary"]["rows"]}
    assert got["boundary"]["head"] == ["Boundary", "heat entering per depth (W/m)", "enthalpy flowing out per depth (W/m)",
                                       "outward flow rate per depth (m²/s)"]
    for r in record["boundary"]["rows"]:
        for i, col in enumerate(record["boundary"]["columns"]):
            v = r[col["key"]]
            assert rows[r["name"]][i] == "—" if v is None else float(rows[r["name"]][i]) == float(f"{v:.6g}")
    shown = dict(got["values"])
    for label, value, unit in record["values"]:
        if isinstance(value, float):
            number = shown[label].removesuffix(f" {unit}") if unit else shown[label]
            assert float(number) == float(f"{value:.6g}"), (label, shown[label], value)
    b = record["balance"]
    line = got["balance"]
    assert line.startswith("source ") and "heat in by conduction" in line and "enthalpy out" in line
    numbers = [float(t) for t in line.replace("W/m", " ").replace("+", " ").replace("−", " ").replace("=", " ")
               .replace(";", " ").split() if _number(t)]
    assert numbers[:4] == [float(f"{b[k]:.6g}") for k in ("source", "conductive_in", "enthalpy_outflow", "sum")]
    assert numbers[4] == float(f"{b['ratio']:.3g}")
    for name, lo, hi, _flat, _note in got["bars"]:
        v = f32(next(f for f in record["fields"] if f["name"] == name)["values"])
        assert lo == float(v.min()) and hi == float(v.max())


def _number(t) -> bool:
    try:
        float(t)
        return True
    except ValueError:
        return False


# --------------------------------------------------------------------------- W

@pytest.mark.parametrize("name, codes, path, row", [
    ("p1", ["W-CELL-PECLET-P1-SUPG", "W-PRESSURE-DROP-MESH"], "physics.cooling.element_order", "element_order"),
    ("unstabilized", ["W-CELL-PECLET-UNSTABILIZED", "W-PRESSURE-DROP-MESH"], "physics.cooling.stabilization", "stabilization"),
    ("coarse", ["W-ENERGY-BALANCE", "W-PRESSURE-DROP-MESH", "W-TEMPERATURE-OUTSIDE-DATA"], "mesh.element_size",
     "element_size")])
def test_w_the_kinds_warnings_are_in_the_record_with_their_rows(client, name, codes, path, row):
    doc, _status, record, _ = routed(client, name)
    accepted = entry(doc)["accept"]                              # the example's reason for its pressure drop
    want = [{"code": d.code, "path": d.path, "message": d.message, "acknowledged": accepted.get(d.code)}
            for d in direct(name).warnings]
    assert record["warnings"] == want and [w["code"] for w in want] == codes
    assert want[0]["path"] == path
    got = page({"action": "tables", "record": record})
    assert got["warnings"] == want
    assert page({"action": "paths", "doc": doc, "paths": [path]}) == [row]


def test_w_the_example_has_only_the_warning_it_accepts(client):
    doc, _status, record, _ = routed(client, "chip")
    assert [(w["code"], w["acknowledged"]) for w in record["warnings"]] == list(entry(doc)["accept"].items())
    assert list(entry(doc)["accept"]) == ["W-PRESSURE-DROP-MESH"]


# --------------------------------------------------------------------------- R

def _check(client, doc):
    return client.post("/api/physics2d/check", json={"doc": doc}).json()


def _solid_without_k():
    d = chip()
    del d["materials"]["silicon"]["thermal_conductivity"]
    return d


def _fluid_without_rho_c():
    d = chip()
    del d["materials"]["water"]["volumetric_heat_capacity"]
    return d


def _no_fluid():
    d = chip()
    del d["materials"]["water"]["dynamic_viscosity"]
    return d


def _no_inlet_temperature():
    d = chip()
    entry(d)["prescribed_temperature"] = {"right": "300 K"}      # an anchor, but not at the inlet
    return d


def _no_velocity():
    d = chip()
    entry(d)["flow"]["traction"]["left"] = ["0 Pa", "0 Pa"]
    del entry(d)["flow"]["prescribed_velocity"]
    return d


def _transient():
    d = chip()
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    return d


@pytest.mark.parametrize("make, path, words", [
    (_solid_without_k, "materials.silicon", "thermal_conductivity"),
    (_fluid_without_rho_c, "materials.water.volumetric_heat_capacity", "needs volumetric_heat_capacity"),
    (_no_fluid, "materials", "needs a fluid region"),
    (_no_inlet_temperature, "physics.cooling.prescribed_temperature", "has no prescribed_temperature"),
    (_no_velocity, "physics.cooling.flow.prescribed_velocity", "needs prescribed_velocity"),
    (_transient, "study", "supports only"),
    (lambda: with_entry(chip(), element_order=3), "physics.cooling.element_order", ""),
    (lambda: with_entry(chip(), stabilization="streamline"), "physics.cooling.stabilization", "")])
def test_r_refusals_name_the_kinds_path_before_anything_runs(client, make, path, words):
    got = _check(client, make())
    assert got["ok"] is False, got
    assert str(got["path"]).startswith(path), got
    assert words in got["detail"], got
    reply = client.post("/api/physics2d/run", json={"doc": make()})
    assert reply.status_code == 400 and words in reply.json()["detail"]


def test_r_a_refusals_path_names_a_tree_row():
    doc = chip()
    paths = ["materials.silicon.thermal_conductivity", "physics.cooling.prescribed_temperature",
             "physics.cooling.flow.prescribed_velocity", "physics.cooling.flow.traction.right",
             "physics.cooling.heat_source_density.chip", "mesh.element_size", "physics.cooling.flow"]
    assert page({"action": "paths", "doc": doc, "paths": paths}) == [
        "materials.silicon", "heat.bottom", "flow.bottom", "flow.right", "source.chip", "element_size", "flow_model"]
    rows = [r[0] for r in page({"action": "rows", "doc": doc})]
    assert set(page({"action": "paths", "doc": doc, "paths": paths})) <= set(rows)


# --------------------------------------------------------------------------- L

def test_l_the_mesh_bound_refuses_before_solving(client):
    doc = chip()
    doc["mesh"]["element_size"] = "0.08 mm"
    checked = _check(client, doc)
    assert checked["ok"] is True and checked["estimated_triangles"] > physics2d_conjugate.MAX_TRIANGLES
    status, record, seconds = route(client, doc)
    assert status["status"] == "failed" and record is None
    assert status["error"]["code"] == "E-MESH-COUNT" and status["error"]["path"] == "mesh.element_size"
    assert "Studio's 2D page solves at most 20000" in status["error"]["detail"]
    assert "triangles" not in status or status["triangles"] is None
    print(f"L bound refused in {seconds:.1f} s")
    assert seconds < 20.0


def test_l_the_estimate_is_given_before_the_run(client):
    got = _check(client, chip())
    assert got["ok"] is True and got["adapter"] == "conjugate2d"
    assert got["estimated_triangles"] == round(4 * 20e-3 * 3e-3 / 0.25e-3 ** 2)
    assert got["estimated_seconds"] > 0


# --------------------------------------------------------------------------- A (the shell's busy refusal, Cancel)

def test_a_a_second_run_is_refused_while_one_runs_and_cancel_keeps_nothing(client):
    reply = client.post("/api/physics2d/run", json={"doc": chip()})
    run_id = reply.json()["run"]
    busy = client.post("/api/physics2d/run", json={"doc": chip()})
    assert busy.status_code == 429
    start = time.monotonic()
    cancelled = client.post(f"/api/physics2d/runs/{run_id}/cancel").json()
    assert cancelled["status"] in ("cancelled", "done")
    if cancelled["status"] == "cancelled":
        assert cancelled["alive"] is False and time.monotonic() - start < 5.0
        assert client.get(f"/api/physics2d/runs/{run_id}/record").status_code == 409


# --------------------------------------------------------------------------- K (setters)

def test_k_every_unit_the_setters_accept_is_the_readers():
    units = page({"action": "units"})
    base = chip()

    def mat(d, key, value, name="water"):
        d["materials"][name][key] = value

    put = {"conductivity": lambda d, u: mat(d, "thermal_conductivity", f"150 {u}", "silicon"),
           "heat_capacity": lambda d, u: mat(d, "volumetric_heat_capacity", f"4.18e6 {u}"),
           "viscosity": lambda d, u: mat(d, "dynamic_viscosity", f"1e-3 {u}"),
           "density": lambda d, u: mat(d, "mass_density", f"1 {u}"),
           "velocity": lambda d, u: entry(d)["flow"]["prescribed_velocity"].update({"left": [f"5 {u}", f"0 {u}"]}),
           "stress": lambda d, u: entry(d)["flow"]["traction"].update({"right": [f"0 {u}", f"0 {u}"]}),
           "temperature": lambda d, u: entry(d)["prescribed_temperature"].update({"left": f"300 {u}"}),
           "heat_flux": lambda d, u: entry(d).update({"inward_heat_flux": {"top": f"10 {u}"}}),
           "film": lambda d, u: entry(d).update({"convection": {"top": {"heat_transfer_coefficient": f"10 {u}",
                                                                        "ambient_temperature": "300 K"}}}),
           "source": lambda d, u: entry(d).update({"heat_source_density": {"chip": f"1e7 {u}"}}),
           "length": lambda d, u: d["mesh"].update({"element_size": f"{2.5e-4 / float(registry._UNITS[u].factor):.15g} {u}"})}
    assert set(units) == set(put)
    for kind, spellings in units.items():
        for u in spellings:
            d = copy.deepcopy(base)
            put[kind](d, u)
            Document.from_dict(d).validate()


def test_k_the_setters_write_documents_the_reader_accepts():
    ops = [["setMaterial", "water", {"thermal_conductivity": "0.61 W/(m K)", "dynamic_viscosity": "1e-3 Pa s",
                                     "mass_density": "998 kg/m^3", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}],
           ["setMaterial", "silicon", {"thermal_conductivity": "148 W/(m K)"}],
           ["setFlowBoundary", "left", {"condition": "velocity", "value": ["4 mm/s", "0 m/s"]}],
           ["setHeatBoundary", "top", {"condition": "convection", "h": "20 W/(m^2 K)", "ambient": "295 K"}],
           ["setHeatBoundary", "bottom", {"condition": "flux", "value": "-50 W/m^2"}],
           ["setSource", "chip", "2e7 W/m^3"], ["setFlowModel", "flow.stokes2d"], ["setElementOrder", 1],
           ["setStabilization", "none"], ["setElementSize", "0.3 mm"]]
    got = page({"action": "edit", "doc": chip(), "ops": ops})
    d = got["doc"]
    Document.from_dict(d).validate()
    e = entry(d)
    assert e["convection"] == {"top": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "295 K"}}
    assert e["inward_heat_flux"] == {"bottom": "-50 W/m^2"} and e["heat_source_density"] == {"chip": "2e7 W/m^3"}
    assert e["flow"]["model"] == "flow.stokes2d" and e["element_order"] == 1 and e["stabilization"] == "none"
    assert d["materials"]["silicon"]["thermal_conductivity"] == "148 W/(m K)"


@pytest.mark.parametrize("ops, words", [
    ([["setMaterial", "silicon", {"thermal_conductivity": "150 W/mK"}]], "W/mK is not a unit of the thermal conductivity"),
    ([["setMaterial", "silicon", {"thermal_conductivity": "0 W/(m K)"}]], "The thermal conductivity must be above 0."),
    ([["setMaterial", "water", {"thermal_conductivity": "0.6 W/(m K)", "dynamic_viscosity": "1e-3 Pa s",
                                "mass_density": "1000 kg/m^3", "volumetric_heat_capacity": ""}]], "volumetric heat capacity"),
    ([["setMaterial", "water", {"thermal_conductivity": "0.6 W/(m K)", "dynamic_viscosity": "1e-3 Pa s",
                                "mass_density": "", "volumetric_heat_capacity": "4e6 J/(m^3 K)"}]], "mass density"),
    ([["setFlowBoundary", "interface", {"condition": "free"}]], "interface is the fluid–solid wall"),
    ([["setFlowBoundary", "left", {"condition": "velocity", "value": ["1 m/s"]}]], "The velocity has two components."),
    ([["setHeatBoundary", "top", {"condition": "temperature", "value": "27 C"}]], "C is not a unit of the temperature"),
    ([["setHeatBoundary", "top", {"condition": "radiation"}]], "a temperature, an inward flux, convection or insulated"),
    ([["setElementOrder", 3]], "The element order is 1 or 2."),
    ([["setStabilization", "gls"]], "The stabilization is none or supg."),
    ([["setFlowModel", "flow.darcy2d"]], "The flow model is flow.navier_stokes2d or flow.stokes2d.")])
def test_k_the_setters_refuse_in_named_words(ops, words):
    got = page({"action": "edit", "doc": chip(), "ops": ops})
    assert words in got["error"], got


def test_k_the_last_prescribed_velocity_stays():
    doc = chip()
    flow = entry(doc)["flow"]
    flow["prescribed_velocity"] = {"left": flow["prescribed_velocity"]["left"]}
    for ops in ([["setFlowBoundary", "left", {"condition": "free"}]],
                [["setFlowBoundary", "left", {"condition": "traction", "value": ["0 Pa", "0 Pa"]}]]):
        assert "Name at least one boundary with a prescribed velocity" in page({"action": "edit", "doc": doc,
                                                                                 "ops": ops})["error"]


# --------------------------------------------------------------------------- the session

def test_a_session_keeps_a_conjugate_run(client):
    doc, _status, record, _ = routed(client, "chip")
    text = page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]


def test_the_velocity_fields_say_a_solid_carries_no_flow(client):
    _doc, _status, record, _ = routed(client, "chip")
    notes = {f["name"]: f.get("note") for f in record["fields"]}
    for name in ("speed", "velocity_x", "velocity_y"):
        assert notes[name] == physics2d_conjugate.SOLID_NOTE
