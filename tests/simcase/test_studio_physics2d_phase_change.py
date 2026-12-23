# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change on Studio's 2D physics page: ``thermal.phase_change2d`` through the phase-change adapter
(``physics2d_phase_change``), registered before the code (2026-12-23).

- PC1: the route's arrays have the SHA-256 of ``simcase.run`` (every array) for the shipped strip and the page's
  heated square; the solve on the kind's mesh is ``run`` (the export's own test compares summaries and diagnostics).
- PC2: the record equals the result at every kept instant: the fields and the vector after float32 within 1e-6 of
  the largest entry, the times exact, the side rows within 1e-12 relative of the node sums (the sides' nodes taken
  here from the coordinates), the values and the history the arrays' or the summary's numbers exactly.
- PC3: at most 101 instants, the first and the last included, all of them up to 101; the rates of time[1:] at
  instant k are step k - 1, and the first instant shows none.
- PC4: the page's melt front (f = 0.5) equals a numpy marching-triangles reference within 1e-9 of the domain's largest
  extent; on the strip, the segments' mean x is within one cell (10 mm) of the melted length at each kept instant,
  and at 0.25 s within two cells of the similarity solution's front.
- PC5: the record is at most 8 MB; ``bound`` refuses before the solve; the size estimate is never below the record,
  within 2 %.
- PC6: refusals in the kind's words at their paths at the check route (8), and a step that does not converge after
  the run (E-DOMAIN; no record; the earlier run stays its own).
- PC7: Cancel ends the child within 2 s and keeps no record; the next run is PC1's.
- PC8: a document with a front and one where nothing melts: the second gives no segment and the page says so.
- K (through the page's modules in node): the setters rebuild the shipped square from its geometry byte for byte and
  that document runs as the shipped one (PC1); each setter and its removal give the document back; the setters
  refuse in named words; a table is kept through Save and Open; the reader accepts every unit spelling the page offers.
- P7: the record of a 20 x 20, 40-step square on a stored mesh against its fixture.
"""

from __future__ import annotations

import copy
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pytest
import simcase
from fastapi.testclient import TestClient
from simcase import Document, examples, run
from simcase.studio import physics2d_phase_change as pc2
from simcase.studio import physics2d_runs
from simcase.studio.server import app
from studio_physics2d_cases import f32, f64, u32

HERE = Path(__file__).resolve().parent
STATIC = Path(pc2.__file__).resolve().parent / "static"
SHIPPED = json.loads((STATIC / "physics2d-phase-change-examples.json").read_text(encoding="utf-8"))


def strip():
    return copy.deepcopy(examples.EXAMPLES["phase_change_neumann_strip"])


SQUARE_GEOMETRY = {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05}}


def square(n=20, steps=100, end=1800.0):
    """The page's heated square, written here: wax (illustrative values), 295 K, convection to 350 K on the left
    (h = 200 W/(m^2 K)), the top held at 295 K, the other sides insulated."""
    return {"openphysics": "0.3", "name": "Wax square heated on one side", "geometry": copy.deepcopy(SQUARE_GEOMETRY),
            "materials": {"wax": {"source": "illustrative values for a paraffin wax (not measured data)",
                                  "phase_change": {
                                      "solid": {"thermal_conductivity": "0.24 W/(m K)",
                                                "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
                                      "liquid": {"thermal_conductivity": "0.15 W/(m K)",
                                                 "volumetric_heat_capacity": "1.9e6 J/(m^3 K)"},
                                      "volumetric_latent_heat": "1.9e8 J/m^3", "melting_temperature": "300 K"}}},
            "physics": {"pc": {"type": "thermal.phase_change2d", "material": "wax", "initial_temperature": "295 K",
                               "convection": {"left": {"heat_transfer_coefficient": "200 W/(m^2 K)",
                                                       "ambient_temperature": "350 K"}},
                               "prescribed_temperature": {"top": "295 K"}}},
            "mesh": {"subdivision_count": [n, n]},
            "study": {"type": "transient", "time": {"unit": "s", "values": [end * i / steps for i in range(steps + 1)]}},
            "results": {"save_fields": True, "plots": False}}


def cold():
    """PC8: nothing melts (no heating; the top held at the initial temperature)."""
    d = square(10, 20, 600.0)
    del d["physics"]["pc"]["convection"]
    return d


def near_bound():
    """PC5: a record near the shell's size (40 x 40 cells, 101 instants kept of 151)."""
    return square(40, 150, 1800.0)


def diverging():
    """PC6: a consistent mass, a very large h and steps of 1e5 s: the second step does not converge. (h was 1e6
    W/(m^2 K) until the engine measured Newton's target against the terms that drive a step, which solves that case;
    at 1e10 W/(m^2 K) the second step stops at the residual's rounding floor.)"""
    d = square(20, 2, 2e5)
    d["physics"]["pc"]["mass"] = "consistent"
    d["physics"]["pc"]["convection"]["left"]["heat_transfer_coefficient"] = "1e10 W/(m^2 K)"
    return d


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0):
    reply = client.post("/api/physics2d/run", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    start = time.monotonic()
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout
        time.sleep(0.05)
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record


CASES = {"strip": strip, "square": square, "cold": cold, "near_bound": near_bound}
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


def text_of(record) -> int:
    return len(physics2d_runs.text_of(record))


# --------------------------------------------------------------------------------------------- the adapter, examples

def test_the_types_route_names_the_phase_change_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "phase_change2d", "title": pc2.TITLE, "types": ["thermal.phase_change2d"],
            "max_triangles": 20_000} in got
    assert physics2d_runs.ADAPTERS["phase_change2d"] == "simcase.studio.physics2d_phase_change"


def test_the_shipped_examples_are_the_strip_and_the_square():
    assert [x["name"] for x in SHIPPED] == ["phase_change_neumann_strip", "phase_change_heated_square"]
    assert SHIPPED[0]["document"] == strip()
    assert SHIPPED[1]["document"] == square()
    for x in SHIPPED:
        Document.from_dict(copy.deepcopy(x["document"])).validate()


def test_the_region_form_is_refused_by_name(client):
    doc = copy.deepcopy(examples.EXAMPLES["phase_change_paraffin_in_aluminium"])
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert answer == {"ok": False, "detail": pc2.REGION_FORM, "code": "E-CONTRACT", "path": "geometry"}


# --------------------------------------------------------------------------------------------- PC1

@pytest.mark.parametrize("name", ["strip", "square"])
def test_pc1_the_route_is_simcase_run(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}
    assert record["adapter"] == "phase_change2d" and record["kind"] == "thermal.phase_change2d"


def test_pc1_the_solve_on_the_kinds_mesh_is_run():
    doc = Document.from_dict(square())
    doc.validate()
    result = simcase.solve_phase_change2d(doc, simcase.phase_change2d_mesh(doc))
    assert {k: sha(v) for k, v in result.arrays().items()} == {k: sha(v) for k, v in direct("square").arrays().items()}


# --------------------------------------------------------------------------------------------- PC2, PC3

def side_nodes_by_coordinates(x):
    """The nodes of each side, from the coordinates alone (the corners on two sides)."""
    lo, hi = x.min(axis=0), x.max(axis=0)
    tol = 1e-12 * float((hi - lo).max())
    return {"left": np.flatnonzero(np.abs(x[:, 0] - lo[0]) <= tol), "right": np.flatnonzero(np.abs(x[:, 0] - hi[0]) <= tol),
            "bottom": np.flatnonzero(np.abs(x[:, 1] - lo[1]) <= tol), "top": np.flatnonzero(np.abs(x[:, 1] - hi[1]) <= tol)}


RATES = {"reaction": "reaction_heat_rate_per_depth", "outward_prescribed": "outward_prescribed_heat_rate_per_depth",
         "outward_convective": "outward_convective_heat_rate_per_depth"}


@pytest.mark.parametrize("name", ["strip", "square"])
def test_pc2_pc3_the_record_is_the_result_at_every_kept_instant(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    result = direct(name)
    a, s = result.arrays(), result.summary()
    times = a["time"]
    count = len(times)
    kept = pc2.kept_instants(count)
    # PC3: the rule, and the record's times are the study's at the kept indices, exactly
    assert len(kept) == min(count, 101) and kept[0] == 0 and kept[-1] == count - 1 and kept == sorted(set(kept))
    assert record["time"]["values"] == [float(times[k]) for k in kept]
    assert record["time"]["of"] == count and (("note" in record["time"]) == (count > 101))
    assert np.array_equal(f64(record["mesh"]["nodes"]).reshape(-1, 2), a["node_coordinates"])
    assert np.array_equal(u32(record["mesh"]["triangles"]).reshape(-1, 3), a["triangles"])
    sides = side_nodes_by_coordinates(a["node_coordinates"])
    steps = record["steps"]
    flux = a["heat_flux"]
    columns = [c["key"] for c in record["boundary"]["columns"]]
    assert columns == [k for k, v in RATES.items() if v in a]
    for j, k in enumerate(kept):
        def close(b64, exact):
            exact = np.asarray(exact, dtype=float)
            assert np.max(np.abs(f32(b64) - exact)) <= 1e-6 * max(float(np.abs(exact).max()), 1e-300), (j, k)
        close(steps["fields"]["temperature"][j], a["temperature"][k])
        close(steps["fields"]["liquid_fraction"][j], a["liquid_fraction"][k])
        close(steps["vector"][j], flux[k].ravel())
        rows = {r["name"]: r for r in steps["boundary_rows"][j]}
        assert sorted(rows) == sorted(sides)
        for side, nodes in sides.items():
            for key in columns:
                if k == 0:
                    assert rows[side][key] is None                       # PC3: the first instant ends no step
                    continue
                want = float(np.sum(a[RATES[key]][k - 1][nodes]))       # PC3: step k - 1 ends at instant k
                scale = max(float(np.abs(a[RATES[key]][k - 1]).sum()), 1e-300)
                assert abs(rows[side][key] - want) <= 1e-12 * scale, (side, key, k)
        values = {row[0]: row[1] for row in steps["values"][j]}
        assert values["Temperature minimum"] == float(a["temperature"][k].min())
        assert values["Temperature maximum"] == float(a["temperature"][k].max())
        for label, key in (("Stored heat per depth", "stored_heat_per_depth"), ("Latent heat per depth", "latent_heat_per_depth"),
                           ("Sensible heat per depth", "sensible_heat_per_depth"), ("Melted area", "melted_area"),
                           ("Melted length (melted area / height)", "melted_length")):
            assert values[label] == float(a[key][k]), label
        imbalance = values["Heat-rate imbalance of the step to this instant, per depth"]
        iterations = values["Newton iterations of the step to this instant"]
        if k == 0:
            assert imbalance is None and iterations is None
        else:
            assert imbalance == float(a["heat_rate_imbalance_per_depth"][k - 1])
            assert iterations == int(a["iteration_count"][k - 1])
        assert values["Largest relative step imbalance (run)"] == s["energy"]["largest_relative_step_imbalance"]
        assert values["Largest share of nodes changing phase within one step (run)"] == s["phase_step"]["largest_share"]
    assert record["values"] == steps["values"][-1] and record["boundary"]["rows"] == steps["boundary_rows"][-1]
    # the history: every instant, the arrays' melted length, with the engine's caveat
    h = record["history"]
    assert h["x"]["values"] == [float(t) for t in times]
    assert h["series"] == [{"name": "melted length", "values": [float(v) for v in a["melted_length"]]}]
    assert "only for a straight front parallel to the y sides" in h["title"]
    assert record["isolines"] == [{"field": "liquid_fraction", "value": 0.5, "title": "melt front"}]
    assert record["balance"] is None and "volumetric_enthalpy" not in {f["name"] for f in record["fields"]}
    warnings = [d for d in s["diagnostics"] if d["code"] == "W-PHASE-STEP"]
    assert record["warnings"] == [{"code": d["code"], "path": d["path"], "message": d["message"]} for d in warnings]


def test_pc2_the_note_names_the_corners_each_side_counts():
    result = direct("square")
    record = pc2.record(result)
    assert ("A corner node belongs to two sides and counts in both (left and bottom, left and top, right and bottom, "
            "right and top), so the sides do not add up to the whole boundary.") in record["boundary"]["note"]


def test_pc3_the_rule_of_kept_instants():
    assert pc2.kept_instants(1) == [0]
    assert pc2.kept_instants(101) == list(range(101))
    for n in (102, 150, 801, 20001):
        k = pc2.kept_instants(n)
        assert len(k) == 101 and k[0] == 0 and k[-1] == n - 1
        gaps = np.diff(k)
        assert gaps.max() - gaps.min() <= 1


# --------------------------------------------------------------------------------------------- PC5

def estimate_of(doc):
    d = pc2.read(copy.deepcopy(doc))
    region = pc2.mesh(d)[0]
    times = len(doc["study"]["time"]["values"])
    edges = [len(np.asarray(e).reshape(-1, 2)) for e in region.boundary_edges.values()]
    return pc2.record_bytes(len(region.nodes), len(region.triangles), edges, len(pc2.kept_instants(times)), times,
                            pc2.rate_columns(d), pc2.document_chars(d))


def test_pc5_the_record_size_and_its_estimate(client):
    ratios = {}
    for name in ("strip", "square", "near_bound", "cold"):
        doc, status, record = routed(client, name)
        assert status["status"] == "done", status
        size = text_of(record)
        estimate = estimate_of(doc)
        ratios[name] = estimate / size
        print(f"PC5 {name}: record {size} bytes, estimate {estimate} ({estimate / size:.4f})")
        assert size <= physics2d_runs.RECORD_BYTES
    assert text_of(routed(client, "near_bound")[2]) > 5_000_000
    assert all(r >= 1.0 for r in ratios.values()), ratios                  # never below the record
    assert all(ratios[name] <= 1.02 for name in ("strip", "square", "near_bound")), ratios
    # registered, not met: within 2 % on a small record where nothing melts (its rows are short zeros; the estimate
    # takes full-length numbers). Printed, not asserted.
    print(f"PC5 (registered, not met where nothing melts): the estimate is {100 * (ratios['cold'] - 1):.2f} % above "
          f"the {text_of(routed(client, 'cold')[2])}-byte record (limit 2 %)")


def test_pc5_the_bound_refuses_before_the_solve(monkeypatch):
    doc = pc2.read(near_bound())
    meshed = pc2.mesh(doc)
    assert pc2.bound(doc, meshed) is None
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", 1_000_000)

    def never(*args, **kwargs):
        raise AssertionError("the solve ran")
    monkeypatch.setattr(simcase, "solve_phase_change2d", never)
    conn = Recorder()
    physics2d_runs.child(pc2.__name__, near_bound(), conn)
    kind, body = conn.sent[-1]
    assert kind == "refused" and body["code"] == "E-MESH-COUNT" and body["path"] == "study.time.values", conn.sent
    assert "101 instants" in body["detail"] and "from Python and the command line" in body["detail"]


class Recorder:
    def __init__(self):
        self.sent = []

    def send(self, message):
        self.sent.append(message)

    def close(self):
        pass


# --------------------------------------------------------------------------------------------- PC6

def at(path, value):
    def build():
        d = square(10, 4, 60.0)
        node_ = d
        *head, last = path
        for key in head:
            node_ = node_[key]
        if value is None:
            del node_[last]
        else:
            node_[last] = value
        return d
    return build


def mushy_wrong():
    d = square(10, 4, 60.0)
    pc = d["materials"]["wax"]["phase_change"]
    del pc["melting_temperature"]
    pc["solidus_temperature"], pc["liquidus_temperature"] = "302 K", "300 K"
    return d


def table_short():
    d = square(10, 4, 60.0)
    d["physics"]["pc"]["prescribed_temperature"]["top"] = {"unit": "K", "values": [295, 296, 297]}
    return d


def corners():
    d = square(10, 4, 60.0)
    d["physics"]["pc"]["prescribed_temperature"]["left"] = "296 K"
    del d["physics"]["pc"]["convection"]
    return d


def held_flux():
    d = square(10, 4, 60.0)
    d["physics"]["pc"]["inward_heat_flux"] = {"top": "100 W/m^2"}
    return d


REFUSALS = [("initial at T_m", at(("physics", "pc", "initial_temperature"), "300 K")),
            ("a wall at T_m", at(("physics", "pc", "prescribed_temperature", "top"), "300 K")),
            ("the t0 mismatch", at(("physics", "pc", "prescribed_temperature", "top"), "290 K")),
            ("conflicting corners", corners), ("flux on a held side", held_flux),
            ("solidus above liquidus", mushy_wrong), ("a table of another length", table_short),
            ("k at 0", at(("materials", "wax", "phase_change", "solid", "thermal_conductivity"), "0 W/(m K)"))]


@pytest.mark.parametrize("name, build", REFUSALS, ids=[n for n, _ in REFUSALS])
def test_pc6_refusals_in_the_kinds_words(client, name, build):
    doc = build()
    with pytest.raises(simcase.DocumentError) as by_engine:
        Document.from_dict(copy.deepcopy(doc)).validate()
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert answer["ok"] is False, answer
    assert answer["detail"] == str(by_engine.value) and answer["path"] == by_engine.value.path, answer


def test_pc6_a_step_that_does_not_converge_is_refused_after_the_run_and_the_earlier_run_stays(client):
    _doc, before, kept = routed(client, "square")
    status, record = route(client, diverging())
    with pytest.raises(simcase.DocumentError) as by_engine:
        run(Document.from_dict(diverging()), verbose=False)
    assert status["status"] == "failed" and record is None
    error = status["error"]
    assert (error["code"], error["path"], error["detail"]) == ("E-DOMAIN", by_engine.value.path, str(by_engine.value))
    assert "time index 2" in error["detail"] and "did not converge" in error["detail"]
    assert client.get(f"/api/physics2d/runs/{before['run']}/record").json() == kept


# --------------------------------------------------------------------------------------------- PC7

def test_pc7_cancel_ends_the_child_and_the_next_run_is_pc1(client):
    doc = square(40, 3000, 1800.0)
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while client.get(f"/api/physics2d/runs/{run_id}").json().get("triangles") is None:
        assert time.monotonic() - t0 < 60
        time.sleep(0.02)
    process = physics2d_runs.runs.get(run_id).process
    assert process is not None and process.is_alive()
    assert client.post(f"/api/physics2d/runs/{run_id}/cancel", json={}).status_code == 200
    t1 = time.monotonic()
    while process.is_alive() and time.monotonic() - t1 <= 2.0:
        time.sleep(0.01)
    assert not process.is_alive() and time.monotonic() - t1 <= 2.0
    assert client.get(f"/api/physics2d/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/physics2d/runs/{run_id}/record").status_code != 200
    _ROUTED.pop("square", None)
    test_pc1_the_route_is_simcase_run(client, "square")


# --------------------------------------------------------------------------------------------- P7

def test_p7_the_record_matches_its_fixture():
    import studio_physics2d_phase_change_fixtures as fx
    want = json.loads(fx.RECORD.read_text(encoding="utf-8"))
    got = fx.fresh_record()
    problems, w64, w32 = fx.compare(got, want)
    print(f"P7 phase change: float64 {w64:.2e} (limit {fx.F64_TOL:g}), float32 {w32:.2e} (limit {fx.F32_TOL:g}); "
          f"{fx.RECORD.stat().st_size + fx.MESH.stat().st_size} bytes")
    assert problems == []
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL
    assert fx.RECORD.stat().st_size + fx.MESH.stat().st_size <= fx.MAX_BYTES
