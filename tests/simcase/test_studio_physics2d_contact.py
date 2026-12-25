# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page, the contact adapter (``physics2d_contact`` and its page module): ``mechanics.contact2d``.

Pre-registered (2026-12-23, before implementation; thresholds never loosened), with the approval's three additions:
(1) the force rows and the profile give the depth unit once and clearly, and the profile's largest pressure equals
the row's; (2) a slave that is not one chain gives one curve per chain (toy record: studio_physics2d_contact_profile.cjs;
here the chain walk itself); (3) the node-step bound on the fixed kind for all four routes (waiting for the fixed kind).

Cases: the frictionless example (at 0.25 mm), the sliding example coarsened (0.5 mm, 4 steps: large sliding with
friction), one edited document (dual multipliers, another load path of 5 steps, small sliding with friction); the
shipped sliding example in full in one test listed as slow.

- A: the adapter runs through the server shell unchanged; the types route names it.
- N1: the record's ``result_sha256`` is the SHA-256 of every array of ``simcase.run(doc).fields``.
- N2: every row, value, balance and profile number is the summary's or the fields' own at every kept step.
- N3: the page shows them to six digits.
- S9, W, R, K, U as registered; the late answers (T5, T6) in studio_physics2d_contact_late.cjs.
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

from simcase import Document, DocumentError, run  # noqa: E402
from simcase.studio import app, physics2d_contact as A, physics2d_runs  # noqa: E402

RUNNER = HERE / "studio_physics2d_contact_runner.mjs"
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


def frictionless() -> dict:
    d = example("contact_cylinder_on_block")
    d["mesh"]["element_size"] = "0.25 mm"
    return d


def coarse_sliding(steps=4) -> dict:
    d = example("sliding_cylinder_on_block")
    d["mesh"]["element_size"] = "0.5 mm"
    rows = entry(d)["load_path"]["translation"]["top"]
    entry(d)["load_path"]["translation"]["top"] = [rows[round(i * (len(rows) - 1) / (steps - 1))] for i in range(steps)]
    return d


def edited() -> dict:
    d = coarse_sliding(5)
    e = entry(d)
    e["sliding"], e["multipliers"] = "small", "dual"
    e["load_path"]["translation"]["top"] = [["0 mm", "-0.004 mm"], ["0.02 mm", "-0.008 mm"], ["0.04 mm", "-0.01 mm"],
                                            ["0.06 mm", "-0.01 mm"], ["0.08 mm", "-0.01 mm"]]
    e["load_path"]["load_factor"] = {"values": [0.6, 0.8, 1, 1, 1]}
    return d


CASES = {"frictionless": frictionless, "shipped_frictionless": lambda: example("contact_cylinder_on_block"),
         "sliding": coarse_sliding, "edited": edited}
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


def arr(b64, dtype):
    return np.frombuffer(base64.b64decode(b64), dtype=dtype)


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


def kept_steps(record) -> list[int]:
    return [p["index"] - 1 for p in record["path"]["points"]] if "path" in record else [0]


def at_step(record, j):
    """The record's own top-level arrays and rows at kept step j (the shell's atInstant, in Python)."""
    if "path" not in record:
        return record
    s = record["steps"]
    out = dict(record, boundary=dict(record["boundary"], rows=s["boundary_rows"][j]), values=s["values"][j],
               balance=s["balance"][j], fields=[dict(f, values=s["fields"][f["name"]][j]) if f["name"] in s["fields"]
                                                else f for f in record["fields"]],
               deformation=dict(record["deformation"], values=s["deformation"][j]),
               contact=dict(record["contact"], pairs=[dict(p, values=s["contact"][j][i])
                                                       for i, p in enumerate(record["contact"]["pairs"])]))
    return out


# --------------------------------------------------------------------------- A

def test_the_types_route_names_the_contact_adapter(client):
    got = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "contact2d", "title": A.TITLE, "types": list(A.TYPES), "max_triangles": A.MAX_TRIANGLES} in got
    assert physics2d_runs.ADAPTERS["contact2d"] == "simcase.studio.physics2d_contact"


def test_the_shipped_examples_are_the_example_files():
    shipped = json.loads((STATIC / "physics2d-contact-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["contact_cylinder_on_block", "sliding_cylinder_on_block"]
    for x in shipped:
        assert x["document"] == example(x["name"])


def test_the_check_route_reads_a_contact_document(client):
    reply = client.post("/api/physics2d/check", json={"doc": coarse_sliding()}).json()
    assert reply["ok"] is True and reply["adapter"] == "contact2d", reply
    assert reply["estimated_seconds"] > 0 and reply["estimated_triangles"] > 0


# --------------------------------------------------------------------------- N1, N2, N3

@pytest.mark.parametrize("name", list(CASES))
def test_n1_the_route_solves_what_simcase_run_solves(client, name):
    _doc, status, record, _seconds = routed(client, name)
    assert status["status"] == "done", status
    fields = direct(name).fields
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(fields.items())}


@pytest.mark.parametrize("name", list(CASES))
def test_n2_every_row_value_balance_and_profile_is_the_kinds_own_at_every_step(client, name):
    _doc, _status, record, _ = routed(client, name)
    r = direct(name)
    s, a = r.summary(), r.fields
    path = "load_factor" in a
    steps = kept_steps(record)
    if path:
        assert record["path"]["of"] == len(s["steps"])
        for p, k in zip(record["path"]["points"], steps):
            assert p["load_factor"] == s["steps"][k]["load_factor"]["value"]
            assert p["translations"] == {q: t["values"] for q, t in s["steps"][k]["translation"].items()}
    else:
        assert "path" not in record and "steps" not in record
    ids = np.asarray(a["contact_node_ids"])
    for j, k in enumerate(steps):
        rec = at_step(record, j)
        rows = {row["name"]: row for row in rec["boundary"]["rows"]}
        for pair, block in s["steps"][k]["contact"].items():
            row = rows[pair]
            assert [row["fx"], row["fy"]] == block["force_per_depth"]["values"]
            assert row["width"] == block["contact_width"]["value"]
            assert row["pressure"] == block["maximum_contact_pressure"]["value"]
            assert row["active"] == block["active_nodes"] and row["unpaired"] == block["unpaired_slave_nodes"]
            if "stick_nodes" in block:
                assert (row["stick"], row["slip"]) == (block["stick_nodes"], block["slip_nodes"])
        reaction = np.asarray(a["reaction_force_per_depth"])[k] if path else np.asarray(a["reaction_force_per_depth"])
        for tag in entry(CASES[name]())["prescribed_displacement"]:
            on = np.unique(np.asarray(r.mesh.boundary[tag]))
            assert [rows[tag]["fx"], rows[tag]["fy"]] == [float(v) for v in reaction[on].sum(axis=0)]
        # the profile: each pair's values are the kind's fields at the step, in surface order (float64)
        pick = (lambda key: np.asarray(a[key])[k]) if path else (lambda key: np.asarray(a[key]))
        for p in rec["contact"]["pairs"]:
            nodes = arr(p["nodes"], "<u4")
            index = np.array([int(np.flatnonzero(ids == v)[0]) for v in nodes])
            assert np.array_equal(arr(p["values"]["pressure"], "<f8"), pick("contact_pressure")[index])
            assert np.array_equal(arr(p["values"]["gap"], "<f8"), pick("gap")[index])
            assert np.array_equal(arr(p["values"]["state"], "u1"), pick("contact_state")[index])
            assert np.array_equal(arr(p["values"]["paired"], "u1"), pick("contact_paired")[index])
            if "tangential" in p["values"]:
                assert np.array_equal(arr(p["values"]["tangential"], "<f8"), pick("tangential_traction")[index])
            # addition 1: the profile's largest pressure is the row's
            assert float(arr(p["values"]["pressure"], "<f8").max(initial=0.0)) == rows[p["name"]]["pressure"]
        u = (np.asarray(a["displacement"])[k] if path else np.asarray(a["displacement"])).astype("<f4")
        assert np.array_equal(arr(rec["deformation"]["values"], "<f4"), u.reshape(-1))
        assert np.array_equal(arr(next(f for f in rec["fields"] if f["name"] == "displacement_y")["values"], "<f4"),
                              u[:, 1])
    b = s["balance"]
    assert record["balance"] == {"what": "force", "unit": "N/m", "applied": b["applied_force_per_depth"]["values"],
                                 "reaction": b["reaction_force_per_depth"]["values"],
                                 "imbalance": b["force_imbalance_per_depth"]["values"]}
    if path:
        assert record["steps"]["balance"][:-1] == [None] * (len(steps) - 1)        # given at the last step only
    last = {f["name"]: f for f in record["fields"]}
    assert np.array_equal(arr(last["von_mises_stress"]["values"], "<f4"), np.asarray(a["von_mises_stress"], "<f4"))
    assert all(last[k].get("last_step_only") is (True if path else None) for k in
               ("von_mises_stress", "stress_xx", "stress_yy", "stress_xy"))
    values = dict((label, v) for label, v, _u in record["values"])
    assert values["Route"] == s["route"] and values["Complementarity residual"] == s["complementarity_residual"]
    assert values["Largest displacement"] == s["maximum_displacement"]["value"]


@pytest.mark.parametrize("name", list(CASES))
def test_n3_the_page_shows_the_records_numbers_to_six_digits(client, name):
    _doc, _status, record, _ = routed(client, name)
    j = len(kept_steps(record)) - 1
    got = page({"action": "tables", "record": record, **({"instant": j} if "path" in record else {})})
    rows = record["boundary"]["rows"]
    keys = [c["key"] for c in record["boundary"]["columns"]]
    for row, shown in zip(rows, got["boundary"]["rows"]):
        assert shown[0] == row["name"]
        for key, cell in zip(keys, shown[1:]):
            v = row.get(key)
            assert cell == ("—" if v is None else v if isinstance(v, str) else _six(v)), (key, cell, v)
    # addition 1: the force columns give the depth unit once, in their heading, and the note says what N/m is
    assert "force per depth, x (N/m)" in got["boundary"]["head"]
    assert "N/m: newtons per metre of depth" in got["boundary"]["note"]
    b = record["balance"]
    v = lambda x: f"({', '.join(_six(c) for c in x)})"
    assert got["balance"] == f"applied {v(b['applied'])} N/m, reaction {v(b['reaction'])} N/m, imbalance {v(b['imbalance'])} N/m"
    for p in got["profiles"]:
        assert f"largest contact pressure {_six(p['maxPressure'])} Pa" in p["svg"]
        row = next(r for r in rows if r["name"] == p["name"])
        assert p["maxPressure"] == row["pressure"]


def test_n1_n2_the_shipped_sliding_example():
    """The shipped sliding example in full (8,353 nodes, 20 steps; over 30 s on each route): N1 and N2 as above. Its
    own client, so that it shares no fixture with the quick tests (it is listed among the slow tests)."""
    CASES["shipped_sliding"] = lambda: example("sliding_cylinder_on_block")
    with TestClient(app) as own:
        test_n1_the_route_solves_what_simcase_run_solves(own, "shipped_sliding")
        test_n2_every_row_value_balance_and_profile_is_the_kinds_own_at_every_step(own, "shipped_sliding")
        _doc, status, record, _ = routed(own, "shipped_sliding")
    assert record["path"]["of"] == 20 and len(record["path"]["points"]) == len(kept_steps(record))


def test_the_profile_runs_along_the_surface_not_by_node_id(client):
    _doc, _status, record, _ = routed(client, "frictionless")
    nodes = arr(record["contact"]["pairs"][0]["nodes"], "<u4")
    x = arr(record["mesh"]["nodes"], "<f8").reshape(-1, 2)[nodes, 0]
    assert np.all(np.diff(x) > 0)                         # the block's top, left to right
    assert not np.array_equal(nodes, np.sort(nodes))      # the kind's node-id order is not the surface's
    assert record["contact"]["pairs"][0]["chains"] == [len(nodes)]


def test_the_chain_walk_splits_a_surface_with_a_gap_and_closes_a_loop():
    xy = np.array([[2, 0], [0, 0], [1, 0], [6, 0], [5, 0], [0, 5], [1, 5], [1, 6], [0, 6]], dtype=float)
    nodes = np.array([0, 1, 2, 3, 4])
    edges = np.array([[1, 2], [2, 0], [4, 3]])
    assert [[int(nodes[i]) for i in c] for c in A.chains(edges, nodes, xy)] == [[1, 2, 0], [4, 3]]
    loop = np.array([5, 6, 7, 8])
    edges = np.array([[5, 6], [6, 7], [7, 8], [8, 5]])
    assert [[int(loop[i]) for i in c] for c in A.chains(edges, loop, xy)] == [[5, 6, 7, 8]]   # along the first edge


def test_s13_s14_the_slider_and_the_last_step_only_fields(client):
    _doc, _status, record, _ = routed(client, "sliding")
    first = page({"action": "tables", "record": record, "instant": 0})
    t = record["path"]["points"][0]["translations"]["top"]
    assert first["point"] == f"step 1 of 4: load factor 1; top moved ({_six(t[0] * 1e3)}, {_six(t[1] * 1e3)}) mm"
    bars = {b["name"]: b for b in first["bars"]}
    assert bars["von_mises_stress"]["absent"] and bars["von_mises_stress"]["absentNote"] == "σ_vM is given at the last step only"
    assert not bars["displacement_magnitude"]["absent"]
    assert first["balance"] == ""                            # the balance is the last step's
    last = page({"action": "tables", "record": record, "instant": 3})
    assert not {b["name"]: b for b in last["bars"]}["von_mises_stress"]["absent"]
    friction = {p["name"]: p for p in last["profiles"]}["top"]
    assert friction["friction"] and set(friction["counts"]) == {"open", "contact", "stick", "slip", "unpaired"}
    assert friction["legend"].startswith("top: open ")


# --------------------------------------------------------------------------- S9

@pytest.mark.parametrize("estimate, asked", [(31.0, True), (29.0, False)])
def test_s9_run_asks_above_30_s_only(estimate, asked):
    got = page({"action": "confirm", "doc": coarse_sliding(), "estimate": estimate})
    assert got["asked"] is asked and got["ran"] == (0 if asked else 1)


def test_s9_the_shipped_sliding_example_is_estimated_over_30_s():
    d = A.read(example("sliding_cylinder_on_block"))
    assert A.check_extra(d)["estimated_seconds"] > 30
    assert A.check_extra(A.read(example("contact_cylinder_on_block")))["estimated_seconds"] < 30


# --------------------------------------------------------------------------- W

def test_w_the_large_sliding_warning_marks_its_pair_row(client):
    d = coarse_sliding()
    entry(d)["sliding"] = "small"
    status, record, _ = route(client, d)
    assert status["status"] == "done", status
    w = [x for x in record["warnings"] if x["code"] == "W-CONTACT-LARGE-SLIDING"]
    assert len(w) == 1 and w[0]["path"] == "physics.slide.contact.top" and 'use sliding: "large"' in w[0]["message"]
    row = next(r for r in record["boundary"]["rows"] if r["name"] == "top")
    assert row["warnings"][0]["code"] == "W-CONTACT-LARGE-SLIDING"
    assert page({"action": "paths", "doc": d, "paths": [w[0]["path"]]}) == ["contact.top"]


# --------------------------------------------------------------------------- R

def test_r_the_kinds_refusals_at_the_check_route_and_their_rows(client):
    d = frictionless()
    d["mesh"]["element_size"] = "0.5 mm"
    entry(d)["contact"]["top"]["rigid_cylinder"]["center"] = ["0 mm", "49.9 mm"]
    status, record, _ = route(client, d)
    assert status["status"] == "failed" and record is None
    e = status["error"]
    assert e["code"] == "E-DOMAIN" and e["path"] == "physics.indent.contact.top.rigid_cylinder"
    assert "starts 0.0001 m inside the slave" in e["detail"]
    assert page({"action": "paths", "doc": d, "paths": [e["path"]]}) == ["contact.top"]


def test_r_a_load_path_that_does_not_settle_names_its_step(monkeypatch):
    """Forced in the process: no shipped or edited document was found that does not settle (registered, not met for a
    natural one). With the engine's iteration limit at 1 its words name no step, so neither do the page's; with an
    engine refusal that names step 3 (as the kind's own test raises one), the page names step 3 and step 2."""
    import galerkin.contact2d
    monkeypatch.setattr(galerkin.contact2d, "MAX_ITERATIONS", 1)
    doc = A.read(coarse_sliding())
    with pytest.raises(DocumentError) as caught:
        A.solve(doc, A.mesh(doc))
    e = caught.value
    assert e.code == "E-DOMAIN" and e.path == "physics.slide.contact" and "does not settle" in str(e)
    u = e.studio["unsettled"]
    assert u == {"step": None, "last": None, "of": 4, "sliding": "large"}
    assert page({"action": "unsettled", "unsettled": u}) == [
        "Did not settle at a step the kind does not name (4 steps).", "Next step: more load steps (a finer load path)."]

    def stuck(*args, **kwargs):
        raise galerkin.contact2d.ContactConvergenceError("step 3: the active set did not settle in 50 iterations", ())
    monkeypatch.setattr(galerkin.contact2d, "solve_large_sliding_frictional_contact_2d", stuck)
    with pytest.raises(DocumentError) as caught:
        A.solve(doc, A.mesh(doc))
    u = caught.value.studio["unsettled"]
    assert "does not settle at step 3" in str(caught.value)
    assert u == {"step": 3, "last": 2, "of": 4, "sliding": "large"}
    lines = page({"action": "unsettled", "unsettled": u})
    assert lines == ["Did not settle: step 3 of 4.", "Last settled: step 2.",
                     "Next step: more load steps before step 3 (a finer load path)."]
    small = page({"action": "unsettled", "unsettled": {"step": 3, "last": 2, "of": 5, "sliding": "small"}})
    assert small == ["Did not settle: step 3 of 5.", "Last settled: step 2.",
                     "Next step: more load steps before step 3 (a finer load path).",
                     "Or run it with sliding: large (the surfaces are paired again at each step)."]
    assert page({"action": "paths", "doc": coarse_sliding(), "paths": ["physics.slide.contact"]}) == ["contact.top"]


def test_r_the_node_step_bound_refuses_after_meshing_and_before_solving(client):
    d = example("sliding_cylinder_on_block")                 # 8,353 nodes × 25 rows > 200,000
    rows = entry(d)["load_path"]["translation"]["top"]
    entry(d)["load_path"]["translation"]["top"] = rows + rows[-1:] * 5
    status, record, seconds = route(client, d)
    assert status["status"] == "failed" and record is None, status
    e = status["error"]
    assert e["code"] == "E-MESH-COUNT" and e["path"] == "physics.slide.load_path"
    assert "8353 nodes × 25 steps = 208,825 node-steps; Studio's 2D page solves at most 200,000" in e["detail"]
    assert e["detail"].endswith("the document still runs in full from Python and the command line")
    assert seconds < 20                                       # refused before the solve (the solve takes over 30 s)


def test_r_the_record_bound_and_its_estimate(monkeypatch):
    doc = A.read(coarse_sliding())
    meshed = A.mesh(doc)
    from simcase.studio import physics2d_child as runs
    record = A.record(A.solve(doc, meshed))
    size = len(json.dumps(record))
    estimate = A.record_bytes(meshed[0].num_nodes, len(meshed[0].triangles), 33, 4)
    assert size <= estimate <= 3 * size, (size, estimate)
    monkeypatch.setattr(runs, "RECORD_BYTES", estimate - 1)
    refusal = A.bound(doc, meshed)
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "mesh.element_size"


# --------------------------------------------------------------------------- K

def _menus():
    from simcase.studio.server import quantity_menus
    return quantity_menus()["quantities"]


def _slot_quantity(path):
    """The quantity the kind's reader reads at a document path (its slots; a list's entries are the list's)."""
    import fnmatch

    from simcase.mechanics_contact2d import _slots
    for slot in _slots():
        if slot.get("kind") != "quantity":
            continue
        pattern = slot["pattern"].replace("{" + A.CONTACT + "}", "").removesuffix("[]")
        if fnmatch.fnmatchcase(path, pattern) and pattern.count(".") == path.count("."):
            return slot["quantity"]
        component = path.rsplit(".", 1)           # a slot with components (x, y) reads each of them
        if slot.get("components") and component[-1] in slot["components"] and fnmatch.fnmatchcase(component[0], pattern) \
                and pattern.count(".") == component[0].count("."):
            return slot["quantity"]
    return {"mesh.element_size": "element_size"}.get(path) or (
        path.rsplit(".", 1)[-1] if path.startswith("materials.") else None)


@pytest.mark.parametrize("make", [lambda: example("contact_cylinder_on_block"), lambda: example("sliding_cylinder_on_block")])
def test_k_every_field_names_the_readers_quantity_and_lists_its_menu(make):
    """Review fix: the forms kept their own unit lists. Each field names the quantity the reader reads at its path,
    and its label lists that quantity's menu from /api/quantities, nothing else."""
    doc, menus = make(), _menus()
    fields = page({"action": "fields", "doc": doc})
    assert fields
    for f in fields:
        if f["kind"] == "choice":
            continue
        assert f["quantity"] == _slot_quantity(f["path"]), f
        text = page({"action": "settings", "doc": doc, "row": f["row"], "menus": menus})
        unitless = menus[f["quantity"]]["menu"] == ["1"]
        want = f"[{f['label']}=" if unitless else f"[{f['label']} ({', '.join(menus[f['quantity']]['menu'])})="
        assert want in text, (f, text)


@pytest.mark.parametrize("row, values", [
    ("material.block", {"Young's modulus": "145000 psi"}),
    ("contact.top", {"Radius": "100000000 nm"}),
    ("contact.top", {"Centre (x, y)": "0 nm, 1e8 nm"}),
    ("prescribed.bottom", {"x": "0 nm"}),
    ("load_path", {"Translation of top (rows of x, y; one row per step)": "0 um, -10 um; 1 mm, -10 um; 2 mm, -10 um; 2 mm, -10 um"}),
])
def test_k_the_forms_take_what_the_reader_takes(row, values):
    """Review fix: the forms refused psi and nm, which the reader's menus list. The setter writes them as typed and
    the reader reads the document."""
    got = page({"action": "edit", "doc": coarse_sliding(), "ops": [["setRow", row, values]]})
    assert "doc" in got, got
    A.read(got["doc"])


def test_k_the_reader_still_refuses_at_the_row(client):
    """A unit the reader refuses (a pressure for a radius) is written by the setter, which checks only a number and a
    unit, and refused by the check route at its row."""
    got = page({"action": "edit", "doc": coarse_sliding(), "ops": [["setRow", "contact.top", {"Radius": "100 kPa"}]]})
    assert "doc" in got, got
    reply = client.post("/api/physics2d/check", json={"doc": got["doc"]}).json()
    assert reply["ok"] is False and reply["path"] == "physics.slide.contact.top.rigid_cylinder.radius", reply
    assert "kPa" in reply["detail"]
    assert page({"action": "paths", "doc": got["doc"], "paths": [reply["path"]]}) == ["contact.top"]


def test_k_the_setters_write_their_row_and_refuse_in_named_words():
    base = coarse_sliding()
    got = page({"action": "edit", "doc": base, "ops": [["setRow", "contact.top", {
        "Friction coefficient of this pair": "0.5", "Centre (x, y)": "0 mm, 101 mm", "Radius": "101 mm"}]]})["doc"]
    c = entry(got)["contact"]["top"]
    assert c["friction_coefficient"] == 0.5 and c["rigid_cylinder"]["center"] == ["0 mm", "101 mm"]
    assert entry(got)["friction_coefficient"] == 0.3            # the entry's own coefficient is not the pair's
    Document.from_dict(got).validate()
    rows = "0 mm, -0.01 mm; 1 mm, -0.01 mm; 2 mm, -0.01 mm"
    got = page({"action": "edit", "doc": base, "ops": [["setRow", "load_path", {
        "Translation of top (rows of x, y; one row per step)": rows, "Load factor (a comma-separated list)": "0.5, 1, 1"}]]})["doc"]
    assert entry(got)["load_path"] == {"translation": {"top": [["0 mm", "-0.01 mm"], ["1 mm", "-0.01 mm"],
                                                              ["2 mm", "-0.01 mm"]]}, "load_factor": {"values": [0.5, 1, 1]}}
    Document.from_dict(got).validate()
    for ops, words in [
        ([["setRow", "load_path", {"Load factor (a comma-separated list)": "1, 1"}]],
         "The load path's columns have one length: load_factor 2 rows, translation of top 4 rows."),
        ([["setRow", "contact.top", {"Radius": "100"}]], "Give the radius a unit."),
        ([["setRow", "contact.top", {"Radius": "mm"}]], "Enter the radius as a number and a unit."),
        ([["setRow", "contact.top", {"Centre (x, y)": "0 mm"}]], "Enter the centre as two values, x and y, separated by a comma."),
        ([["setRow", "material.block", {"Poisson's ratio": "a third"}]], "Enter the poisson's ratio as a number."),
        ([["setRow", "entry", {"Sliding": "huge"}]], "Sliding is small or large."),
    ]:
        assert page({"action": "edit", "doc": base, "ops": ops}) == {"error": words}, ops
    off = page({"action": "edit", "doc": base, "ops": [["setRow", "entry", {"Friction coefficient (every pair)": ""}]]})["doc"]
    assert "friction_coefficient" not in entry(off) and "multipliers" not in entry(off)


def accepted_modulus() -> dict:
    d = coarse_sliding()
    d["materials"]["block"]["youngs_modulus"] = {"value": "1 GPa", "accept": {"W-MAGNITUDE": "a model block"}}
    return d


def bare_and_spaced() -> dict:
    d = coarse_sliding(3)
    e = entry(d)
    e["load_path"]["load_factor"] = [0.5, 1, 1]
    e["contact"]["top"]["rigid_cylinder"]["radius"] = "100  mm"
    e["contact"]["top"]["rigid_cylinder"]["center"] = ["0 mm", " 100 mm"]
    e["friction_coefficient"] = 0.30
    d["mesh"]["element_size"] = "0.5  mm"
    return d


@pytest.mark.parametrize("name, make", [
    ("cylinder on block", lambda: example("contact_cylinder_on_block")),
    ("sliding cylinder", lambda: example("sliding_cylinder_on_block")),
    ("accepted modulus", accepted_modulus), ("bare factors, odd spacing", bare_and_spaced)])
def test_k_apply_without_an_edit_leaves_the_document_unchanged(name, make):
    """Review fix: Apply alone rewrote each field (a {value, accept} quantity shown as [object Object], spacing
    normalised, a bare load-factor list made a tagged array). Every row's form, submitted as shown, now leaves the
    document canonical-JSON identical."""
    doc = make()
    Document.from_dict(copy.deepcopy(doc)).validate()
    got = page({"action": "apply_unchanged", "doc": doc})
    assert got and all(r["same"] for r in got), [r for r in got if not r["same"]]
    assert all("[object Object]" not in v for r in got for v in r["values"].values())


# --------------------------------------------------------------------------- U

def test_u_the_words_in_english_and_korean():
    shell, adapter = page({"action": "strings"})
    for table in (shell, adapter):
        assert set(table["en"]) == set(table["ko"])
        hangul = [k for k, v in table["ko"].items() if not any("\uac00" <= ch <= "\ud7a3" for ch in v)]
        assert not hangul, hangul
