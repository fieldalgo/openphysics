# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 4 acceptance corpus (cad_analysis_cases.json), run from the corpus.

Each wired case is read by its ID from the corpus, the one source of its steps and expected values,
and runs as ``test_case[<ID>]``. The steps that change the document run in Node with Studio's own
document operations (drivers/cad_analysis_driver.cjs, track A's workspace-cad-physics.mjs); meshing
and heat go through Studio's routes (/api/model3d/cad/mesh and /api/model3d/cad/heat) with the
pinned worker and the compiled mesher; geometry checks replay the document on the worker.

What each check reads (the corpus's ``steps`` say what it means):

- Mesh measures: each body's mesh volume from the mesh route and each face's mesh area (its exposed
  triangles, plus the facets of a contact that covers it) against the corpus's exact measures, at
  the planar tolerances. Contacts come from the worker's reply; whether a contact's nodes are shared
  is read from the mesh after the node split of contract section 8 (the bonded contacts of the
  document joined, the others apart).
- Heat values: the cad-steady-heat-v3 record (values and field). A face's temperatures are those
  of every node of its boundary triangles in the record's field; a contact's are those of the field
  nodes at the positions of the contact's mesh nodes.
- Balance (N3 and every ``balance`` item): |sum of the outward face rates - generated heat| <= the
  larger of 1e-9 times the largest of |each rate| and the generated heat, and 1e-11 W; the record's
  own balance_w agrees with that difference within the same bound.
- A recorded document is compared with Studio's version 6 reading of the fixture plus exactly the
  keys the case lists. Studio's reader stands for the oracle's upgrade here: test_studio_cad_upgrade.py
  ties the reader to the oracle's upgrade_v5(upgrade_v4(...)) for every stage 2 and 3 version 4 and 5
  file, so the comparison holds against the oracle by transitivity.

Not run here: the cases on curved geometry, which stay registered until the sampling of curved
faces has its quality refusals (B4-3), and X1. Tests need OPENPHYSICS_CAD_WORKER, the compiled
meshloom kernel and Node.js; without them they are skipped, and a skip is not a pass.
"""
import base64
import copy
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402
import simcase  # noqa: E402
from simcase.studio import app, cad_mesh, cad_replay  # noqa: E402

HERE = Path(__file__).parent
DRIVER = HERE / "drivers" / "cad_analysis_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = {**os.environ, "OPENPHYSICS_STUDIO_STATIC": str(STATIC)}
CORPUS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))
STAGE3 = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
TOL = CORPUS["tolerances"]
WIRED = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"
         and c.get("runner", "").startswith(f"pytest:tests/simcase/{Path(__file__).name}::")]
DOCUMENT_STEPS = {"set_material", "set_source", "set_interface", "set_condition", "remove_condition",
                  "change_unit", "edit_feature"}


@pytest.fixture
def native():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    pytest.importorskip("galerkin")
    if not shutil.which("node"):
        pytest.skip("Node.js runs the document steps")


# ---- helpers -----------------------------------------------------------------------------------

def node(mode, **given):
    job = subprocess.run(["node", str(DRIVER), mode], input=json.dumps(given), capture_output=True, text=True,
                         timeout=300, env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def value(text):
    """A corpus number ('4800 - 96*pi', '20 + 10/pi', '5/2', 7) as a float."""
    if isinstance(text, (int, float)):
        return float(text)
    total, s = 0.0, str(text).replace(" ", "")
    for sign, num, pi in re.findall(r"([+-]?)(\d+(?:/\d+)?)?(\*pi\^2|\*pi|/pi|pi\^2|pi)?", s):
        if not num and not pi:
            continue
        n, _, d = (num or "1").partition("/")
        power = {"*pi": 1, "pi": 1, "*pi^2": 2, "pi^2": 2, "/pi": -1}.get(pi, 0)
        total += (-1 if sign == "-" else 1) * int(n) / int(d or 1) * math.pi ** power
    return total


def near(a, b, rel):
    return abs(a - b) <= rel * max(1.0, abs(b))


def measures_of(name):
    """The exact measures a geometry name gives: this corpus's, or stage 3's as 'stage3:<name>'."""
    if name.startswith("stage3:"):
        return STAGE3["measures"][name.split(":", 1)[1]]
    return CORPUS["measures"][name]


def planar(measures):
    return all(f["surface"] == "plane" for f in measures["faces"].values())


def check_geometry(doc, name):
    """The worker's replay of ``doc`` against the measures ``name``: volume, bodies, and every face by
    reference (by area and centroid for a face without one), at the planar tolerances."""
    m = measures_of(name)
    assert planar(m), f"{name}: curved measures are not run here"
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    table = [f for b in reply["bodies"] for f in b["face_table"]]
    volume = sum(b["measure"]["volume"] for b in reply["bodies"])
    assert near(volume, value(m["volume_mm3"]), TOL["planar_volume_rel"]), (name, volume)
    if "bodies" in m:
        assert sorted(b["id"] for b in reply["bodies"]) == sorted(m["bodies"]), name
        for b in reply["bodies"]:
            assert near(b["measure"]["volume"], value(m["bodies"][b["id"]]), TOL["planar_volume_rel"]), (name, b["id"])
    else:
        assert len(reply["bodies"]) == 1, name
    assert len(table) == len(m["faces"]), (name, len(table))
    unnamed = {k: f for k, f in m["faces"].items() if k.startswith("?")}
    for f in table:
        if f.get("reference"):
            label = f["reference"]
        else:
            hits = [k for k, e in unnamed.items() if near(f["area_mm2"], value(e["area_mm2"]), TOL["planar_area_rel"])
                    and all(c is None or abs(f["centroid_mm"][i] - value(c)) <= 1e-9 for i, c in enumerate(e["centroid_mm"]))]
            assert len(hits) == 1, (name, f)
            label = hits[0]
            unnamed.pop(label)
        e = m["faces"][label]
        assert f["surface"] == e["surface"], (name, label)
        assert near(f["area_mm2"], value(e["area_mm2"]), TOL["planar_area_rel"]), (name, label, f["area_mm2"])
        for i, c in enumerate(e["centroid_mm"]):
            assert c is None or abs(f["centroid_mm"][i] - value(c)) <= 1e-9 * max(1.0, abs(value(c))), (name, label)
    return reply


def bonded_tags(doc, reply):
    """The contact tags of ``reply`` that ``doc`` leaves bonded (contract section 5)."""
    apart = {frozenset(x["bodies"]) for x in doc.get("interfaces", []) if x["state"] == "separated"}
    return {c["tag"] for c in reply["contacts"] if frozenset(c["bodies"]) not in apart}


def triangle_areas(nodes, tri):
    p = nodes[tri]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


class Run:
    """One case's run: its document, client, labelled heat records and mesh replies."""

    def __init__(self, case):
        # each case starts as a fresh Studio: no mesh kept from another case (K1 and K2 check reuse)
        cad_mesh._cache.clear()
        self.case, self.client = case, TestClient(app)
        self.doc = node("read", doc=CORPUS["fixtures"][case["start"]])["doc"] if "start" in case else None
        self.labelled, self.records, self.reused = {}, [], []

    # -- routes
    def mesh(self, h_mm):
        return self.client.post("/api/model3d/cad/mesh", json=dict(doc=self.doc, h_mm=h_mm)).json()

    def heat(self, doc, **request):
        seen = []
        real = cad_mesh.mesh

        def spy(*a, **kw):
            out = real(*a, **kw)
            seen.append(out.get("reused"))
            return out
        cad_mesh.mesh = spy
        try:
            reply = self.client.post("/api/model3d/cad/heat", json=dict(doc=doc, **request)).json()
        finally:
            cad_mesh.mesh = real
        self.reused.append(seen[-1] if seen else None)
        return reply

    # -- steps
    def document_step(self, step):
        step = {k: v for k, v in step.items()}
        code = step.get("code")
        out = node("step", doc=self.doc, step=step)
        if code:
            assert "error" in out and out["error"]["code"] == code, (step, out)
            return
        assert "doc" in out, (step, out)
        self.doc = out["doc"]


def refused(reply, step):
    assert reply.get("ok") is False and reply.get("code") == step["code"], (step, reply)
    for key, want in step.get("params", {}).items():
        assert reply.get("params", {}).get(key) == want, (step, reply)


# ---- mesh steps --------------------------------------------------------------------------------

def check_mesh(run, step):
    reply = run.mesh(step["h_mm"])
    if "code" in step:
        refused(reply, step)
        return reply
    assert reply["ok"], reply
    expect = step["expect"]
    m = measures_of(expect["geometry"])
    assert planar(m), "curved mesh measures are not run here"
    solid = cad_replay.replay(run.doc)
    assert solid["ok"], solid
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    nodes_mm = mesh["nodes_m"] * 1e3
    bodies = mesh["bodies"]
    # each body's mesh volume
    want = {k: value(v) for k, v in m["bodies"].items()} if "bodies" in m else {bodies[0]: value(m["volume_mm3"])}
    assert sorted(bodies) == sorted(want), (bodies, want)
    for b in bodies:
        assert near(reply["stats"]["bodies"][b]["volume_mm3"], want[b], TOL["planar_volume_rel"]), (b, reply["stats"]["bodies"][b])
    # each face's mesh area: its exposed triangles, plus the facets of a contact that covers it
    area = {t: float(triangle_areas(nodes_mm, tri).sum()) for t, tri in mesh["faces"].items()}
    contacts = solid["contacts"]
    for label, f in m["faces"].items():
        got = area.get(label, 0.0)
        for c in contacts:
            on = [pair for pair in c["faces"] if label in pair]
            if on:
                assert len(c["faces"]) == 1, f"{label}: a contact over several face pairs is not read here"
                got += area[c["tag"]]
        assert near(got, value(f["area_mm2"]), TOL["planar_area_rel"]), (label, got, f["area_mm2"])
    if "regions" in expect:
        assert bodies == expect["regions"], bodies
    if "contacts" in expect:
        split = cad_mesh.split_nodes(mesh, bonded_tags(run.doc, solid))
        assert len(contacts) == len(expect["contacts"]), contacts
        for want_c, c in zip(expect["contacts"], contacts):
            assert c["bodies"] == want_c["bodies"], c
            assert near(c["area_mm2"], value(want_c["area_mm2"]), TOL["planar_area_rel"]), c
            covered = sorted(f["reference"] for b in solid["bodies"] for f in b["face_table"]
                             if f.get("exposed_area_mm2") == 0 and any(f["reference"] in p for p in c["faces"]))
            assert covered == sorted(want_c["covered"]), covered
            a, b = c["bodies"]
            sides = [set(np.unique(split["sides"][x][c["tag"]])) for x in (a, b)]
            assert (sides[0] == sides[1]) is want_c["nodes_shared"], c["tag"]
    if "face_triangles_at_least" in expect:
        e = expect["face_triangles_at_least"]
        ref = run.labelled[e["than"]]
        count = lambda r: next(x["triangles"] for x in r["boundaries"] if x["name"] == e["face"])
        assert count(reply) >= e["times"] * count(ref), (count(reply), count(ref))
    if "face_circumradius_max_mm" in expect:
        e = expect["face_circumradius_max_mm"]
        p = nodes_mm[mesh["faces"][e["face"]]]
        a, b, c = (np.linalg.norm(p[:, (i + 1) % 3] - p[:, (i + 2) % 3], axis=1) for i in range(3))
        radius = a * b * c / (4 * triangle_areas(nodes_mm, mesh["faces"][e["face"]]))
        assert radius.max() <= e["value"], radius.max()
    return reply


# ---- heat steps --------------------------------------------------------------------------------

def field_of(record):
    f = record["field"]
    arr = lambda text, d: np.frombuffer(base64.b64decode(text), dtype=d)
    return dict(nodes=arr(f["nodes_m"], "<f8").reshape(-1, 3), T=arr(f["temperature_k"], "<f8"),
                tets=arr(f["tetrahedra"], "<u4").reshape(-1, 4), regions=arr(f["regions"], "<u4"),
                names=f["region_names"], faces={t: arr(v, "<u4").reshape(-1, 3) for t, v in f["boundary_faces"].items()})


def contact_temperatures(run, record, bodies):
    """The field's temperatures at every node of the contact of ``bodies``: the field nodes at the
    positions of the contact facets' nodes of the run's mesh."""
    solid = cad_replay.replay(record["document"])
    tag = next(c["tag"] for c in solid["contacts"] if sorted(c["bodies"]) == sorted(bodies))
    mesh = cad_mesh.unpack_mesh(run.mesh(record["settings"]["h_mm"])["volume_mesh"])
    at = {tuple(p) for p in mesh["nodes_m"][np.unique(mesh["faces"][tag])]}
    f = field_of(record)
    hit = np.array([tuple(p) in at for p in f["nodes"]])
    assert hit.any() and len({tuple(p) for p in f["nodes"][hit]}) == len(at), tag
    return f["T"][hit]


def balance_ok(values, tol):
    """N3's bound: |sum of outward rates - generated| <= max(rel x the largest of |each rate| and
    |generated|, abs_floor_w). The floor is the corpus's (tolerances.balance_abs_floor_w), for runs
    where no heat flows and every rate is rounding."""
    assert set(tol) == {"rel", "abs_floor_w"}, tol
    rates = list(values["outward_w"].values())
    generated = sum(b["generated_w"] for b in values["bodies"].values())
    bound = max(tol["rel"] * max([abs(r) for r in rates] + [abs(generated)]), tol["abs_floor_w"])
    residual = sum(rates) - generated
    # the record's own balance_w (outward minus generated, section 9) agrees with the computed one
    ok = abs(residual) <= bound and abs(values["balance_w"] - residual) <= bound
    return ok, (sum(rates), generated, values["balance_w"], bound)


def check_item(run, step, record, item, fixture=None):
    q, v, f = item["quantity"], record["values"], None
    tol = item.get("tol", {})

    def close(got, want):
        if "rel" in tol:
            assert abs(got - want) <= tol["rel"] * abs(want), (item, got)
        elif "abs_w" in tol:
            assert abs(got - want) <= tol["abs_w"], (item, got)
        elif "abs_k" in tol:
            assert np.all(np.abs(np.asarray(got) - want) <= tol["abs_k"]), (item, np.max(np.abs(np.asarray(got) - want)))
        else:
            raise AssertionError(f"no tolerance in {item}")

    if q == "outward_rate_w":
        got = sum(v["outward_w"][face] for face in item["faces"])
        if "relative_to" in item:
            base = sum(run.labelled[item["relative_to"]]["values"]["outward_w"][face] for face in item["faces"])
            close(got, base * item["params"]["factor"])
        else:
            close(got * item.get("factor", 1), item["value"])
    elif q == "temperature_k_on_faces":
        f = field_of(record)
        close(f["T"][np.unique(np.concatenate([f["faces"][face] for face in item["faces"]]))], item["value"])
    elif q == "temperature_k_in_body":
        f = field_of(record)
        close(f["T"][np.unique(f["tets"][f["regions"] == f["names"].index(item["body"])])], item["value"])
    elif q == "max_temperature_k":
        close(field_of(record)["T"].max(), item["value"])
    elif q == "generated_w":
        close(sum(b["generated_w"] for b in v["bodies"].values()), item["value"])
    elif q == "generated_w_in_body":
        close(v["bodies"][item["body"]]["generated_w"], item["value"])
    elif q == "interface_rate_w":
        a, b = item["bodies"]
        tag, entry = next((t, e) for t, e in v["interfaces"].items() if sorted(t[1:].split("|")) == sorted([a, b]))
        close(entry["w"] if tag == f"~{a}|{b}" else -entry["w"], item["value"])
    elif q == "temperature_k_on_contact":
        close(contact_temperatures(run, record, item["bodies"]), item["value"])
    elif q == "contact_nodes_shared":
        solid = cad_replay.replay(record["document"])
        c = next(c for c in solid["contacts"] if sorted(c["bodies"]) == sorted(item["bodies"]))
        mesh = cad_mesh.unpack_mesh(run.mesh(record["settings"]["h_mm"])["volume_mesh"])
        split = cad_mesh.split_nodes(mesh, bonded_tags(record["document"], solid))
        sides = [set(np.unique(split["sides"][x][c["tag"]])) for x in c["bodies"]]
        assert (sides[0] == sides[1]) is item["value"], c["tag"]
    elif q == "balance":
        ok, detail = balance_ok(v, tol)
        assert ok, detail
    elif q == "record_kind":
        assert record["result"] == item["value"]
    elif q == "record_document":
        source = fixture if item["upgraded_from"] != "saved" else run.saved["document"]
        expected = {**node("read", doc=source)["doc"], **item["with"]}
        assert record["document"] == expected, (record["document"], expected)
        assert json.dumps(record["document"]) == json.dumps(expected), "key order"
    elif q == "record_values":
        solid = cad_replay.replay(record["document"])
        covered = {f["reference"] for b in solid["bodies"] for f in b["face_table"] if f.get("exposed_area_mm2") == 0}
        named = {f["reference"] for b in solid["bodies"] for f in b["face_table"] if f.get("reference")}
        assert set(v["outward_w"]) == named - covered, set(v["outward_w"]) ^ (named - covered)
        for tag, want in item["interfaces"].items():
            assert {k: v["interfaces"][tag][k] for k in want} == want, v["interfaces"][tag]
        assert sorted(v["bodies"]) == sorted(item["bodies"])
    elif q == "mesh_key_same_as":
        assert record["mesh_key"] == run.labelled[item["step"]]["mesh_key"]
    elif q == "mesh_key_differs_from":
        assert record["mesh_key"] != run.labelled[item["step"]]["mesh_key"]
    elif q == "mesh_reused":
        assert run.reused[-1] is item["value"], run.reused
    elif q == "run_differs_from":
        assert record["run"] != run.labelled[item["step"]]["run"]
    elif q == "mesh_volume_m3":
        mine = record["mesh"]["volume_mm3"] * 1e-9
        other = run.labelled[item["same_as"]]["mesh"]["volume_mm3"] * 1e-9
        assert abs(mine - other) <= tol["rel"] * abs(other), (mine, other)
    else:
        raise AssertionError(f"unknown expectation {q}")


def check_heat(run, step, reply, fixture=None):
    if "code" in step:
        refused(reply, step)
        return None
    assert reply.get("ok"), reply
    record = reply["record"]
    assert node("heat_record", record=record) is True, "Studio's record reader refuses the record"
    run.records.append(record)
    if "label" in step:
        run.labelled[step["label"]] = record
    for item in step["expect"]:
        check_item(run, step, record, item, fixture)
    return record


# ---- the other steps ---------------------------------------------------------------------------

def stage3_fixtures_open_as_version_6():
    """V1: every version 5 fixture of the stage 3 corpus reads as version 6 and replays with the same
    measures, references and conditions; saving writes version 6 and reopening gives the same bytes."""
    checked = 0
    for name, fixture in STAGE3["fixtures"].items():
        if fixture["version"] != 5:
            continue
        v6 = node("read", doc=fixture)["doc"]
        assert v6["version"] == 6, name
        assert [{k: c[k] for k in ("id", "faces", "unresolved", "kelvin")} for c in v6["conditions"]] == [
            {k: c[k] for k in ("id", "faces", "unresolved", "kelvin")} for c in fixture["conditions"]], name
        assert all(c["kind"] == "fixed_temperature" for c in v6["conditions"]), name
        # the worker's whole reply: bodies, face tables (measures and references), sketches
        assert cad_replay.replay(fixture) == cad_replay.replay(v6), name
        back = node("save_reopen", doc=v6)["doc"]
        assert json.dumps(back) == json.dumps(v6), name
        checked += 1
    assert checked >= 20, checked


def stage3_corpus_passes():
    """V4: the stage 3 corpus's Node runner passes on this build (its pytest cases run on their own)."""
    job = subprocess.run(["node", "--test", str(HERE / "studio_cad_parametric.cjs")], capture_output=True, text=True,
                         timeout=3000, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stdout[-4000:] + job.stderr[-2000:]


def same_key_order(a, b):
    """Whether two equal JSON values list their object keys in the same order at every level (a
    number written 310.0 in Python comes back from Node as 310: equal, so not compared as text)."""
    if isinstance(a, dict):
        return list(a) == list(b) and all(same_key_order(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return all(same_key_order(x, y) for x, y in zip(a, b))
    return True


def saved_v1_record(doc, conductivity):
    """A cad-steady-heat-v1 record of a version 5 document as stage 3 saved it, values only (maps not
    kept): the form Studio's reader accepts for a version 5 run (workspace-cad-heat-record.mjs)."""
    faces = [face for c in doc["conditions"] for face in c["faces"]]
    return dict(result="cad-steady-heat-v1", run="r" * 8, mesh_key="a" * 64, document=doc,
                settings=dict(h_mm=2, conductivity=conductivity),
                mesh=dict(nodes=100, tetrahedra=300),
                values=dict(centre_mm=[10, 5, 2.5], centre_k=310.0, minimum_k=300.0, maximum_k=320.0,
                            balance_w=0.0, outward_w={face: 0.0 for face in faces}),
                maps="not kept")


def run_case(case_id, balance_log=None):
    case = CASES[case_id]
    run = Run(case)
    for step in case["steps"]:
        op = step["op"]
        if op in DOCUMENT_STEPS:
            before = run.doc
            run.document_step(step)
            if "code" in step:
                assert run.doc == before
        elif op == "start":
            run.doc = node("read", doc=CORPUS["fixtures"][step["fixture"]])["doc"]
        elif op == "check":
            check_geometry(run.doc, step["geometry"])
        elif op == "save_reopen":
            back = node("save_reopen", doc=run.doc)["doc"]
            assert back == run.doc
            run.doc = back
        elif op == "mesh":
            reply = check_mesh(run, step)
            if "label" in step:
                run.labelled[step["label"]] = reply
        elif op == "heat":
            record = check_heat(run, step, run.heat(run.doc, h_mm=step["h_mm"]))
            if record and balance_log is not None:
                balance_log.append((case_id, record["values"]))
        elif op == "heat_document":
            fixture = CORPUS["fixtures"][step["fixture"]]
            doc = node("read", doc=fixture)["doc"] if step.get("upgrade_first") else fixture
            reply = run.heat(doc, h_mm=step["h_mm"], **step["request"])
            if "code" in step:
                refused(reply, step)
                assert reply.get("path") in ("/" + step["path"], step["path"]), reply
                continue
            record = check_heat(run, step, reply, fixture)
            if balance_log is not None:
                balance_log.append((case_id, record["values"]))
        elif op == "results":
            settings = dict(h_mm=run.records[-1]["settings"]["h_mm"])
            for e in step["expect"]:
                record = run.labelled[e["step"]]
                assert node("run_status", record=record, doc=run.doc, settings=settings)["current"] is e["current"], e
                depth = next(c["depth"] for c in record["document"]["commands"] if c["op"] == "extrude")
                assert depth == e["document_depth_mm"], e
        elif op == "save_heat_record":
            record = run.records[-1]
            assert node("heat_record", record=record) is True
            if step.get("no_internal_face_tags"):
                text = json.dumps(record)
                assert '"?' not in text and "?body" not in text
                assert all(not t.startswith("?") for t in record["field"]["boundary_faces"])
        elif op == "open_all_stage3_fixtures":
            stage3_fixtures_open_as_version_6()
        elif op == "stage3_corpus":
            stage3_corpus_passes()
        elif op == "open_saved_result":
            assert step["result"] == "cad-steady-heat-v1" and step["document_version"] == 5
            saved = saved_v1_record(copy.deepcopy(CORPUS["fixtures"][case["start"]]), step["conductivity"])
            assert node("heat_record", record=saved) is True, "Studio's reader refuses the saved record"
            # "opens unchanged": Studio opens a session file holding the record and gives back the
            # same record, its values and its embedded version 5 document included
            opened = node("open_session", doc=run.doc, runs=[saved])
            assert opened["runs"] == [saved], "Studio changed the saved record when opening it"
            assert same_key_order(opened["runs"][0], saved), "key order"
            assert opened["runs"][0]["document"]["version"] == 5
            run.saved = saved
        elif op == "recompute_saved_result":
            reply = run.heat(run.saved["document"], h_mm=run.saved["settings"]["h_mm"],
                             conductivity=run.saved["settings"]["conductivity"])
            record = check_heat(run, {"expect": step["expect"]}, reply)
            if balance_log is not None:
                balance_log.append((case_id, record["values"]))
        elif op == "balance_all":
            log = []
            for other in WIRED:
                if other != case_id and any(s["op"] in ("heat", "heat_document", "recompute_saved_result")
                                            for s in CASES[other]["steps"]):
                    run_case(other, log)
            assert log
            for cid, values in log:
                ok, detail = balance_ok(values, case["expect"])
                assert ok, (cid, detail)
        else:
            raise AssertionError(f"{case_id}: no runner for step {op}")
    return run


@pytest.mark.parametrize("case_id", WIRED)
def test_case(native, case_id):
    assert CASES[case_id]["runner"] == f"pytest:tests/simcase/{Path(__file__).name}::test_case[{case_id}]"
    run_case(case_id)


def test_the_number_reader():
    assert value("4800 - 96*pi") == pytest.approx(4800 - 96 * math.pi, rel=1e-15)
    assert value("20 + 10/pi") == pytest.approx(20 + 10 / math.pi, rel=1e-15)
    assert value("5/2") == 2.5 and value(7) == 7.0 and value("125/4*pi") == pytest.approx(125 / 4 * math.pi)
