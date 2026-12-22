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
- Heat values: the cad-steady-heat-v4 record (values and field). A face's temperatures are those
  of every node of its boundary triangles in the record's field; a contact's are those of the field
  nodes at the positions of the contact's mesh nodes.
- Balance (N3 and every ``balance`` item): |sum of the outward face rates - generated heat| <= the
  larger of 1e-9 times the largest of |each rate| and the generated heat, and 1e-11 W; the record's
  own balance_w agrees with that difference within the same bound.
- A recorded document is compared with Studio's version 7 reading of the fixture plus exactly the
  keys the case lists. Studio's reader stands for the oracle's upgrade here: test_studio_cad_upgrade.py
  ties the reader to the oracle's upgrade_v6(upgrade_v5(upgrade_v4(...))) for every stage 2 and 3 version 4 and 5
  file, so the comparison holds against the oracle by transitivity.

Not run here: the cases on curved geometry, which stay registered until the sampling of curved
faces has its quality refusals (B4-3), and X1. Tests need the CAD worker, the compiled
meshloom kernel and Node.js; without them they are skipped, and a skip is not a pass.
"""
import base64
import copy
import json
import math
import re
import shutil
import subprocess
import sys
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path

import numpy as np
import pytest
import cad_worker


pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402
import simcase  # noqa: E402
from simcase.studio import app, cad_mesh, cad_replay  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from cad_analysis_oracle import evaluate  # noqa: E402

HERE = Path(__file__).parent
DRIVER = HERE / "drivers" / "cad_analysis_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))  # the worker for the Node driver too
CORPUS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))
STAGE3 = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
TOL = CORPUS["tolerances"]
WIRED = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"
         and c.get("runner", "").startswith(f"pytest:tests/simcase/{Path(__file__).name}::")]
DOCUMENT_STEPS = {"set_material", "set_source", "set_interface", "set_condition", "remove_condition",
                  "change_unit", "edit_feature"}    # and edit_condition, edit_sketch (run_case)


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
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
    reference (by area and centroid for a face without one), at the stage 3 corpus's tolerances."""
    m = measures_of(name)
    # as in the stage 3 corpus: the planar tolerances, or its curved ones when a face is curved
    t3 = STAGE3["tolerances"]
    area_rel, volume_rel, centroid_abs = ((TOL["planar_area_rel"], TOL["planar_volume_rel"], t3["planar_centroid_abs_mm"])
                                          if planar(m) else (t3["curved_area_rel"], t3["curved_volume_rel"],
                                                             t3["curved_centroid_abs_mm"]))
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    table = [f for b in reply["bodies"] for f in b["face_table"]]
    volume = sum(b["measure"]["volume"] for b in reply["bodies"])
    assert near(volume, value(m["volume_mm3"]), volume_rel), (name, volume)
    if "bodies" in m:
        assert sorted(b["id"] for b in reply["bodies"]) == sorted(m["bodies"]), name
        for b in reply["bodies"]:
            assert near(b["measure"]["volume"], value(m["bodies"][b["id"]]), volume_rel), (name, b["id"])
    else:
        assert len(reply["bodies"]) == 1, name
    assert len(table) == len(m["faces"]), (name, len(table))
    unnamed = {k: f for k, f in m["faces"].items() if k.startswith("?")}
    for f in table:
        if f.get("reference"):
            label = f["reference"]
        else:
            hits = [k for k, e in unnamed.items() if near(f["area_mm2"], value(e["area_mm2"]), area_rel)
                    and all(c is None or abs(f["centroid_mm"][i] - value(c)) <= centroid_abs for i, c in enumerate(e["centroid_mm"]))]
            assert len(hits) == 1, (name, f)
            label = hits[0]
            unnamed.pop(label)
        e = m["faces"][label]
        assert f["surface"] == e["surface"], (name, label)
        assert near(f["area_mm2"], value(e["area_mm2"]), area_rel), (name, label, f["area_mm2"])
        for i, c in enumerate(e["centroid_mm"]):
            assert c is None or abs(f["centroid_mm"][i] - value(c)) <= centroid_abs, (name, label)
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
    solid = cad_replay.replay(run.doc)
    assert solid["ok"], solid
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    nodes_mm = mesh["nodes_m"] * 1e3
    bodies = mesh["bodies"]
    contacts = solid["contacts"]
    split = cad_mesh.split_nodes(mesh, bonded_tags(run.doc, solid))
    # the faces' mesh triangles, outward from their body: exposed triangles, plus the facets of a
    # contact that covers the face, from that body's side
    def triangles(label):
        body = label.split("/")[0]
        parts = [split["sides"][body][label]] if label in split["sides"][body] else []
        for c in contacts:
            if any(label in pair for pair in c["faces"]):
                assert len(c["faces"]) == 1, f"{label}: a contact over several face pairs is not read here"
                parts.append(split["sides"][body][c["tag"]])
        return np.concatenate(parts) if parts else np.zeros((0, 3), dtype=np.int64)
    nodes_split = split["nodes_m"] * 1e3
    area = {label: float(triangle_areas(nodes_split, triangles(label)).sum()) for label in m["faces"]}
    # the sag of each curved tag (the worker's deviation_mm, Q1) and the largest of each body (s)
    curved = {} if planar(m) else {c["tag"]: c["deviation_mm"] for c in cad_replay.replay(
        run.doc, for_mesh=True, h_mm=step["h_mm"])["plc"]["curved"]}
    sag = lambda label: max([d for t, d in curved.items() if t == label or (t.startswith("~") and any(
        label in pair for c in contacts if c["tag"] == t for pair in c["faces"]))] or [0.0])
    largest = {b: max([d for t, d in curved.items() if b in cad_mesh.tag_bodies(t)] or [0.0]) for b in bodies}
    # each face's mesh area: planar tolerance, or the chord bound of a face that has the factor
    for label, f in m["faces"].items():
        exact = value(f["area_mm2"])
        if "chord_area_per_sag_mm" in f:
            s = sag(label) if f["surface"] != "plane" else largest[label.split("/")[0]]
            bound = 1e-6 * exact + s * value(f["chord_area_per_sag_mm"])
            assert abs(area[label] - exact) <= bound, (label, area[label], exact, bound)
        else:
            assert near(area[label], exact, TOL["planar_area_rel"]), (label, area[label], exact)
    # each body's mesh volume: planar tolerance, or the chord bound (the body's curved face area x s)
    want = {k: value(v) for k, v in m["bodies"].items()} if "bodies" in m else {bodies[0]: value(m["volume_mm3"])}
    assert sorted(bodies) == sorted(want), (bodies, want)
    curved_area = {b: sum(value(f["area_mm2"]) for label, f in m["faces"].items()
                          if f["surface"] != "plane" and label.split("/")[0] == b) for b in bodies}
    if "chord_volume_per_sag_mm2" in m:
        assert abs(sum(curved_area.values()) - value(m["chord_volume_per_sag_mm2"])) <= 1e-9 * sum(curved_area.values())
    volume = {b: reply["stats"]["bodies"][b]["volume_mm3"] for b in bodies}
    for b in bodies:
        if curved_area[b]:
            assert abs(volume[b] - want[b]) <= 1e-6 * want[b] + largest[b] * curved_area[b], (b, volume[b], want[b])
        else:
            assert near(volume[b], want[b], TOL["planar_volume_rel"]), (b, volume[b], want[b])
    check_min_ratio(f"mesh {expect['geometry']}", run.doc, dict(h_mm=step["h_mm"]), mesh["nodes_m"],
                    mesh["tetrahedra"], mesh["regions"], mesh["bodies"])
    if expect.get("inscribed"):
        check_inscribed(m, bodies, area, volume, want)
    if "regions" in expect:
        assert bodies == expect["regions"], bodies
    if "contacts" in expect:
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


def sliver_floor():
    """K2 of the stage 5 corpus (cad_part_cases.json): the floor on every run's smallest V / h_loc^3.
    Read from the corpus, which registers it; a corpus without K2 is an error, not a skip."""
    part = json.loads((HERE / "cad_part_cases.json").read_text(encoding="utf-8"))
    (k2,) = [c for c in part["cases"] if c["id"] == "K2"]
    (step,) = k2["steps"]
    return float(step["expect"]["min_ratio_min"])


def check_min_ratio(what, doc, settings, nodes_m, tets, regions, names):
    """K2: the run's smallest V / h_loc^3, h_loc the size field at each tetrahedron's centroid for its
    body (the definition of cad_mesh.build's sliver check, contract section 8), at least the floor
    K2 registers. Logged for every run (E's request of stage 4)."""
    prepared, refusal = cad_mesh.prepare(doc, settings["h_mm"], settings.get("curve_tolerance_mm"))
    assert refusal is None, refusal
    sizes = cad_mesh.SizeField(prepared["doc"], cad_mesh.Plc(prepared["solid"]), settings["h_mm"])
    p = np.asarray(nodes_m)[np.asarray(tets)] * 1e3
    volumes, centroids = np.linalg.det(p[:, 1:] - p[:, :1]) / 6, p.mean(axis=1)
    regions = np.asarray(regions)
    ratio = min(float((volumes[regions == i] / sizes.at(centroids[regions == i], body) ** 3).min())
                for i, body in enumerate(names) if np.any(regions == i))
    floor = sliver_floor()
    print(f"{what}: min V/h_loc^3 {ratio:.3e} at h {settings['h_mm']} mm (K2 floor {floor:g})")
    assert ratio >= floor, (what, "K2", ratio, floor)
    return ratio


def check_inscribed(m, bodies, area, volume, want):
    """Q1's inscribed sampling, signed only where the corpus's measures write a sign
    (tolerances.inscribed): inscribed_volume_sign on the body, inscribed_area_sign on a planar face,
    'le' at most the CAD value and 'ge' at least; no sign without the field. A curved face's area has
    no sign (Schwarz's lantern): its chord bound alone holds it."""
    rounding = 1e-12
    holds = {"le": lambda got, exact: got <= exact * (1 + rounding), "ge": lambda got, exact: got >= exact * (1 - rounding)}
    if "inscribed_volume_sign" in m:
        assert "bodies" not in m and len(bodies) == 1, "a volume sign on a measure of several bodies"
        sign = m["inscribed_volume_sign"]
        assert holds[sign](volume[bodies[0]], want[bodies[0]]), (bodies[0], sign, volume[bodies[0]], want[bodies[0]])
    for label, f in m["faces"].items():
        if "inscribed_area_sign" in f:
            assert f["surface"] == "plane", label
            sign = f["inscribed_area_sign"]
            assert holds[sign](area[label], value(f["area_mm2"])), (label, sign, area[label], f["area_mm2"])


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
    elif q == "nodal_max_error_k":
        f = field_of(record)
        close(np.abs(f["T"] - profile(item, f["nodes"])).max(), 0.0)
    elif q == "generated_w_mesh":
        generated = sum(b["generated_w"] for b in v["bodies"].values())
        close(generated, item["heat_source_density"] * record["mesh"]["volume_mm3"] * 1e-9)
    elif q == "outward_rate_w_equals_generated":
        close(sum(v["outward_w"][face] for face in item["faces"]), sum(b["generated_w"] for b in v["bodies"].values()))
    elif q == "reference":
        check_reference(record, item)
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


def profile(item, nodes_m):
    """A closed-form temperature at points (metres): the oracle's formula with r, each point's distance
    from the case's axis (x, y or z through the origin, where the fixtures put it)."""
    axis = "xyz".index(item["axis"])
    r = np.linalg.norm(np.delete(nodes_m, axis, axis=1), axis=1)
    return np.array([evaluate(item.get("profile") or item["formula"], {**item["params"], "r": x}) for x in r])


def tetrahedron_rule(s=2):
    """Grundmann-Moller's rule on the reference tetrahedron, exact for polynomials of degree 2s + 1
    (degree 5 here: the corpus asks for 4 or more). Returns barycentric points (n, 4) and weights
    summing to 1/6, the reference volume."""
    n, points, weights = 3, [], []
    for i in range(s + 1):
        w = (-1) ** i * 2 ** (-2 * s) * (2 * s + n + 1 - 2 * i) ** (2 * s + 1) / (factorial(i) * factorial(2 * s + n + 1 - i))
        for parts in combinations_with_replacement(range(n + 1), s - i):
            beta = np.zeros(n + 1)
            for k in parts:
                beta[k] += 1
            points.append((2 * beta + 1) / (2 * s + n + 1 - 2 * i))
            weights.append(w)
    w = np.array(weights)
    return np.array(points), w / w.sum() / 6


def rms_error(record, item):
    """sqrt(volume mean of (T_h - T)^2) over the mesh / scale_k: T_h the P1 field of the record,
    integrated with the degree 5 rule on every tetrahedron."""
    f = field_of(record)
    lam, w = tetrahedron_rule()
    corners = f["nodes"][f["tets"]]                       # (t, 4, 3)
    points = np.einsum("qa,tad->tqd", lam, corners)       # (t, q, 3)
    th = np.einsum("qa,ta->tq", lam, f["T"][f["tets"]])
    exact = profile(item, points.reshape(-1, 3)).reshape(th.shape)
    jac = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1]))
    integral = float(np.sum(jac[:, None] * w[None] * (th - exact) ** 2))
    return math.sqrt(integral / float(np.sum(jac / 6))) / item["scale_k"]


def rate_rel(e, values):
    """converge's rate_rel: |factor x (sum of the faces' outward rates) - formula| / |formula|, with
    the item's factor (default 1) applied as outward_rate_w applies it (steps.heat)."""
    want = evaluate(e["formula"], e["params"])
    return abs(e.get("factor", 1) * sum(values["outward_w"][face] for face in e["faces"]) - want) / abs(want)


def converge(run, step):
    """Heat at each h_mm (with its curve_tolerance_mm when the step lists one per level); each error
    decreases strictly from level to level when asked, its order on
    the finest pair is at least order_min_finest_pair, and its last value at most finest_max."""
    errors = {e["error"]: [] for e in step["errors"]}
    tols = step.get("curve_tolerance_mm", [None] * len(step["h_mm"]))  # a tolerance per level, in order
    assert len(tols) == len(step["h_mm"]), (step["h_mm"], tols)
    for h, tol in zip(step["h_mm"], tols):
        reply = run.heat(run.doc, h_mm=h, **({"curve_tolerance_mm": tol} if tol is not None else {}))
        assert reply.get("ok"), (h, reply)
        record = reply["record"]
        v = record["values"]
        f = field_of(record)
        check_min_ratio(f"converge {run.case['id']}", record["document"], record["settings"], f["nodes"], f["tets"],
                        f["regions"], f["names"])
        for e in step["errors"]:
            if e["error"] == "rms_over_scale":
                got = rms_error(record, e)
            elif e["error"] == "rate_rel":
                got = rate_rel(e, v)
            elif e["error"] == "generated_rel":
                want = evaluate(e["formula"], e["params"])
                got = abs(sum(b["generated_w"] for b in v["bodies"].values()) - want) / abs(want)
            else:
                raise AssertionError(f"unknown error {e['error']}")
            errors[e["error"]].append(got)
    for e in step["errors"]:
        got, hs = errors[e["error"]], step["h_mm"]
        print(f"converge {e['error']}: " + ", ".join(f"h {h}: {x:.3e}" for h, x in zip(hs, got)))
        if e.get("decreasing"):
            assert all(a > b for a, b in zip(got, got[1:])), (e["error"], got)
        if "order_min_finest_pair" in e:
            order = math.log(got[-2] / got[-1]) / math.log(hs[-2] / hs[-1])
            assert order >= e["order_min_finest_pair"], (e["error"], got, order)
        assert got[-1] <= e["finest_max"], (e["error"], got)
    return errors


def check_reference(record, item):
    """X1: the run's quantities, compared with the stored independent reference by its consumer module
    (test_reference_cad_analysis.compare_run, which holds the record and its threshold rule). Q_* are
    the record's outward rates of the hole wall, the left face and the convective top; T_mean_right is
    the area mean of the P1 field over the right face (exact for P1: each triangle's area times the
    mean of its three nodes)."""
    from test_reference_cad_analysis import RECORD_PATH, compare_run
    assert HERE.parents[1] / item["record"] == RECORD_PATH, item["record"]
    v, f = record["values"]["outward_w"], field_of(record)
    tri = f["faces"]["body3/extrude2/sketch1/side/right"]
    areas = triangle_areas(f["nodes"], tri)
    got = {"Q_wall": v["body3/hole7/sketch5/wall/p6"], "Q_left": v["body3/extrude2/sketch1/side/left"],
           "Q_end": v["body3/extrude2/sketch1/end"],
           "T_mean_right": float(np.sum(areas * f["T"][tri].mean(axis=1)) / np.sum(areas))}
    for name, measured, want, relative, tau in compare_run({n: got[n] for n in item["names"]}):
        print(f"X1 {name}: {measured:.6g} against {want:.6g}, relative {relative:.2e} (tau {tau:.2e})")


def check_heat(run, step, reply, fixture=None):
    if "code" in step:
        refused(reply, step)
        return None
    assert reply.get("ok"), reply
    record = reply["record"]
    assert node("heat_record", record=record) is True, "Studio's record reader refuses the record"
    run.records.append(record)
    f = field_of(record)
    check_min_ratio(f"heat {run.case['id']}", record["document"], record["settings"], f["nodes"], f["tets"],
                    f["regions"], f["names"])
    if "label" in step:
        run.labelled[step["label"]] = record
    for item in step["expect"]:
        check_item(run, step, record, item, fixture)
    return record


# ---- the other steps ---------------------------------------------------------------------------

def stage3_fixtures_open_as_version_6():
    """V1: every version 5 fixture of the stage 3 corpus reads as the current version (6, and 7 from
    stage 5) and replays with the same measures, references and conditions; saving writes that version
    and reopening gives the same bytes."""
    checked = 0
    for name, fixture in STAGE3["fixtures"].items():
        if fixture["version"] != 5:
            continue
        v6 = node("read", doc=fixture)["doc"]
        assert v6["version"] == cad_replay.DOCUMENT_VERSION, name      # the current version (7 from stage 5)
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
        elif op == "converge":
            converge(run, step)
        elif op == "edit_condition":
            run.document_step(step)
        elif op == "edit_sketch":
            run.document_step(step)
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


def test_rate_rel_applies_the_factor():
    """N1's rate_rel item has factor -1: heat enters the inner wall, so its outward rate is -Q. With
    the factor the error is that of the magnitude; without it, about 2."""
    item = next(e for s in CASES["N1"]["steps"] if s["op"] == "converge" for e in s["errors"] if e["error"] == "rate_rel")
    assert item["factor"] == -1
    q = evaluate(item["formula"], item["params"])
    values = {"outward_w": {item["faces"][0]: -q * (1 + 1e-4)}}
    assert rate_rel(item, values) == pytest.approx(1e-4, rel=1e-6)
    assert rate_rel({k: v for k, v in item.items() if k != "factor"}, values) == pytest.approx(2 + 1e-4, rel=1e-6)


def test_the_quadrature_is_exact_to_degree_5():
    """The rms rule integrates every monomial x^a y^b z^c with a + b + c <= 5 over the reference
    tetrahedron exactly: a! b! c! / (a + b + c + 3)!."""
    lam, w = tetrahedron_rule()
    xyz = lam[:, 1:]
    for a in range(6):
        for b in range(6 - a):
            for c in range(6 - a - b):
                got = float(np.sum(w * xyz[:, 0] ** a * xyz[:, 1] ** b * xyz[:, 2] ** c))
                exact = factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 3)
                assert got == pytest.approx(exact, rel=1e-12, abs=1e-15), (a, b, c)
    # and not to degree 6: the rule is not exact by accident everywhere
    got = float(np.sum(w * xyz[:, 0] ** 6))
    assert got != pytest.approx(factorial(6) / factorial(9), rel=1e-12)


def test_the_number_reader():
    assert value("4800 - 96*pi") == pytest.approx(4800 - 96 * math.pi, rel=1e-15)
    assert value("20 + 10/pi") == pytest.approx(20 + 10 / math.pi, rel=1e-15)
    assert value("5/2") == 2.5 and value(7) == 7.0 and value("125/4*pi") == pytest.approx(125 / 4 * math.pi)
