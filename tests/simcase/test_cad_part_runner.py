# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 5a acceptance corpus (cad_part_cases.json), run from the corpus.

Each wired case is read by its ID from the corpus, the one source of its steps and expected values,
and runs as ``test_case[<ID>]``. Written by the acceptance track, apart from the tracks that implement
stage 5a, and through the product's public paths only:

- STEP files: Studio's routes /api/model3d/cad/step-list and /api/model3d/cad/step-export, with the
  pinned worker;
- document changes: Studio's own document code in Node (drivers/cad_part_driver.cjs: addFeature with the
  condition transfer of workspace-cad-changes.mjs, addImport, the reader), and for materials and
  conditions the stage 4 driver (drivers/cad_analysis_driver.cjs);
- geometry: the worker's replay; meshing and heat: Studio's routes /api/model3d/cad/mesh and
  /api/model3d/cad/heat, read with the stage 4 runner's helpers (heat items, balance, convergence, and
  K2's floor on the smallest V / h_loc^3, which both runners assert).

Expected values come only from the corpus: its measures through cad_part_oracle.expr, its formulas
through cad_analysis_oracle.evaluate, and the stored OCCT values through
test_reference_cad_part.compare_run. A ``faces_where`` predicate is resolved against the current model
to references before a step runs, as a user picks faces; it must select exactly one face (or group).

Mesh checks: each body's mesh volume against the measures (or each solid's stored OCCT volume) within
1e-6 V + s A_curved (s the largest deviation_mm of the body's tags in the PLC, A_curved the curved area
of the body: the stage 4 body bound), or at the planar tolerance for a body with no curved face; and
every face's mesh area within 1e-6 A + s * its chord factor where the measures give one (s the face's
own deviation_mm for a curved face, the body's largest for a planar one: the stage 4 face bound; for the
caps of T3, T4 and T5 the larger of that and the body's largest boundary_sag_mm, by the user's decision
of 2026-12-13), and at the planar tolerance otherwise (sampled planar faces too: a lattice in a plane keeps its area).
Tests need OPENPHYSICS_CAD_WORKER, the compiled meshloom kernel and Node.js; without them they are
skipped, and a skip is not a pass.
"""
import base64
import copy
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402
from simcase.studio import app, cad_mesh, cad_replay  # noqa: E402

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "_support"))
from cad_part_oracle import cone_bounds, expr  # noqa: E402
import test_cad_analysis_runner as S4  # noqa: E402
import test_reference_cad_part as REF  # noqa: E402

DRIVER = HERE / "drivers" / "cad_part_driver.cjs"
CORPUS = json.loads((HERE / "cad_part_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
TOL = CORPUS["tolerances"]
WIRED = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"
         and c.get("runner", "").startswith(f"pytest:tests/simcase/{Path(__file__).name}::")]


@pytest.fixture
def native():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    pytest.importorskip("galerkin")
    if not shutil.which("node"):
        pytest.skip("Node.js runs the document steps")


# ---- helpers -----------------------------------------------------------------------------------

def driver(mode, **given):
    job = subprocess.run(["node", str(DRIVER), mode], input=json.dumps(given), capture_output=True, text=True,
                         timeout=600, env=S4.NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def file_text(entry):
    """A fixture's file entry as the document holds it: the stored file's text, checked against the
    SHA-256 and byte count the corpus records."""
    data = (ROOT / entry["path"]).read_bytes()
    assert hashlib.sha256(data).hexdigest() == entry["sha256"] and len(data) == entry["bytes"], entry["path"]
    return {"id": entry["id"], "name": entry["name"], "sha256": entry["sha256"], "bytes": entry["bytes"],
            "text": data.decode("utf-8")}


def fixture(name):
    """The fixture as Studio reads it: file texts filled in, then Studio's reader (versions 1-7 -> 7)."""
    doc = copy.deepcopy(CORPUS["fixtures"][name])
    if doc.get("files"):
        doc["files"] = [file_text(f) for f in doc["files"]]
    return driver("read", doc=doc)["doc"]


def table(reply):
    return [f for b in reply["bodies"] for f in b["face_table"]]


def replay(doc):
    reply = cad_replay.replay(doc)
    assert reply["ok"], {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return reply


def select(doc, where):
    """The one reference ``where`` selects in the model of ``doc`` (steps: faces_where)."""
    faces = [f for f in table(replay(doc)) if f.get("reference")]
    hits = [f for f in faces if f["surface"] == where["surface"]]
    if "area_mm2" in where:
        want = expr(where["area_mm2"])
        hits = [f for f in hits if abs(f["area_mm2"] - want) <= 1e-6 * want]
    if "centroid_axis" in where:
        i = "xyz".index(where["centroid_axis"])
        pick = max if where["side"] == "max" else min
        best = pick(f["centroid_mm"][i] for f in hits)
        hits = [f for f in hits if abs(f["centroid_mm"][i] - best) <= 1e-9]
    refs = sorted({f["reference"] for f in hits})
    assert len(refs) == 1, (where, refs)
    return refs[0]


def resolved(doc, item):
    """``item`` with its faces_where (one predicate, or a list for an edge entry) replaced by references."""
    item = copy.deepcopy(item)
    if "faces_where" in item:
        where = item.pop("faces_where")
        item["faces"] = sorted(select(doc, w) for w in where) if isinstance(where, list) else [select(doc, where)]
    for e in item.get("edges", []):
        if "faces_where" in e:
            e["faces"] = sorted(select(doc, w) for w in e.pop("faces_where"))
    return item


def refused(got, expect):
    """``got`` (a reply or a driver error) is the refusal ``expect`` names."""
    error = got.get("error", got)
    assert error.get("code") == expect["code"], (expect, got)
    if "path" in expect:
        assert error.get("path") == expect["path"], (expect, error)
    for key, want in expect.get("params", {}).items():
        assert (error.get("params") or {}).get(key) == want, (expect, error)
    return error


def bbox_of(measure):
    b = measure["bbox"]
    return [*b["min"], *b["max"]] if isinstance(b, dict) else list(b)


def check_measures(reply, name):
    """The replay of a model against the measures ``name`` (planar tolerance for every listed face but one the
    measure names in ``area_rel``, which takes that tolerance only when the worker gives it ``spline_edges`` >= 1 on a
    surface not ``bspline``; a
    group's faces by their areas in any order, the unreferenced area, the box, the centroids listed within
    the box tolerance), or the stage 4 measures
    for 'stage4:<name>'."""
    if name.startswith("stage4:"):
        return S4.check_geometry(reply["_doc"], name[7:])
    m = CORPUS["measures"][name]
    rel, box = TOL["planar_area_rel"], TOL["bbox_abs_mm"]
    volume = sum(b["measure"]["volume"] for b in reply["bodies"])
    assert abs(volume - expr(m["volume_mm3"])) <= TOL["planar_volume_rel"] * expr(m["volume_mm3"]), (name, volume)
    lo = np.min([bbox_of(b["measure"])[:3] for b in reply["bodies"]], axis=0)
    hi = np.max([bbox_of(b["measure"])[3:] for b in reply["bodies"]], axis=0)
    assert np.max(np.abs(np.r_[lo, hi] - [expr(x) for x in m["bbox_mm"]])) <= box, (name, lo, hi)
    for body, want in m.get("body_volumes_mm3", {}).items():  # stage 5d: a model of several bodies
        (got,) = [b["measure"]["volume"] for b in reply["bodies"] if b["id"] == body]
        assert abs(got - expr(want)) <= TOL["planar_volume_rel"] * expr(want), (name, body, got)
    by, marked = {}, {}
    for f in table(reply):
        by.setdefault(f.get("reference"), []).append(f["area_mm2"])
        marked.setdefault(f.get("reference"), []).append(f.get("spline_edges", 0) >= 1 and f["surface"] != "bspline")
    for ref, area in m.get("faces", {}).items():
        assert len(by.get(ref, [])) == 1, (name, ref, by.get(ref))
        # the user's decision of 2026-12-18 (W3): a face the measure names in area_rel takes that tolerance
        # (spline_bounded_area_rel), and only if the worker gives it spline_edges >= 1 on a surface not bspline
        key = m.get("area_rel", {}).get(ref)
        if key is not None:
            assert marked[ref] == [True], (name, ref, "named in area_rel without spline_edges on an analytic surface")
        tol = TOL[key] if key is not None else rel
        assert abs(by[ref][0] - expr(area)) <= tol * expr(area), (name, ref, by[ref][0])
    for ref, areas in m.get("groups", {}).items():
        got, want = sorted(by.get(ref, [])), sorted(expr(a) for a in areas)
        assert len(got) == len(want) and all(abs(a - b) <= rel * b for a, b in zip(got, want)), (name, ref, got)
    if "unreferenced_area_mm2" in m:
        assert abs(sum(by.get(None, [])) - expr(m["unreferenced_area_mm2"])) <= rel * expr(m["unreferenced_area_mm2"])
    for ref, at in m.get("centroids_mm", {}).items():  # where a face lies (stage 5c: which end a sweep starts)
        hits = [f["centroid_mm"] for f in table(reply) if f.get("reference") == ref]
        assert len(hits) == 1, (name, ref, len(hits))
        assert np.max(np.abs(np.array(hits[0]) - [expr(x) for x in at])) <= box, (name, ref, hits[0], at)
    if "faces" in m:
        named = set(m["faces"]) | set(m.get("groups", {}))
        assert {r for r in by if r} == named, (name, {r for r in by if r} ^ named)
    return reply


class Run(S4.Run):
    """One case's run, on Studio's routes; the stage 4 Run's heat and mesh routes and records."""

    def mesh(self, h_mm, curve_tolerance_mm=None):
        request = dict(doc=self.doc, h_mm=h_mm)
        if curve_tolerance_mm is not None:
            request["curve_tolerance_mm"] = curve_tolerance_mm
        return self.client.post("/api/model3d/cad/mesh", json=request).json()

    def __init__(self, case):
        cad_mesh._cache.clear()
        self.case, self.client = case, TestClient(app)
        self.doc = fixture(case["start"])
        self.labelled, self.records, self.reused, self.listed = {}, [], [], None

    def document_step(self, step):
        step = resolved(self.doc, step)
        out = S4.node("step", doc=self.doc, step=step)
        assert "doc" in out, (step, out)
        self.doc = out["doc"]

    def step_list(self, entry):
        return self.client.post("/api/model3d/cad/step-list", json=dict(name=entry["name"], text=entry["text"])).json()

    def step_export(self, doc):
        return self.client.post("/api/model3d/cad/step-export", json=dict(doc=doc)).json()


# ---- steps -------------------------------------------------------------------------------------

def step_list(run, step):
    reply = run.step_list(run.doc["files"][0])
    expect = step["expect"]
    if "code" in expect:
        refused(reply, expect)
        return
    assert reply.get("ok"), reply
    solids = reply["solids"]
    print(f"{run.case['id']} list: " + "; ".join(f"item {s['item']} occ {s['occurrence']} closed {s['closed']} "
                                                  f"V {s['measure']['volume']!r}" for s in solids))
    assert len(solids) == expect["solids"], solids
    for key in ("items", "closed", "occurrence"):
        if key in expect:
            assert [s[{"items": "item"}.get(key, key)] for s in solids] == expect[key], (key, solids)
    for s, v in zip(solids, expect.get("volume_mm3", [])):
        assert abs(s["measure"]["volume"] - expr(v)) <= TOL["planar_volume_rel"] * expr(v), (s, v)
    for s, b in zip(solids, expect.get("bbox_mm", [])):
        assert np.max(np.abs(np.array(bbox_of(s["measure"])) - [expr(x) for x in b])) <= TOL["bbox_abs_mm"], (s, b)
    run.listed = reply


def import_listed(run, step):
    solid = run.listed["solids"][step["solid"]]
    entry = run.doc["files"][0]
    made = driver("add_import", doc=run.doc, name=entry["name"], text=entry["text"],
                  solids=[{"item": solid["item"], "occurrence": solid["occurrence"]}])
    assert "doc" in made, made
    assert made["bodies"] == [step["body"]], made["bodies"]
    run.doc = made["doc"]


def check_solid(run, step):
    expect = step["expect"]
    reply = replay(run.doc)
    (body,) = reply["bodies"]
    volume, box = body["measure"]["volume"], bbox_of(body["measure"])
    print(f"{run.case['id']} solid: V {volume!r} box {box} faces {len(body['face_table'])} import {body.get('import')}")
    assert abs(volume - expr(expect["volume_mm3"])) <= expect["volume_abs_mm3"], volume
    assert np.max(np.abs(np.array(box) - expect["bbox_mm"])) <= expect["bbox_abs_mm"], box
    assert len(body["face_table"]) == expect["faces"]
    for key, least in expect.get("repaired_min", {}).items():
        assert body["import"]["repaired"][key] >= least, body["import"]


def check_reference(run, step):
    reply = replay(run.doc)
    (body,) = reply["bodies"]
    solid = dict(volume=body["measure"]["volume"], area=body["measure"]["area"], bbox=bbox_of(body["measure"]),
                 faces=len(body["face_table"]))
    print(f"{run.case['id']} vs OCCT: {solid}")
    assert REF.compare_run(step["reference"], solid) == []


def one_instance_assembly(doc, instance):
    """The part ``doc`` as the one fixed instance ``instance`` of an assembly (contract version 13)."""
    part = {k: copy.deepcopy(doc[k]) for k in ("next_id", "files", "workplanes", "commands")}
    return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Acceptance assembly", "unit": "mm",
            "next_id": 1000, "parts": [dict(id="partdef1", name="partdef1", **part)],
            "instances": [{"id": instance, "part": "partdef1"}],
            "constraints": [{"id": "ac1", "kind": "fixed", "instance": instance}], "materials": [], "bodies": [],
            "interfaces": [], "conditions": [], "studies": []}


def check_replay(run, step):
    """The replay of the model, or of the model as the one instance ``in_assembly`` of an assembly: accepted, or
    (open cases of stage 5, MQ10) refused as ``expect`` names, the refusal naming its cause."""
    doc = one_instance_assembly(run.doc, step["in_assembly"]) if "in_assembly" in step else run.doc
    expect = step.get("expect") or {}
    if "code" in expect:
        error = refused(cad_replay.replay(doc), expect)
        print(f"{run.case['id']} replay{' in an assembly' if 'in_assembly' in step else ''}: {error.get('code')} "
              f"{error.get('params')}")
        return
    replay(doc)


def round_trip(run, step):
    expect = step["expect"]
    if "code" in expect:
        # open cases of stage 5 (MQ10): a model the kernel exports but cannot read back; the import's refusal names
        # its cause (the replay of the model itself is refused, so nothing is compared)
        exported = run.step_export(run.doc)
        assert exported.get("ok"), exported
        listed = run.step_list({"name": "round-trip.step", "text": exported["text"]})
        assert listed.get("ok") and len(listed["solids"]) == expect["solids"], listed
        doc = {"format": "openphysics-cad", "version": 9, "name": "Round trip", "unit": "mm", "next_id": 4,
               "files": [{"id": "file1", "name": "round-trip.step", "sha256": exported["sha256"],
                          "bytes": exported["bytes"], "text": exported["text"]}],
               "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                               "item": s["item"], "occurrence": s["occurrence"]}
                                              for s in listed["solids"]],
               "materials": [], "bodies": [], "interfaces": [], "conditions": []}
        error = refused(cad_replay.replay(doc), expect)
        print(f"{run.case['id']} round trip: exported {exported['bytes']} bytes, read back {error.get('code')} "
              f"{(error.get('params') or {}).get('reason')}")
        return
    original = replay(run.doc)
    exported = run.step_export(run.doc)
    assert exported.get("ok"), exported
    listed = run.step_list({"name": "round-trip.step", "text": exported["text"]})
    assert listed.get("ok"), listed
    assert len(listed["solids"]) == expect["solids"] and all(s["closed"] for s in listed["solids"]), listed["solids"]
    blank = driver("read", doc={"format": "openphysics-cad", "version": 7, "name": "Round trip", "unit": "mm",
                                "next_id": 1, "files": [], "workplanes": [], "commands": [], "materials": [],
                                "bodies": [], "interfaces": [], "conditions": []})["doc"]
    made = driver("add_import", doc=blank, name="round-trip.step", text=exported["text"],
                  solids=[{"item": s["item"], "occurrence": s["occurrence"]} for s in listed["solids"]])
    assert "doc" in made, made
    back = replay(made["doc"])
    tol = TOL["round_trip"]
    assert [len(b["face_table"]) for b in back["bodies"]] == expect["faces"]
    # the read-back model has the original's bodies and faces, so the pairs below compare them all
    assert len(back["bodies"]) == len(original["bodies"]), (len(original["bodies"]), len(back["bodies"]))
    assert [len(b["face_table"]) for b in original["bodies"]] == expect["faces"]
    for a, b in zip(original["bodies"], back["bodies"]):
        va, vb = a["measure"]["volume"], b["measure"]["volume"]
        fa, fb = sorted(f["area_mm2"] for f in a["face_table"]), sorted(f["area_mm2"] for f in b["face_table"])
        print(f"{run.case['id']} round trip {a['id']}: V {va!r} -> {vb!r}, {len(fa)} faces, "
              f"largest face difference {max(abs(x - y) / x for x, y in zip(fa, fb)):.2e}, {exported['bytes']} bytes")
        assert abs(va - vb) <= tol["rel"] * va
        assert all(abs(x - y) <= tol["rel"] * x for x, y in zip(fa, fb))
        assert np.max(np.abs(np.array(bbox_of(a["measure"])) - bbox_of(b["measure"]))) <= tol["bbox_abs_mm"]
    run.doc = made["doc"]


def edit(run, step):
    expect = step["expect"]
    before = copy.deepcopy(run.doc)
    if "change" in step:
        # L7: a parameter of an existing command changed through Studio's editFeature
        change = dict(step["change"])
        out = driver("edit_feature", doc=run.doc, id=change.pop("command"), set=change)
        if "code" in expect:
            refused(out, expect)
            assert run.doc == before
            return
        assert "doc" in out, out
        run.doc = out["doc"]
        check_conditions(run, expect)
        return
    command = resolved(run.doc, step["add_command"])
    if expect.get("entry_kept_as_written"):
        # section 6: readers accept either order of an edge's faces and keep it as written (writers,
        # addFeature among them, order the pair), so the command is read as a saved document holds it
        written = {**run.doc, "commands": [*run.doc["commands"], command],
                   "next_id": max(run.doc["next_id"], 1 + max(int(re.search(r"\d+$", i).group()) for i in
                                                            [command["id"]] + [e["id"] for e in command["edges"]]))}
        out = driver("read", doc=written)
        assert "doc" in out, out
        assert out["doc"]["commands"][-1]["edges"][0]["faces"] == command["edges"][0]["faces"]
        run.doc = out["doc"]
        reply = replay(run.doc)
        reply["_doc"] = run.doc
        check_measures(reply, expect["geometry"])
        return
    out = driver("add_command", doc=run.doc, command=command)
    if "code" in expect:
        error = refused(out, expect)
        if "max_mm_range" in expect:
            low, high = expect["max_mm_range"]
            got = (error.get("params") or {}).get("max_mm")
            if got is not None:
                assert low < got <= high and float(f"{got:.{expect.get('max_mm_figures', 17)}g}") == got, got
        assert run.doc == before
        return
    assert "doc" in out, out
    run.doc = out["doc"]
    check_conditions(run, expect)
    if "geometry" in expect:
        reply = replay(run.doc)
        reply["_doc"] = run.doc
        check_measures(reply, expect["geometry"])
    if "volume_mm3" in expect:
        # the kernel's volume of the built body, exact surfaces: the planar tolerance
        assert expect.get("tol") == "planar_volume_rel", expect.get("tol")
        body_bound(replay(run.doc), expr(expect["volume_mm3"]))


def check_conditions(run, expect):
    if "conditions" in expect:
        # each unresolved entry on the keys the corpus lists (face and reason; Studio adds candidates)
        got = [{"kelvin": c.get("kelvin"), "faces": c["faces"],
                "unresolved": [{k: u[k] for k in ("face", "reason")} for u in c.get("unresolved", [])]}
               for c in run.doc["conditions"]]
        assert got == expect["conditions"], got
    if "faces_without_condition_include" in expect:
        held = {f for c in run.doc["conditions"] for f in c["faces"]}
        assert not held & set(expect["faces_without_condition_include"])
        names = {f["reference"] for f in table(replay(run.doc)) if f.get("reference")}
        assert set(expect["faces_without_condition_include"]) <= names


def body_bound(reply, want):
    """A built body's volume with curved faces, by the kernel, against a closed form: within the
    planar tolerance (the kernel measures exact surfaces)."""
    volume = sum(b["measure"]["volume"] for b in reply["bodies"])
    assert abs(volume - want) <= TOL["planar_volume_rel"] * want, (volume, want)


def check_mesh(run, step):
    """Each body's mesh volume within 1e-6 V + s A_curved (s the largest deviation_mm of the body's tags,
    A_curved the area of its curved faces in the replay's face table, which the case's check steps hold to
    the measures), against the measures or the stored OCCT volume of each solid; every face's (and group's)
    mesh area by its chord factor or at the planar tolerance, except the curved faces the step lists in
    area_unbounded (free-form faces, for which no area bound is derived) and none with volume_only (faces
    the measures do not fix); the sampled faces named by the step; the inscribed signs the measures write;
    and K2's floor (not for a step with k2 "not_applied": X3, stage 7c section 3.3, records the ratio)."""
    h = step["h_mm"]
    tol = step.get("curve_tolerance_mm")  # the run's optional chord tolerance on curved faces
    expect = step["expect"]
    reply = run.mesh(h, tol)
    if "code" in expect:  # open cases of stage 5 (MQ10): the mesh route refuses with its cause
        error = refused(reply, expect)
        print(f"{run.case['id']} mesh h {h} tol {tol}: {error.get('code')} {error.get('params')}")
        return reply
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    solid = cad_replay.replay(run.doc, for_mesh=True, h_mm=h, curve_tolerance_mm=tol)
    assert solid["ok"], solid
    curved = solid["plc"]["curved"]
    mesh = cad_mesh.unpack_mesh(reply["volume_mesh"])
    bodies = mesh["bodies"]
    assert sorted(bodies) == sorted(b["id"] for b in solid["bodies"]), (bodies, [b["id"] for b in solid["bodies"]])
    faces = {b["id"]: b["face_table"] for b in solid["bodies"]}
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    each = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6
    volume = {b: float(each[mesh["regions"] == i].sum()) for i, b in enumerate(bodies)}
    largest = {b: max([c["deviation_mm"] for c in curved if b in cad_mesh.tag_bodies(c["tag"])], default=0.0)
               for b in bodies}
    area_curved = {b: sum(f["area_mm2"] for f in faces[b] if f["surface"] != "plane") for b in bodies}
    if "geometry" in expect:
        m = CORPUS["measures"][expect["geometry"]]
        if "body_volumes_mm3" in m:  # stage 5d: a volume for each body
            want = {b: expr(v) for b, v in m["body_volumes_mm3"].items()}
            assert sorted(want) == sorted(bodies), (expect["geometry"], sorted(want), bodies)
        else:
            # one volume: a model of one body (several need body_volumes_mm3)
            assert len(bodies) == 1, f"{expect['geometry']}: measures of one volume for {bodies}"
            want = {bodies[0]: expr(m["volume_mm3"])}
    else:
        m = None
        ref = REF.values(expect["volume_against_reference"])
        # one stored volume per solid, in the order the file lists them and the import makes bodies
        assert len(ref["volume"]) == len(bodies), (ref["volume"], bodies)
        want = {b: float(v) for b, v in zip([b["id"] for b in solid["bodies"]], ref["volume"])}
    for b in bodies:
        bound = 1e-6 * want[b] + largest[b] * area_curved[b] if area_curved[b] else TOL["planar_volume_rel"] * want[b]
        if "volume_sag_factor" in expect:
            # stage 5d (MF4): the derived bound. deviation_mm is the largest distance of a triangle's centroid
            # from the surface, and over a triangle whose corners lie on a surface the gap's mean is 3/4 of its
            # value at the centroid (to first order), so |dV| <= 3/4 s A_curved while s <= rho_min / 8
            rho = expect["volume_rho_min_mm"]
            assert largest[b] <= rho / 8, ("first order", largest[b], rho)
            bound = 1e-6 * want[b] + expect["volume_sag_factor"] * largest[b] * area_curved[b]
        print(f"{run.case['id']} mesh h {h} {b}: {int((mesh['regions'] == bodies.index(b)).sum())} tetrahedra, "
              f"V {volume[b]!r} want {want[b]!r} (bound {bound:.3e}, s {largest[b]:.3e})")
        assert abs(volume[b] - want[b]) <= bound, (b, volume[b], want[b], bound)
    unbounded = set(expect.get("area_unbounded", []))  # free-form faces: no derived area bound (stage 5c)
    if m is not None and not expect.get("volume_only"):
        # each face's (each group's) mesh area: within 1e-6 A + s * factor where the measures give a chord
        # factor (s the face's own deviation_mm for a curved face, the body's largest for a planar one;
        # tolerances.chord), else at the planar tolerance; a curved model must give its factors
        (body,) = bodies
        assert not area_curved[body] or "chord_area_per_sag_mm" in m, f"{expect['geometry']}: no chord factors"
        nodes_mm = mesh["nodes_m"] * 1e3
        area = {t: float(S4.triangle_areas(nodes_mm, tri).sum()) for t, tri in mesh["faces"].items()}
        sag = {c["tag"]: c["deviation_mm"] for c in curved}
        surface = {f["reference"]: f["surface"] for f in faces[body] if f.get("reference")}
        factors = {k: expr(v) for k, v in m.get("chord_area_per_sag_mm", {}).items()}
        # T3, T4 and T5 only (the user's approval of 2026-12-11): a cone face's bound adds the derived rim term
        rims = {k: cone_bounds(*v, h, tol=tol)["boundary_mm2"] for k, v in m.get("chord_cone_rims", {}).items()}
        # T3, T4 and T5's caps only (the user's decision of 2026-12-13, option A2): a cap's s is the larger of
        # the body's s and the largest boundary_sag_mm of the body's curved tags, the chord sag of the sampled
        # boundary curves the PLC reports apart from deviation_mm; the volume bound keeps s
        capped = set(m.get("chord_cap_boundary_sag", []))
        rim_sag = max((c["boundary_sag_mm"] for c in curved if body in cad_mesh.tag_bodies(c["tag"])),
                      default=0.0) if capped else 0.0
        listed = {**{k: expr(v) for k, v in m["faces"].items()},
                  **{k: sum(expr(a) for a in v) for k, v in m.get("groups", {}).items()}}
        if "unreferenced_area_mm2" in m:
            rest = [t for t in area if t.startswith("?")]
            area["unreferenced"] = sum(area[t] for t in rest)
            listed["unreferenced"] = expr(m["unreferenced_area_mm2"])
            if "chord_unreferenced_per_sag_mm" in m:
                factors["unreferenced"] = expr(m["chord_unreferenced_per_sag_mm"])
                sag["unreferenced"] = max((sag[t] for t in rest if t in sag), default=largest[body])
                surface["unreferenced"] = "curved"
        worst, at = 0.0, None
        for label, exact in listed.items():
            if label in unbounded:
                assert label not in factors and surface[label] != "plane", label
                continue
            if label in factors:
                s_f = sag[label] if surface[label] != "plane" else largest[body]
                if label in capped:
                    assert surface[label] == "plane", label
                    s_f = max(s_f, rim_sag)
                bound = 1e-6 * exact + s_f * factors[label] + rims.get(label, 0.0)
            else:
                bound = TOL["planar_area_rel"] * exact
            assert abs(area[label] - exact) <= bound, (label, area[label], exact, bound)
            if abs(area[label] - exact) / bound >= worst:
                worst, at = abs(area[label] - exact) / bound, label
        print(f"{run.case['id']} mesh h {h}: {len(listed)} face areas, {len(factors)} by chord factor, the largest "
              f"error {worst:.2f} of its bound ({at})")
    if expect.get("inscribed"):
        check_inscribed(m, volume, want)
    if "plc_sampled" in expect:
        tags = {c["tag"]: c for c in curved}
        assert set(expect["plc_sampled"]) <= set(tags), sorted(tags)
        assert not set(expect["plc_one_facet"]) & set(tags), sorted(tags)
        if "plc_sampling" in expect:  # stage 5c: how each sampled face was sampled, as the PLC reports it
            assert all(tags[t].get("sampling") == expect["plc_sampling"] for t in expect["plc_sampled"]), (
                expect["plc_sampling"], {t: tags[t].get("sampling") for t in expect["plc_sampled"]})
        worst = max(expect["plc_sampled"], key=lambda t: tags[t]["deviation_mm"])
        assert tags[worst]["deviation_mm"] <= expect["sampled_deviation_max_mm"], (
            "deviation_mm", worst, tags[worst]["deviation_mm"], expect["sampled_deviation_max_mm"])
        if "sampled_min_angle_min_deg" in expect:  # stage 5d: each sampled face's smallest triangle angle
            flattest = min(expect["plc_sampled"], key=lambda t: tags[t]["min_angle_deg"])
            print(f"{run.case['id']} mesh h {h}: smallest sampled angle "
                  f"{tags[flattest]['min_angle_deg']:.2f} ({flattest})")
            assert tags[flattest]["min_angle_deg"] >= expect["sampled_min_angle_min_deg"], (
                "min_angle_deg", flattest, tags[flattest]["min_angle_deg"], expect["sampled_min_angle_min_deg"])
    if expect.get("k2") == "not_applied":
        # stage 7c section 3.3: K2's floor is not applied to X3; its smallest V / h_loc^3 is recorded, not bounded
        ratio = min_ratio(run.doc, h, tol, mesh)
        print(f"mesh {run.case['id']}: min V/h_loc^3 {ratio:.3e} at h {h} mm (K2 not applied, recorded only)")
        return reply
    ratio = S4.check_min_ratio(f"mesh {run.case['id']}", run.doc, {"h_mm": h, "curve_tolerance_mm": tol},
                               mesh["nodes_m"], mesh["tetrahedra"], mesh["regions"], mesh["bodies"])
    if "min_ratio_min" in expect:  # stage 5d: a step's own floor on V / h_loc^3, above K2's
        assert ratio >= expect["min_ratio_min"], ("min_ratio", ratio, expect["min_ratio_min"])
    return reply


def min_ratio(doc, h_mm, curve_tolerance_mm, mesh):
    """The smallest V / h_loc^3 of a mesh, as S4.check_min_ratio computes it, without K2's floor (stage 7c
    section 3.3: recorded for X3, not bounded)."""
    prepared, refusal = cad_mesh.prepare(doc, h_mm, curve_tolerance_mm)
    assert refusal is None, refusal
    sizes = cad_mesh.SizeField(prepared["doc"], cad_mesh.Plc(prepared["solid"]), h_mm)
    p = np.asarray(mesh["nodes_m"])[np.asarray(mesh["tetrahedra"])] * 1e3
    volumes, centroids = np.linalg.det(p[:, 1:] - p[:, :1]) / 6, p.mean(axis=1)
    regions = np.asarray(mesh["regions"])
    return min(float((volumes[regions == i] / sizes.at(centroids[regions == i], body) ** 3).min())
               for i, body in enumerate(mesh["bodies"]) if np.any(regions == i))


SIGNS = {"le": lambda got, exact: got <= exact * (1 + 1e-12), "ge": lambda got, exact: got >= exact * (1 - 1e-12)}


def check_inscribed(m, volume, want):
    """``inscribed: true`` (tolerances.inscribed): the signs the measures write, and none where they write
    none. The stage 5 measures write a body's sign as inscribed_volume_sign; a face's sign has no place in
    them yet, so a measure that names one is refused here rather than read past."""
    assert m is not None, "inscribed is read against measures"
    unknown = {k for k in m if "sign" in k} - {"inscribed_volume_sign"}
    assert not unknown, f"signs this runner does not read: {unknown}"
    if "inscribed_volume_sign" in m:
        (body,) = volume
        sign = m["inscribed_volume_sign"]
        assert SIGNS[sign](volume[body], want[body]), (body, sign, volume[body], want[body])


OWN_ITEMS = {"record_document", "recompute_from_record"}


def heat(run, step):
    items = [resolved(run.doc, item) for item in step["expect"]]
    record = S4.check_heat(run, {**step, "expect": [i for i in items if i["quantity"] not in OWN_ITEMS]},
                           run.heat(run.doc, h_mm=step["h_mm"]))
    for item in items:
        if item.get("faces_of_group"):
            held = [f for f in table(replay(run.doc)) if f.get("reference") == item["faces"][0]]
            assert len(held) == item["faces_of_group"], held
        if item["quantity"] == "record_document":
            # V4: the record embeds the current (version 16) document with its files' text
            doc = record["document"]
            assert doc["version"] == item["version"]
            got = [hashlib.sha256(f["text"].encode("utf-8")).hexdigest() for f in doc["files"]]
            assert got == item["files_text_sha256"] == [f["sha256"] for f in doc["files"]], got
        elif item["quantity"] == "recompute_from_record":
            # the record alone, with no other copy of the file, recomputes to the same values
            again = run.heat(record["document"], h_mm=record["settings"]["h_mm"])
            assert again.get("ok"), again
            a, b = record["values"]["outward_w"], again["record"]["values"]["outward_w"]
            assert a.keys() == b.keys() and all(abs(a[k] - b[k]) <= 1e-12 * max(1.0, abs(a[k])) for k in a), (a, b)
    return record


def upgrade(run, step):
    """V1 and V5: the fixture read as the current version (7 in stage 5a, 8 in stage 5b, 9 in stage 5c,
    10 in stage 6a, 11 in stage 6b, 12 in stage 6c, 13 in stage 7a, 14 since stage 7b) is the oracle's upgrade (files [] after next_id, then the version,
    then studies [] after conditions, then the version), and replays and meshes as the fixture does on the same worker: the same measures
    and the same mesh key."""
    from cad_parametric_oracle import upgrade_v4, upgrade_v5, upgrade_v6, upgrade_v7, upgrade_v8, upgrade_v9, upgrade_v10, upgrade_v11, upgrade_v12, upgrade_v13, upgrade_v14, upgrade_v15
    raw = CORPUS["fixtures"][run.case["start"]]
    expect = step["expect"]
    old = upgrade_v5(upgrade_v4(raw) if raw["version"] == 4 else raw) if raw["version"] < 6 else raw
    want = old
    for version, step_up in ((6, upgrade_v6), (7, upgrade_v7), (8, upgrade_v8), (9, upgrade_v9), (10, upgrade_v10), (11, upgrade_v11), (12, upgrade_v12), (13, upgrade_v13), (14, upgrade_v14), (15, upgrade_v15)):
        if want["version"] == version:
            want = step_up(want)
    assert json.dumps(run.doc) == json.dumps(want), "the upgrade is not the oracle's, key order included"
    assert run.doc["version"] == expect["version"]
    if "files" in expect:
        assert run.doc["files"] == expect["files"]
    a, b = replay(raw), replay(run.doc)
    assert [x["measure"] for x in a["bodies"]] == [x["measure"] for x in b["bodies"]]
    assert table(a) == table(b)
    h = expect["same_mesh_key_h_mm"]
    ka = run.client.post("/api/model3d/cad/mesh", json=dict(doc=raw, h_mm=h)).json()
    kb = run.mesh(h)
    assert ka.get("ok") and kb.get("ok"), (ka.get("code"), kb.get("code"))
    assert ka["key"] == kb["key"], (ka["key"], kb["key"])


def save_load(run, step):
    """V2: a document saved to a session file and read back keeps each file's text byte for byte."""
    back = driver("save_reopen", doc=run.doc)["doc"]
    assert back == run.doc
    got = [hashlib.sha256(f["text"].encode("utf-8")).hexdigest() for f in back["files"]]
    assert got == step["expect"]["files_text_sha256"]
    if step["expect"].get("crlf_kept"):
        assert all("\r\n" in f["text"] for f in back["files"])


def mesh_count(run, step):
    expect = step["expect"]
    for h, most, independent in zip(step["h_mm"], expect["tetrahedra_max"], expect["independent"]):
        started = time.perf_counter()
        reply = run.mesh(h)
        seconds = time.perf_counter() - started
        assert reply.get("ok"), reply
        count = len(cad_mesh.unpack_mesh(reply["volume_mesh"])["tetrahedra"])
        solid = cad_replay.replay(run.doc, for_mesh=True, h_mm=h)
        sampled = {c["tag"]: c["triangles"] for c in solid["plc"]["curved"]}
        areas = {f["reference"]: f["area_mm2"] for f in table(solid)}
        ratios = {t: round(n / (areas[t] / (0.433 * h * h)), 2) for t, n in sampled.items() if t in areas}
        print(f"{run.case['id']} h {h}: {count} tetrahedra ({count / independent:.2f} x independent, bound {most}), "
              f"{seconds:.1f} s; triangles / (area / 0.433 h^2): {ratios}")
        near = near_walls(cad_mesh.unpack_mesh(reply["volume_mesh"]), sampled, 1.0) if sampled else None
        if near is not None:
            print(f"{run.case['id']} h {h}: {near:.1%} of tetrahedra have their centroid within 1 mm of a node of the "
              f"sampled curved walls (a lower bound on the share within 1 mm of those walls)")
        assert count <= most and count <= expect["ratio_max"] * independent, (h, count, most)


def near_walls(mesh, tags, distance_mm):
    """The share of tetrahedra whose centroid lies within ``distance_mm`` of a node of the faces ``tags``
    (the sampled curved walls; caps left out, which on a thin ring are near every point); the distance to
    the nearest such node is at least that to the walls, so this is a lower bound on the share within
    that distance of the walls (a recorded number, not a bound)."""
    nodes = mesh["nodes_m"] * 1e3
    wall = nodes[np.unique(np.concatenate([mesh["faces"][t].ravel() for t in tags]))]
    centroids = nodes[mesh["tetrahedra"]].mean(axis=1)
    near = 0
    for i in range(0, len(centroids), 2000):
        d2 = ((centroids[i:i + 2000, None, :] - wall[None, :, :]) ** 2).sum(axis=2).min(axis=1)
        near += int((d2 <= distance_mm ** 2).sum())
    return near / len(centroids)


def read_document(run, step):
    doc = copy.deepcopy(run.doc)
    for pointer, value in step["mutate"].items():
        *parents, last = pointer.split("/")
        target = doc
        for part in parents:
            target = target[int(part)] if isinstance(target, list) else target[part]
        key = int(last) if isinstance(target, list) else last
        target[key] = target[key] + 1 if value == "+1" else value
    out = driver("read", doc=doc)
    expect = step["expect"]
    if expect.get("ok"):
        assert "doc" in out, out
    else:
        refused(out, expect)


def add_file(run, step):
    expect = step["expect"]
    if "path" in step:
        data = (ROOT / step["path"]).read_bytes()
    else:
        source = (ROOT / step["generate"]["from"]).read_bytes()
        pad = step["generate"]["pad_comment_to_bytes"] - len(source)
        marker = b"DATA;\n"
        assert pad > len(b"/**/\n") and marker in source
        data = source.replace(marker, marker + b"/*" + b" " * (pad - len(b"/**/\n")) + b"*/\n", 1)
        assert len(data) == step["generate"]["pad_comment_to_bytes"]
    # the bytes as Studio's File › Import CAD file… reads them: strict UTF-8, no control character, one file's
    # limit (J1's encoding refusal comes from here, before any request)
    before = copy.deepcopy(run.doc)
    decoded = driver("decode", bytes_b64=base64.b64encode(data).decode("ascii"))
    if "error" in decoded:
        assert "code" in expect, decoded
        refused(decoded, expect)
        assert run.doc == before
        return
    text = decoded["text"]
    assert text.encode("utf-8") == data  # nothing converted: a byte order mark and every CR kept
    listed = run.step_list({"name": "added.step", "text": text}) if "code" not in expect else None
    solids = [{"item": s["item"], "occurrence": s["occurrence"]} for s in listed["solids"][:1]] if listed else [{"item": 1, "occurrence": [0]}]
    out = driver("add_import", doc=run.doc, name="added.step", text=text, solids=solids)
    if "code" in expect:
        refused(out, expect)
        assert run.doc == before
        return
    assert "doc" in out, out
    run.doc = out["doc"]
    if "files" in expect:
        assert len(run.doc["files"]) == expect["files"]
    if "total_bytes" in expect:
        assert sum(f["bytes"] for f in run.doc["files"]) == expect["total_bytes"]
    if "reused" in expect:
        assert out["file"] == expect["reused"]


def export_step(run, step):
    refused(run.step_export(run.doc), step["expect"])


def replay_plc(run, step):
    """Stage 5d (X3b): the replay for meshing at h_mm samples every face: it is not refused, and every curved
    face of the model (each face whose surface is not a plane) has an entry in the PLC's curved list. With
    time_limit "lifted" the worker runs without Studio's time limit: the step checks the sampling, not its
    time (a mesh step checks the route within its limits). With time_max_s (stage 7c, X3t) the replay, timed
    around cad_replay.replay (the worker's --plc request and reading its reply), takes at most that many seconds;
    with sampling "not_checked" (X3t only) the step checks that time and no refusal, not the sampling."""
    expect = step["expect"]
    limit = cad_replay.time_limit
    if expect.get("time_limit") == "lifted":
        cad_replay.time_limit = lambda doc: 3600.0
    try:
        started = time.perf_counter()
        solid = cad_replay.replay(run.doc, for_mesh=True, h_mm=step["h_mm"],
                                  curve_tolerance_mm=step.get("curve_tolerance_mm"))
        seconds = time.perf_counter() - started
    finally:
        cad_replay.time_limit = limit
    assert solid.get("ok"), {k: solid.get(k) for k in ("code", "params", "refused")}
    if expect.get("sampling") == "not_checked":
        # stage 7c (X3t): the timing case checks the replay's time only; the sampling stays X3b's check
        print(f"{run.case['id']} replay h {step['h_mm']}: {seconds:.2f} s (sampling not checked)")
        assert seconds <= expect["time_max_s"], ("replay time", round(seconds, 2), expect["time_max_s"])
        return
    curved = {c["tag"] for c in solid["plc"]["curved"]}
    faces = [f for b in solid["bodies"] for f in b["face_table"] if f["surface"] != "plane"]
    missing = sorted(f["reference"] for f in faces if f["reference"] not in curved)
    print(f"{run.case['id']} replay h {step['h_mm']}: {len(curved)} curved entries, {len(faces)} curved faces, "
          f"{seconds:.2f} s")
    assert not missing, missing[:10]
    if "time_max_s" in expect:
        # stage 7c section 3.4 (X3t): an absolute drift alarm on the replay's time, not a fraction of any limit
        assert seconds <= expect["time_max_s"], ("replay time", round(seconds, 2), expect["time_max_s"])


STEPS = {"step_list": step_list, "import_listed": import_listed, "check_solid": check_solid,
         "check_reference": check_reference, "round_trip": round_trip, "edit": edit, "mesh": check_mesh,
         "heat": heat, "mesh_count": mesh_count, "read_document": read_document, "add_file": add_file,
         "export": export_step, "upgrade": upgrade, "save_load": save_load, "replay_plc": replay_plc}


def other_runner(step):
    """K1, G1 and K2's runner steps: stage 4 cases by the stage 4 runner, the stage 3 corpus's runners as
    pytest node IDs, and K2's floor."""
    name = step["runner"]
    single = re.fullmatch(r"pytest:tests/simcase/test_cad_analysis_runner\.py::test_case\[(\w+)\]", name)
    if single:
        S4.run_case(single.group(1))
    elif name == "pytest:tests/simcase/test_cad_analysis_runner.py":
        for cid in S4.WIRED:
            S4.run_case(cid)
    elif name == "every runner that tests/simcase/cad_parametric_cases.json names":
        stage3 = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))
        ids = sorted({c["runner"][len("pytest:"):] for c in stage3["cases"] if c.get("runner")})
        job = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *ids], cwd=ROOT,
                             capture_output=True, text=True, timeout=3600)
        print(job.stdout[-400:])
        assert job.returncode == 0, job.stdout[-2000:]
    elif name.startswith("every wired mesh, heat and converge step"):
        # K2 holds inside every run: both runners assert the floor through S4.check_min_ratio on each mesh
        # and heat reply. Here: the floor is K2's, and this runner's mesh and heat paths go through it.
        # This step proves the wiring only; the values are proven by the other wired cases' runs, so K2
        # passing means something only in a job that also runs them (the stage 4 and stage 5 runners).
        import inspect
        assert S4.sliver_floor() == step["expect"]["min_ratio_min"]
        assert "check_min_ratio" in inspect.getsource(check_mesh)
        assert "check_min_ratio" in inspect.getsource(S4.check_heat) and "check_min_ratio" in inspect.getsource(S4.check_mesh)
    else:
        raise AssertionError(f"no runner for {name}")


def run_case(case_id):
    case = CASES[case_id]
    run = Run(case)
    for step in case["steps"]:
        op = step["op"]
        if op in ("set_material", "set_condition"):
            run.document_step(step)
        elif op == "check":
            reply = replay(run.doc)
            reply["_doc"] = run.doc
            if step.get("volume_only"):
                m = CORPUS["measures"][step["geometry"]]
                (body,) = reply["bodies"]
                assert abs(body["measure"]["volume"] - expr(m["volume_mm3"])) <= TOL["planar_volume_rel"] * expr(m["volume_mm3"])
                assert np.max(np.abs(np.array(bbox_of(body["measure"])) - [expr(x) for x in m["bbox_mm"]])) <= TOL["bbox_abs_mm"]
            else:
                check_measures(reply, step["geometry"])
        elif op == "check_replay":
            check_replay(run, step)
        elif op == "converge":
            S4.converge(run, {**step, "errors": [resolved(run.doc, e) for e in step["errors"]]})
        elif op == "runner":
            other_runner(step)
        elif op in STEPS:
            STEPS[op](run, step)
        else:
            raise AssertionError(f"{case_id}: no runner for step {op}")
    return run


if WIRED:  # no parametrized test without a wired case: an empty one would be a skip, and a skip is no pass
    @pytest.mark.parametrize("case_id", WIRED)
    def test_case(native, case_id):
        assert CASES[case_id]["runner"] == f"pytest:tests/simcase/{Path(__file__).name}::test_case[{case_id}]"
        run_case(case_id)


#: runners other than this file that a wired case of this corpus may name: G1 has its own file, so the
#: test shards can place its stage 3 and 4 reruns apart from this runner
OTHER_RUNNERS = {"pytest:tests/simcase/test_cad_part_regression.py::test_case[G1]"}


def test_the_wired_cases_name_this_runner_and_the_others_none():
    """A wired case runs: it names this file's test_case[<its ID>] (or a runner listed above), so a
    misspelt or missing runner cannot leave a wired case that nothing runs."""
    runner = f"pytest:tests/simcase/{Path(__file__).name}::test_case[{{}}]"
    for c in CORPUS["cases"]:
        assert c["status"] in ("wired", "registered"), (c["id"], c["status"])
        if c["status"] == "wired":
            assert c.get("runner") in (runner.format(c["id"]), *OTHER_RUNNERS), (c["id"], c.get("runner"))
            assert c["id"] in WIRED or c["runner"] in OTHER_RUNNERS, c["id"]
        else:
            assert "runner" not in c, c["id"]


def test_the_face_table_counts_spline_edges_only_on_analytic_faces_that_have_them(native):
    """W3's offset top disc (#84, a plane) has one B-spline boundary edge and the upper band of the group #102
    (a cylinder, 50 pi mm2) two: the worker's face table gives spline_edges there and omits the key on every
    other face; W1, the same part before the offset, has no B-spline edge and no face with the key."""
    w1 = replay(Run(CASES["W1"]).doc)
    assert not [f for b in w1["bodies"] for f in b["face_table"] if "spline_edges" in f]
    w3 = replay(Run(CASES["W3"]).doc)
    marked = {}
    for f in (f for b in w3["bodies"] for f in b["face_table"] if "spline_edges" in f):
        band = f["reference"] == "body3/import2/face/102" and abs(f["area_mm2"] - 50 * math.pi) <= 1e-9 * 50 * math.pi
        marked["102 upper band" if band else f["reference"]] = f["spline_edges"]
    assert marked == {"body3/import2/face/84": 1, "102 upper band": 2}, marked


def horn_torus():
    """A circle of radius 5 revolved about an axis 5 from its centre (a horn torus, R = r): one torus face, which
    the pinned kernel's tessellation gives no triangle."""
    sketch = {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [{"id": "c", "xy": [5.1, 0.1]}], "lines": [],
              "arcs": [], "circles": [{"id": "ring", "center": "c", "r": 4.8}],
              "constraints": [{"id": "cx", "kind": "coordinate", "point": "c", "axis": "x", "value": 5},
                              {"id": "cy", "kind": "coordinate", "point": "c", "axis": "y", "value": 0},
                              {"id": "d", "kind": "diameter", "curve": "ring", "value": 10}]}
    revolve = {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3", "operation": "new",
               "axis": "y", "angle": 360, "flip": False}
    return {"format": "openphysics-cad", "version": 9, "name": "Horn torus", "unit": "mm", "next_id": 4, "files": [],
            "workplanes": [], "commands": [sketch, revolve], "materials": [], "bodies": [], "interfaces": [],
            "conditions": []}


HORN_FACE = "body3/revolve2/sketch1/side/ring"


def test_a_horn_torus_is_refused_for_meshing_as_a_face_the_worker_cannot_sample(native):
    """cad_document_v6.md section 8, surface: the kernel's tessellation gives the face no triangle to start from,
    the one surface cause the refusal names (params.cause display)."""
    for h, tolerance in ((2.0, None), (1.0, 0.01)):
        got = cad_replay.replay(horn_torus(), for_mesh=True, h_mm=h, curve_tolerance_mm=tolerance)
        assert (got.get("code"), got.get("params")) == (
            "CAD_MESH_UNSUPPORTED", {"reason": "surface", "face": HORN_FACE, "cause": "display"}), got


def test_a_replay_whose_display_mesh_leaves_a_face_undrawn_is_refused_by_name(native):
    """cad_document_v9.md section 8, display: the kernel's display mesh gives the horn torus's face no triangle, so
    the replay is refused with CAD_WORKER, reason display and the face, not returned with a face Studio cannot draw."""
    got = cad_replay.replay(horn_torus())
    assert (got.get("code"), got.get("params")) == ("CAD_WORKER", {"reason": "display", "face": HORN_FACE}), got


def test_the_comment_padding_reaches_the_byte_count():
    source = (ROOT / "tests/simcase/data/cad_step/box_mm.step").read_bytes()
    target = 10485761
    marker = b"DATA;\n"
    data = source.replace(marker, marker + b"/*" + b" " * (target - len(source) - len(b"/**/\n")) + b"*/\n", 1)
    assert len(data) == target and data.startswith(b"ISO-10303-21;")


def test_area_rel_relaxes_only_the_named_face(native):
    """The user's decision of 2026-12-18 (W3) as the runner applies it: on W3's replay the worker reports
    spline_edges on the moved disc (#84, named in area_rel) and on the upper band of the wall group (#102,
    not named, its area exact). Only the named face takes spline_bounded_area_rel: the band, a listed face
    and the named face without its spline_edges are each checked at the planar 1e-9."""
    name = "grooved_top_offset"
    reply = replay(fixture(name))
    reply["_doc"] = None
    rows = table(reply)
    disc = [f for f in rows if f.get("reference") == "body3/import2/face/84"]
    bands = [f for f in rows if f.get("reference") == "body3/import2/face/102"]
    assert [f.get("spline_edges", 0) for f in disc] == [1], disc
    assert sorted(f.get("spline_edges", 0) for f in bands) == [0, 2], bands
    check_measures(copy.deepcopy(reply), name)

    def failing(change):
        bad = copy.deepcopy(reply)
        change(table(bad))
        with pytest.raises(AssertionError):
            check_measures(bad, name)

    def shift(ref, factor, only_spline=False):
        def change(faces):
            for f in faces:
                if f.get("reference") == ref and (not only_spline or f.get("spline_edges", 0)):
                    f["area_mm2"] *= factor
        return change

    failing(shift("body3/import2/face/102", 1 - 2e-9, only_spline=True))   # the band with spline_edges 2
    failing(shift("body3/import2/face/75", 1 - 2e-9))                      # a listed face without splines
    failing(shift("body3/import2/face/84", 1 - 2e-8))                      # the named face beyond 1e-8

    def unmark(faces):
        for f in faces:
            if f.get("reference") == "body3/import2/face/84":
                f.pop("spline_edges", None)
    failing(unmark)                                                         # named without the worker's mark
