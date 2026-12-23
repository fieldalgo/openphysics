# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every CAD record kind the server writes, of a part document and of an assembly and at each element order,
through Studio's own readers: the record is read, saved in a session, opened and saved again unchanged, kept for
browser recovery and read back, and its values-only form is read too.

The records are the server's own, made here by its routes with the worker, never written by hand, so a key that
the server starts to write and Studio's strict readers do not know fails this test in CI. The assembly is the
acceptance corpus's plate (test_studio_cad_assembly_runs.py) placed twice; the part document is the same plate
alone, its conditions on the first instance's faces without the instance. Version 13 section 10 gives the
assembly record's `instances`, qualified names and effective body entries. Version 16 section 17 gives the curved
second-order record's node placement, its edge nodes and its nodal stress; the plate has no round face, and the
keys are there all the same.

Needs the pinned CAD worker, the compiled mesher and Node; without the worker or the mesher it is skipped, which is
not a pass.
"""
import copy
import json
import subprocess
import time
from pathlib import Path

import pytest
import cad_worker

import test_studio_cad_assembly_runs as T
from simcase.studio import cad_heat, cad_study

STATIC = Path(cad_heat.__file__).parent / "static"
SIDE = "inst{}:body3/extrude2/sketch1/{}"
SUPPORTS = [("symmetry", [SIDE.format(1, "side/left")], {}), ("symmetry", [SIDE.format(1, "side/bottom")], {}),
            ("symmetry", [SIDE.format(1, "start")], {}), ("symmetry", [SIDE.format(2, "side/bottom")], {}),
            ("symmetry", [SIDE.format(2, "start")], {})]
LOAD = [("force", [SIDE.format(2, "side/right")], {"fx": 1e4, "fy": 0.0, "fz": 0.0})]
WARM = [("fixed_temperature", [SIDE.format(1, "side/left")], {"kelvin": 350.0}),
        ("fixed_temperature", [SIDE.format(2, "side/right")], {"kelvin": 350.0})]
HELD = [("fixed_temperature", [SIDE.format(1, "side/left"), SIDE.format(2, "side/left")], {"kelvin": 400.0}),
        ("fixed_temperature", [SIDE.format(1, "side/right"), SIDE.format(2, "side/right")], {"kelvin": 300.0})]
ELECTRODES = [("potential", [SIDE.format(1, "side/left"), SIDE.format(2, "side/left")], {"volts": 1.0}),
              ("potential", [SIDE.format(1, "side/right"), SIDE.format(2, "side/right")], {"volts": 0.0})]
COOLED = [("fixed_temperature", [SIDE.format(1, "side/left"), SIDE.format(2, "side/left")], {"kelvin": 300.0})]
STACKED = [{"id": "inst1", "part": "partdef1"}, {"id": "inst2", "part": "partdef1", "placement": {"translation": [0, 0, 5]}}]
END_TO_END = [{"id": "inst1", "part": "partdef1"}, {"id": "inst2", "part": "partdef1", "placement": {"translation": [20, 0, 0]}}]
SWEEP = {"id": "study990", "name": "Sweep", "kind": "sweep",
         "parameter": {"kind": "feature", "part": "partdef1", "feature": "extrude2", "key": "depth"}, "values": [5, 6]}

# name: (instances, inst2's material override, conditions, study or None for the steady heat route)
KINDS = {
    "steady": (STACKED, {"thermal_conductivity": 40.0}, HELD, None),
    "transient": (STACKED, {"thermal_conductivity": 40.0}, HELD,
                  {"kind": "transient_heat", "initial_kelvin": 300.0, "time": {"end_s": 1e6, "steps": 2}}),
    "electric": (STACKED, {}, ELECTRODES, {"kind": "electric"}),
    "joule": (STACKED, {}, ELECTRODES + COOLED, {"kind": "joule"}),
    "structural": (END_TO_END, {"young_modulus": 1e11, "poisson_ratio": 0.15}, SUPPORTS + LOAD, {"kind": "structural"}),
    "structural_order2": (END_TO_END, {"young_modulus": 1e11, "poisson_ratio": 0.15}, SUPPORTS + LOAD,
                          {"kind": "structural", "element_order": 2}),
    "structural_order2_curved": (END_TO_END, {"young_modulus": 1e11, "poisson_ratio": 0.15}, SUPPORTS + LOAD,
                                 {"kind": "structural", "element_order": 2, "element_shape": "curved"}),
    "thermo_structural": (END_TO_END, {"thermal_expansion": 2.4e-5}, SUPPORTS + WARM,
                          {"kind": "thermo_structural", "reference_kelvin": 300}),
    "thermo_structural_order2": (END_TO_END, {"thermal_expansion": 2.4e-5}, SUPPORTS + WARM,
                                 {"kind": "thermo_structural", "reference_kelvin": 300, "element_order": 2}),
    "sweep": (STACKED, {"thermal_conductivity": 40.0}, HELD, SWEEP),
}


def assembly_doc(name):
    instances, override, conditions, study = KINDS[name]
    studies = [] if study is None else [dict({"id": "study50", "name": "S"}, **study)] if study is not SWEEP else [copy.deepcopy(SWEEP)]
    doc = T.assembly(instances, override, conditions, studies)
    doc["version"] = 16            # Studio upgrades a document as it opens it, so its runs carry the current version
    return doc


def part_doc(assembly):
    """The plate alone as a part document: the part definition's commands, the part's body entry, the conditions of
    the first instance's faces without the instance (conditions left with no face are dropped)."""
    (part,) = assembly["parts"]
    entry = next(b for b in assembly["bodies"] if b["body"] == "partdef1:body3")
    conditions = []
    for c in assembly["conditions"]:
        faces = [f.split(":", 1)[1] for f in c["faces"] if f.startswith("inst1:")]
        if faces:
            conditions.append(dict(c, faces=faces))
    studies = copy.deepcopy(assembly["studies"])
    for s in studies:
        if s["kind"] == "sweep":
            s["parameter"] = {k: v for k, v in s["parameter"].items() if k != "part"}
    return {"format": "openphysics-cad", "version": 16, "name": "Plate", "unit": assembly["unit"], "next_id": assembly["next_id"],
            "files": part["files"], "workplanes": part["workplanes"], "commands": part["commands"],
            "materials": assembly["materials"], "bodies": [dict(entry, body="body3")], "interfaces": [],
            "conditions": conditions, "studies": studies}


def run(doc):
    if not doc["studies"]:
        out = cad_heat.run(copy.deepcopy(doc), 2, jobs=T.Jobs())
    elif doc["studies"][0]["kind"] == "sweep":
        from fastapi.testclient import TestClient
        from simcase.studio import app
        c = TestClient(app)
        started = c.post("/api/model3d/cad/runs", json={"doc": doc, "study": doc["studies"][0]["id"], "h_mm": 2}).json()
        assert started.get("ok"), started
        for _ in range(6000):
            out = c.get(f"/api/model3d/cad/runs/{started['run']}").json()
            if out.get("status") != "running":
                break
            time.sleep(0.05)
        assert out.get("status") == "done", out
        return out["record"]
    else:
        out = cad_study.run(copy.deepcopy(doc), doc["studies"][0]["id"], 2, jobs=T.Jobs())
    assert out.get("ok"), out
    return out["record"]


@pytest.fixture(scope="module")
def records():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    out = {}
    for name in KINDS:
        a = assembly_doc(name)
        out[f"assembly/{name}"] = run(a)
        out[f"part/{name}"] = run(part_doc(a))
    return out


CHECK = """
import {readFileSync} from 'node:fs';
const S = %s;
const R = await import(S + 'workspace-cad-heat-record.mjs'), Y = await import(S + 'workspace-cad-summary.mjs');
const Ss = await import(S + 'workspace-model3d-session.mjs'), Rc = await import(S + 'workspace-model3d-recovery.mjs');
const read = r => /cad-sweep/.test(r.result) ? Y.isCadSweepRecord(r) : /cad-structural/.test(r.result) ? R.isCadStructuralRecord(r)
  : /cad-steady-heat/.test(r.result) ? R.isCadHeatRecord(r) : R.isCadStudyRecord(r);
const out = {};
for (const [name, r] of Object.entries(JSON.parse(readFileSync(%s, 'utf8')))) {
  const row = out[name] = {read: read(r)};
  const text = Ss.writeModel3dSession(r.document, null, [r]), back = Ss.readModel3dSession(JSON.parse(text));
  row.opened = back.runs.length === 1 && JSON.stringify(back.runs[0]) === JSON.stringify(r);
  row.again = Ss.writeModel3dSession(back.document, null, back.runs) === text;
  const kept = Rc.model3dRecoveryText(r.document, [r]);
  const stored = Rc.readModel3dRecovery({version: 1, savedAt: new Date().toISOString(), session: kept.text});
  row.recovered = kept.ok && !stored.review && JSON.stringify(stored.offer.session.runs[0]) === JSON.stringify(r);
  row.values_only = r.maps === 'kept' ? read(Rc.valuesOnlyRecord(r)) : null;
}
console.log(JSON.stringify(out));
"""


def test_every_record_kind_of_a_part_and_an_assembly_is_read_saved_opened_and_recovered(records, tmp_path):
    source = tmp_path / "records.json"
    source.write_text(json.dumps(records))
    script = CHECK % (json.dumps(STATIC.as_uri() + "/"), json.dumps(str(source)))
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True, timeout=300)
    except FileNotFoundError:
        pytest.fail("Node.js required")
    assert done.returncode == 0, done.stderr
    got = json.loads(done.stdout)
    # every kind made on both documents, with the names the contract gives
    assert sorted(got) == sorted(f"{d}/{k}" for d in ("part", "assembly") for k in KINDS)
    for name, r in records.items():
        assert ("instances" in r) == name.startswith("assembly/"), name
    order2 = {n for n, r in records.items() if r.get("mesh", {}).get("element_order") == 2}
    assert order2 == {f"{d}/{k}" for d in ("part", "assembly") for k in KINDS if "order2" in k}
    # version 16 section 17: only the curved study's record says how its nodes were placed
    curved = {n for n, r in records.items() if "moved" in r.get("mesh", {})}
    assert curved == {f"{d}/{k}" for d in ("part", "assembly") for k in KINDS if k.endswith("curved")}
    bad = {n: row for n, row in got.items()
           if not (row["read"] and row["opened"] and row["again"] and row["recovered"] and row["values_only"] in (True, None))}
    assert not bad, bad


BROKEN = """
import {readFileSync} from 'node:fs';
const R = await import(%s + 'workspace-cad-heat-record.mjs');
const x = JSON.parse(readFileSync(%s, 'utf8'));
console.log(JSON.stringify(Object.fromEntries(Object.entries(x).map(([k, r]) => [k, /structural/.test(r.result) ? R.isCadStructuralRecord(r)
  : /steady/.test(r.result) ? R.isCadHeatRecord(r) : R.isCadStudyRecord(r)]))));
"""


def test_an_assembly_record_keeps_the_readers_strictness(records, tmp_path):
    """Version 13 section 10's rule, both ways: `instances` exactly for an assembly, right after `document`, equal to
    its instances; qualified names only of the document's instances; the part document's record with no key."""
    steady, study, part = records["assembly/steady"], records["assembly/structural"], records["part/steady"]
    cases = {"steady": steady, "study": study, "part": part}

    def without(r, key):
        return {k: v for k, v in r.items() if k != key}

    def moved(r, key, after):
        items = [(k, v) for k, v in r.items() if k != key]
        at = [k for k, _ in items].index(after) + 1
        return dict(items[:at] + [(key, r[key])] + items[at:])

    cases["no instances"] = without(steady, "instances")
    cases["instances after settings"] = moved(steady, "instances", "settings")
    cases["study: instances after study"] = moved(study, "instances", "study")
    b = copy.deepcopy(steady); b["instances"][1]["placement"] = {"translation": [0, 0, 6]}; cases["other placement"] = b
    b = copy.deepcopy(steady); b["instances"] = b["instances"][:1]; cases["one instance left out"] = b
    cases["part with instances"] = moved(dict(part, instances=[]), "instances", "document")
    b = copy.deepcopy(steady)
    tag = next(iter(b["values"]["outward_w"]))
    b["values"]["outward_w"]["inst9:" + tag.split(":", 1)[1]] = b["values"]["outward_w"].pop(tag)
    cases["face of an instance not in the document"] = b
    source = tmp_path / "broken.json"
    source.write_text(json.dumps(cases))
    done = subprocess.run(["node", "--input-type=module", "-e", BROKEN % (json.dumps(STATIC.as_uri() + "/"), json.dumps(str(source)))],
                          capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    got = json.loads(done.stdout)
    assert got == {"steady": True, "study": True, "part": True, **{k: False for k in cases if k not in ("steady", "study", "part")}}


GAP = {"class": "SmBrep", "number": 0, "label": "Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol", "count": 2}


@pytest.fixture(scope="module")
def accepted_assembly(records):
    """The stacked pair of the steady kind, its part an import of box_mm.step (the same 20 x 10 x 5 mm block) that
    Studio's writer gives ``"accept": "kernel_check"`` (version 16 section 4.9). The box passes every kernel test, so
    the server writes no ``accepted_bodies``; the list is added by hand as the last key, the way a run of an accepted
    solid writes it, naming both instances' bodies."""
    text = (Path(__file__).parent / "data" / "cad_step" / "box_mm.step").read_text()
    listed = json.loads(subprocess.run([cad_worker.worker_path(), "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                       capture_output=True, timeout=600, check=True).stdout)
    solid = listed["solids"][0]
    made = subprocess.run(["node", "--input-type=module", "-e", f"""
      import {{blankCadDocument}} from {json.dumps((STATIC / 'workspace-cad-document.mjs').as_uri())};
      import {{addImport}} from {json.dumps((STATIC / 'workspace-cad-features.mjs').as_uri())};
      const made = addImport(blankCadDocument('Box', 'mm'), {{name: 'box.step', text: {json.dumps(text)},
        solids: [{{item: {solid['item']}, occurrence: {json.dumps(solid['occurrence'])}, name: 'Box', accept: 'kernel_check'}}]}});
      console.log(JSON.stringify(made));"""], capture_output=True, text=True, timeout=120)
    assert made.returncode == 0, made.stderr
    made = json.loads(made.stdout)
    part, body = made["doc"], made["bodies"][0]
    doc = assembly_doc("steady")
    doc["parts"][0] = dict(doc["parts"][0], next_id=part["next_id"], files=part["files"], workplanes=part["workplanes"],
                           commands=part["commands"])
    doc["bodies"] = [{"body": f"partdef1:{body}", "material": "mat10"}, {"body": f"inst2:{body}", "material": "mat11"}]
    doc["conditions"] = []                       # the plate's faces, set again below on the box's
    from simcase.studio import cad_replay
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    faces = {(b["id"], round(f["centroid_mm"][2], 6)): f["reference"] for b in reply["bodies"] for f in b["face_table"] if f["reference"]}
    doc["conditions"] = [dict(id="bc40", kind="fixed_temperature", kelvin=400.0, faces=[faces[(f"inst1:{body}", 0.0)]], unresolved=[]),
                         dict(id="bc41", kind="fixed_temperature", kelvin=300.0, faces=[faces[(f"inst2:{body}", 10.0)]], unresolved=[])]
    record = run(doc)
    assert record["document"]["parts"][0]["commands"][0]["accept"] == "kernel_check" and "accepted_bodies" not in record
    return dict(record, accepted_bodies=[{"body": f"inst1:{body}", "tests": [GAP]}, {"body": f"inst2:{body}", "tests": [GAP]}])


def test_an_assembly_record_with_accepted_bodies_keeps_both_keys(accepted_assembly, tmp_path):
    """`instances` right after `document` and `accepted_bodies` last, on one record: Studio's reader takes off both,
    instances first, and the record is read, saved, opened, recovered and read in values-only form as the others."""
    r = accepted_assembly
    keys = list(r)
    assert keys[keys.index("document") + 1] == "instances" and keys[-1] == "accepted_bodies"
    cases = {"assembly/accepted": r}
    source = tmp_path / "records.json"
    source.write_text(json.dumps(cases))
    done = subprocess.run(["node", "--input-type=module", "-e", CHECK % (json.dumps(STATIC.as_uri() + "/"), json.dumps(str(source)))],
                          capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr
    row = json.loads(done.stdout)["assembly/accepted"]
    assert row["read"] and row["opened"] and row["again"] and row["recovered"] and row["values_only"] in (True, None), row
    # each key still judged: a body of no instance, the list not last, the instances moved
    broken = {}
    b = copy.deepcopy(r); b["accepted_bodies"][1]["body"] = "inst9:" + b["accepted_bodies"][1]["body"].split(":", 1)[1]; broken["body of no instance"] = b
    b = copy.deepcopy(r); b["accepted_bodies"][0]["body"] = b["accepted_bodies"][0]["body"].split(":", 1)[1]; broken["unqualified body"] = b
    items = list(r.items()); items.insert(3, items.pop()); broken["list not last"] = dict(items)
    items = [(k, v) for k, v in r.items() if k != "instances"]; at = [k for k, _ in items].index("settings") + 1
    broken["instances after settings"] = dict(items[:at] + [("instances", r["instances"])] + items[at:])
    broken["no instances"] = {k: v for k, v in r.items() if k != "instances"}
    source.write_text(json.dumps(broken))
    done = subprocess.run(["node", "--input-type=module", "-e", BROKEN % (json.dumps(STATIC.as_uri() + "/"), json.dumps(str(source)))],
                          capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    assert json.loads(done.stdout) == {k: False for k in broken}
