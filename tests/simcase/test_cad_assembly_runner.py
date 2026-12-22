# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 7a corpus (cad_assembly_cases.json): each wired case, one ``test_case[<ID>]``,
run through the server's routes and Studio's own modules as contract version 13 states, and judged against
the corpus's closed forms only (test_cad_assembly_corpus.py recomputes them from the stored placements).

A case's document is an assembly (``"kind": "assembly"``) built from the corpus's part fixtures and its
steps: instances, constraints, body entries (a part definition's default or an instance's own), conditions,
interfaces and studies, every body and face named with its instance. Files are read from this directory
and from the installed simcase package only.

Tests need OPENPHYSICS_CAD_WORKER and the compiled mesher (the ``native`` fixture); without them they are
skipped, and a skip is not a pass. Steps that call Studio's modules need Node (its absence fails them).
Registered cases are not run.
"""
import base64
import copy
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_assembly_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items() if c["status"] == "wired")
M = CORPUS["materials"]
STUDY = "study999"
STRUCTURAL = ("fixed", "displacement", "symmetry", "pressure", "force")


class Jobs:
    """The run's job slots; ``claims`` lists every owner, so a mesh made shows as a ``cad-mesh-`` claim."""

    def __init__(self):
        self.claims = []

    def claim_slot(self, owner):
        self.claims.append(owner)
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def client():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def static_module(name):
    from simcase import studio
    return (Path(studio.__file__).parent / "static" / name).as_uri()


def node(script, payload):
    """Run an ES module script with Studio's modules on stdin's JSON; its stdout as JSON."""
    exe = shutil.which("node")
    assert exe is not None, "Node is needed to call Studio's modules"
    out = subprocess.run([exe, "--input-type=module", "-e", script], input=json.dumps(payload),
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def packed(text, dtype="<f8", width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def within(got, want, tol):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    if "abs" in tol:
        return err, tol["abs"]
    return err, tol["rel"] * float(np.max(np.abs(np.asarray(want, float))))


# ---- the document ------------------------------------------------------------------------------

class Model:
    """The case's version 13 assembly, built step by step."""

    def __init__(self, parts):
        self.doc = {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Acceptance assembly",
                    "unit": "mm", "next_id": 1000,
                    "parts": [dict(id=pid, name=pid, **copy.deepcopy(CORPUS["fixtures"][fx]))
                              for pid, fx in parts.items() if pid.startswith("partdef")],
                    "instances": [], "constraints": [], "materials": [], "bodies": [], "interfaces": [],
                    "conditions": [], "studies": []}
        self.next = 900
        self.history = []

    def new_id(self, prefix):
        self.next += 1
        return f"{prefix}{self.next}"

    def add_instance(self, step):
        entry = {"id": step["instance"], "part": step["part"]}
        if step.get("placement"):
            entry["placement"] = copy.deepcopy(step["placement"])
        self.doc["instances"].append(entry)

    def add_constraint(self, step):
        self.doc["constraints"].append(copy.deepcopy(step["constraint"]))

    def material_of(self, body):
        """The material a body entry names, an instance's own or else its part definition's default."""
        entries = {b["body"]: b for b in self.doc["bodies"]}
        if body in entries:
            mid = entries[body]["material"]
        else:
            inst, name = body.split(":", 1)
            (part,) = [i["part"] for i in self.doc["instances"] if i["id"] == inst]
            mid = entries[f"{part}:{name}"]["material"]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        return mat

    def set_body(self, step):
        props = {k: v for k, v in step.items() if k not in ("op", "body")}
        base = {} if step["body"].startswith("partdef") else \
            {k: v for k, v in self.material_of(step["body"]).items() if k not in ("id", "name")}
        mid = self.new_id("mat")
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **dict(base, **props)))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def set_condition(self, step):
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=self.new_id("bc"), kind=step["kind"], **values,
                                           faces=list(step["faces"]), unresolved=[]))

    def clear_conditions(self, step):
        self.doc["conditions"] = []

    def set_interface(self, step):
        self.doc["interfaces"].append({"bodies": list(step["bodies"]), "state": step["state"]})

    def move_instance(self, step):
        (entry,) = [i for i in self.doc["instances"] if i["id"] == step["instance"]]
        entry.pop("placement", None)
        if step["placement"]:
            entry["placement"] = copy.deepcopy(step["placement"])

    def document(self, study):
        doc = copy.deepcopy(self.doc)
        if isinstance(study, dict):
            doc["studies"].append(dict(id=STUDY, name="Study", **copy.deepcopy(study)))
            return doc, STUDY
        return doc, study

    def reply(self, study, h_mm, jobs=None):
        from simcase.studio import cad_heat, cad_study
        doc, sid = self.document(study)
        jobs = jobs or Jobs()
        if sid is None:
            return cad_heat.run(doc, h_mm, jobs=jobs)
        return cad_study.run(doc, sid, h_mm, None, jobs=jobs)

    def condition_on(self, faces):
        (c,) = [c for c in self.doc["conditions"] if sorted(c["faces"]) == sorted(faces)]
        return c["id"]


def resolve(model, name):
    """``name@face[/rest]`` as the record's summary name: the condition on that face by its ID."""
    if "@" not in name:
        return name
    head, tail = name.split("@", 1)
    found = []
    for c in model.doc["conditions"]:
        for face in c["faces"]:
            if tail == face or tail.startswith(face + "/"):
                found.append((len(face), c["id"], tail[len(face):]))
    assert found, name
    _, cid, rest = max(found)
    return f"{head}/{cid}{rest}"


# ---- the record ------------------------------------------------------------------------------------

class Record:
    def __init__(self, record):
        self.record = record
        f = record["field"]
        self.nodes = packed(f["nodes_m"], "<f8", 3)
        self.tets = packed(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = packed(f["regions"], "<u4")
        self.names = f["region_names"]
        self.faces = {t: packed(v, "<u4", 3).astype(np.int64) for t, v in f["boundary_faces"].items()}

    def body_nodes(self, body):
        g = self.names.index(body)
        return np.unique(self.tets[self.regions == g])

    def triangles(self, tag):
        tris = self.faces[tag]
        p = self.nodes[tris] * 1e3
        n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        area = 0.5 * np.linalg.norm(n, axis=1)
        unit = n / (2 * area)[:, None]
        body = tag.split("/", 1)[0]
        centre = self.nodes[self.body_nodes(body)].mean(axis=0) * 1e3
        sign = np.sign(np.einsum("ij,ij->i", unit, p.mean(axis=1) - centre))   # outward for a convex body
        return unit * sign[:, None], area, p.mean(axis=1)


def summary(record):
    from simcase.studio import cad_sweep
    return dict(cad_sweep.record_summary(record))


def check_item(model, rec, it):
    q, r = it["quantity"], rec.record
    if q == "summary":
        name = resolve(model, it["name"])
        got = summary(r)[name]
        err, bound = within(got, it["value"], it["tol"])
        print(f"{it['name']}: {got!r} error {err:.3e} bound {bound:.3e}")
        assert err <= bound, (name, got)
    elif q == "body_volume_mm3":
        for b in it["bodies"]:
            got = r["mesh"]["bodies"][b]["volume_mm3"]
            err, bound = within(got, it["value"], it["tol"])
            print(f"volume {b}: {got!r} error {err:.3e}")
            assert err <= bound, (b, got)
    elif q == "instance_boundary_area_mm2":
        for i in it["instances"]:
            got = sum(float(rec.triangles(t)[1].sum()) for t in rec.faces if t.startswith(i + ":"))
            err, bound = within(got, it["value"], it["tol"])
            print(f"boundary area {i}: {got!r} error {err:.3e}")
            assert err <= bound, (i, got)
    elif q == "bounding_box_mm":
        got = [(rec.nodes.min(axis=0) * 1e3).tolist(), (rec.nodes.max(axis=0) * 1e3).tolist()]
        err, bound = within(got, it["value"], it["tol"])
        print(f"bounding box {got} error {err:.3e}")
        assert err <= bound, got
    elif q == "body_bounding_box_mm":
        p = rec.nodes[rec.body_nodes(it["body"])]
        got = [p.min(axis=0).tolist(), p.max(axis=0).tolist()]
        want = [[v * 1e-3 for v in corner] for corner in it["value"]]   # the server's mm -> m conversion
        print(f"{it['body']} bounds (m): {got}")
        assert it["exact"] and got == want, (got, want)
    elif q == "record_instances_equal_document":
        want = [dict({"instance": i["id"], "part": i["part"]},
                     **({"placement": i["placement"]} if "placement" in i else {})) for i in model.doc["instances"]]
        assert r["instances"] == want, r["instances"]
    elif q == "uniform_temperature_k":
        for b in it["bodies"]:
            t = packed(r["field"]["temperature_k"])[rec.body_nodes(b)]
            err = max(abs(t.max() - it["value"]), abs(t.min() - it["value"]))
            print(f"{b}: {t.min()!r} to {t.max()!r} K")
            assert err <= it["tol"]["rel"] * it["value"], (b, t.min(), t.max())
    elif q in ("face_normal", "face_centroid_mm", "face_area_mm2"):
        normals, area, centres = rec.triangles(it["face"])
        if q == "face_normal":
            err = float(np.max(np.abs(normals - np.asarray(it["value"]))))
            bound = it["tol"]["abs"]
        elif q == "face_centroid_mm":
            got = (centres * area[:, None]).sum(axis=0) / area.sum()
            err, bound = within(got, it["value"], it["tol"])
        else:
            err, bound = within(area.sum(), it["value"], it["tol"])
        print(f"{q} {it['face']}: error {err:.3e} bound {bound:.3e}")
        assert err <= bound, (q, it["face"], err)
    elif q == "face_triangles_at_most":
        worst = 0.0
        for tag, tris in rec.faces.items():
            if tag.startswith(it["instance"] + ":"):
                other = it["of"] + tag[len(it["instance"]):]
                ratio = len(tris) / len(rec.faces[other])
                print(f"{tag}: {len(tris)} triangles against {len(rec.faces[other])}, ratio {ratio:.3f}")
                worst = max(worst, ratio)
        assert worst <= it["factor"], worst
    elif q == "interface":
        got = r["values"]["interfaces"][it["tag"]]
        print(f"interface {it['tag']}: {got}")
        assert got["state"] == it["state"], got
        err, bound = within(got["area_mm2"], it["area_mm2"], it["tol"])
        assert err <= bound, got
        if "w" in it:
            assert got["w"] == it["w"] or abs(got["w"]) <= 1e-9 * 32.0, got
    elif q == "strain_energy_j":
        got = sum(b["strain_energy_j"] for b in r["values"]["bodies"].values())
        err, bound = within(got, it["value"], it["tol"])
        print(f"strain energy {got!r} error {err:.3e}")
        assert err <= bound
    elif q == "record_result":
        assert r["result"] == it["value"], r["result"]
    elif q == "power_is_sum_of_joule":
        v = r["values"]
        total = sum(b["joule_w"] for b in v["bodies"].values())
        print(f"power {v['power_w']!r}, sum of joule_w {total!r}")
        assert abs(v["power_w"] - total) <= it["tol"]["rel"] * abs(total)
    elif q == "record_value":
        got = r["values"]
        for k in it["path"]:
            got = got[k]
        err, bound = within(got, it["value"], it["tol"])
        print(f"{'/'.join(it['path'])}: {got!r} bound {bound:.3e}")
        assert err <= bound
    elif q == "body_balance_w":
        v = r["values"]
        for b in it["bodies"]:
            out = sum(w for tag, w in v["outward_w"].items() if tag.split("/", 1)[0] == b)
            for tag, e in v["interfaces"].items():
                a_body, b_body = tag[1:].split("|")
                out += e["w"] if a_body == b else -e["w"] if b_body == b else 0.0
            got = out - v["bodies"][b]["generated_w"]
            print(f"balance of {b}: {got!r}")
            assert abs(got - it["value"]) <= it["tol"]["abs"], (b, got)
    else:
        raise KeyError(q)


# ---- steps -----------------------------------------------------------------------------------------

def run_step(model, step, results):
    reply = model.reply(step["study"], step["h_mm"])
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    rec = Record(reply["record"])
    for it in step["expect"]:
        check_item(model, rec, it)
    results[step["label"]] = reply["record"]


def refused(model, step, results):
    jobs = Jobs()
    reply = model.reply(step["study"], step["h_mm"], jobs)
    print(f"refused: {reply.get('code')} {json.dumps(reply.get('params'))}")
    assert reply.get("ok") is False and reply.get("code") == step["code"], reply
    if "params" in step:
        got, want = reply.get("params"), step["params"]
        if "tol" in step:
            for k, t in step["tol"].items():
                assert abs(got[k] - want[k]) <= t, (k, got[k], want[k])
            got = {k: v for k, v in got.items() if k not in step["tol"]}
            want = {k: v for k, v in want.items() if k not in step["tol"]}
        assert got == want, (got, want)
    if step.get("params_from_diagnostics"):
        same_diagnostics(reply.get("params"), results["diagnostics"])
    results["refused"] = step
    if step.get("expect_no_mesh"):
        assert not [c for c in jobs.claims if c.startswith("cad-mesh-")], jobs.claims


def estimate_reply(doc, study, h_mm):
    body = dict(doc=doc, h_mm=h_mm, **({"study": study} if study is not None else {}))
    r = client().post("/api/model3d/cad/estimate", json=body)
    assert r.status_code == 200, r.text[:300]
    return r.json()


def estimate(model, step, results):
    doc, sid = model.document(step["study"])
    reply = estimate_reply(doc, sid, step["h_mm"])
    print(f"estimate: {json.dumps(reply)[:300]}")
    if step["expect"].get("not_refused"):
        assert reply.get("ok") is True, reply


def same_record(model, step, results):
    a, b = results[step["a"]], results[step["b"]]
    skip = set(step["except"])
    if step.get("except_document_keys"):
        a, b = ({**r, "document": {k: v for k, v in r["document"].items() if k not in step["except_document_keys"]}}
                for r in (a, b))
    from simcase.studio.cad_export import js_json
    differ = [k for k in sorted(set(a) | set(b)) if k not in skip and js_json(a.get(k)) != js_json(b.get(k))]
    print(f"same_record: apart from {sorted(skip)} differing: {differ}")
    assert set(a) == set(b) and not differ, differ


def mesh_keys_differ(model, step, results):
    a, b = results[step["a"]]["mesh_key"], results[step["b"]]["mesh_key"]
    print(f"mesh keys {a[:12]} and {b[:12]}")
    assert a != b


CONTACT_NOTICE = """
import {cadContactNotice} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {before, after} = JSON.parse(text);
process.stdout.write(JSON.stringify(cadContactNotice(before, after)));
"""


def contact_notice(model, step, results):
    from simcase.studio import cad_replay
    replies = []
    for placement in (step["before"], step["after"]):
        model.move_instance({"instance": step["instance"], "placement": placement})
        reply = cad_replay.replay(model.document(None)[0])
        assert reply.get("ok"), reply
        replies.append(reply)
    got = node(CONTACT_NOTICE % static_module("workspace-cad-assembly.mjs"),
               {"before": replies[0], "after": replies[1]})
    print(f"contact notice: {got}")
    assert got == step["expect"], got


VALIDATE = """
import {validateCadDocument} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
let out;
try { validateCadDocument(JSON.parse(text).doc); out = {ok: true}; }
catch (e) { out = {ok: false, code: e.code, path: e.path}; }
process.stdout.write(JSON.stringify(out));
"""


def readers(doc):
    studio = node(VALIDATE % static_module("workspace-cad-schema.mjs"), {"doc": doc})
    reply = client().post("/api/model3d/cad/replay", json={"doc": doc}).json()
    return studio, {k: reply.get(k) for k in ("ok", "code", "path")}


def read_refused(model, step, results):
    doc = copy.deepcopy(model.doc)
    e = step["edit"]
    if "assembly_key" in e:
        doc[e["assembly_key"]] = copy.deepcopy(e["value"])
    else:
        entry = doc["instances"][e["instance"]]
        for k in ("placement", "id", "part"):
            if k in e:
                entry[k] = copy.deepcopy(e[k])
    want = {"ok": False, "code": step["code"], "path": step["path"]}
    studio, server = readers(doc)
    print(f"{step['label']}: Studio {studio}, server {server}")
    assert studio == want and server == want, (studio, server)


def limit_document(model, step, results):
    part = step["part"]
    doc = copy.deepcopy(model.doc)
    doc["parts"] = [p for p in doc["parts"] if p["id"] == part]
    for k in range(step.get("extra_parts", 0)):
        doc["parts"].append(dict(copy.deepcopy(doc["parts"][0]), id=f"partdef{100 + k}", name=f"Copy {k}"))
    spacing = step.get("spacing_mm", [0, 20, 0])
    doc["instances"] = [dict({"id": f"inst{k + 1}", "part": part},
                             **({"placement": {"translation": [c * k for c in spacing]}} if k else {}))
                        for k in range(step["instances"])]
    doc["constraints"] = [{"id": f"ac{200 + k}", "kind": "fixed", "instance": i["id"]}
                          for k, i in enumerate(doc["instances"])]
    reply = estimate_reply(doc, None, 2)
    print(f"{step['instances']} instances: {json.dumps({k: reply.get(k) for k in ('ok', 'code', 'path', 'params')})}")
    want = step["expect"]
    if "not_refused_for" in want:
        assert reply.get("code") != want["not_refused_for"], reply
        return
    assert (reply.get("ok"), reply.get("code"), reply.get("params")) == (False, want["code"], want["params"]), reply
    if "path" in want:
        assert reply.get("path") == want["path"], reply


def job(doc, study, h_mm):
    import time
    c = client()
    started = c.post("/api/model3d/cad/runs", json=dict(doc=doc, h_mm=h_mm, **({"study": study} if study else {})))
    started = started.json()
    assert started.get("ok"), started
    while True:
        view = c.get(f"/api/model3d/cad/runs/{started['run']}").json()
        if view.get("status") != "running":
            return view
        time.sleep(0.02)


def sweep_entry(sid, step):
    entry = {"id": sid, "name": "Sweep", "kind": "sweep"}
    if step["study"] is not None:
        entry["study"] = step["study"]
    return dict(entry, parameter=copy.deepcopy(step["parameter"]), values=copy.deepcopy(step["values"]))


def sweep(model, step, results):
    from simcase.studio import cad_heat
    doc = copy.deepcopy(model.doc)
    doc["studies"].append(sweep_entry("study990", step))
    view = job(doc, "study990", step["h_mm"])
    assert view.get("status") == "done", {k: view.get(k) for k in ("status", "code", "path", "params")}
    points = view["record"]["values"]["points"]
    expect = step["expect"]
    for k, (point, want) in enumerate(zip(points, expect["points"], strict=True)):
        assert point["status"] == want["status"], point
        for name, it in want.get("summary", {}).items():
            got = dict(point["summary"])[resolve(model, name)]
            err, bound = within(got, it["value"], it["tol"])
            print(f"point {k} {name}: {got!r} error {err:.3e}")
            assert err <= bound
    if expect.get("mesh_keys") == "all_differ":
        assert len({p["mesh_key"] for p in points}) == len(points)
    if expect.get("summary_equals_run"):
        for k, point in enumerate(points):
            d = copy.deepcopy(doc)
            p = step["parameter"]
            (part,) = [x for x in d["parts"] if x["id"] == p["part"]]
            (sk,) = [c for c in part["commands"] if c.get("id") == p["sketch"]]
            (con,) = [c for c in sk["constraints"] if c["id"] == p["constraint"]]
            con["value"] = step["values"][k]
            reply = cad_heat.run(d, step["h_mm"], jobs=Jobs())
            assert reply.get("ok"), reply
            assert point["summary"] == [list(e) for e in summary(reply["record"]).items()], k
            assert point["mesh_key"] == reply["record"]["mesh_key"], k


def sweep_refused(model, step, results):
    doc = copy.deepcopy(model.doc)
    doc["studies"].append(sweep_entry("study990", step))
    index = len(doc["studies"]) - 1
    want = {"ok": False, "code": step["expect"]["code"], "path": step["expect"]["path"].replace("<i>", str(index))}
    studio, server = readers(doc)
    print(f"sweep refused: Studio {studio}, server {server}")
    assert studio == want and server == want, (studio, server)


REFUSAL_TEXT = """
import {cadRefusal} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {reply, doc} = JSON.parse(text);
process.stdout.write(JSON.stringify(cadRefusal(reply, doc)));
"""


def overlap_from_server_and_studio(model, step, results):
    """Before any run, the estimate route (a worker request that checks contacts, version 13 section 11)
    gives the run's overlap refusal, instances included, and Studio's message of that reply names its
    bodies in English and in Korean (section 7: Studio shows the overlap from the worker's reply)."""
    want = results["refused"]
    doc = model.document(None)[0]
    reply = estimate_reply(doc, None, want["h_mm"])
    print(f"estimate: {reply.get('code')} {json.dumps(reply.get('params'))}")
    assert reply.get("ok") is False and reply.get("code") == want["code"], reply
    assert reply.get("params") == want["params"], (reply.get("params"), want["params"])
    text = node(REFUSAL_TEXT % static_module("workspace-cad-ko.mjs"), {"reply": reply, "doc": doc})
    print(f"Studio: {text}")
    missing = [(lang, b) for lang in ("en", "ko") for b in want["params"]["bodies"] if b not in text[lang]]
    assert not missing, missing


# ---- Studio's assembly operations ------------------------------------------------------------------

STUDIO_CALL = """
import * as A from '%s';
import * as S from '%s';
import * as D from '%s';
import * as C from '%s';
const MODULES = {A, S, D, C};
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {fn, args} = JSON.parse(text);
const [m, name] = fn.split('.');
const arg = a => a && typeof a === 'object' && a.$edit_dimensions ? (d => D.editDimensions(d, a.$edit_dimensions)) : a;
let out;
try {
  const value = MODULES[m][name](...args.map(arg));
  const doc = value && typeof value === 'object' && value.kind === 'assembly' ? value
    : value && value.doc && value.doc.kind === 'assembly' ? value.doc : null;
  out = {ok: true, value, notice: doc ? A.cadAssemblyNotice(doc) : null};
} catch (e) {
  if (!e.code) throw e;
  out = {ok: false, code: e.code, path: e.path ?? null, params: e.params ?? null};
}
process.stdout.write(JSON.stringify(out));
"""


def studio(fn, *args):
    """Call ``<module>.<function>`` of Studio's modules (A assembly, S schema, D document, C changes) on
    JSON arguments; a refusal comes back as {ok: false, code, path, params}."""
    mods = [static_module(f"workspace-cad-{n}.mjs") for n in ("assembly", "schema", "document", "changes")]
    return node(STUDIO_CALL % tuple(mods), {"fn": fn, "args": list(args)})


def replay(doc):
    from simcase.studio import cad_replay
    reply = cad_replay.replay(doc)
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return reply


def allocating(doc, registered):
    """The document with next_id at the registered ID's number, so that Studio's operation allocates that
    very ID (version 4 section 2: it takes the first free <prefix><n> from next_id)."""
    out = copy.deepcopy(doc)
    out["next_id"] = int("".join(ch for ch in registered if ch.isdigit()))
    return out


def face_of(reply, ref):
    (face,) = [f for b in reply["bodies"] for f in b["face_table"] if f["reference"] == ref]
    return face


def check_placement(model, want, before):
    (entry,) = [i for i in model.doc["instances"] if i["id"] == want["instance"]]
    got = entry.get("placement", {})
    print(f"placement of {want['instance']}: {got}")
    t = want["translation"]
    if "p" in want:
        p = face_of(before, f"{want['instance']}:body3/extrude2/sketch1/end")["placed_geometry"]["point_mm"]
        t = [2 * p[0] if v == "2 p_x" else v for v in t]
    got_t = got.get("translation", [0, 0, 0])
    if want.get("exact"):
        assert got_t == t and got.get("rotation") == want["rotation"], (got, t)
        return
    assert max(abs(a - b) for a, b in zip(got_t, t)) <= want["tol"]["mm"], (got_t, t)
    if want["rotation"] is None:
        r = got.get("rotation")
        assert r is None or abs(r["angle"]) * np.pi / 180 <= want["tol"]["rad"], r


def same_diagnostics(got, want, tol_mm=1e-9):
    """Equal, the free motions' point_mm within 1e-9 mm (the solve's own tolerance in section 5)."""
    def strip(d):
        d = copy.deepcopy(d)
        pts = []
        for f in d["free"]:
            for m in f["motions"]:
                if "point_mm" in m:
                    pts.append(m.pop("point_mm"))
        return d, pts
    (g, gp), (w, wp) = strip(got), strip(want)
    assert g == w, (got, want)
    assert len(gp) == len(wp) and all(abs(a - b) <= tol_mm for p, q in zip(gp, wp) for a, b in zip(p, q)), (gp, wp)


def solve(model, step, results):
    before = replay(model.doc)
    r = studio("A.solveCadAssembly", model.doc, before)
    assert r["ok"], r
    model.doc = r["value"]
    check_placement(model, step["expect"]["placement"], before)
    if "diagnostics" in step["expect"]:
        d = studio("A.cadAssemblyDiagnostics", model.doc, replay(model.doc))
        print(f"diagnostics: {d}")
        assert d["ok"], d
        same_diagnostics(d["value"], step["expect"]["diagnostics"])


def diagnostics(model, step, results):
    d = studio("A.cadAssemblyDiagnostics", model.doc, replay(model.doc))
    print(f"diagnostics: {d}")
    assert d["ok"], d
    same_diagnostics(d["value"], step["expect"])
    results["diagnostics"] = d["value"]


def constraint_refused(model, step, results):
    c = step["constraint"]
    fields = {k: v for k, v in c.items() if k != "id"}
    r = studio("A.addCadConstraint", allocating(model.doc, c["id"]), fields, replay(model.doc))
    print(f"addCadConstraint: {r}")
    assert r == {"ok": False, "code": step["code"], "path": r["path"], "params": step["params"]}, r


def estimate_with_constraint(model, step, results):
    doc, sid = model.document(step["study"])
    doc["constraints"].append(copy.deepcopy(step["constraint"]))
    reply = estimate_reply(doc, sid, step["h_mm"])
    print(f"estimate: {reply.get('code')} {json.dumps(reply.get('params'))}")
    want = step["expect"]
    assert reply.get("ok") is False and reply.get("code") == want["refused"], reply
    assert reply.get("params") == want["params"], reply.get("params")


def part_document(model, part):
    r = studio("S.cadPartDocument", model.doc, next(p for p in model.doc["parts"] if p["id"] == part))
    assert r["ok"], r
    return r["value"]


def edit_part(model, step, results):
    part, op = step["part"], step["operation"]
    assert op["edit"] == "dimension"
    before_doc, before_part = model.doc, part_document(model, step["part"])
    values = {f"{op['sketch']}/{op['constraint']}": op["value"]}
    r = studio("A.editCadPart", model.doc, part, {"$edit_dimensions": values})
    assert r["ok"], r
    edited = r["value"]
    model.doc = edited
    after_part = part_document(model, part)
    tables = {"before": replay(before_part), "after": replay({**after_part, "conditions": []})}
    rec = studio("C.changeRecord", before_part, after_part, {"tables": tables})
    assert rec["ok"], rec
    applied = studio("A.applyCadPartChangeRecord", before_doc, edited, part, rec["value"])
    assert applied["ok"], applied
    model.doc = applied["value"]
    notice = {"instances": (r["notice"] or {}).get("instances", []),
              "unresolved": (applied["notice"] or {}).get("unresolved", [])}
    print(f"part edit: change record {rec['value']}, notice {r['notice']} then {applied['notice']}")
    assert notice == step["expect_notice"], notice


def duplicate_part(model, step, results):
    model.history.append(model.doc)
    r = studio("A.duplicateCadPart", allocating(model.doc, step["as"]), step["part"])
    assert r["ok"] and r["value"]["id"] == step["as"], r
    model.doc = r["value"]["doc"]


def replace_part(model, step, results):
    """replaceCadInstancePart with the new part definition's resolved face references from the worker's
    replay of that part definition (version 13 section 6)."""
    new = part_document(model, step["part"])
    refs = [f["reference"] for b in replay(new)["bodies"] for f in b["face_table"]
            if f.get("reference") and not f["reference"].startswith("?")]
    model.history.append(model.doc)
    r = studio("A.replaceCadInstancePart", model.doc, step["instance"], step["part"], refs)
    assert r["ok"], r
    model.doc = r["value"]
    items = [u for c in model.doc["conditions"] for u in c["unresolved"]]
    notice = r["notice"] or {}
    print(f"replace: unresolved {items}, notice {notice}")
    assert items == step["expect"]["unresolved"], items
    for k, v in step["expect"]["notice"].items():
        assert notice.get(k, []) == v, (k, notice.get(k))


def undo(model, step, results):
    model.doc = model.history.pop()


def delete_refused(model, step, results):
    (kind, target), = step["target"].items()
    fn = {"instance": "A.deleteCadInstance", "part": "A.deleteCadPart"}[kind]
    want = [model.condition_on(d["condition_on"]) if isinstance(d, dict) else d for d in step["params"]["dependents"]]
    r = studio(fn, model.doc, target)
    print(f"{fn}: {r}")
    assert r == {"ok": False, "code": step["code"], "path": r["path"],
                 "params": {kind: target, "dependents": want}}, r


# ---- STEP export ---------------------------------------------------------------------------------------

STEP_EXPORT = """
import {exportStepFile} from '%s';
import {cadRefusal} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {doc, reply} = JSON.parse(text);
const seen = {requests: [], saved: [], said: [], refusals: []};
await exportStepFile(doc, {
  request: async (url, body) => { seen.requests.push(url); return reply; },
  save: (name, data) => { seen.saved.push(name); },
  say: message => { seen.said.push(message); },
  refusal: (r, d) => { seen.refusals.push(r); return cadRefusal(r, d); },
});
process.stdout.write(JSON.stringify(seen));
"""


def part_document_of(fixture, version=16):
    """A fixture as a part document of the given version, without physics."""
    return {"format": "openphysics-cad", "version": version, "name": fixture, "unit": "mm",
            **copy.deepcopy(CORPUS["fixtures"][fixture]), "materials": [], "bodies": [], "interfaces": [],
            "conditions": [], "studies": []}


def step_export_refused(model, step, results):
    """The worker's --step-export (called directly, past the server's own check), the server's route and
    Studio's exportStepFile each refuse the assembly with the same code, path and params and give no file."""
    from simcase.studio import cad_replay
    doc = model.document(None)[0]
    want = {"code": step["code"], "path": step["path"], "params": step["params"]}
    files = sorted(os.listdir("."))
    raw, too_large = cad_replay._encoded(doc)
    assert not too_large
    worker = cad_replay._run_step("--step-export", raw, 60)
    server = client().post("/api/model3d/cad/step-export", json={"doc": doc}).json()
    for name, reply in (("worker", worker), ("server", server)):
        print(f"{name}: {json.dumps({k: v for k, v in reply.items() if k != 'refused'})}")
        assert reply.get("ok") is False and "text" not in reply, reply
        assert {k: reply.get(k) for k in want} == want, (name, reply)
    assert sorted(os.listdir(".")) == files
    seen = node(STEP_EXPORT % (static_module("workspace-cad-import.mjs"), static_module("workspace-cad-ko.mjs")),
                {"doc": doc, "reply": server})
    print(f"Studio: requests {seen['requests']}, saved {seen['saved']}, refusals {seen['refusals']}")
    assert seen["saved"] == [] and len(seen["refusals"]) == 1 and len(seen["said"]) == 1, seen
    assert {k: seen["refusals"][0].get(k) for k in want} == want, seen["refusals"]


def step_export_part(model, step, results):
    from simcase.studio import cad_replay
    reply = cad_replay.step_export(part_document_of(step["fixture"]))
    assert reply.get("ok") is True, {k: v for k, v in reply.items() if k != "text"}
    listed = cad_replay.step_list("part.step", reply["text"])
    print(f"part STEP: {reply['bytes']} bytes, {len(listed.get('solids', []))} solid(s)")
    assert listed.get("ok") is True and len(listed["solids"]) == step["expect"]["solids"], listed


# ---- part documents ------------------------------------------------------------------------------------

def sw3_document(version):
    """Stage 6c's SW3 bar (the plate, L = 20 mm) as a part document: held normal on side/left, side/bottom
    and start, 10 kN along x on side/right, one structural study."""
    doc = part_document_of("plate", version)
    doc["materials"] = [dict(id="mat901", name="Material mat901", **M)]
    doc["bodies"] = [{"body": "body3", "material": "mat901"}]
    side = "body3/extrude2/sketch1/"
    doc["conditions"] = [{"id": f"bc90{i + 2}", "kind": "symmetry", "faces": [side + f], "unresolved": []}
                         for i, f in enumerate(("side/left", "side/bottom", "start"))]
    doc["conditions"].append({"id": "bc905", "kind": "force", "fx": 1e4, "fy": 0.0, "fz": 0.0,
                              "faces": [side + "side/right"], "unresolved": []})
    doc["studies"] = [{"id": "study906", "name": "Study", "kind": "structural"}]
    return doc


def study_run(doc, h_mm):
    from simcase.studio import cad_study
    reply = cad_study.run(doc, doc["studies"][0]["id"], h_mm, None, jobs=Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return reply["record"]


def part_document_step(model, step, results):
    assert step["steps"] == "sw3"
    results["part_document"] = sw3_document


def run_part_document(model, step, results):
    doc = results["part_document"](step["version"])
    assert doc["studies"][0]["kind"] == step["study"]["kind"]
    results[step["label"]] = study_run(doc, step["h_mm"])


def make_assembly(model, step, results):
    """makeCadAssembly of the version 13 part document runs on the same mesh: nodes, tetrahedra, regions and
    maps bit for bit, region and face names and summary names qualified by the made instance."""
    part = results[step["expect"]["same_mesh_and_field_as"]]
    r = studio("A.makeCadAssembly", results["part_document"](16))
    assert r["ok"], r
    asm = r["value"]
    (inst,) = asm["instances"]
    assert set(inst) == {"id", "part"}, inst
    one = study_run(asm, step["h_mm"])
    q = inst["id"] + ":"
    pf, af = part["field"], one["field"]
    same = {k: pf[k] == af[k] for k in ("nodes_m", "tetrahedra", "regions")}
    names = af["region_names"] == [q + n for n in pf["region_names"]]
    faces = af["boundary_faces"] == {q + t: v for t, v in pf["boundary_faces"].items()}
    maps = part["maps"] == one["maps"]
    def qualified(name):
        for b in pf["region_names"]:
            name = name.replace(f"bodies/{b}/", f"bodies/{q}{b}/")
        return name
    want = {qualified(n): v for n, v in summary(part).items()}
    got = summary(one)
    differ = sorted(set(want) ^ set(got)) + [n for n in want if n in got and want[n] != got[n]]
    print(f"make_assembly: {inst}, field {same}, region names {names}, faces {faces}, maps {maps}, "
          f"summary differing {differ}, record instances {one.get('instances')}")
    assert all(same.values()) and names and faces and maps and not differ, differ
    assert one["instances"] == [{"instance": inst["id"], "part": inst["part"]}], one["instances"]
    results[step["label"]] = one


EDITS = ("add_instance", "add_constraint", "set_body", "set_condition", "clear_conditions", "set_interface",
         "move_instance")
STEPS = {"run": run_step, "refused": refused, "estimate": estimate, "same_record": same_record,
         "mesh_keys_differ": mesh_keys_differ, "contact_notice": contact_notice, "read_refused": read_refused,
         "limit_document": limit_document, "sweep": sweep, "sweep_refused": sweep_refused,
         "overlap_from_server_and_studio": overlap_from_server_and_studio, "solve": solve,
         "diagnostics": diagnostics, "constraint_refused": constraint_refused,
         "estimate_with_constraint": estimate_with_constraint, "edit_part": edit_part,
         "duplicate_part": duplicate_part, "replace_part": replace_part, "undo": undo,
         "delete_refused": delete_refused, "step_export_refused": step_export_refused,
         "step_export_part": step_export_part, "part_document": part_document_step,
         "run_part_document": run_part_document, "make_assembly": make_assembly}


def run_case(cid):
    case = CASES[cid]
    model, results = Model(case["parts"]), {}
    for step in case["steps"]:
        if step["op"] in EDITS:
            getattr(model, step["op"])(step)
        else:
            STEPS[step["op"]](model, step, results)


@pytest.mark.parametrize("cid", WIRED or [pytest.param(None, marks=pytest.mark.skip(reason="no case wired yet"))])
def test_case(native, cid):
    run_case(cid)
