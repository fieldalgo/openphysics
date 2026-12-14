# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 6c corpus (cad_sweep_cases.json): each wired case, one ``test_case[<ID>]``,
run through the server's routes and Studio's own modules as contract version 12 states, and judged against
the corpus's closed forms, its twin fixtures (cad_sweep_twins.json), the independent summary and table
reference (cad_sweep_reference.py) and the independent file readers (cad_export_readers.py) only.

A case's document is its fixture upgraded to version 6 by Studio's reader of steady heat (cad_heat), then
given the version 12 keys the corpus's steps set: materials, bodies, conditions and studies. A summary name
written ``name@faces`` in the corpus stands for the name with the ID of the condition on those faces.

Tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, and a skip is
not a pass. Steps that call Studio's modules need Node; the notices step also needs the pinned SolidCraft
checkout the worker was built from (OPENPHYSICS_SOLIDCRAFT_SOURCE) and the toolchain's rust-src component.
Registered cases are not run.
"""
import base64
import copy
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_export_readers as X  # noqa: E402
import cad_sweep_reference as R  # noqa: E402

CORPUS = json.loads((HERE / "cad_sweep_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items() if c["status"] == "wired")
STUDY = "study99"
KEYS = ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity", "young_modulus",
        "poisson_ratio", "thermal_expansion")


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
    if exe is None:
        pytest.skip("Node is needed to call Studio's modules")
    out = subprocess.run([exe, "--input-type=module", "-e", script], input=json.dumps(payload),
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


# ---- the document ------------------------------------------------------------------------------

class Model:
    """The case's document (a version 13 part document, the version 12 shape), built step by step."""

    def __init__(self, start):
        from simcase.studio import cad_heat
        doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(CORPUS["fixtures"][start]))
        assert refusal is None, refusal
        self.doc = dict(doc, version=13, materials=[], bodies=[], interfaces=[], conditions=[], studies=[])

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: step[k] for k in KEYS if k in step}))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append(dict(body=step["body"], material=mid))

    def material_of(self, body):
        (mid,) = [b["material"] for b in self.doc["bodies"] if b["body"] == body]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        return mat

    def edit_material(self, step):
        self.material_of(step["body"]).update({k: v for k, v in step.items() if k not in ("op", "body")})

    def edit_dimension(self, step):
        (sketch,) = [c for c in self.doc["commands"] if c.get("id") == step["sketch"]]
        (constraint,) = [c for c in sketch["constraints"] if c["id"] == step["constraint"]]
        constraint["value"] = step["value"]

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def add_study(self, step):
        study = copy.deepcopy(step["study"])
        self.doc["studies"].append(dict(id=study.pop("id"), name="Study", **study))

    def document(self, study):
        """The document with the run's study: an added study's ID, a new study, or None (steady heat)."""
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
            return cad_heat.run(doc, h_mm, jobs=jobs), doc
        return cad_study.run(doc, sid, h_mm, None, jobs=jobs), doc

    def run(self, study, h_mm):
        reply, _ = self.reply(study, h_mm)
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        return reply["record"]


def resolve(doc, name):
    """``name@faces[/rest]`` as the record's summary name (the condition on those faces by its ID)."""
    if "@" not in name:
        return name
    head, tail = name.split("@", 1)
    found = []
    for c in doc["conditions"]:
        for face in c["faces"]:
            if tail == face or tail.startswith(face + "/"):
                found.append((len(face), c["id"], tail[len(face):]))
    assert found, name
    _, cid, rest = max(found)
    return f"{head}/{cid}{rest}"


def packed(text, dtype="<f8", width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def within(got, want, tol, scale=None):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    if "abs" in tol:
        return err, tol["abs"]
    if "rel_of_max" in tol:
        return err, tol["rel_of_max"] * scale
    return err, tol["rel"] * float(np.max(np.abs(np.asarray(want, float))))


# ---- steps -------------------------------------------------------------------------------------------

def run_step(model, step, results):
    jobs = Jobs()
    reply, _ = model.reply(step["study"], step["h_mm"], jobs)
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    record = reply["record"]
    results[step.get("label", "_last")] = record
    if step.get("expect_measured"):
        check_measured(record["measured"], "run")
        reader = node(READER % (static_module("workspace-cad-summary.mjs"),
                                static_module("workspace-cad-heat-record.mjs")), {"record": record})
        print(f"measured {json.dumps(record['measured'])}; reader {reader}")
        assert reader == {"read": True, "without": True}, reader
    if "expect_memory_below" in step:
        it = step["expect_memory_below"]
        est = estimate_reply(model, step["study"], step["h_mm"])
        assert est["limits"]["memory_mb"] == it["limit"], est["limits"]
        print(f"estimate {est['memory_mb']} MB, below {it['fraction_of_limit']} of {it['limit']} MB; the run ran")
        assert est["memory_mb"] < it["fraction_of_limit"] * it["limit"], est
    if step.get("expect_meshed"):
        meshed = [c for c in jobs.claims if c.startswith("cad-mesh-")]
        print(f"meshed: {record['mesh']['tetrahedra'] if 'tetrahedra' in record['mesh'] else record['mesh']}")
        assert meshed or record.get("mesh"), jobs.claims


class Environment:
    """The server's environment variables for one step, restored afterwards."""

    def __init__(self, values):
        self.values, self.saved = values or {}, {}

    def __enter__(self):
        for k, v in self.values.items():
            self.saved[k] = os.environ.get(k)
            os.environ[k] = v

    def __exit__(self, *exc):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def estimate_reply(model, study, h_mm):
    doc, sid = model.document(study)
    body = dict(doc=doc, h_mm=h_mm, **({"study": sid} if sid is not None else {}))
    r = client().post("/api/model3d/cad/estimate", json=body)
    assert r.status_code == 200, r.text[:300]
    return r.json()


def estimate(model, step, results):
    reply, want = estimate_reply(model, step["study"], step["h_mm"]), step["expect"]
    print(f"estimate: {json.dumps(reply)}")
    if "label" in step:
        results[step["label"]] = reply
    if "refused" in want:
        got = (reply.get("ok"), reply.get("code"), reply.get("params"))
        assert got == (False, want["refused"], want["params"]), reply
        return
    assert reply.get("ok") is True, reply
    if want.get("not_refused"):
        return
    import math
    expected = want["expected_tetrahedra"]
    assert expected["value"] == 6.3 * expected["volume_mm3"] / step["h_mm"] ** 3
    calibrated = want["calibration"] * expected["value"]
    assert want["tetrahedra"] == math.ceil(calibrated) and want["nodes"] == math.ceil(0.35 * calibrated)
    assert want["memory_mb"] == math.ceil(115 + 1.851 * calibrated / 1000)
    got = {k: reply[k] for k in ("tetrahedra", "nodes", "memory_mb")}
    assert got == {k: want[k] for k in got}, got


def substitute(value, results):
    """``"<label.key>"`` as that step's answer's value."""
    if isinstance(value, dict):
        return {k: substitute(v, results) for k, v in value.items()}
    if isinstance(value, str) and value.startswith("<") and value.endswith(">") and "." in value:
        label, key = value[1:-1].split(".", 1)
        return results[label][key]
    return value


def refused(model, step, results):
    jobs = Jobs()
    with Environment(step.get("env")):
        reply, _ = model.reply(step["study"], step["h_mm"], jobs)
    want = substitute(step["params"], results)
    print(f"refused: {reply.get('code')} {json.dumps(reply.get('params'))}; claims {jobs.claims}")
    assert (reply.get("ok"), reply.get("code"), reply.get("params")) == (False, step["code"], want), reply
    if step.get("expect_no_mesh"):
        assert not [c for c in jobs.claims if c.startswith("cad-mesh-")], jobs.claims


def with_fixture(model, step, results, tmp):
    run_steps(Model(step["fixture"]), step["steps"], results, tmp)


COMPARE = """
import {compareCadRecords} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {a, b, fields} = JSON.parse(text);
const b64 = x => Buffer.from(x.buffer, x.byteOffset, x.byteLength).toString('base64');
let out;
try {
  const r = compareCadRecords(a, b, {fields});
  out = {summary: r.summary, fields: r.fields === undefined ? null
    : Object.fromEntries(Object.entries(r.fields).map(([k, v]) => [k, Array.isArray(v) ? v.map(b64) : b64(v)]))};
} catch (e) {
  out = {refused: {code: e.code, path: e.path, params: e.params}};
}
process.stdout.write(JSON.stringify(out));
"""


def tampered(record, how):
    out = copy.deepcopy(record)
    if how == "drop_last_node":
        out["field"]["nodes_m"] = base64.b64encode(packed(out["field"]["nodes_m"])[:-3].tobytes()).decode()
    elif how == "drop_maps":                 # as Studio keeps a run without maps
        out["maps"] = "not kept"
        out.pop("field", None)
        out.pop("surface", None)
    else:
        raise KeyError(how)
    return out


def compare(model, step, results):
    a, b = results[step["a"]], results[step["b"]]
    if "tamper_b" in step:
        b = tampered(b, step["tamper_b"])
    got = node(COMPARE % static_module("workspace-cad-summary.mjs"), dict(a=a, b=b, fields=step["fields"]))
    want = step["expect"]
    if "refused" in want:
        print(f"compare refused: {got.get('refused')}")
        refusal = got.get("refused") or {}
        assert (refusal.get("code"), refusal.get("params")) == (want["refused"], {"reason": want["reason"]}), got
        return
    assert "refused" not in got, got
    summary = {e["name"]: e for e in got["summary"]}
    assert [e["name"] for e in got["summary"]] == [n for n, _ in R.record_summary(a)] + \
        [n for n, _ in R.record_summary(b) if n not in dict(R.record_summary(a))]
    for e in got["summary"]:
        x, y = dict(R.record_summary(a)).get(e["name"]), dict(R.record_summary(b)).get(e["name"])
        assert e["a"] == x and e["b"] == y, e
        assert e["difference"] == (None if x is None or y is None else R._zero(y - x)), e
    if want.get("summary_zero"):
        bad = [e for e in got["summary"] if e["a"] is None or e["b"] is None or e["difference"] != 0.0]
        print(f"summary differences: {len(got['summary'])} entries, {len(bad)} not exactly 0")
        assert not bad, bad
    if want.get("summary_present"):
        assert got["summary"] and all(e["difference"] is not None for e in got["summary"]), got["summary"]
    for name, it in want.get("summary", {}).items():
        e = summary[resolve(a["document"], name)]
        err, bound = within(e["difference"], it["value"], it["tol"])
        print(f"difference {name}: {e['difference']!r} error {err:.3e} bound {bound:.3e}")
        assert err <= bound, (name, e)
    if not step["fields"]:
        assert got["fields"] is None
        return
    fields = got["fields"]
    present = [k for k in ("temperature_k", "potential_v", "current_density_a_m2", "displacement_m", "von_mises_pa",
                           "principal_stress_pa") if k in a["field"] and k in b["field"]]
    assert sorted(fields) == sorted(present), (sorted(fields), present)
    for k in present:
        if isinstance(fields[k], list):
            continue
        assert np.array_equal(packed(fields[k]), packed(b["field"][k]) - packed(a["field"][k])), k
    if want.get("fields_zero"):
        worst = {k: float(np.max(np.abs(packed(v)))) for k, v in fields.items() if not isinstance(v, list)}
        print(f"field differences: largest {worst}")
        assert fields and all(v == 0.0 for v in worst.values()), worst
    for name, tol in want.get("fields", {}).items():
        assert name == "displacement_equals_a", name
        d, ua = packed(fields["displacement_m"]), packed(a["field"]["displacement_m"])
        err, bound = within(d, ua, tol, float(np.max(np.abs(ua))))
        print(f"displacement difference against a: error {err:.3e} bound {bound:.3e}")
        assert err <= bound


def record_mesh(record):
    f = record["field"]
    return {"nodes": packed(f["nodes_m"], "<f8", 3), "tetrahedra": packed(f["tetrahedra"], "<u4", 4).astype(np.int64),
            "regions": [f["region_names"][g] for g in packed(f["regions"], "<u4")],
            "faces": {t: packed(v, "<u4", 3).astype(np.int64) for t, v in f["boundary_faces"].items()}}


def triangles(tris):
    return sorted(tuple(sorted(t)) for t in tris.tolist())


def same_mesh(got, want, where):
    assert got["nodes"].dtype == want["nodes"].dtype and got["nodes"].shape == want["nodes"].shape, where
    assert got["nodes"].tobytes() == want["nodes"].tobytes(), f"{where}: nodes differ"
    assert np.array_equal(got["tetrahedra"], want["tetrahedra"]), f"{where}: tetrahedra differ"
    assert got["regions"] == want["regions"], f"{where}: regions differ"
    assert sorted(got["faces"]) == sorted(want["faces"]), (where, sorted(got["faces"]), sorted(want["faces"]))
    for tag in want["faces"]:
        assert triangles(got["faces"][tag]) == triangles(want["faces"][tag]), f"{where}: {tag}"
    print(f"{where}: {len(want['nodes'])} nodes, {len(want['tetrahedra'])} tetrahedra, "
          f"{len(want['faces'])} face groups the same as the record's")


def gmshio_mesh(path):
    import gmshio
    m = gmshio.read_msh(path)
    tag_index = {int(t): k for k, t in enumerate(m.point_tags)}
    order = np.argsort(m.point_tags)
    remap = np.array([tag_index[int(t)] for t in np.sort(m.point_tags)])
    assert np.array_equal(remap, order)
    position = np.empty(len(order), dtype=np.int64)
    position[order] = np.arange(len(order))

    def named(dim, block):
        tags = m.entity_physical.get((dim, block.entity_tag), ())
        (name,) = [m.physical_names[(dim, t)] for t in tags if (dim, t) in m.physical_names]
        return name
    tets, regions, faces = [], [], {}
    for block in m.blocks:
        if block.type == "tetra":
            tets.append(position[block.cells])
            regions += [named(3, block)] * len(block)
        elif block.type == "triangle":
            faces.setdefault(named(2, block), []).append(position[block.cells])
    return {"nodes": np.ascontiguousarray(m.points[order], dtype="<f8"), "tetrahedra": np.vstack(tets),
            "regions": regions, "faces": {k: np.vstack(v) for k, v in faces.items()}}


def export_msh(model, step, results, tmp):
    record = results[step["of"]]
    assert record["settings"]["h_mm"] == step["h_mm"]
    r = client().post("/api/model3d/cad/export/msh", json={"record": record})
    assert r.status_code == 200, r.text
    assert r.headers["content-type"].startswith("text/plain")
    want = record_mesh(record)
    hand = X.msh_mesh(X.read_msh(r.content.decode("utf-8")))
    expect = step["expect"]
    assert expect["same_mesh"] == "bitwise"
    if expect["reader"] == "hand":
        same_mesh(hand, want, "MSH by the hand reader")
        return
    path = tmp / "mesh.msh"
    path.write_bytes(r.content)
    by_gmshio = gmshio_mesh(path)
    same_mesh(by_gmshio, want, "MSH by gmshio.read_msh")
    if expect.get("same_as_hand_reader"):
        same_mesh(by_gmshio, hand, "gmshio against the hand reader")


def posted(route, body):
    r = client().post(f"/api/model3d/cad/export/{route}", json=body)
    assert r.status_code == 200, (r.status_code, r.text[:500])
    return r


def disposition(r):
    value = r.headers["content-disposition"]
    assert value.startswith('attachment; filename="') and value.endswith('"'), value
    return value[len('attachment; filename="'):-1]


def file_stem(record):
    """<model name>-<study ID>, characters other than letters, digits, -, _ and . written as _."""
    import re
    return re.sub(r"[^A-Za-z0-9._-]", "_", f"{record['document']['name']}-{record.get('study') or 'steady'}")


def unzip(data):
    import io
    import zipfile
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        return [(i.filename, z.read(i)) for i in z.infolist()]


def vtu_encoding(text, want):
    import xml.etree.ElementTree as ET
    root = ET.fromstring(text)
    # VTK XML reads an absent header_type as UInt32 (meshio writes none); read_vtu decodes it so
    got = {"type": root.get("type"), "byte_order": root.get("byte_order"),
           "header_type": root.get("header_type", "UInt32"), "compressor": root.get("compressor")}
    assert got == {k: want[k] for k in got}, got
    formats = {el.get("format") for el in root.find("UnstructuredGrid/Piece").iter("DataArray")}
    assert formats == {want["format"]}, formats


def field_value(record, source, k=None):
    """A record's array named as the corpus names it: ``key``, ``key[:,c]`` (one column) or ``key[k]`` (the
    k-th saved time)."""
    import re
    f = record["field"]
    key, column, at = re.fullmatch(r"(\w+)(?:\[:,(\d)\])?(\[k\])?", source).groups()
    if key in ("regions", "tetrahedra"):
        return packed(f[key], "<u4", 4 if key == "tetrahedra" else None)
    value = f[key][k] if at else f[key]
    if not at and isinstance(value, list):
        value = value[-1]
    out = packed(value, "<f8", 3 if key in ("nodes_m", "displacement_m", "current_density_a_m2",
                                             "principal_stress_pa") else None)
    return out[:, int(column)] if column is not None else out


def vtu_value(parsed, target):
    if target == "points":
        return parsed["points"]
    if target == "connectivity":
        return parsed["connectivity"]
    where, name = target.split(":")
    return parsed[f"{where}_data"][name]


def bitwise(got, want, what):
    got, want = np.asarray(got), np.asarray(want)
    assert got.shape == want.shape, (what, got.shape, want.shape)
    if want.dtype.kind == "f":
        assert got.dtype == want.dtype and got.tobytes() == want.tobytes(), what
    else:
        assert np.array_equal(got.astype(np.int64), want.astype(np.int64)), what


def vtu_units(parsed):
    return json.loads(bytes(int(b) for b in parsed["field_data"]["units"]).decode("utf-8"))


def check_vtu(text, record, expect, k=None):
    vtu_encoding(text, expect["encoding"])
    parsed = X.read_vtu(text)
    if "types" in expect:
        assert set(parsed["types"].tolist()) == {expect["types"]}
    for target, source in {**expect.get("bitwise", {}), **expect.get("bitwise_per_time", {})}.items():
        bitwise(vtu_value(parsed, target), field_value(record, source, k), target)
    units = vtu_units(parsed)
    for name, unit in expect.get("units", {}).items():
        assert units.get(name) == unit, (name, units)
    for name in expect.get("units_exclude", ()):
        assert name not in units, (name, units)
    return parsed


def export_vtu(model, step, results, tmp):
    record, expect = results[step["of"]], step["expect"]
    if "time_index" in step:
        return export_vtu_one(model, step, results, tmp)
    if not step.get("series"):
        r = posted("vtu", {"record": record})
        assert disposition(r) == file_stem(record) + ".vtu"
        parsed = check_vtu(r.content.decode("utf-8"), record, expect)
        print(f"VTU: {len(parsed['points'])} points, {len(parsed['types'])} cells, arrays "
              f"{sorted(parsed['point_data'])} {sorted(parsed['cell_data'])} as the record's")
        return
    from simcase import export
    r = posted("vtu", {"record": record})
    assert r.headers["content-type"] == "application/zip"
    assert disposition(r) == file_stem(record) + ".zip"
    members = unzip(r.content)
    saved = record["field"]["saved_s"]
    names = [f"fields_{k}.vtu" for k in range(len(saved))] + ["fields.pvd"]
    assert [n for n, _ in members] == names, [n for n, _ in members]
    data = dict(members)
    pvd = X.read_pvd(data["fields.pvd"].decode("utf-8"))
    assert pvd == [(float(t), f"fields_{k}.vtu") for k, t in enumerate(saved)], pvd
    if expect["zip"].get("equals_time_series_dir"):
        export.export_cad_time_series(record, tmp / "series")
        assert sorted(p.name for p in (tmp / "series").iterdir()) == sorted(names)
        for n in names:
            assert (tmp / "series" / n).read_bytes() == data[n], n
    for k in range(len(saved)):
        check_vtu(data[f"fields_{k}.vtu"].decode("utf-8"), record, expect, k)
        one = posted("vtu", {"record": record, "time_index": k})
        assert disposition(one) == file_stem(record) + ".vtu"
        assert one.content == data[f"fields_{k}.vtu"], k
    print(f"VTU series: {names}, times {saved}, each time's file the ZIP's member byte for byte")


CSV = """
import * as S from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {record, table} = JSON.parse(text);
process.stdout.write(JSON.stringify({text: S[table](record)}));
"""
CSV_FUNCTIONS = {"summary": "cadSummaryCsv", "sweep": "cadSweepCsv", "time_series": "cadTimeSeriesCsv"}
CSV_REFERENCE = {"summary": R.summary_csv, "sweep": R.sweep_csv, "time_series": R.time_series_csv}


def studio_csv(record, table):
    return node(CSV % static_module("workspace-cad-summary.mjs"),
                dict(record=record, table=CSV_FUNCTIONS[table]))["text"]


def time_series_rows(record, header, rows):
    h = record["values"].get("heat", record["values"])
    conditions = [c["id"] for c in record["document"]["conditions"] if c["id"] in h["conditions_w"]]
    bodies = list(h["bodies"])
    assert header == ["time_s", *[f"conditions_w/{c}" for c in conditions],
                      *[f"bodies/{b}/{q}" for b in bodies for q in ("minimum_k", "maximum_k", "stored_j")]], header
    assert len(rows) == len(h["times_s"]), (len(rows), len(h["times_s"]))
    for k, row in enumerate(rows):
        want = [h["times_s"][k], *[h["conditions_w"][c][k - 1] if k else None for c in conditions],
                *[h["bodies"][b][q][k] for b in bodies for q in ("minimum_k", "maximum_k", "stored_j")]]
        assert row == ["" if w is None else X.js_number(w) for w in want], k
    print(f"time series: {header}, {len(rows)} rows, every cell the record's double")


def table_text(record, table):
    """The server's CSV of a table, which must be Studio's and the reference's text exactly."""
    r = posted("csv", {"record": record, "table": table})
    assert r.headers["content-type"] == "text/csv; charset=utf-8"
    stem = file_stem(record) + ("" if table == "summary" or record["result"] in ("cad-sweep-v1", "cad-sweep-v2") else f"-{table}")
    assert disposition(r) == stem + ".csv"
    text = r.content.decode("utf-8")
    assert text == studio_csv(record, table), f"the server and Studio write different {table} tables"
    assert text == CSV_REFERENCE[table](record), f"the {table} table differs from the reference's"
    assert text.endswith("\n") and "\r" not in text
    return r.content


def export_sweep_csv(step, results):
    record, expect = results[step["of"]], step["expect"]
    points = record["values"]["points"]
    header, rows = X.read_csv(table_text(record, "sweep"))
    names = []
    for p in points:
        for name, _ in p.get("summary", []):
            if name not in names:
                names.append(name)
    assert header == ["value", "status", "code", *names], header
    assert len(rows) == len(points)
    for p, row in zip(points, rows):
        assert row[0] == X.js_number(p["value"]) and X.number(row[0]) == p["value"]
        assert row[1] == p["status"]
        values = dict(p.get("summary", []))
        if p["status"] == "refused":
            assert row[2] == p["code"] and all(c == "" for c in row[3:]), row
        else:
            assert row[2] == ""
            assert row[3:] == [X.js_number(values[n]) if n in values else "" for n in names], row
            assert all(X.number(c) == values[n] for c, n in zip(row[3:], names) if n in values)
    print(f"sweep table: {len(header)} columns, {len(rows)} rows, every number cell Number::toString of the "
          f"record's double")
    k = expect["summary_csv_of_point"]
    doc = results[step["of"] + ".docs"][k]
    reply = ordinary(doc, record["document"]["studies"][-1].get("study"), record["settings"]["h_mm"])
    assert reply.get("ok"), reply
    run = reply["record"]
    header, rows = X.read_csv(table_text(run, "summary"))
    summary = R.record_summary(run)
    assert header == ["name", "value"] and [r[0] for r in rows] == [n for n, _ in summary]
    assert [r[1] for r in rows] == [X.js_number(v) for _, v in summary]
    assert [list(e) for e in summary] == points[k]["summary"]
    print(f"summary table of point {k}'s ordinary run: {len(rows)} rows, the same doubles as the point's summary")


def export_csv(model, step, results, tmp):
    if "table" not in step:
        assert step["expect"].get("sweep_csv") and step["expect"].get("text_exact")
        return export_sweep_csv(step, results)
    record, table, expect = results[step["of"]], step["table"], step["expect"]
    r = posted("csv", {"record": record, "table": table})
    assert r.headers["content-type"] == "text/csv; charset=utf-8"
    stem = file_stem(record) + ("" if table == "summary" or record["result"] in ("cad-sweep-v1", "cad-sweep-v2") else f"-{table}")
    assert disposition(r) == stem + ".csv"
    text = r.content.decode("utf-8")
    assert expect.get("text_exact")
    assert text == studio_csv(record, table), "the server and Studio write different tables"
    assert text == CSV_REFERENCE[table](record), "the table differs from the reference's"
    header, rows = X.read_csv(r.content)
    if table == "time_series":
        time_series_rows(record, header, rows)


def export_bundle(model, step, results, tmp):
    import hashlib
    record, expect = results[step["of"]], step["expect"]
    r = posted("bundle", {"record": record})
    assert r.headers["content-type"] == "application/zip"
    assert disposition(r) == file_stem(record) + ".zip"
    members = unzip(r.content)
    assert [n for n, _ in members] == expect["members"], [n for n, _ in members]
    data = dict(members)
    assert expect["document_bytes"] == "json_stringify"
    assert data["document.json"] == X.js_json(record["document"]).encode("utf-8")
    manifest = json.loads(data["manifest.json"])
    digest = hashlib.sha256(data["document.json"]).hexdigest()
    assert manifest == {"format": "openphysics-cad-run", "version": 1, "result": record["result"],
                        "study": record.get("study"), "settings": record["settings"], "mesh_key": record["mesh_key"],
                        "versions": record["versions"], "document_sha256": digest}
    assert json.loads(data["record.json"]) == record
    assert data["record.json"] == X.js_json(record).encode("utf-8")
    from simcase.studio import cad_study
    again = cad_study.run(json.loads(data["document.json"]), manifest["study"], manifest["settings"]["h_mm"],
                          manifest["settings"].get("curve_tolerance_mm"), jobs=Jobs())
    assert again.get("ok"), again
    skip = set(expect["rerun_equals"])
    first = {k: v for k, v in record.items() if k not in skip}
    second = {k: v for k, v in again["record"].items() if k not in skip}
    assert sorted(first) == sorted(second), (sorted(first), sorted(second))
    differ = [k for k in first if X.js_json(first[k]) != X.js_json(second[k])]
    print(f"bundle: {[n for n, _ in members]}, sha256 {manifest['document_sha256'][:12]}..., rerun differs only in "
          f"{sorted(k for k in record if k in skip)}; other keys differing: {differ}")
    assert not differ, differ


def refusal_of(r):
    body = r.json()
    return {"ok": body.get("ok"), "code": body.get("code"), "params": body.get("params")}


def export_refused(model, step, results, tmp):
    record = tampered(results[step["of"]], step["tamper"])
    for route in step["formats"]:
        r = client().post(f"/api/model3d/cad/export/{route}", json={"record": record})
        got = refusal_of(r)
        print(f"{route}: {r.status_code} {got}")
        assert got == {"ok": False, "code": step["expect"]["code"], "params": step["expect"]["params"]}, got


TWINS_STUDIO = """
const S = await import('%s'), P = await import('%s');
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {records, points, sweeps} = JSON.parse(text);
const out = {summaries: records.map(([r, series]) => {
  const summary = S.cadRecordSummary(r);
  return {summary, units: summary.map(([n]) => [n, S.cadSummaryUnit(n)]), summary_csv: S.cadSummaryCsv(r),
          time_series_csv: series ? S.cadTimeSeriesCsv(r) : null};
}), points: points.cases.map(c => JSON.stringify(P.cadSweepPoint(points.document, c.sweep, c.k))),
  sweep_csv: sweeps.map(r => S.cadSweepCsv(r))};
process.stdout.write(JSON.stringify(out));
"""


def twin_record(entry):
    if "record" in entry:
        return entry["record"]
    return json.loads((HERE / entry["file"]).read_text(encoding="utf-8"))["records"][entry["key"]]


def twins_of_server(tw):
    from simcase.studio import cad_sweep
    summaries = []
    for e in tw["summaries"]:
        r = twin_record(e)
        summaries.append({"summary": [list(p) for p in cad_sweep.record_summary(r)],
                          "summary_csv": cad_sweep.summary_csv(r),
                          "time_series_csv": cad_sweep.time_series_csv(r) if "time_series_csv" in e else None})
    doc = tw["points"]["document"]
    points = []
    for c in tw["points"]["cases"]:
        (sweep,) = [st for st in doc["studies"] if st["id"] == c["sweep"]]
        points.append(X.js_json(cad_sweep.sweep_point(doc, sweep, c["k"])))
    return {"summaries": summaries, "points": points, "sweep_csv": [cad_sweep.sweep_csv(c["record"])
                                                                  for c in tw["sweep_csv"]]}


def twins(model, step, results):
    tw = json.loads((HERE / step["fixture"]).read_text(encoding="utf-8"))
    if step["impl"] == "studio":
        script = TWINS_STUDIO % (static_module("workspace-cad-summary.mjs"), static_module("workspace-cad-schema.mjs"))
        got = node(script,
                   {"records": [[twin_record(e), "time_series_csv" in e] for e in tw["summaries"]],
                    "points": tw["points"], "sweeps": [c["record"] for c in tw["sweep_csv"]]})
        keys = ("summary", "units", "summary_csv", "time_series_csv")
    else:
        got = twins_of_server(tw)
        keys = ("summary", "summary_csv", "time_series_csv")
    checked = 0
    for e, g in zip(tw["summaries"], got["summaries"], strict=True):
        for k in keys:
            if k in e:
                assert g[k] == e[k], (e["name"], k)
                if k == "summary":   # the same doubles, not only equal values (-0 against 0)
                    assert [X.js_json(v) for _, v in g[k]] == [X.js_json(v) for _, v in e[k]], e["name"]
                checked += 1
    for c, text in zip(tw["points"]["cases"], got["points"], strict=True):
        assert text == c["expect_json"], (c["sweep"], c["k"])
        checked += 1
    for c, text in zip(tw["sweep_csv"], got["sweep_csv"], strict=True):
        assert text == c["expect"]
        checked += 1
    print(f"twins ({step['impl']}): {len(tw['summaries'])} records, {len(tw['points']['cases'])} points, "
          f"{len(tw['sweep_csv'])} sweep table; {checked} outputs equal the fixture's")


def route_refusal(route, body, expect):
    r = client().post(f"/api/model3d/cad/export/{route}", json=body)
    reply = r.json()
    print(f"{route} {json.dumps({k: v for k, v in body.items() if k != 'record'})}: {r.status_code} "
          f"{ {k: v for k, v in reply.items() if k != 'refused'} }")
    assert reply.get("ok") is False and reply.get("code") == expect["code"], reply
    assert reply.get("path") == expect["path"], reply
    if expect.get("params_absent"):
        assert "params" not in reply, reply


def export_vtu_refused(model, step, results, tmp):
    route_refusal("vtu", {"record": results[step["of"]], "time_index": step["time_index"]}, step["expect"])


def export_csv_refused(model, step, results, tmp):
    route_refusal("csv", {"record": results[step["of"]], "table": step["table"]}, step["expect"])


def export_vtu_one(model, step, results, tmp):
    record = results[step["of"]]
    assert step["expect"] == {"single_vtu": True}
    r = posted("vtu", {"record": record, "time_index": step["time_index"]})
    assert r.headers["content-type"] == "application/octet-stream"
    assert disposition(r) == file_stem(record) + ".vtu"
    parsed = X.read_vtu(r.content.decode("utf-8"))
    bitwise(parsed["points"], field_value(record, "nodes_m"), "points")
    bitwise(parsed["point_data"]["temperature"], field_value(record, "temperature_k"), "temperature")
    print(f"VTU at time_index {step['time_index']}: one file of {len(parsed['points'])} points")


def raised(call, kind):
    from simcase import export
    want = export.Refused if kind == "simcase.export.Refused" else {"ValueError": ValueError,
                                                                     "FileExistsError": FileExistsError}[kind]
    with pytest.raises(want) as info:
        call()
    assert type(info.value) is want, type(info.value)
    return info.value


def export_library(model, step, results, tmp):
    from simcase import export
    record, expect = results[step["of"]], step["expect"]
    it = expect["time_index_refused"]
    for value in it["values"]:
        out = tmp / f"refused_{len(list(tmp.iterdir()))}"
        out.mkdir()
        exc = raised(lambda: export.export_cad_record(record, out / "fields.vtu", time_index=value), it["raises"])
        assert (exc.code, exc.params) == (it["code"], it["params"]), (value, exc.code, exc.params)
        assert it["writes_nothing"] and not list(out.iterdir()), value
        print(f"export_cad_record time_index {value!r}: Refused {exc.code} {exc.params}")
    it = expect["suffix"]
    raised(lambda: export.export_cad_record(record, tmp / it["output"], time_index=it["time_index"]), it["raises"])
    existing = tmp / "existing.zip"
    existing.write_bytes(b"kept")
    raised(lambda: export.export_cad_record(record, existing), expect["exists"]["raises"])
    assert existing.read_bytes() == b"kept"
    it = expect["order"]
    raised(lambda: export.export_cad_record(record, tmp / it["output"], time_index=it["time_index"]), it["raises"])
    print("export_cad_record: suffix ValueError, existing file FileExistsError, time_index checked before the suffix")


def export_oversize(model, step, results, tmp):
    size, expect = step["bytes"], step["expect"]
    body = b" " * size
    c = client()
    for how in expect["by"]:
        if how == "content_length":
            r = c.post(step["route"], content=body, headers={"content-type": "application/json"})
            assert r.request.headers["content-length"] == str(size)
        else:
            def chunks():
                for at in range(0, size, 1 << 24):
                    yield body[at:at + (1 << 24)]
            r = c.post(step["route"], content=chunks(), headers={"content-type": "application/json"})
            assert "content-length" not in r.request.headers
        print(f"{size} bytes by {how}: HTTP {r.status_code}")
        assert r.status_code == expect["status"], (how, r.status_code, r.text[:200])


def parameter_of(model, parameter):
    """The sweep's parameter as the document names it (``material_of`` a body as that body's material)."""
    out = copy.deepcopy(parameter)
    if "material_of" in out:
        out["material"] = model.material_of(out.pop("material_of"))["id"]
        out = {k: out[k] for k in ("kind", "material", "key")}
    if "condition_on" in out:
        faces = sorted(out.pop("condition_on"))
        (cid,) = [c["id"] for c in model.doc["conditions"] if sorted(c["faces"]) == faces]
        out = {"kind": out["kind"], "condition": cid, "key": out["key"]}
    return out


def sweep_entry(model, sid, step):
    entry = dict(id=sid, name="Sweep", kind="sweep")
    if step["study"] is not None:
        entry["study"] = step["study"]
    return dict(entry, parameter=parameter_of(model, step["parameter"]), values=copy.deepcopy(step["values"]))


VALIDATE = """
import {validateCadDocument} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
let out;
try { validateCadDocument(JSON.parse(text).doc); out = {ok: true}; }
catch (e) { out = {ok: false, code: e.code, path: e.path}; }
process.stdout.write(JSON.stringify(out));
"""


def sweep_refused(model, step, results):
    """The document with the sweep added, read by Studio's reader and by the server's (the replay route)."""
    doc = copy.deepcopy(model.doc)
    step = dict(step)
    if step["study"] == "<another sweep>":
        doc["studies"].append(sweep_entry(model, "study97", dict(step, study=doc["studies"][0]["id"])))
        step["study"] = "study97"
    doc["studies"].append(sweep_entry(model, "study90", step))
    index = len(doc["studies"]) - 1
    want = {"ok": False, "code": step["expect"]["code"], "path": step["expect"]["path"].replace("<i>", str(index))}
    studio = node(VALIDATE % static_module("workspace-cad-schema.mjs"), {"doc": doc})
    reply = client().post("/api/model3d/cad/replay", json={"doc": doc}).json()
    server = {k: reply.get(k) for k in ("ok", "code", "path")}
    print(f"{step['label']}: Studio {studio}, server {server}")
    assert studio == want, (step["label"], studio, want)
    assert server == want, (step["label"], server, want)


RULE = "-" * 78


def notice_entries(text):
    """{(name, version or None): license expression} of the notices' sections, each a rule line, its
    heading (``name version (crate)``, ``... (crates: name version, ...)`` or ``name[-version] (Rust
    standard library)``) and its ``License:`` line."""
    import re
    out, lines = {}, text.splitlines()
    for k in range(len(lines) - 2):
        if lines[k] != RULE or not lines[k + 2].startswith("License: "):
            continue
        head, lic = lines[k + 1], lines[k + 2][len("License: "):]
        if m := re.fullmatch(r"(\S+) (\S+) \(crate\)", head):
            out[(m[1], m[2])] = lic
        elif m := re.fullmatch(r".* \(crates: (.*)\)", head):
            for item in m[1].split(", "):
                name, version = item.split(" ")
                out[(name, version)] = lic
        elif m := re.fullmatch(r"(.+?)(?:-(\d\S*))? \(Rust standard library\)", head):
            out[(m[1], m[2])] = lic
        else:
            raise AssertionError(f"a notice heading of no known form: {head!r}")
    return out


def linked_crates(source, toolchain, host):
    """The crates the worker links for the host: the normal dependencies of the crates build.py builds, as
    cargo resolves them from the lock file (proc-macros and what only they use run at build time and are
    not linked)."""
    import re
    roots = ("solidcraft-sketch", "solidcraft-kernel")
    args = ["cargo", toolchain, "tree", "--locked", "--offline", "-e", "normal", "--target", host,
            "--prefix", "depth", "--no-dedupe", "--format", "{p}|{l}"]
    for r in roots:
        args += ["-p", r]
    text = subprocess.run(args, cwd=source, capture_output=True, text=True, check=True).stdout
    out, skip_below = {}, None
    for line in text.splitlines():
        if not line.strip():
            continue
        depth, rest = re.fullmatch(r"(\d+)(.*)", line).groups()
        depth = int(depth)
        if skip_below is not None and depth > skip_below:
            continue
        skip_below = None
        spec, lic = rest.split("|")
        name, version = re.match(r"(\S+) v(\S+)", spec).groups()
        if "(proc-macro)" in spec:
            skip_below = depth
            continue
        out[(name, version)] = lic
    return out


def std_crates(toolchain, tmp):
    """The standard-library crates rustc links into a binary for the host, with their versions from the
    toolchain's own library lock file (the rust-src component)."""
    import tomllib
    main = tmp / "m.rs"
    main.write_text("fn main() {}\n")
    line = subprocess.run(["rustc", toolchain, "--edition=2024", "--print", "link-args", str(main), "-o",
                           str(tmp / "m")], capture_output=True, text=True, check=True).stdout
    import re
    names = sorted({m.replace("_", "-") for m in re.findall(r"lib([a-z0-9_]+)-[0-9a-f]+\.rlib", line)})
    sysroot = subprocess.run(["rustc", toolchain, "--print", "sysroot"], capture_output=True, text=True,
                             check=True).stdout.strip()
    lock_path = Path(sysroot) / "lib/rustlib/src/rust/library/Cargo.lock"
    if not lock_path.is_file():
        pytest.skip("The toolchain's rust-src component is needed for the standard library's versions")
    packages = tomllib.loads(lock_path.read_text())["package"]
    by_name = {}
    for pkg in packages:
        by_name.setdefault(pkg["name"], []).append(pkg)
    out = []
    for name in names:
        found = by_name.get(name) or by_name.get(name.replace("-", "_"))
        assert found, name
        (pkg,) = found if len(found) == 1 else [p for p in found if "source" in p][:1] or found[:1]
        out.append((pkg["name"], pkg["version"] if "source" in pkg else None))
    return out


def notices(model, step, results, tmp):
    import re
    expect = step["expect"]
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    source = os.environ.get("OPENPHYSICS_SOLIDCRAFT_SOURCE")
    if not source:
        pytest.skip("OPENPHYSICS_SOLIDCRAFT_SOURCE (the pinned SolidCraft checkout) is needed for its graph")
    printed = subprocess.run([worker, "--notices"], capture_output=True, check=True).stdout
    beside = Path(worker + ".notices.txt").read_bytes()
    assert expect["file_matches_flag"] and printed == beside, "notices.txt and --notices differ"
    text = printed.decode("utf-8")
    build = (HERE.parents[1] / "tools/studio_cad/build.py").read_text(encoding="utf-8")
    toolchain = re.search(r'pin = "(\+[0-9.]+)"', build)[1]
    host = re.search(r"host: (\S+)", subprocess.run(["rustc", toolchain, "-vV"], capture_output=True, text=True,
                                                    check=True).stdout)[1]
    listed = notice_entries(text)
    assert expect["crates_from"] == "cargo_metadata_and_std"
    crates = linked_crates(source, toolchain, host)
    missing = {k: v for k, v in crates.items() if listed.get(k) != v}
    print(f"crates: {len(crates)} linked for {host}, {len(missing)} missing or with another license: {missing}")
    std = std_crates(toolchain, tmp)
    absent = [k for k in std if k not in listed]
    print(f"standard library: {len(std)} linked ({', '.join(n + ('-' + v if v else '') for n, v in std)}); "
          f"absent: {absent}")
    if expect["solidcore_notice"]:
        notice = (Path(source) / "solidcore" / "NOTICE").read_text(encoding="utf-8")
        assert notice.strip() in text, "solidcore's NOTICE is not in the notices"
    assert not missing and not absent, (missing, absent)


def same_record(model, step, results):
    """Two records equal as JSON (JSON.stringify's text) apart from the listed keys."""
    a, b = results[step["a"]], results[step["b"]]
    skip = set(step["except"])
    keys = sorted(set(a) | set(b))
    differ = [k for k in keys if k not in skip and X.js_json(a.get(k)) != X.js_json(b.get(k))]
    print(f"same_record: {len(keys)} keys, apart from {sorted(skip)} differing: {differ}; "
          f"measured {a.get('measured')} / {b.get('measured')}")
    assert set(a) == set(b) and not differ, differ


MEMORY_K = {None: 1.851, "structural": 9.061}


def memory_check(model, step, results):
    """A shape the memory model was not fitted on: the solve's own peak at most the estimate before meshing
    and at most the model of section 15 for the run's own tetrahedra."""
    m = Model(step["start"])
    m.set_material(dict(CORPUS["materials"], body=step["material_on"]))
    for c in step["conditions"]:
        m.set_condition(dict(c, op="set_condition"))
    study = step["study"]
    est = estimate_reply(m, study, step["h_mm"])
    assert est.get("ok"), est
    record = m.run(study, step["h_mm"])
    tetrahedra = len(packed(record["field"]["tetrahedra"], "<u4", 4))
    model_mb = 115 + MEMORY_K[None if study is None else study["kind"]] * tetrahedra / 1000
    peak = record["measured"]["max_rss_mb"]
    print(f"{step['start']} h {step['h_mm']} {'steady heat' if study is None else study['kind']}: measured "
          f"{peak:.1f} MB, estimate {est['memory_mb']} MB, model {model_mb:.1f} MB for {tetrahedra} tetrahedra")
    assert step["expect"]["measured_at_most"] == ["estimate_memory_mb", "model_after_mesh"]
    assert peak <= est["memory_mb"] and peak <= model_mb, (peak, est["memory_mb"], model_mb)


SWEEP = "study90"


def job(doc, study, h_mm, cancel=None):
    """A run through POST /api/model3d/cad/runs, polled to its end; ``cancel(view)`` says when to cancel."""
    import time
    c = client()
    started = c.post("/api/model3d/cad/runs", json=dict(doc=doc, h_mm=h_mm, **({"study": study} if study else {})))
    started = started.json()
    assert started.get("ok"), started
    run, cancelled = started["run"], False
    while True:
        view = c.get(f"/api/model3d/cad/runs/{run}").json()
        if view.get("status") != "running":
            return view
        if cancel is not None and not cancelled and cancel(view):
            c.post(f"/api/model3d/cad/runs/{run}/cancel")
            cancelled = True
        time.sleep(0.02)


def ordinary(doc, study, h_mm):
    """An ordinary run of a document (the steady heat run without a study), as the server runs it."""
    from simcase.studio import cad_heat, cad_study
    if study is None:
        return cad_heat.run(doc, h_mm, jobs=Jobs())
    return cad_study.run(doc, study, h_mm, None, jobs=Jobs())


def same_doubles(a, b):
    return X.js_json(a) == X.js_json(b)


def check_measured(m, where):
    phases = m["phases"]
    assert m["elapsed_s"] > 0, (where, m)
    assert all(v >= 0 for v in phases.values()), (where, m)
    assert sum(phases.values()) <= m["elapsed_s"] + 1e-6, (where, m)
    assert m["max_rss_mb"] is None or m["max_rss_mb"] > 0, (where, m)


def sweep(model, step, results):
    doc = copy.deepcopy(model.doc)
    doc["studies"].append(sweep_entry(model, SWEEP, step))
    view = job(doc, SWEEP, step["h_mm"])
    assert view.get("status") == "done", {k: view.get(k) for k in ("status", "code", "path", "params", "refused")}
    record = view["record"]
    points = record["values"]["points"]
    docs = [R.sweep_point(doc, SWEEP, k) for k in range(len(step["values"]))]
    results[step.get("label", "_sweep")] = record
    results[step.get("label", "_sweep") + ".docs"] = docs
    assert record["result"] == "cad-sweep-v2" and record["study"] == SWEEP
    assert [p["value"] for p in points] == step["values"]
    expect = step["expect"]
    for k, (point, want) in enumerate(zip(points, expect.get("points", [{}] * len(points)), strict=True)):
        print(f"point {k} ({point['value']}): {point['status']} "
              + (json.dumps({n: v for n, v in point['summary']})[:300] if point["status"] == "done"
                 else json.dumps({x: point.get(x) for x in ('code', 'path', 'params')})))
        if not want:
            continue
        assert point["status"] == want["status"], (k, point)
        if want["status"] == "refused":
            assert point["code"] == want["code"], (k, point)
            if "params" in want:
                assert point["params"] == want["params"], (k, point)
            if want.get("params_check") == "estimate_over_limit":
                assert point["params"]["estimate"] > point["params"]["limit"], point
            continue
        summary = dict(point["summary"])
        for name, it in want.get("summary", {}).items():
            got = summary[resolve(docs[k], name)]
            err, bound = within(got, it["value"], it["tol"])
            print(f"  {name}: {got!r} error {err:.3e} bound {bound:.3e}")
            assert err <= bound, (k, name, got)
        if want.get("balanced"):
            rates = [v for n, v in point["summary"] if n.startswith("conditions_w/")]
            scale = max(abs(r) for r in rates)
            print(f"  balance {summary['balance_w']:.3e}, rates {rates}")
            assert abs(summary["balance_w"]) <= 1e-9 * scale and abs(sum(rates)) <= 1e-9 * scale, (k, rates)
    done = [p for p in points if p["status"] == "done"]
    if expect.get("mesh_keys") == "all_equal":
        assert len({p["mesh_key"] for p in done}) == 1, [p["mesh_key"] for p in done]
        assert len({(p["mesh"]["nodes"], p["mesh"]["tetrahedra"]) for p in done}) == 1
    elif expect.get("mesh_keys") == "all_differ":
        assert len({p["mesh_key"] for p in done}) == len(done), [p["mesh_key"] for p in done]
    if "linear_in" in expect:
        it = expect["linear_in"]
        first = dict(points[0]["summary"])[resolve(docs[0], it["name"])]
        for k, point in enumerate(points):
            got = dict(point["summary"])[resolve(docs[k], it["name"])]
            want = first * (point["value"] - it["offset"]) / (points[0]["value"] - it["offset"])
            err, bound = within(got, want, it["tol"])
            print(f"  linear {it['name']} at {point['value']}: {got!r} against {want!r}, error {err:.3e} "
                  f"bound {bound:.3e}")
            assert err <= bound, (k, got, want)
    if expect.get("summary_equals_run") or expect.get("refusal_equals_run"):
        for k, point in enumerate(points):
            reply = ordinary(docs[k], step["study"], step["h_mm"])
            if point["status"] == "done":
                assert reply.get("ok"), (k, reply.get("code"))
                rec = reply["record"]
                assert point["summary"] == [list(e) for e in R.record_summary(rec)], k
                assert same_doubles(point["summary"], R.record_summary(rec)), k
                assert point["mesh_key"] == rec["mesh_key"], k
                assert point["mesh"] == {"nodes": rec["mesh"]["nodes"], "tetrahedra": rec["mesh"]["tetrahedra"]}, k
            else:
                got = (point["code"], point.get("path"), point.get("params"))
                assert got == (reply.get("code"), reply.get("path"), reply.get("params") or None), (k, got, reply)
        print("  every point equals an ordinary run of its document")
    if "measured_points" in expect:
        m = record["measured"]
        assert len(m["points"]) == expect["measured_points"] == len(points)
        check_measured({k: v for k, v in m.items() if k != "points"}, "sweep")
        for k, entry in enumerate(m["points"]):
            check_measured(entry, f"point {k}")
        print(f"  measured {json.dumps(m)}")
        reader = node(READER % (static_module("workspace-cad-summary.mjs"),
                                static_module("workspace-cad-heat-record.mjs")), {"record": record})
        assert reader == {"read": True, "without": True}, reader


READER = """
const S = await import('%s'), H = await import('%s');
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {record} = JSON.parse(text);
const read = r => /^cad-sweep-v[12]$/.test(r.result) ? S.isCadSweepRecord(r)
  : /^cad-structural-v[12]$/.test(r.result) ? H.isCadStructuralRecord(r)
  : H.isCadHeatRecord(r) || H.isCadStudyRecord(r);
const {measured, ...rest} = record;
process.stdout.write(JSON.stringify({read: read(record), without: read(rest)}));
"""


def sweep_cancelled(model, step, results):
    full = results[step["of"]]
    doc = full["document"]
    if step["cancel"] == "after_first_point":
        view = job(doc, full["study"], full["settings"]["h_mm"], cancel=lambda v: v.get("point", 0) >= 1)
        assert view.get("status") == "done", view
        points = view["record"]["values"]["points"]
        n = next(k for k, p in enumerate(points) if p["status"] != "done")
        assert n >= 1 and all(p["status"] == "cancelled" and set(p) == {"value", "status"} for p in points[n:]), points
        for k in range(n):
            assert same_doubles(points[k], full["values"]["points"][k]), k
        assert [p["value"] for p in points] == [p["value"] for p in full["values"]["points"]]
        print(f"cancelled after the first point: {n} done points equal the full sweep's, "
              f"{len(points) - n} cancelled")
    else:
        view = job(doc, full["study"], full["settings"]["h_mm"], cancel=lambda v: True)
        print(f"cancelled at once: {json.dumps({k: v for k, v in view.items() if k != 'refused'})}")
        assert step["expect"] == {"refused": "CAD_RUN_CANCELLED", "record_saved": False}
        assert view.get("code") == "CAD_RUN_CANCELLED" and "record" not in view, view


STEPS = {"run": run_step, "compare": compare, "twins": twins, "estimate": estimate, "refused": refused,
         "sweep_refused": sweep_refused, "same_record": same_record, "memory_check": memory_check,
         "sweep": sweep, "sweep_cancelled": sweep_cancelled}
WITH_TMP = {"with_fixture": with_fixture, "export_msh": export_msh, "export_vtu": export_vtu, "export_csv": export_csv,
            "export_bundle": export_bundle, "export_refused": export_refused,
            "export_vtu_refused": export_vtu_refused, "export_csv_refused": export_csv_refused,
            "export_library": export_library, "export_oversize": export_oversize, "notices": notices}
EDITS = ("set_material", "edit_material", "edit_dimension", "set_condition", "add_study")


def run_steps(model, steps, results, tmp):
    for step in steps:
        if step["op"] in EDITS:
            getattr(model, step["op"])(step)
        elif step["op"] in WITH_TMP:
            WITH_TMP[step["op"]](model, step, results, tmp)
        else:
            STEPS[step["op"]](model, step, results)


def run_case(cid, tmp):
    case = CASES[cid]
    run_steps(Model(case["start"]), case["steps"], {}, tmp)


@pytest.mark.parametrize("cid", WIRED or [pytest.param(None, marks=pytest.mark.skip(reason="no case wired yet"))])
def test_case(native, cid, tmp_path):
    run_case(cid, tmp_path)
