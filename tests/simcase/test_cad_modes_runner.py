# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD natural frequency corpus (cad_modes_cases.json): each case, one ``test_case[<ID>]``,
run through Studio's study runs (simcase.studio.cad_study.run, contract version 17 sections 2 to 6) and
judged against the corpus's closed forms, Timoshenko's beam and the same-mesh scikit-fem solve
(cad_modes_reference.py) only. Nothing of galerkin.structural_modes3d is read for a reference.

A case's document is its fixture upgraded by Studio's reader to the current version (17), then given the
keys the corpus's steps set: materials, bodies, interfaces, conditions and studies. MO8's document imports
its STEP file through Studio's own add_import (the part runner's driver). Every value a case judges is printed,
so that a case that does not pass reports what it measured.

Tests need the CAD worker and the compiled mesher; without them they are skipped, and a skip is not a pass.
Cases the corpus lists as registered are run only with ``OPENPHYSICS_MODES_RUN_REGISTERED=1``.
"""
import base64
import contextlib
import copy
import hashlib
import itertools
import json
import math
import os
import sys
from pathlib import Path

import cad_worker
import numpy as np
import pytest

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
CORPUS = json.loads((HERE / "cad_modes_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RUN = sorted((cid for cid, c in CASES.items()
              if c["status"] == "wired" or os.environ.get("OPENPHYSICS_MODES_RUN_REGISTERED") == "1"),
             key=lambda cid: int(cid[2:]))
STUDY = "study99"
SWEEP = "study98"
AXES = "xyz"
SUPPORTS = ("fixed", "displacement", "symmetry")
ELASTIC = ("young_modulus", "poisson_ratio", "density")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@contextlib.contextmanager
def environment(values):
    saved = {k: os.environ.get(k) for k in values}
    try:
        for k, v in values.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        yield
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


# ---- the document ------------------------------------------------------------------------------

def step_document(name):
    """MO8's start: a blank document with every closed solid of the file imported by Studio's add_import."""
    import test_cad_part_runner as P
    from simcase.studio import cad_replay
    text = (HERE / "data" / "cad_step" / name).read_text(encoding="utf-8")
    listed = cad_replay.step_list(name, text)
    assert listed["ok"], listed
    blank = P.driver("read", doc={"format": "openphysics-cad", "version": 7, "name": "Modes", "unit": "mm",
                                  "next_id": 1, "files": [], "workplanes": [], "commands": [], "materials": [],
                                  "bodies": [], "interfaces": [], "conditions": []})["doc"]
    made = P.driver("add_import", doc=blank, name=name, text=text,
                    solids=[{"item": s["item"], "occurrence": s["occurrence"]} for s in listed["solids"] if s["closed"]])
    assert "doc" in made, made
    return made["doc"]


def current(doc):
    """A fixture as the current version: Studio's upgrade, then the keys of version 10 on, in their order."""
    from simcase.studio import cad_heat
    if doc.get("version", 0) <= 6:
        doc6, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(doc))
        assert refusal is None, refusal
        doc = cad_heat.upgrade_v6(doc6)
    else:
        doc = dict(copy.deepcopy(doc), version=17)
    tail = ("materials", "bodies", "interfaces", "conditions", "studies")
    out = {k: v for k, v in doc.items() if k not in tail}
    for k in tail:
        out[k] = copy.deepcopy(doc.get(k, []))
    return out


class Model:
    def __init__(self, start):
        self.start(start)

    def start(self, start):
        if start.startswith("step:"):
            self.doc = current(step_document(start[5:]))
        else:
            self.doc = current(copy.deepcopy(CORPUS["fixtures"][start]))
        self.added = []

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        # the grammar's order (version 11 section 4); thermal_conductivity is required of every material by the
        # grammar (version 10) and takes no part in a modes study, so the stage 6b corpora's 10 W/(m K) is given
        keys = ("thermal_conductivity", "density", "young_modulus", "poisson_ratio")
        given = dict({"thermal_conductivity": 10.0}, **{k: step[k] for k in ELASTIC if step.get(k) is not None})
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: given[k] for k in keys if k in given}))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def material_of(self, body):
        (mid,) = [b["material"] for b in self.doc["bodies"] if b["body"] == body]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        return mat

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))
        return cid

    def remove_condition(self, step):
        before = len(self.doc["conditions"])
        self.doc["conditions"] = [c for c in self.doc["conditions"] if not (
            c["kind"] == step["kind"] and sorted(c["faces"]) == sorted(step["faces"]))]
        assert len(self.doc["conditions"]) == before - 1, step

    def set_interface(self, step):
        self.doc["interfaces"] = [i for i in self.doc["interfaces"] if sorted(i["bodies"]) != sorted(step["bodies"])]
        if step["state"] != "bonded":
            self.doc["interfaces"].append({"bodies": list(step["bodies"]), "state": step["state"]})

    def condition_on(self, kind, faces):
        (c,) = [c for c in self.doc["conditions"] if c["kind"] == kind and sorted(c["faces"]) == sorted(faces)]
        return c["id"]

    def document(self, study):
        """The document with the added studies and, for a study object, that study as ``STUDY``."""
        doc = copy.deepcopy(self.doc)
        doc["studies"] = [copy.deepcopy(s) for s in self.added]
        if isinstance(study, dict):
            doc["studies"].append(dict(id=STUDY, name="Frequencies", **copy.deepcopy(study)))
            return doc, STUDY
        return doc, study

    def reply(self, study, h_mm):
        from simcase.studio import cad_study
        doc, sid = self.document(study)
        return cad_study.run(doc, sid, h_mm, None, jobs=Jobs()), doc, sid


def resolve_faces(model, faces):
    """A face named in words (MO8's "every planar face whose points all have the least z") as the replayed
    model's faces of that description."""
    if not any(" " in f for f in faces):
        return list(faces)
    from simcase.studio import cad_replay
    (words,) = faces
    assert words == "every planar face whose points all have the least z", words
    reply = cad_replay.replay(model.doc)
    assert reply.get("ok"), reply
    planes = [(f["centroid_mm"][2], f["reference"]) for body in reply["bodies"] for f in body["face_table"]
              if f.get("surface") == "plane"]
    least = min(z for z, _ in planes)
    lowest = [name for z, name in planes if abs(z - least) <= 1e-9]
    print(f"face '{words}': {lowest} at z = {least} mm")
    return lowest


# ---- the record -------------------------------------------------------------------------------

def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


class Record:
    def __init__(self, reply, doc):
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        self.record = record = reply["record"]
        self.doc = doc
        assert record["result"] == "cad-modes-v1", record["result"]
        v = record["values"]
        self.modes = v["modes"]
        self.f = [m["frequency_hz"] for m in self.modes]
        self.rounding = [m["relative_rounding"] for m in self.modes]
        self.mass = v["mass_kg"]
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.faces = {t: arr(x, "<u4", 3).astype(np.int64) for t, x in f["boundary_faces"].items()}

    def axis(self, i):
        return AXES[int(np.argmax(self.modes[i]["effective_mass_kg"]))]

    def show(self, label):
        print(f"{label}: f = {[float(x) for x in self.f]} Hz, axes {[self.axis(i) for i in range(len(self.f))]}, "
              f"mass {self.mass!r} kg, rounding max {max(self.rounding):.2e}, mesh_key {self.record.get('mesh_key')}")


def contract_checks(rec):
    """Section 4's checks, which a record that is written must meet."""
    assert all(math.isfinite(x) and x > 0 for x in rec.f) and rec.f == sorted(rec.f), rec.f
    assert all(m["relative_residual"] <= 1e-6 for m in rec.modes)
    for k in range(3):
        assert sum(m["effective_mass_kg"][k] for m in rec.modes) <= rec.mass * (1 + 1e-9)


def rel(a, b):
    return abs(a / b - 1)


# ---- the steps ---------------------------------------------------------------------------------

def run_step(model, step, results):
    reply, doc, sid = model.reply(step["study"], step["h_mm"])
    kind = next(s for s in doc["studies"] if s["id"] == sid)["kind"]
    if kind != "modes":
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
        print(f"{step['label']}: {kind} {reply['record']['result']}")
        results[step["label"]] = reply
        return
    rec = Record(reply, doc)
    rec.show(step["label"])
    contract_checks(rec)
    results[step["label"]] = rec
    results[step["label"] + ".step"] = (copy.deepcopy(model.doc), copy.deepcopy(model.added), step)
    check(model, rec, step["expect"], results)


def check(model, rec, e, results):
    if "modes" in e:
        for i, m in enumerate(e["modes"]):
            err = rel(rec.f[i], m["frequency_hz"]["value"])
            print(f"  mode {i + 1}: {rec.f[i]!r} Hz axis {rec.axis(i)} against {m['frequency_hz']['value']!r} "
                  f"({m['axis']}), error {err:.3e} gate {m['frequency_hz']['tol']['rel']}")
            assert rec.axis(i) == m["axis"] and err <= m["frequency_hz"]["tol"]["rel"]
    if "modes_by_rank" in e:
        for i, m in enumerate(e["modes_by_rank"]):
            err = rel(rec.f[i], m["frequency_hz"]["value"])
            print(f"  mode {i + 1}: {rec.f[i]!r} Hz against {m['frequency_hz']['value']!r}, error {err:.3e} "
                  f"gate {m['frequency_hz']['tol']['rel']}")
            assert err <= m["frequency_hz"]["tol"]["rel"]
    for p in e.get("pairs", []):
        a, b = (rec.f[k - 1] for k in p["modes"])
        print(f"  pair {p['modes']}: split {abs(b - a) / a:.3e} gate {p['split_rel_max']}")
        assert abs(b - a) / a <= p["split_rel_max"]
    if "reported" in e:
        print(f"  reported: Timoshenko {e['reported']['timoshenko_hz']}")
    for body, want in e.get("bodies", {}).items():
        got = rec.record["values"]["bodies"][body]["mass_kg"]
        print(f"  {body} mass {got!r} kg against {want['mass_kg']['value']!r}")
        assert rel(got, want["mass_kg"]["value"]) <= want["mass_kg"]["tol"]["rel"]
    if "mass_kg" in e:
        print(f"  mass {rec.mass!r} kg against {e['mass_kg']['value']!r}")
        assert rel(rec.mass, e["mass_kg"]["value"]) <= e["mass_kg"]["tol"]["rel"]
    if "each_in" in e:
        whole = results[e["each_in"]["label"]]
        for i, f in enumerate(rec.f):
            near = min(whole.f, key=lambda g, f=f: abs(g / f - 1))
            print(f"  half mode {i + 1}: {f!r} Hz, nearest whole {near!r} Hz, difference {rel(f, near):.3e} "
                  f"gate {e['each_in']['rel_max']}")
            assert rel(f, near) <= e["each_in"]["rel_max"]
    if "axes" in e:
        assert [rec.axis(i) for i in range(len(e["axes"]))] == e["axes"]
    for i, share in enumerate(e.get("effective_mass_share", [])):
        got = rec.modes[i]["effective_mass_kg"][AXES.index(share["axis"])] / rec.mass
        print(f"  mode {i + 1} share along {share['axis']}: {got!r} against {share['value']!r}, error "
              f"{rel(got, share['value']):.3e} gate {share['tol']['rel']}")
        assert rel(got, share["value"]) <= share["tol"]["rel"]
    if "effective_mass_other_axes_max_kg" in e:
        axis = AXES.index(e["effective_mass_share"][0]["axis"])
        other = max(m["effective_mass_kg"][k] for m in rec.modes for k in range(3) if k != axis)
        print(f"  largest effective mass along the other axes: {other:.3e} kg, gate "
              f"{e['effective_mass_other_axes_max_kg']:.3e} kg")
        assert other <= e["effective_mass_other_axes_max_kg"]
    if e.get("sum_at_most_mass"):
        sums = [sum(m["effective_mass_kg"][k] for m in rec.modes) for k in range(3)]
        print(f"  sums of effective masses {sums} kg, mass {rec.mass!r} kg")
        assert all(s <= rec.mass * (1 + 1e-9) for s in sums)
    if "unused_loads" in e:
        got = rec.record["values"].get("unused_loads")
        want = None if e["unused_loads"] is None else [c["id"] for c in model.doc["conditions"]
                                                      if c["kind"] == "pressure"]
        print(f"  unused_loads {got} against {want}")
        assert got == want
    if "frequencies_equal" in e:
        other = results[e["frequencies_equal"]["label"]]
        print(f"  frequencies equal to {e['frequencies_equal']['label']}'s: {rec.f == other.f}")
        assert rec.f == other.f and [m["frequency_hz"].hex() for m in rec.modes] == \
            [m["frequency_hz"].hex() for m in other.modes]
    if "mesh_key_equal" in e:
        assert rec.record["mesh_key"] == results[e["mesh_key_equal"]["label"]].record["mesh_key"]
    if "warning_code" in e:
        codes = [w["code"] for w in rec.record["values"].get("warnings", [])]
        print(f"  warnings {codes}")
        assert e["warning_code"] in codes
    if "first_frequency_above_hz" in e:
        print(f"  first frequency {rec.f[0]!r} Hz, beam {e['first_frequency_above_hz']!r} Hz")
        assert rec.f[0] > e["first_frequency_above_hz"]


def converge(model, step, results):
    recs = []
    for h in step["h_mm"]:
        reply, doc, _ = model.reply(step["study"], h)
        rec = Record(reply, doc)
        contract_checks(rec)
        rec.show(f"order {step['study']['element_order']} h {h}")
        recs.append(rec)
        print(f"  mass {rec.mass!r} kg")
        assert rel(rec.mass, step["expect_mass_kg"]["value"]) <= step["expect_mass_kg"]["tol"]["rel"]
    ref = step["reference_hz"]
    errors = [[rel(r.f[k], ref[k]) for k in range(len(ref))] for r in recs]
    for h, e in zip(step["h_mm"], errors):
        print(f"  h {h}: {len(recs[step['h_mm'].index(h)].tets)} tetrahedra, errors {[f'{x:.3e}' for x in e]}")
    if step.get("error_falls_at_every_size"):
        for k in range(len(ref)):
            falls = all(a[k] > b[k] for a, b in itertools.pairwise(errors))
            print(f"  mode {k + 1}: error falls at every size: {falls}")
            assert falls, (k + 1, [e[k] for e in errors])
    if "finest_error_rel_max" in step:
        assert max(errors[-1]) <= step["finest_error_rel_max"], errors[-1]
    if step.get("order_on", {}).get("mesh") == "even_divisions":
        levels = even_divisions(recs[step["h_mm"].index(step["order_on"]["of_h_mm"])], step)
        (_, f1, rd1), (_, f2, rd2) = levels[-2:]
        e1, e2 = ([rel(f[k], ref[k]) for k in range(len(ref))] for f in (f1, f2))
        rounding1, rounding2, ratio = rd1, rd2, 2.0
    else:
        (h1, h2), (r1, r2), (e1, e2) = step["h_mm"][-2:], recs[-2:], errors[-2:]
        rounding1, rounding2, ratio = r1.rounding, r2.rounding, h1 / h2
    floor = step["rounding_floor"]
    for n in step["order_on_modes"]:
        k = n - 1
        above = e1[k] > floor["factor"] * rounding1[k] and e2[k] > floor["factor"] * rounding2[k]
        order = math.log(e1[k] / e2[k]) / math.log(ratio) if e2[k] > 0 else math.inf
        print(f"  mode {n}: order {order:.3f} (gate {step['order_min']}), errors above {floor['factor']} x rounding: "
              f"{above} ({rounding1[k]:.2e}, {rounding2[k]:.2e})")
        if n in floor["must_hold_on_modes"]:
            assert above, (n, e1[k], e2[k])
        if above:
            assert order >= step["order_min"], (n, order)


def even_divisions(rec, step):
    """MO1's order mesh: the run's mesh and that mesh split ``divisions`` times, each tetrahedron into eight
    (scikit-fem's MeshTet.refined), each level solved by simcase.solve_structural_modes3d at the study's order.
    The bar is a box, so the supports are chosen on its planes: the sides held by symmetry in their normal
    component, the start (and, held-held, the end) in all three; at order 2 an edge midpoint lies on a plane
    exactly when its edge does. Returns [(tetrahedra, frequencies, relative_rounding)] per level."""
    from crosscheck import require_tool
    require_tool("scikit-fem")
    from simcase import mesh3d_from_mesher, quadratic_mesh3d, solve_structural_modes3d
    from skfem import MeshTet
    mat = rec.doc["materials"][0]
    order, count = step["study"]["element_order"], step["study"]["count"]
    mesh = MeshTet(np.ascontiguousarray(rec.nodes.T), np.ascontiguousarray(rec.tets.T))
    out = []
    for level in range(step["order_on"]["divisions"] + 1):
        if level:
            mesh = mesh.refined()
        linear = mesh3d_from_mesher({
            "nodes": np.ascontiguousarray(mesh.p.T), "tetrahedra": np.ascontiguousarray(mesh.t.T),
            "regions": np.zeros(mesh.t.shape[1], np.int64), "region_names": ["body3"], "boundary_faces": {}})
        target = quadratic_mesh3d(linear) if order == 2 else linear
        nodes = np.asarray(target.nodes, dtype=float)
        lo, hi = nodes.min(axis=0), nodes.max(axis=0)
        held = set()
        for axis in (0, 1):
            for value in (lo[axis], hi[axis]):
                held |= {(int(n), axis) for n in np.flatnonzero(abs(nodes[:, axis] - value) < 1e-9)}
        for value in [lo[2]] + ([hi[2]] if step["ends"] == "held-held" else []):
            held |= {(int(n), c) for n in np.flatnonzero(abs(nodes[:, 2] - value) < 1e-9) for c in range(3)}
        solution, _, warnings = solve_structural_modes3d(target, sorted(held), mat["young_modulus"],
                                                         mat["poisson_ratio"], mat["density"], count)
        f = [float(x) for x in solution.frequency]
        rounding = [float(x) for x in solution.relative_rounding_estimate]
        print(f"  even division {level}: {mesh.t.shape[1]} tetrahedra, f = {f} Hz, errors "
              f"{[f'{rel(a, b):.3e}' for a, b in zip(f, step['reference_hz'])]}, rounding max {max(rounding):.2e}, "
              f"warnings {[w['code'] for w in warnings]}")
        out.append((mesh.t.shape[1], f, rounding))
    return out


def repeat(model, step, results):
    doc, added, first = results[step["label"] + ".step"]
    again = Model.__new__(Model)
    again.doc, again.added = copy.deepcopy(doc), copy.deepcopy(added)
    reply, d, _ = again.reply(first["study"], first["h_mm"])
    rec = Record(reply, d)
    rec.show(f"{step['label']} again")
    same = [m["frequency_hz"].hex() for m in rec.modes] == [m["frequency_hz"].hex() for m in results[step["label"]].modes]
    print(f"  bit for bit: {same}")
    assert same


def held_faces(rec):
    """The boundary triangles of the record's fixed faces (MO8 holds one face)."""
    faces = [f for c in rec.doc["conditions"] if c["kind"] == "fixed" for f in c["faces"]]
    return np.concatenate([rec.faces[f] for f in faces])


def same_mesh_reference(model, step, results):
    from crosscheck import require_tool
    require_tool("scikit-fem")
    import cad_modes_reference as REF
    rec = results[step["label"]]
    e = step["expect"]
    try:
        tris = held_faces(rec)
        assert len(rec.nodes) and len(rec.tets) and len(tris)
    except (KeyError, ValueError, AssertionError) as exc:
        pytest.fail(f"not compared: the record's mesh cannot be read whole ({exc!r})")
    digest = hashlib.sha256(np.ascontiguousarray(rec.nodes, "<f8").tobytes()
                            + np.ascontiguousarray(rec.tets, "<i8").tobytes()).hexdigest()
    mat = model.material_of(rec.doc["bodies"][0]["body"])
    modes, mass = REF.same_mesh_modes(rec.nodes, rec.tets, mat["young_modulus"], mat["poisson_ratio"],
                                      mat["density"], [(tris, (0, 1, 2))], e["count"])
    print(f"  mesh sha256 {digest}, {len(rec.nodes)} nodes, {len(rec.tets)} tetrahedra; reference mass {mass!r} kg, "
          f"record {rec.mass!r} kg")
    worst = 0.0
    for i, (m, f) in enumerate(zip(modes, rec.f)):
        err = rel(f, m["frequency_hz"])
        worst = max(worst, err)
        print(f"  mode {i + 1}: record {f!r} Hz, scikit-fem {m['frequency_hz']!r} Hz, difference {err:.3e}")
    assert worst <= e["frequency_rel_max"], worst


def phrase_params(model, item, reply, sid):
    """The params an item writes as phrases, computed as the phrase says."""
    want = copy.deepcopy(item["params"])
    got = reply.get("params") or {}
    for k, v in list(want.items()):
        if v == "material_of:body3":
            want[k] = model.material_of("body3")["id"]
        elif v == "the modes study's ID":
            want[k] = sid
        elif isinstance(v, str) and v.startswith("> "):
            assert got.get(k) is not None and got[k] > float(v[2:]), (k, got.get(k))
            want[k] = got[k]
        elif isinstance(v, str) and v.startswith("3 x "):
            want[k] = free_components(model, item)
        elif isinstance(v, str) and v.startswith("120 x "):
            assert got[k] % 120 == 0 and got[k] > want["limit"], got
            print(f"  values {got[k]} = 120 x {got[k] // 120} nodes")
            want[k] = got[k]
    return want


def free_components(model, item):
    """3 x the nodes of the run's mesh not on the held face, from a structural run of the same document and size."""
    from simcase.studio import cad_study
    doc, _ = model.document({"kind": "structural"})
    reply = cad_study.run(doc, STUDY, item["h_mm"], None, jobs=Jobs())
    assert reply.get("ok"), reply
    f = reply["record"]["field"]
    nodes = arr(f["nodes_m"], "<f8", 3)
    held = set()
    for c in doc["conditions"]:
        if c["kind"] in SUPPORTS:
            for face in c["faces"]:
                held |= set(arr(f["boundary_faces"][face], "<u4").tolist())
    return 3 * (len(nodes) - len(held))


def refused(model, step, results):
    item = step
    m = copy.deepcopy(model)
    if "start" in item:
        m.start(item["start"])
        m.set_material(dict(body="body3", **CORPUS["materials"]["steel"]))
    if "material" in item:
        mat = m.material_of("body3")
        order = ("id", "name", "thermal_conductivity", "density", "young_modulus", "poisson_ratio")
        for k, v in item["material"].items():
            if v is None:
                mat.pop(k, None)
            else:
                mat[k] = v
        edited = {k: mat[k] for k in order if k in mat}
        mat.clear()
        mat.update(edited)
    if "supports" in item:
        m.doc["conditions"] = [c for c in m.doc["conditions"] if c["kind"] not in SUPPORTS]
        for s in item["supports"]:
            m.set_condition(dict(op="set_condition", **s))
    if "document_version" in item:
        m.doc["version"] = item["document_version"]
    with environment(item.get("env", {})):
        reply, _, sid = m.reply(item["study"], item.get("h_mm", 2.5))
    print(f"refused ({item['why']}): {reply.get('code')} path {reply.get('path')} params {json.dumps(reply.get('params'))}")
    assert not reply.get("ok") and reply.get("code") == item["code"], reply
    if "path" in item:
        assert reply.get("path") == item["path"]
    if "params" in item:
        want = phrase_params(m, item, reply, sid)
        got = reply.get("params")
        if "free" in want:
            assert [{k: v for k, v in x.items() if k != "point_mm"} for x in got["free"]] == \
                [{k: v for k, v in x.items() if k != "point_mm"} for x in want["free"]]
            for g, w in zip(got["free"], want["free"]):
                if "point_mm" in w:
                    assert np.allclose(g["point_mm"], w["point_mm"], rtol=0, atol=1e-6), (g, w)
            got = {k: v for k, v in got.items() if k != "free"}
            want = {k: v for k, v in want.items() if k != "free"}
        assert got == want, (got, want)


def client():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def job(doc, study, h_mm):
    import time
    c = client()
    started = c.post("/api/model3d/cad/runs", json={"doc": doc, "h_mm": h_mm, "study": study}).json()
    assert started.get("ok"), started
    while True:
        view = c.get(f"/api/model3d/cad/runs/{started['run']}").json()
        if view.get("status") != "running":
            return view
        time.sleep(0.05)


def sweep(model, step, results):
    from simcase.studio import cad_sweep
    doc, _ = model.document(step["study"])
    doc["studies"].append({"id": SWEEP, "name": "Sweep", "kind": "sweep", "study": step["study"],
                           "parameter": copy.deepcopy(step["parameter"]), "values": list(step["values"])})
    view = job(doc, SWEEP, step["h_mm"])
    assert view.get("status") == "done", {k: view.get(k) for k in ("status", "code", "path", "params", "refused")}
    points = view["record"]["values"]["points"]
    e = step["expect"]
    for k, point in enumerate(points):
        assert point["status"] == "done", point
        summary = dict(point["summary"])
        names = [n for n, _ in point["summary"]]
        assert names == e["summary_columns"], names
        single = cad_sweep.sweep_point(doc, next(s for s in doc["studies"] if s["id"] == SWEEP), k)
        from simcase.studio import cad_study
        reply = cad_study.run(single, step["study"], step["h_mm"], None, jobs=Jobs())
        rec = Record(reply, single)
        same = [summary[f"mode_{i + 1}_hz"].hex() for i in range(len(rec.f))] == [x.hex() for x in rec.f]
        print(f"point {k} (depth {point['value']}): sweep {[summary[f'mode_{i + 1}_hz'] for i in range(len(rec.f))]}, "
              f"single {rec.f}, bit for bit {same}")
        assert same


def add_study(model, step):
    study = copy.deepcopy(step["study"])
    model.added.append(dict(id=study.pop("id"), name=study.pop("name", "Study"), **study))


def run_case(cid):
    case = CASES[cid]
    model = Model(case["start"])
    results = {}
    for step in case["steps"]:
        op = step["op"]
        if op == "set_material":
            model.set_material(step)
        elif op == "set_condition":
            model.set_condition(dict(step, faces=resolve_faces(model, step["faces"])))
        elif op == "remove_condition":
            model.remove_condition(step)
        elif op == "set_interface":
            model.set_interface(step)
        elif op == "start":
            model.start(step["fixture"])
        elif op == "add_study":
            add_study(model, step)
        elif op == "run":
            run_step(model, step, results)
        elif op == "converge_modes":
            converge(model, step, results)
        elif op == "repeat":
            repeat(model, step, results)
        elif op == "same_mesh_reference":
            same_mesh_reference(model, step, results)
        elif op == "refused":
            refused(model, step, results)
        elif op == "sweep":
            sweep(model, step, results)
        else:
            raise AssertionError(op)


@pytest.mark.parametrize("cid", RUN)
def test_case(native, cid):
    run_case(cid)
