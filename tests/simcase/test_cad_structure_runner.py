# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 6b corpus (cad_structure_cases.json): each wired case, one ``test_case[<ID>]``,
run through Studio's study runs (simcase.studio.cad_study.run, contract version 11 sections 9 and 10) and
judged against the corpus's closed forms (cad_structure_oracle.py), converged targets and bounds, and the
independent solver (cad_structure_reference.py) only.

A case's document is its fixture upgraded to version 6 by Studio's reader of steady heat (cad_heat), then
given the version 11 keys the corpus's steps set: materials, bodies, interfaces, conditions and the studies
of one run. Every run's record is also held to section 10's own relations (force balance, work, reactions
and loads naming the document's supports and loads).

Tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, and a skip is
not a pass. Registered cases are not run.
"""
import base64
import copy
import json
import math
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_structure_reference as R  # noqa: E402
from cad_structure_oracle import evaluate  # noqa: E402

CORPUS = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items() if c["status"] == "wired")
STUDY = "study99"
SUPPORTS = ("fixed", "displacement", "symmetry")
LOADS = ("pressure", "force")
STRUCTURAL = SUPPORTS + LOADS
ELASTIC = ("young_modulus", "poisson_ratio", "thermal_expansion")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


# ---- the document ------------------------------------------------------------------------------

class Model:
    """The case's version 11 document, built step by step."""

    def __init__(self, case):
        from simcase.studio import cad_heat
        doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(CORPUS["fixtures"][case["start"]]))
        assert refusal is None, refusal
        self.doc = dict(doc, version=11, materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
        self.start = case["start"]

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        keys = ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity") + ELASTIC
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: step[k] for k in keys if k in step}))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append(dict(body=step["body"], material=mid))

    def edit_material(self, step):
        (mid,) = [b["material"] for b in self.doc["bodies"] if b["body"] == step["body"]]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        mat.update({k: v for k, v in step.items() if k not in ("op", "body")})

    def material_of(self, body):
        (mid,) = [b["material"] for b in self.doc["bodies"] if b["body"] == body]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        return mat

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        entry = dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]), unresolved=[])
        self.doc["conditions"].append(entry)

    def set_interface(self, step):
        """Touching bodies are bonded unless an interface entry records them separated (version 6 section 7)."""
        self.doc["interfaces"] = [i for i in self.doc["interfaces"] if sorted(i["bodies"]) != sorted(step["bodies"])]
        if step["state"] != "bonded":
            self.doc["interfaces"].append(dict(bodies=list(step["bodies"]), state=step["state"]))

    def condition_on(self, faces):
        (c,) = [c for c in self.doc["conditions"] if sorted(c["faces"]) == sorted(faces)
                and c["kind"] in STRUCTURAL]
        return c["id"]

    def document(self, study, also=()):
        doc = copy.deepcopy(self.doc)
        doc["studies"] = [copy.deepcopy(s) | {"name": s.get("name", s["id"])} for s in also]
        doc["studies"].append(dict(id=STUDY, name="Study", **copy.deepcopy(study)))
        return doc

    def reply(self, study, h_mm, also=()):
        from simcase.studio import cad_study
        doc = self.document(study, also)
        return cad_study.run(doc, STUDY, h_mm, None, jobs=Jobs()), doc

    def run(self, study, h_mm, also=()):
        reply, doc = self.reply(study, h_mm, also)
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
        rec = Record(reply["record"], doc)
        contract_relations(self, rec)
        return rec


def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


class Record:
    def __init__(self, record, doc):
        self.record, self.doc = record, doc
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = arr(f["regions"], "<u4")
        self.names = f["region_names"]
        self.faces = {t: arr(v, "<u4", 3).astype(np.int64) for t, v in f["boundary_faces"].items()}
        self.u = arr(f["displacement_m"], "<f8", 3)
        self.von_mises = arr(f["von_mises_pa"], "<f8")
        self.principal = arr(f["principal_stress_pa"], "<f8", 3)
        self.temperature = arr(f["temperature_k"], "<f8") if "temperature_k" in f else None
        kind = doc["studies"][-1]["kind"]
        values = record["values"]
        self.structure = values["structure"] if kind == "thermo_structural" else values
        self.heat = values.get("heat") if kind == "thermo_structural" else None

    def tris(self, faces):
        return np.concatenate([self.faces[f] for f in faces])

    def face_nodes(self, faces):
        return np.unique(self.tris(faces))

    def area(self, tris):
        p = self.nodes[tris]
        return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)

    def face_mean(self, faces):
        tris = self.tris(faces)
        a = self.area(tris)
        return (self.u[tris].mean(axis=1) * a[:, None]).sum(axis=0) / a.sum()

    def volume_m3(self, body):
        return self.record["mesh"]["bodies"][body]["volume_mm3"] * 1e-9


def contract_relations(model, rec):
    """Contract version 11 section 10: the record's own relations, on every run."""
    s = rec.structure
    supports = [c["id"] for c in model.doc["conditions"] if c["kind"] in SUPPORTS]
    loads = [c["id"] for c in model.doc["conditions"] if c["kind"] in LOADS]
    assert sorted(s["reactions_n"]) == sorted(supports) and sorted(s["loads_n"]) == sorted(loads)
    total = np.sum([*s["reactions_n"].values(), *s["loads_n"].values()], axis=0) if supports or loads else np.zeros(3)
    assert np.allclose(total, s["force_balance_n"], rtol=0, atol=1e-9 * max(1.0, float(np.abs(total).max())))
    force_scale = sum(np.abs(v).sum() for v in [*s["reactions_n"].values(), *s["loads_n"].values()])
    force_scale += s.get("thermal_force_n", 0.0)
    assert np.max(np.abs(s["force_balance_n"])) <= 1e-9 * force_scale + 1e-300, (s["force_balance_n"], force_scale)
    work_scale = max(abs(s["stress_work_j"]), abs(s["load_work_j"]), s.get("thermal_work_j", 0.0))
    assert abs(s["stress_work_j"] - s["load_work_j"]) <= 1e-9 * work_scale, (s["stress_work_j"], s["load_work_j"])
    if "thermal_work_j" not in s:
        energy = sum(b["strain_energy_j"] for b in s["bodies"].values())
        assert abs(2 * energy - s["stress_work_j"]) <= 1e-9 * abs(s["stress_work_j"])


# ---- quantities ------------------------------------------------------------------------------------

def radial(rec, nodes):
    p = rec.nodes[nodes]
    r = np.hypot(p[:, 0], p[:, 2])
    return (rec.u[nodes, 0] * p[:, 0] + rec.u[nodes, 2] * p[:, 2]) / r, r


def measure(model, rec, it):
    """The run's value of a scalar corpus quantity (for converge steps), in the corpus's units."""
    q = it["quantity"]
    if q == "face_mean_displacement_mm":
        return float(rec.face_mean(it["faces"])["xyz".index(it["axis"])] * 1e3)
    if q == "radial_displacement_mean_mm":
        ur, _ = radial(rec, rec.face_nodes(it["faces"]))
        return float(ur.mean() * 1e3)
    if q == "radial_displacement_max_error_mm":
        ur, r = radial(rec, np.arange(len(rec.nodes)))
        want = np.array([evaluate(it["formula"], dict(it["params"], r=x)) for x in r])
        return float(np.max(np.abs(ur - want)) * 1e3)
    raise KeyError(q)


def within(got, want, tol, scale=None):
    got = np.asarray(got, dtype=float)
    want = np.asarray(want, dtype=float)
    err = float(np.max(np.abs(got - want)))
    if "abs" in tol:
        return err, tol["abs"]
    if "rel_of_max" in tol:
        return err, tol["rel_of_max"] * scale
    return err, tol["rel"] * float(np.max(np.abs(want)))


def check_item(model, rec, it, results):
    q = it["quantity"]
    if q == "record_history":
        before = results[it["label"]]
        got = history(before.record["document"], rec.doc)
        print(f"{q}: {got}")
        assert got == it["value"], q
        return
    if q == "mesh_key_equals":
        got = rec.record["mesh_key"] == results[it["label"]].record["mesh_key"]
        print(f"{q}: {got}")
        assert got == it["value"], q
        return
    if q == "load_time_s":
        got = rec.structure["load_time_s"]
        print(f"{q}: {got}")
        assert (got is None) if it["value"] is None else abs(got - it["value"]) <= it["tol"]["abs"], (q, got)
        return
    s = rec.structure
    scale = None
    if q == "displacement_nodal_max_error_mm":
        want = np.array([[evaluate(it["profile"], dict(it["params"], x=x, y=y, z=z, axis=a)) for a in "xyz"]
                         for x, y, z in rec.nodes])
        got, scale = rec.u, float(np.max(np.abs(rec.u)))
    elif q == "face_mean_displacement_mm":
        got, want = measure(model, rec, it), it["value"]
    elif q == "principal_stress_pa":
        got, want = rec.principal, np.broadcast_to(np.asarray(it["value"], float), rec.principal.shape)
    elif q == "von_mises_pa":
        got, want = rec.von_mises, np.full(len(rec.von_mises), it["value"])
        if not it["value"]:
            want = np.zeros(len(rec.von_mises))
    elif q == "reactions_n":
        got, want = s["reactions_n"][model.condition_on(it["condition_on"])], it["value"]
    elif q == "loads_n":
        got, want = s["loads_n"][model.condition_on(it["condition_on"])], it["value"]
    elif q == "load_work_j":
        got, want = s["load_work_j"], it["value"]
    elif q == "strain_energy_j":
        got, want = sum(b["strain_energy_j"] for b in s["bodies"].values()), it["value"]
    elif q == "overlap_mm":
        got, want = s["overlaps"][it["tag"]]["max_overlap_mm"], it["value"]
    elif q == "slab_identity_rel":
        p = it["params"]
        mat = model.material_of("body3")
        rho_c = mat["density"] * mat["specific_heat"]
        assert math.isclose(rho_c, p["rho_c"], rel_tol=1e-12)
        heat = rec.heat
        stored = heat["bodies"]["body3"]["stored_j"][-1]
        t0 = [st for st in rec.doc["studies"] if st["id"] == rec.doc["studies"][-1]["heat"]][0]["initial_kelvin"]
        q_h = stored - rho_c * t0 * rec.volume_m3("body3")
        want = evaluate("slab_end_displacement", dict(p, Q=q_h))
        got = float(rec.face_mean(it["faces"])[2])
    else:
        raise KeyError(q)
    err, bound = within(got, want, it["tol"], scale)
    print(f"{q}: error {err:.4e} bound {bound:.4e}")
    assert err <= bound, (q, err, bound)


def history(recorded, current):
    """Contract version 10 section 10 (version 11 the same): a record is history when its document, with
    what the study does not read removed (names), differs from the current one."""
    def strip(doc):
        d = copy.deepcopy(doc)
        d.pop("name", None)
        for m in d.get("materials", []):
            m.pop("name", None)
        for st in d.get("studies", []):
            st.pop("name", None)
        return d
    return strip(recorded) != strip(current)


# ---- steps -----------------------------------------------------------------------------------------

def run_step(model, step, results):
    rec = model.run(step["study"], step["h_mm"], step.get("also_studies", ()))
    for it in step["expect"]:
        check_item(model, rec, it, results)
    if "label" in step:
        results[step["label"]] = rec
    results["_last"] = rec


def converge(model, step, results):
    values = [measure(model, model.run(step["study"], h), step["quantity"]) for h in step["h_mm"]]
    if "target" in step:
        scale = abs(step["target"])
        errors = [abs(v - step["target"]) / scale for v in values]
    else:
        scale = abs(step["relative_to"])
        errors = [abs(v) / scale for v in values]
    if step["order_from"] == "error":
        order = math.log2(errors[-2] / errors[-1])
    else:
        order = math.log2(abs(values[-3] - values[-2]) / abs(values[-2] - values[-1]))
    print(f"{step['quantity']['quantity']}: values {', '.join(f'{v:.7g}' for v in values)}, errors "
          f"{', '.join(f'{100 * e:.3f}%' for e in errors)}, order {order:.3f} (min {step['order_min']}), "
          f"finest {100 * errors[-1]:.3f}% bound {100 * step['finest_error_rel_max']:.3f}%")
    assert errors[0] > errors[1] > errors[2], errors
    assert order >= step["order_min"], order
    assert errors[-1] <= step["finest_error_rel_max"], (errors[-1], step["finest_error_rel_max"])


def refused(model, step, results):
    reply, _ = model.reply(step["study"], step["h_mm"])
    want = copy.deepcopy(step["params"])
    if want.get("material", "").startswith("<"):
        want["material"] = model.material_of(want["body"])["id"]
    got = reply.get("params")
    print(f"refused: {reply.get('code')} {json.dumps(got)}")
    assert not reply.get("ok") and reply.get("code") == step["code"], reply
    if "free" in want:
        assert [{k: v for k, v in m.items() if k != "point_mm"} for m in got["free"]] == \
            [{k: v for k, v in m.items() if k != "point_mm"} for m in want["free"]]
        for g, w in zip(got["free"], want["free"]):
            if "point_mm" in w:
                assert np.allclose(g["point_mm"], w["point_mm"], rtol=0, atol=1e-6), (g, w)
        got = {k: v for k, v in got.items() if k != "free"}
        want = {k: v for k, v in want.items() if k != "free"}
    assert got == want, (got, want)


def outward_tractions(rec, tris, pa):
    """-pa n per boundary triangle, n pointing out of the tetrahedron it bounds."""
    key = {tuple(sorted(t)): i for i, t in enumerate(map(tuple, tris))}
    p = rec.nodes[tris]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    sign = np.zeros(len(tris))
    for t in rec.tets:
        for drop in range(4):
            i = key.get(tuple(sorted(np.delete(t, drop))))
            if i is not None:
                sign[i] = 1.0 if np.dot(n[i], p[i].mean(axis=0) - rec.nodes[t[drop]]) > 0 else -1.0
    assert np.all(sign != 0)
    return [(tris[i:i + 1], -pa * sign[i] * n[i]) for i in range(len(tris))]


def same_mesh_reference(model, step, results):
    """IV2: each named case's run solved again on the record's own mesh by the independent solver."""
    tol = step["tol"]
    for r in step["runs"]:
        case = CASES[r["as"]]
        m = Model(case)
        study, also = None, ()
        for s in case["steps"]:
            if s["op"] in ("set_material", "set_condition", "set_interface"):
                getattr(m, s["op"])(s)
            elif s["op"] in ("run", "converge"):
                study, also = s["study"], s.get("also_studies", ())
        rec = m.run(study, r["h_mm"], also)
        names = rec.names
        mats = [m.material_of(names[g]) for g in rec.regions]
        young = np.array([x["young_modulus"] for x in mats])
        poisson = np.array([x["poisson_ratio"] for x in mats])
        face_supports, tractions = [], []
        for c in m.doc["conditions"]:
            if c["kind"] not in STRUCTURAL:
                continue
            tris = rec.tris(c["faces"])
            if c["kind"] == "fixed":
                face_supports.append((tris, {0: 0.0, 1: 0.0, 2: 0.0}))
            elif c["kind"] == "displacement":
                face_supports.append((tris, {i: c[k] * 1e-3 for i, k in enumerate(("dx", "dy", "dz")) if k in c}))
            elif c["kind"] == "symmetry":
                axis = int(np.argmin(np.ptp(rec.nodes[np.unique(tris)], axis=0)))
                face_supports.append((tris, {axis: 0.0}))
            elif c["kind"] == "force":
                tractions.append((tris, np.array([c["fx"], c["fy"], c["fz"]]) / rec.area(tris).sum()))
            else:
                tractions.extend(outward_tractions(rec, tris, c["pa"]))
        kw = {}
        if study["kind"] == "thermo_structural":
            kw = dict(expansion=np.array([x["thermal_expansion"] for x in mats]),
                      delta_t=rec.temperature[rec.tets].mean(axis=1) - study["reference_kelvin"])
        ref = R.solve(rec.nodes, rec.tets, young, poisson, {}, tractions, face_supports=face_supports, **kw)
        du = float(np.max(np.abs(rec.u - ref["u"])))
        dvm = float(np.max(np.abs(rec.von_mises - R.von_mises(ref["stress"]))))
        umax, vmax = float(np.max(np.abs(ref["u"]))), float(np.max(R.von_mises(ref["stress"])))
        print(f"IV2 {r['as']} h {r['h_mm']}: displacement {du / umax:.3e} of the largest, von Mises "
              f"{dvm / vmax:.3e} of the largest")
        assert du <= tol["displacement_rel_of_max"] * umax and dvm <= tol["von_mises_rel_of_max"] * vmax


RUNS = {"run": run_step, "converge": converge, "refused": refused, "same_mesh_reference": same_mesh_reference}


def run_case(cid):
    case = CASES[cid]
    model, results = Model(case), {}
    for step in case["steps"]:
        if step["op"] in ("set_material", "edit_material", "set_condition", "set_interface"):
            getattr(model, step["op"])(step)
        else:
            RUNS[step["op"]](model, step, results)


@pytest.mark.parametrize("cid", WIRED or [pytest.param(None, marks=pytest.mark.skip(reason="no case wired yet"))])
def test_case(native, cid):
    run_case(cid)
