# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the buckling corpus (cad_buckling_cases.json): each case, one ``test_case[<ID>]``, run through Studio's
study runs (simcase.studio.cad_study.run) and judged against closed forms, the one-dimensional column and the
independent solve on the record's own mesh (cad_buckling_reference.py), with the gates the corpus states.

Every value a case judges is printed, so a case that does not pass reports what it measured. Tests need the CAD worker
and the compiled mesher; without them they are skipped, and a skip is not a pass. Cases the corpus lists as registered
are run only with ``OPENPHYSICS_BUCKLING_RUN_REGISTERED=1``."""
import copy
import json
import math
import os
import sys
from pathlib import Path

import cad_worker
import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_buckling_reference as R
from test_cad_listed_split_runner import Jobs, arr, current

CORPUS = json.loads((HERE / "cad_buckling_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RUN = sorted((cid for cid, c in CASES.items()
              if c["status"] == "wired" or os.environ.get("OPENPHYSICS_BUCKLING_RUN_REGISTERED") == "1"),
             key=lambda cid: int(cid[2:]))
STUDY = "study99"


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


class Model:
    def __init__(self):
        self.doc = None

    def start(self, fixture):
        self.doc = current(copy.deepcopy(CORPUS["fixtures"][fixture]))

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        keys = ("thermal_conductivity", "density", "young_modulus", "poisson_ratio")
        given = dict({"thermal_conductivity": 10.0}, **{k: step[k] for k in keys[1:]})
        extra = {k: step[k] for k in ("yield_strength",) if k in step}
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: given[k] for k in keys}, **extra))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def set_yield(self, step):
        mid = next(b["material"] for b in self.doc["bodies"] if b["body"] == step["body"])
        mat = next(m for m in self.doc["materials"] if m["id"] == mid)
        mat["yield_strength"] = step["yield_strength"]

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def set_interface(self, step):
        self.doc["interfaces"] = [i for i in self.doc["interfaces"] if sorted(i["bodies"]) != sorted(step["bodies"])]
        if step["state"] != "bonded":
            self.doc["interfaces"].append({"bodies": list(step["bodies"]), "state": step["state"]})

    def material_of(self, body):
        mid = next(b["material"] for b in self.doc["bodies"] if b["body"] == body)
        return next(m for m in self.doc["materials"] if m["id"] == mid)

    def reply(self, study, h_mm):
        from simcase.studio import cad_study
        doc = copy.deepcopy(self.doc)
        doc["studies"] = [dict(id=STUDY, name="Study", **copy.deepcopy(study))]
        return cad_study.run(doc, STUDY, h_mm, None, jobs=Jobs()), doc


def _shapes(field, count, n):
    """field.buckling_shapes as (count, n, 3) at the first n nodes (the vertices)."""
    packed = field["buckling_shapes"]
    if isinstance(packed, list):
        out = [arr(p, "<f8", 3) for p in packed]
    else:
        flat = arr(packed, "<f8", 3)
        out = np.split(flat, count)
    return np.array([s[:n] for s in out])


class Record:
    def __init__(self, reply, doc, study):
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        self.record = record = reply["record"]
        self.doc, self.study = doc, study
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = arr(f["regions"], "<u4").astype(np.int64)
        self.names = f["region_names"]
        self.values = record["values"]
        self.faces = {ref: arr(t, "<u4", 3).astype(np.int64) for ref, t in f.get("boundary_faces", {}).items()}
        self.factors = [x["load_factor"] for x in self.values.get("factors", [])]
        self.shapes = _shapes(f, len(self.factors), len(self.nodes)) if "buckling_shapes" in f else None


def _axis_of(nodes, tris):
    p = nodes[tris]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]).sum(axis=0)
    axis = int(np.argmax(np.abs(n)))
    assert abs(n[axis]) > (1 - 1e-9) * np.linalg.norm(n), "a symmetry face not along an axis"
    return axis


def reference(model, rec, count):
    """The independent solve on the record's own mesh with the document's supports and loads."""
    held, pressures, forces = [], [], []
    for c in rec.doc["conditions"]:
        # a condition on bodies the study leaves out is not in the record's faces (unused_conditions)
        present = [rec.faces[ref] for ref in c["faces"] if ref in rec.faces]
        if not present:
            continue
        tris = np.concatenate(present)
        if c["kind"] == "fixed":
            held.append((tris, [0, 1, 2]))
        elif c["kind"] == "symmetry":
            held.append((tris, [_axis_of(rec.nodes, tris)]))
        elif c["kind"] == "displacement":
            held.append((tris, [a for a, k in enumerate(("dx", "dy", "dz")) if k in c]))
        elif c["kind"] == "pressure":
            pressures.append((tris, c["pa"]))
        elif c["kind"] == "force":
            forces.append((tris, (c["fx"], c["fy"], c["fz"])))
    bodies = [rec.names[g] for g in rec.regions]
    mats = [model.material_of(b) for b in bodies]
    young = [m["young_modulus"] for m in mats]
    nu = [m["poisson_ratio"] for m in mats]
    density = [m["density"] for m in mats]
    acc = rec.study.get("acceleration_m_s2")
    return R.same_mesh_buckling(rec.nodes, rec.tets, young, nu, held, count, pressures=pressures, forces=forces,
                                density=density if acc else None, acceleration=acc)


def measured_section(rec, axis, length):
    """The area and the smaller second moment of area of the mesh's section, from its tetrahedra: the volume and its
    second moments about the centroid across ``axis``, over the length (exact for a prism of straight edges)."""
    p = rec.nodes[rec.tets]
    vol = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6
    # second moments of a tetrahedron about the origin: V / 20 (sum x_i x_j over vertices + sum x_i^2)
    s = p.sum(axis=1)
    centroid = (vol[:, None] * s / 4).sum(axis=0) / vol.sum()
    q = p - centroid
    sq = q.sum(axis=1)
    second = (vol[:, None, None] / 20) * (np.einsum("ti,tj->tij", sq, sq) + np.einsum("tki,tkj->tij", q, q))
    m = second.sum(axis=0)
    others = [a for a in range(3) if a != axis]
    return float(vol.sum() / length), float(min(m[others[0], others[0]], m[others[1], others[1]]) / length)


class Judge:
    def __init__(self, label):
        self.label, self.failed = label, []

    def __call__(self, name, ok, text):
        print(f"  [{'passed' if ok else 'FAILED'}] {self.label} {name}: {text}")
        if not ok:
            self.failed.append(f"{self.label} {name}: {text}")


def check(model, rec, e, results, refs, judge):
    def ref():
        if rec not in refs:
            refs[rec] = reference(model, rec, max(len(rec.factors), 1))
        return refs[rec]

    for key, want in e.items():
        if key in ("closed_form", "closed_form_measured"):
            if key == "closed_form":
                value = want["value"]
                how = "closed form"
            else:
                area, inertia = measured_section(rec, want["axis"], want["length_m"])
                mat = model.material_of(rec.names[0])
                kappa = R.shear_coefficient_thin_tube(mat["poisson_ratio"])
                p = R.euler_shear(mat["young_modulus"], mat["poisson_ratio"], inertia, area, want["length_m"],
                                  want["effective"], kappa)
                value = p / (area * want["pressure_pa"])
                how = f"closed form on the mesh's section (A {area * 1e6:.6f} mm2, I {inertia * 1e12:.6f} mm4)"
            r = ref()["factors"]
            for k in want["factors"]:
                got, mine = rec.factors[k - 1], r[k - 1]
                gate = min(want["cap"], max(want["floor"], 2 * abs(mine / value - 1)))
                err = abs(got / value - 1)
                judge(f"factor {k} against the {how}", err <= gate,
                      f"{got!r} against {value!r}, relative {err:.3e}; the independent solve {mine!r}, relative "
                      f"{abs(mine / value - 1):.3e} (gate twice it, within {want['floor']} to {want['cap']}: "
                      f"{gate:.4e})")
        elif key == "equal_pair":
            a, b = (rec.factors[k - 1] for k in want["factors"])
            ra, rb = (ref()["factors"][k - 1] for k in want["factors"])
            gate = min(want["cap"], max(want["floor"], 2 * abs(ra / rb - 1)))
            judge("equal pair", abs(a / b - 1) <= gate, f"{a!r} and {b!r}, apart by {abs(a / b - 1):.3e}; the "
                  f"independent solve's apart by {abs(ra / rb - 1):.3e} (gate twice it, within {want['floor']} to "
                  f"{want['cap']}: {gate:.4e})")
        elif key == "prestress_as":
            other = results[want["run"]].values
            mine = rec.values["prestress"]
            worst, where = 0.0, ""

            def walk(x, y, path):
                nonlocal worst, where
                if isinstance(y, dict):
                    for k2 in y:
                        walk(x.get(k2) if isinstance(x, dict) else None, y[k2], f"{path}/{k2}")
                elif isinstance(y, list) and y and isinstance(y[0], (int, float)):
                    xa, ya = np.asarray(x, float), np.asarray(y, float)
                    scale = max(float(np.abs(ya).max()), 1e-300)
                    off = float(np.abs(xa - ya).max()) / scale
                    if off > worst:
                        worst, where = off, path
                elif isinstance(y, (int, float)) and not isinstance(y, bool):
                    off = abs(float(x) - y) / max(abs(y), 1e-300)
                    if off > worst:
                        worst, where = off, path
            try:
                walk(mine, other, "")
                judge("prestress as the structural record", worst <= want["tol_of_scale"],
                      f"largest difference {worst:.3e} of its scale at {where or '-'} (gate {want['tol_of_scale']})")
            except (TypeError, ValueError) as exc:
                judge("prestress as the structural record", False, f"not comparable: {exc!r}")
        elif key == "stress_at_factor":
            bodies = rec.values["bodies"]
            lam1 = rec.factors[0]
            for b, v in bodies.items():
                want_s = v["max_von_mises_pa"] * lam1
                judge(f"stress_at_factor_1_pa of {b}", abs(v["stress_at_factor_1_pa"] - want_s)
                      <= want["tol_rel"] * abs(want_s), f"{v['stress_at_factor_1_pa']!r} against max_von_mises_pa x "
                      f"factor 1 = {want_s!r}")
            for k, entry in enumerate(rec.values["factors"]):
                want_s = max(v["max_von_mises_pa"] for v in bodies.values()) * entry["load_factor"]
                judge(f"stress_at_factor_pa of factor {k + 1}", abs(entry["stress_at_factor_pa"] - want_s)
                      <= want["tol_rel"] * abs(want_s), f"{entry['stress_at_factor_pa']!r} against {want_s!r}")
        elif key == "union_of":
            if any(run not in results for run in want["runs"]):
                judge("factors as the listed runs'", False, f"runs {want['runs']} did not all give a record")
                continue
            theirs = sorted(f for run in want["runs"] for f in results[run].factors)
            for k, (a, b) in enumerate(zip(rec.factors, theirs, strict=True)):
                judge(f"factor {k + 1} as the listed runs'", abs(a / b - 1) <= want["tol_rel"],
                      f"{a!r} against {b!r} (gate {want['tol_rel']})")
        elif key == "yield_warning":
            given = [w for w in rec.values.get("warnings", []) if w["code"] == "W-BUCKLING-ABOVE-YIELD"]
            named = [b["body"] for w in given for b in w["params"]["bodies"]]
            judge("W-BUCKLING-ABOVE-YIELD bodies", named == want["bodies"] and len(given) <= 1,
                  f"{len(given)} warnings naming {named} (wanted {want['bodies']})")
            for w in given:
                for b in w["params"]["bodies"]:
                    v = rec.values["bodies"][b["body"]]
                    mat = model.material_of(b["body"])
                    ok = (abs(b["stress_pa"] - v["stress_at_factor_1_pa"]) <= 1e-12 * abs(v["stress_at_factor_1_pa"])
                          and b["yield_strength_pa"] == mat["yield_strength"] and b["stress_pa"] > mat["yield_strength"])
                    judge(f"warning entry {b['body']}", ok, f"stress_pa {b['stress_pa']!r} (the body's "
                          f"stress_at_factor_1_pa {v['stress_at_factor_1_pa']!r}), yield_strength_pa "
                          f"{b['yield_strength_pa']!r} (its material's {mat['yield_strength']!r})")
        elif key == "below_load":
            given = [w for w in rec.values.get("warnings", []) if w["code"] == "W-BUCKLING-BELOW-LOAD"]
            lam1 = rec.factors[0]
            ok = lam1 < want["factor_below"] and len(given) == 1 and abs(given[0]["params"]["factor"] - lam1) <= 1e-12
            judge("W-BUCKLING-BELOW-LOAD", ok, f"first factor {lam1!r}, {len(given)} warnings "
                  f"{[w['params'] for w in given]}")
        else:
            raise AssertionError(key)


def same_mesh(model, rec, step, refs, judge):
    if rec not in refs or len(refs[rec]["factors"]) < step["count"]:
        refs[rec] = reference(model, rec, step["count"])
    r = refs[rec]
    e = step["expect"]
    for k in range(step["count"]):
        a, b = rec.factors[k], r["factors"][k]
        judge(f"factor {k + 1} against the independent solve", abs(a / b - 1) <= e["factors"]["tol_rel"],
              f"{a!r} against {b!r}, relative {abs(a / b - 1):.3e} (gate {e['factors']['tol_rel']})")
    for group in e["shape_spaces"]["groups"]:
        mine = np.stack([rec.shapes[k - 1].ravel() for k in group], axis=1)
        theirs = np.stack([r["shapes"][k - 1].ravel() for k in group], axis=1)
        angle = R.principal_angles(mine, theirs)
        judge(f"shapes {group} against the independent solve", angle <= e["shape_spaces"]["angle_rad"],
              f"largest principal angle {angle:.3e} rad (gate {e['shape_spaces']['angle_rad']})")


def refused(reply, want, judge):
    if reply.get("ok"):
        judge("refusal", False, "the run was not refused")
        return
    params = reply.get("params") or {}
    ok = reply.get("code") == want["code"]
    if "params" in want:
        ok = ok and params == want["params"]
    if "params_subset" in want:
        ok = ok and all(params.get(k) == v for k, v in want["params_subset"].items())
    if "params_keys" in want:
        ok = ok and sorted(params) == sorted(want["params_keys"])
    if "path_end" in want:
        ok = ok and str(reply.get("path", "")).endswith(want["path_end"])
    judge("refusal", ok, f"{reply.get('code')} at {reply.get('path')} {json.dumps(params)} (wanted "
          f"{json.dumps({k: v for k, v in want.items()})})")


def run_case(cid):
    case = CASES[cid]
    model = Model()
    results, refs, failed = {}, {}, []
    for step in case["steps"]:
        op = step["op"]
        judge = Judge(step.get("label", op))
        if op == "start":
            model.start(step["fixture"])
        elif op in ("set_material", "set_condition", "set_interface", "set_yield"):
            getattr(model, op)(step)
        elif op == "run":
            reply, doc = model.reply(step["study"], step["h_mm"])
            if "refused" in step:
                refused(reply, step["refused"], judge)
            elif not reply.get("ok"):
                judge("run", False, f"refused {reply.get('code')} at {reply.get('path')} "
                      f"{json.dumps(reply.get('params'))}: {reply.get('refused')}")
            else:
                rec = Record(reply, doc, step["study"])
                results[step["label"]] = rec
                print(f"{step['label']}: {len(rec.tets)} tetrahedra, factors {rec.factors}, warnings "
                      f"{[w['code'] for w in rec.values.get('warnings', [])]}")
                check(model, rec, step.get("expect", {}), results, refs, judge)
        elif op == "same_mesh_buckling":
            if step["label"] not in results:
                judge("independent solve", False, "its run gave no record")
            else:
                same_mesh(model, results[step["label"]], step, refs, judge)
        else:
            raise AssertionError(op)
        failed += judge.failed
    print(f"{cid}: {len(failed)} failed")
    return failed


@pytest.mark.parametrize("cid", RUN)
def test_case(native, cid):
    failed = run_case(cid)
    assert not failed, failed


def test_module_math():
    assert math.isclose(R.GREENHILL, 7.837347)
