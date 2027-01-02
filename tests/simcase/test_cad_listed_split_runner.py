# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the listed-split corpus (cad_listed_split_cases.json): each case, one ``test_case[<ID>]``, run through
Studio's study runs (simcase.studio.cad_study.run) and judged against closed forms, a run of one block alone, the
independent solver's values stored in the corpus (cad_structure_reference.py) and digests of main's records.

A case's document is its fixture upgraded by Studio's reader to the current version, then given the keys the corpus's
steps set. Every value a case judges is printed, so a case that does not pass reports what it measured.

Tests need the CAD worker and the compiled mesher; without them they are skipped, and a skip is not a pass. Cases the
corpus lists as registered are run only with ``OPENPHYSICS_LISTED_SPLIT_RUN_REGISTERED=1``."""
import base64
import copy
import hashlib
import json
import os
import sys
from pathlib import Path

import cad_worker
import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
CORPUS = json.loads((HERE / "cad_listed_split_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RUN = sorted((cid for cid, c in CASES.items()
              if c["status"] == "wired" or os.environ.get("OPENPHYSICS_LISTED_SPLIT_RUN_REGISTERED") == "1"),
             key=lambda cid: int(cid[2:]))
STUDY = "study99"
ROUNDING_REL = 1e-10        # what separates BLAS kernels on these runs (the warning-joint comparisons: 3.3e-13)


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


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
    def __init__(self):
        self.doc = None

    def start(self, fixture):
        self.doc = current(copy.deepcopy(CORPUS["fixtures"][fixture]))

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        keys = ("thermal_conductivity", "density", "young_modulus", "poisson_ratio")
        given = dict({"thermal_conductivity": 10.0}, **{k: step[k] for k in keys[1:]})
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: given[k] for k in keys}))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def set_interface(self, step):
        self.doc["interfaces"] = [i for i in self.doc["interfaces"] if sorted(i["bodies"]) != sorted(step["bodies"])]
        if step["state"] != "bonded":
            self.doc["interfaces"].append({"bodies": list(step["bodies"]), "state": step["state"]})

    def reply(self, study, h_mm):
        from simcase.studio import cad_study
        doc = copy.deepcopy(self.doc)
        doc["studies"] = [dict(id=STUDY, name="Study", **copy.deepcopy(study))]
        return cad_study.run(doc, STUDY, h_mm, None, jobs=Jobs()), doc


def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def digest(record):
    """sha256 of the record's field and values as canonical JSON: what must not change, bit for bit."""
    text = json.dumps({"field": record["field"], "values": record["values"]}, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


class Record:
    def __init__(self, reply, doc):
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        self.record = record = reply["record"]
        self.doc = doc
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = arr(f["regions"], "<u4").astype(np.int64)
        self.names = f["region_names"]
        self.values = record["values"]
        self.modes = self.values.get("modes")
        self.f = [m["frequency_hz"] for m in self.modes] if self.modes else None
        self.u = arr(f["displacement_m"], "<f8", 3) if "displacement_m" in f else None

    def energy(self, body=None):
        bodies = self.values["bodies"]
        return float(bodies[body]["strain_energy_j"]) if body else float(sum(b["strain_energy_j"]
                                                                              for b in bodies.values()))

    def umax(self):
        return float(np.linalg.norm(self.u, axis=1).max())

    def body_nodes(self, body):
        return np.unique(self.tets[self.regions == self.names.index(body)])


def check(rec, e, results, label):
    failed = []

    def judge(name, ok, text):
        print(f"  [{'passed' if ok else 'FAILED'}] {label} {name}: {text}")
        if not ok:
            failed.append(f"{label} {name}: {text}")

    for key, want in e.items():
        if key == "energy_as_run":
            for body in want["bodies"]:
                other = results[want["run"]]
                a, b = rec.energy(body), other.energy()
                judge(f"energy of {body}", abs(a / b - 1) <= want["tol"]["rel"],
                      f"{a!r} J against {b!r} J of {want['run']}, relative {abs(a / b - 1):.3e} (gate "
                      f"{want['tol']['rel']})")
        elif key == "energy_reference":
            for body in want["bodies"]:
                a = rec.energy(body)
                judge(f"energy of {body} against the reference", abs(a / want["value"] - 1) <= want["tol"]["rel"],
                      f"{a!r} J against {want['value']!r} J, relative {abs(a / want['value'] - 1):.3e} (gate "
                      f"{want['tol']['rel']})")
        elif key == "zero_on":
            nodes = rec.body_nodes(want["body"])
            umax = float(np.linalg.norm(rec.u, axis=1).max())
            on = float(np.linalg.norm(rec.u[nodes], axis=1).max())
            judge(f"displacement of {want['body']}", on <= want["tol_of_max"] * umax,
                  f"largest |u| on its {len(nodes)} vertices {on:.3e} m, of the model {umax:.3e} m (gate "
                  f"{want['tol_of_max']} of it)")
            w, total = rec.energy(want["body"]), rec.energy()
            judge(f"strain energy of {want['body']}", w <= want["energy_tol_of_total"] * total,
                  f"{w:.3e} J of {total:.3e} J (gate {want['energy_tol_of_total']} of it)")
        elif key == "pairs_of":
            single = results[want["run"]].f
            for i in range(want["count"]):
                for k in (2 * i, 2 * i + 1):
                    err = abs(rec.f[k] / single[i] - 1)
                    judge(f"mode {k + 1}", err <= want["tol"]["rel"],
                          f"{rec.f[k]!r} Hz against mode {i + 1} of {want['run']} {single[i]!r} Hz, relative "
                          f"{err:.3e} (gate {want['tol']['rel']})")
        elif key == "as_main":
            # main's values at rounding on any machine; bit for bit (the digest) where asked, on the machine and
            # BLAS kernel the digests were taken on
            for body, value in want["energies"].items():
                a = rec.energy(body)
                judge(f"strain energy of {body} as main's", abs(a / value - 1) <= ROUNDING_REL,
                      f"{a!r} J against {value!r} J, relative {abs(a / value - 1):.3e} (gate {ROUNDING_REL})")
            judge("largest |u| as main's", abs(rec.umax() / want["umax_m"] - 1) <= ROUNDING_REL,
                  f"{rec.umax()!r} m against {want['umax_m']!r} m (gate {ROUNDING_REL})")
            if os.environ.get("OPENPHYSICS_LISTED_SPLIT_DIGEST") == "1":
                got = digest(rec.record)
                judge("digest", got == want["digest"], f"{got} (want {want['digest']}, main's record)")
        else:
            raise AssertionError(key)
    return failed


def run_case(cid):
    case = CASES[cid]
    model = Model()
    results, failed = {}, []
    for step in case["steps"]:
        op = step["op"]
        if op == "start":
            model.start(step["fixture"])
        elif op in ("set_material", "set_condition", "set_interface"):
            getattr(model, op)(step)
        elif op == "run":
            reply, doc = model.reply(step["study"], step["h_mm"])
            if not reply.get("ok"):
                text = f"refused {reply.get('code')} {json.dumps(reply.get('params'))}: {reply.get('refused')}"
                print(f"  [FAILED] {step['label']}: {text}")
                failed.append(f"{step['label']}: {text}")
                continue
            rec = Record(reply, doc)
            results[step["label"]] = rec
            if rec.f:
                shown = f"f {rec.f} Hz"
            else:
                energies = {b: v["strain_energy_j"] for b, v in rec.values["bodies"].items()}
                shown = f"strain energy {json.dumps(energies)} J, largest |u| {rec.umax()!r} m"
            print(f"{step['label']}: {len(rec.tets)} tetrahedra, {shown}, digest {digest(rec.record)}")
            failed += check(rec, step.get("expect", {}), results, step["label"])
        else:
            raise AssertionError(op)
    print(f"{cid}: {len(failed)} failed")
    return failed


@pytest.mark.parametrize("cid", RUN)
def test_case(native, cid):
    failed = run_case(cid)
    assert not failed, failed
