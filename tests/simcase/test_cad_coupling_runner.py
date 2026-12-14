# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 7b corpus (cad_coupling_cases.json): each wired case, one ``test_case[<ID>]``,
run through the server's routes and Studio's own modules as contract version 14 states, and judged against the
corpus's closed forms only (test_cad_coupling_corpus.py recomputes them; test_reference_cad_coupling.py owns
the comparison with the stored scikit-fem references of CA1 and C3F).

A case's document is a version 14 part document built from the corpus's fixtures and steps (an assembly for
CA1), with its studies. The record is read where contract version 14 section 10 puts each value: ``values``
of cad-joule-v3 (``heat``, ``electric``, ``coupling``) and of cad-structural-v3 (``heat`` with its
``bodies.<b>.thermoelastic_w``, ``structure``, ``coupling``). Where the implementation names a field more
precisely than the contract (a list of displacement fields per saved time), ``Record`` is the one place to
read it.

Tests need OPENPHYSICS_CAD_WORKER and the compiled mesher (the ``native`` fixture); without them they are
skipped, and a skip is not a pass. Steps that call Studio's modules need Node (its absence fails them).
Registered cases are not run; test_steps_have_handlers checks, without any implementation, that every step and
quantity of the corpus has its handler here and that every case's documents can be built.
"""
import base64
import copy
import json
import math
import os
import shutil
import subprocess
from itertools import pairwise
from pathlib import Path

import cad_coupling_oracle as O
import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_coupling_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items() if c["status"] == "wired")
STUDY = "study999"
STRUCTURAL = ("fixed", "displacement", "symmetry", "pressure", "force")
PROPERTIES = ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity", "young_modulus",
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
    exe = shutil.which("node")
    assert exe is not None, "Node is needed to call Studio's modules"
    out = subprocess.run([exe, "--input-type=module", "-e", script], input=json.dumps(payload),
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


# ---- the document ------------------------------------------------------------------------------------

def part_geometry(fixture):
    """A corpus fixture (a version 5 part document) as version 14 geometry: the reader's own upgrade."""
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(CORPUS["fixtures"][fixture]))
    assert refusal is None, refusal
    return {k: doc[k] for k in ("name", "unit", "next_id", "workplanes", "commands")}


class Model:
    """The case's version 14 document, built step by step: a part document, or an assembly (CA1)."""

    def __init__(self, case):
        self.assembly = False
        self.start({"fixture": case["start"]} if case["start"] else None)

    def start(self, step):
        self.history = []
        if step is None:
            self.doc = None
            return
        g = part_geometry(step["fixture"])
        self.doc = {"format": "openphysics-cad", "version": 14, "name": g["name"], "unit": g["unit"],
                    "next_id": g["next_id"], "files": [], "workplanes": g["workplanes"], "commands": g["commands"],
                    "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
        self.assembly = False

    def build_assembly(self, step):
        parts = [{"id": pid, "name": pid, "files": [], **{k: v for k, v in part_geometry(fx).items()
                                                          if k in ("next_id", "workplanes", "commands")}}
                 for pid, fx in step["parts"].items()]
        self.doc = {"format": "openphysics-cad", "version": 14, "kind": "assembly", "name": "Acceptance assembly",
                    "unit": "mm", "next_id": 1000, "parts": parts,
                    "instances": [{"id": i["instance"], "part": i["part"],
                                   **({"placement": i["placement"]} if i.get("placement") else {})}
                                  for i in step["instances"]],
                    "constraints": copy.deepcopy(step["constraints"]), "materials": [], "bodies": [],
                    "interfaces": [], "conditions": [], "studies": []}
        self.assembly = True

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}",
                                          **{k: copy.deepcopy(step[k]) for k in PROPERTIES if k in step}))
        entries = {b["body"]: b for b in self.doc["bodies"]}
        entry = entries.get(step["body"], {"body": step["body"]})
        entry["material"] = mid
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]] + [entry]

    def set_body(self, step):
        entries = {b["body"]: b for b in self.doc["bodies"]}
        entries[step["body"]]["heat_source_density"] = step["heat_source_density"]

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def clear_conditions(self, step):
        self.doc["conditions"] = []

    def material(self):
        return self.doc["materials"][-1]

    def condition_on(self, faces, structural=None):
        (c,) = [c for c in self.doc["conditions"] if sorted(c["faces"]) == sorted(faces)
                and (structural is None or (c["kind"] in STRUCTURAL) == structural)]
        return c["id"]

    def document(self, study, also=(), version=14):
        doc = copy.deepcopy(self.doc)
        doc["version"] = version
        doc["studies"] = [dict(copy.deepcopy(s), name=s.get("name", s["id"])) for s in also]
        doc["studies"].append(dict(id=STUDY, name="Study", **copy.deepcopy(study)))
        return doc

    def reply(self, study, h_mm, also=(), version=14, jobs=None):
        from simcase.studio import cad_study
        doc = self.document(study, also, version)
        return cad_study.run(doc, STUDY, h_mm, None, jobs=jobs or Jobs()), doc

    def run(self, study, h_mm, also=(), version=14):
        reply, doc = self.reply(study, h_mm, also, version)
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        return Record(reply["record"], doc)


EDITS = ("set_material", "set_body", "set_condition", "clear_conditions")


# ---- the record -----------------------------------------------------------------------------------------

def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


class Record:
    """A record and the document it was run from, read as contract version 14 section 10 places each value."""

    def __init__(self, record, doc):
        self.record, self.doc = record, doc
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = arr(f["regions"], "<u4")
        self.names = f["region_names"]
        self.faces = {t: arr(v, "<u4", 3).astype(np.int64) for t, v in f["boundary_faces"].items()}
        self.saved = list(f["saved_s"]) if "saved_s" in f else None
        temps = f.get("temperature_k")
        self.temperatures = [arr(t, "<f8") for t in temps] if isinstance(temps, list) else \
            ([arr(temps, "<f8")] if temps is not None else [])
        self.kind = doc["studies"][-1]["kind"]
        v = record["values"]
        self.heat = v.get("heat") if self.kind in ("joule", "thermo_structural") else v
        # cad-structural-v3 is {"electric"?, "heat", "coupling"?, "structure"} (contract 40ee6d41d section 10)
        self.electric = v.get("electric") if self.kind in ("joule", "thermo_structural") else \
            (v if self.kind == "electric" else None)
        self.structure = v.get("structure") if self.kind == "thermo_structural" else \
            (v if self.kind == "structural" else None)
        self.coupling = v.get("coupling")
        self._fields = {}
        for key, width in (("displacement_m", 3), ("principal_stress_pa", 3), ("von_mises_pa", None)):
            raw = f.get(key)
            if raw is not None:
                self._fields[key] = [arr(x, "<f8", width) for x in raw] if isinstance(raw, list) else \
                    [arr(raw, "<f8", width)]

    def index(self, time_s):
        """The saved time's position (the last when time_s is None). A record without saved times keeps one map
        (a steady run, or the final time of a study that keeps no per-time maps): it answers only for the
        last time of its heat study."""
        if time_s is None:
            return -1
        if self.saved is None:
            times = (self.heat or {}).get("times_s")
            last = times is None or abs(times[-1] - time_s) <= 1e-9 * max(1.0, time_s)
            assert len(self.temperatures) == 1 and last, \
                f"the record keeps no map at {time_s} s (no saved_s; heat times {times})"
            return -1
        (k,) = [i for i, s in enumerate(self.saved) if abs(s - time_s) <= 1e-9 * max(1.0, time_s)]
        return k

    def temperature(self, time_s=None):
        return self.temperatures[self.index(time_s)]

    def field(self, key, time_s=None):
        fields = self._fields[key]
        return fields[self.index(time_s) if len(fields) > 1 else 0]

    def body_nodes(self, bodies=None):
        names = bodies or self.names
        return np.unique(np.concatenate([self.tets[self.regions == self.names.index(b)].ravel() for b in names]))

    def tris(self, faces):
        return np.concatenate([self.faces[f] for f in faces])

    def face_mean(self, key, faces, time_s=None):
        tris = self.tris(faces)
        p = self.nodes[tris]
        a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        values = self.field(key, time_s)
        return (values[tris].mean(axis=1) * a[:, None]).sum(axis=0) / a.sum()


# ---- quantities ------------------------------------------------------------------------------------------

def within(got, want, tol, scale=None):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.max(np.abs(got - want))) if got.size else 0.0
    if "abs" in tol:
        return err, tol["abs"]
    if "rel_of_max" in tol:
        return err, tol["rel_of_max"] * scale
    return err, tol["rel"] * float(np.max(np.abs(want)))


def current_of(model, rec, faces):
    """The magnitude of the current through a potential condition: values.electric.conditions.<id>.a (contract
    version 10 section 10; conditions_a is the summary's name for it)."""
    return abs(rec.electric["conditions"][model.condition_on(faces, structural=False)]["a"])


def check_item(model, rec, it, results):
    q, tol = it["quantity"], it.get("tol", {})
    t = it.get("time_s")
    if q == "record_result":
        got = rec.record["result"]
        print(f"{q}: {got}")
        assert got == it["value"], (got, it["value"])
        return
    if q == "coupling_history":
        c = rec.coupling or rec.heat.get("coupling")
        n = len(c["temperature_change_k"])
        print(f"{q}: {n} entries, last changes {c['temperature_change_k'][-1]:.3e} K"
              + (f", {c['conductivity_change_rel'][-1]:.3e}" if "conductivity_change_rel" in c else ""))
        if it["entries"] == "steps":
            study = next(s for s in rec.doc["studies"] if "time" in s)
            assert n == study["time"]["steps"], (n, study["time"]["steps"])
            changes = c["temperature_change_k"]
        else:
            changes = c["temperature_change_k"][-1:]
        assert max(changes) <= it["temperature_change_k_at_most"]
        if "conductivity_change_rel_at_most" in it:
            rel = c["conductivity_change_rel"] if it["entries"] == "steps" else c["conductivity_change_rel"][-1:]
            assert max(rel) <= it["conductivity_change_rel_at_most"]
        return
    if q == "balance_w":
        got = float(np.max(np.abs(rec.heat["balance_w"])))
        if "abs" in tol:
            bound = tol["abs"]
        elif "rel_of_power" in tol:
            bound = tol["rel_of_power"] * abs(rec.electric["power_w"])
        else:                               # rel_of_largest_rate: of the largest face rate or generated heat
            rates = [abs(x) for v in rec.heat["outward_w"].values() for x in np.atleast_1d(v)]
            rates += [abs(x) for b in rec.heat["bodies"].values() for x in np.atleast_1d(b.get("generated_w", 0))]
            bound = tol["rel_of_largest_rate"] * max(rates)
        print(f"{q}: {got:.3e} bound {bound:.3e}")
        assert got <= bound, (got, bound)
        return
    if q == "temperature_k_in_body":
        nodes = rec.body_nodes(it.get("bodies"))
        got, want = rec.temperature(t)[nodes], it["value"]
    elif q == "current_a":
        got = current_of(model, rec, it["faces"])
        want = it["value"] if "value" in it else O.uniform_joule_current(
            dict(it["params"], T=float(np.mean(rec.temperature(None)))))
    elif q == "interface_current_a":
        got, want = abs(rec.electric["interfaces"][it["tag"]]["a"]), it["value"]
    elif q == "interface_w":
        got, want = rec.heat["interfaces"][it["tag"]]["w"], it["value"]
    elif q == "power_is_joule_heat":
        got = rec.electric["power_w"]
        want = sum(b["joule_w"] for b in rec.electric["bodies"].values())
    elif q == "outward_equals_power":
        got = sum(rec.heat["outward_w"][f] for f in it["faces"])
        want = rec.electric["power_w"]
    elif q == "thermoelastic_w_each_interval":
        got = np.concatenate([np.asarray(rec.heat["bodies"][b]["thermoelastic_w"]) for b in it["bodies"]])
        want = np.full(len(got), it["value"])
        if not it["value"]:
            tol = {"abs": tol["abs"]}
    elif q == "thermal_strain_extremes":
        got = [rec.structure["thermal_strain_min"], rec.structure["thermal_strain_max"]]
        want = [it["value"]] * 2
    elif q == "stored_j":
        stored = sum(np.asarray(b["stored_j"]) for b in rec.heat["bodies"].values())
        k = rec.heat["times_s"].index(next(s for s in rec.heat["times_s"] if abs(s - t) <= 1e-9 * max(1, t)))
        got, want = stored[k] - stored[0] if it.get("since_start") else stored[k], it["value"]
    elif q == "face_mean_displacement_mm":
        got = float(rec.face_mean("displacement_m", it["faces"], t)["xyz".index(it["axis"])] * 1e3)
        want = it["value"]
    elif q == "displacement_nodal_max_error_mm":
        u = rec.field("displacement_m", t)
        got = u
        want = np.array([[it["params"]["strain"] * x for x in p] for p in rec.nodes])
        tol = it["tol"]
        err, bound = within(got, want, tol, float(np.max(np.abs(u))))
        print(f"{q}: error {err:.4e} bound {bound:.4e}")
        assert err <= bound, (q, err, bound)
        return
    elif q == "von_mises_pa":
        got = rec.field("von_mises_pa", t)
        want = np.full(len(got), it["value"])
    elif q == "principal_stress_pa":
        got = rec.field("principal_stress_pa", t)
        want = np.broadcast_to(np.sort(np.asarray(it["value"], float)), got.shape)
        got = np.sort(got, axis=1)
    elif q == "reactions_n":
        got, want = rec.structure["reactions_n"][model.condition_on(it["condition_on"], True)], it["value"]
    else:
        raise KeyError(q)
    err, bound = within(got, want, tol)
    print(f"{q}{'' if t is None else f' at {t} s'}: error {err:.4e} bound {bound:.4e}")
    assert err <= bound, (q, err, bound)


def level_error(model, rec, e):
    """One level's error of a converge step."""
    if e["error"] == "nodal_max_error_k":
        x = rec.nodes[:, "xyz".index(e["axis"])]
        want = np.array([O.coupled_bar_profile({**e["params"], "x": xi}) for xi in x])
        return float(np.max(np.abs(rec.temperature() - want)))
    if e["error"] == "current_error_a":
        return abs(current_of(model, rec, e["faces"]) - e["value"])
    if e["error"] == "reaction_error_n":
        r = rec.structure["reactions_n"][model.condition_on(e["condition_on"], True)]["xyz".index(e["axis"])]
        return abs(r - e["value"])
    raise KeyError(e["error"])


# ---- steps -----------------------------------------------------------------------------------------------

def run_step(model, step, results):
    rec = model.run(step["study"], step["h_mm"], step.get("also_studies", ()), step.get("version", 14))
    for it in step.get("expect", []):
        check_item(model, rec, it, results)
    if "label" in step:
        results[step["label"]] = rec


def level_studies(study):
    """One study per level: its steps and, when the case gives one per level, its save_every (written only
    when not 1, as the writers do)."""
    time = study["time"]
    everies = time.get("save_every", 1)
    everies = everies if isinstance(everies, list) else [everies] * len(time["steps"])
    for n, every in zip(time["steps"], everies):
        s = copy.deepcopy(study)
        s["time"] = {"end_s": time["end_s"], "steps": n, **({"save_every": every} if every != 1 else {})}
        yield n, s


def converge_time(model, step, results):
    values, per_level = [], {it["quantity"]: it for it in step["each_level"]}
    temp = per_level["temperature_k_in_body"]
    for k, (n, study) in enumerate(level_studies(step["study"])):
        rec = model.run(study, step["h_mm"])
        got = rec.temperature(step["time_s"])
        want = temp["values"][k]
        print(f"steps {n}: temperature {np.mean(got):.9f} K against backward Euler {want:.9f} K")
        assert float(np.max(np.abs(got - want))) <= temp["tol"]["abs"]
        values.append(float(np.mean(got)))
        for it in step["each_level"]:
            if it["quantity"] == "temperature_k_in_body":
                continue
            if it["quantity"] == "current_a":
                it = dict(it, value=O.uniform_joule_current(dict(step["against_closed_form"]["params"],
                                                                 T=float(np.mean(got)))))
            if it["quantity"] == "balance_w":
                it = dict(it, tol={"abs": it["tol"]["rel_of_power"] * abs(rec.electric["power_w"])})
            check_item(model, rec, it, results)
    closed = step["against_closed_form"]
    a, b, c = values[-3:]
    o = math.log2(abs(a - b) / abs(b - c))
    print(f"order against the closed form {closed['value']:.6f} K: {o:.3f} (min {closed['order_min_successive']})")
    assert o >= closed["order_min_successive"], o


def converge(model, step, results):
    errors = {i: [] for i in range(len(step["errors"]))}
    for h in step["h_mm"]:
        rec = model.run(step["study"], h)
        for it in step.get("each_level", []):
            if it["quantity"] == "reactions_balance_n":
                a, b = (rec.structure["reactions_n"][model.condition_on(f, True)]["xyz".index(it["axis"])]
                        for f in it["condition_on"])
                assert abs(a + b) <= it["tol"]["rel"] * abs(it["tol"]["rel_of"]), (a, b)
                continue
            check_item(model, rec, it, results)
        for i, e in enumerate(step["errors"]):
            errors[i].append(level_error(model, rec, e))
    for i, e in enumerate(step["errors"]):
        v = errors[i]
        o = math.log2(v[-2] / v[-1])
        print(f"{e['error']}: {v}, order {o:.3f}, finest max {e['finest_max']:.4e}")
        if e.get("decreasing"):
            assert all(a > b for a, b in pairwise(v)), v
        assert o >= e["order_min_finest_pair"], (v, o)
        assert v[-1] <= e["finest_max"], (v[-1], e["finest_max"])


def converge_space(model, step, results):
    outs = {i: [] for i in range(len(step["outputs"]))}
    for h in step["h_mm"]:
        rec = model.run(step["study"], h, step.get("also_studies", ()))
        for it in step.get("each_level", []):
            check_item(model, rec, it, results)
        for i, it in enumerate(step["outputs"]):
            if it["quantity"] == "temperature_k_on_faces":
                tris = rec.tris(it["faces"])
                outs[i].append(rec.temperature(it["time_s"])[np.unique(tris)])
            else:
                outs[i].append(rec.face_mean("displacement_m", it["faces"], it["time_s"])["xyz".index(it["axis"])]
                               * 1e3)
    for i, it in enumerate(step["outputs"]):
        means = [float(np.mean(x)) for x in outs[i]]
        o = math.log2(abs(means[0] - means[1]) / abs(means[1] - means[2]))
        err, bound = within(outs[i][-1], it["value"], it["tol"])
        print(f"{it['quantity']}: h order {o:.3f} (min {step['order_min_successive_h']}), finest error {err:.4e} "
              f"bound {bound:.4e}; wrong capacities {step['distinguishes']}")
        assert o >= step["order_min_successive_h"], o
        assert err <= bound, (err, bound)


def same_record(model, step, results):
    from simcase.studio.cad_export import js_json
    a, b = results[step["a"]].record, results[step["b"]].record
    skip = set(step["except"])
    differ = [k for k in sorted(set(a) | set(b)) if k not in skip and js_json(a.get(k)) != js_json(b.get(k))]
    print(f"same_record: apart from {sorted(skip)} differing: {differ}; results {a['result']}, {b['result']}")
    assert set(a) == set(b) and not differ, differ
    assert a["result"] == b["result"] == step["expect_result"]


def same_temperatures(model, step, results):
    """The two runs' temperature maps at every time both records keep, the final time always among them. An
    uncoupled thermo_structural record keeps only its final map (no saved_s; version 13's record, contract
    version 14 section 10), a coupled one a map per saved time."""
    a, b = results[step["a"]], results[step["b"]]
    def maps(rec):
        if rec.saved is None:
            return {round(rec.heat["times_s"][-1], 9): rec.temperatures[-1]}
        return {round(t, 9): m for t, m in zip(rec.saved, rec.temperatures)}
    ma, mb = maps(a), maps(b)
    common = sorted(set(ma) & set(mb))
    assert common and common[-1] == max(ma) == max(mb), (sorted(ma), sorted(mb))
    worst = max(float(np.max(np.abs(ma[t] - mb[t]) / np.abs(mb[t]))) for t in common)
    print(f"same_temperatures at {common} s:", end=" ")
    print(f"same_temperatures: largest relative difference {worst:.3e}")
    assert worst <= step["tol"]["rel"], worst


VERSION_RUNNERS = {"cad_physics_cases.json": "test_cad_physics_runner", "cad_structure_cases.json":
                   "test_cad_structure_runner", "cad_sweep_cases.json": "test_cad_sweep_runner",
                   "cad_assembly_cases.json": "test_cad_assembly_runner"}


def version_identity(model, step, results):
    """R6: each named case's documents at version 13 and at version 14 give the same records apart from the
    listed keys and document.version. The case's own runner builds the documents and runs its steps (its own
    checks hold on the version 14 run); every run it makes (``cad_study.run``, ``cad_heat.run`` and the
    server's runs route) is taken at both versions, and the two records are compared to the bit."""
    import importlib
    import tempfile

    from simcase.studio import cad_heat, cad_study
    from simcase.studio.cad_export import js_json
    skip, document_keys = set(step["except"]), set(step["except_document_keys"])
    inside, compared = [], []

    def stripped(record):
        out = {k: v for k, v in record.items() if k not in skip}
        out["document"] = {k: v for k, v in record["document"].items() if k not in document_keys}
        return js_json(out)

    def twice(call):
        def at_both(doc, *args, **kwargs):
            if inside:
                return call(doc, *args, **kwargs)
            inside.append(True)
            try:
                old, new = (call(dict(copy.deepcopy(doc), version=v), *args, **kwargs) for v in (13, 14))
            finally:
                inside.pop()
            a, b = old.get("record"), new.get("record")
            assert (a is None) == (b is None), ({k: old.get(k) for k in ("ok", "status", "code", "path")},
                                               {k: new.get(k) for k in ("ok", "status", "code", "path")})
            if a is not None:
                assert (a["document"]["version"], b["document"]["version"]) == (13, 14)
                differ = [k for k in sorted(set(a) | set(b)) if k not in skip and k != "document"
                          and js_json(a.get(k)) != js_json(b.get(k))]
                assert set(a) == set(b) and not differ and stripped(a) == stripped(b), differ
                compared.append(b["result"])
            return new
        return at_both

    for corpus, cid in step["cases"]:
        runner = importlib.import_module(VERSION_RUNNERS[corpus])
        patched = [(cad_study, "run"), (cad_heat, "run")] + [(runner, "job")] * hasattr(runner, "job")
        saved = [(m, name, getattr(m, name)) for m, name in patched]
        compared.clear()
        try:
            for m, name, call in saved:
                setattr(m, name, twice(call))
            if corpus == "cad_sweep_cases.json":
                with tempfile.TemporaryDirectory() as tmp:
                    runner.run_case(cid, Path(tmp))
            else:
                runner.run_case(cid)
        finally:
            for m, name, call in saved:
                setattr(m, name, call)
        print(f"version_identity {cid}: {len(compared)} records equal at versions 13 and 14 apart from "
              f"{sorted(skip)} and document.{sorted(document_keys)}: {sorted(set(compared))}")
        assert compared, cid


VALIDATE = """
import {validateCadDocument} from '%s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
let out;
try { validateCadDocument(JSON.parse(text).doc); out = {ok: true}; }
catch (e) { out = {ok: false, code: e.code, path: e.path}; }
process.stdout.write(JSON.stringify(out));
"""


def read_refused(model, step, results):
    doc = model.document({"kind": "joule"})
    doc["studies"] = [{"id": "first", "name": "First", "kind": "joule"}]
    e = step["edit"]
    if "material_key" in e:
        doc["materials"][0][e["material_key"]] = copy.deepcopy(e["value"])
    elif e["study"]["kind"] != "sweep":
        doc["studies"] = [{"id": "first", "name": "First", **copy.deepcopy(e["study"])}]
    else:                                   # the corpus names the first material mat0 (its document's own ID)
        sweep = copy.deepcopy(e["study"])
        sweep["parameter"]["material"] = doc["materials"][0]["id"]
        doc["studies"].append({"id": "sweep1", "name": "Sweep", **sweep})
    studio = node(VALIDATE % static_module("workspace-cad-schema.mjs"), {"doc": doc})
    reply = client().post("/api/model3d/cad/replay", json={"doc": doc}).json()
    server = {k: reply.get(k) for k in ("ok", "code", "path")}
    print(f"{step['label']}: Studio {studio}, server {server}")
    for got in (studio, server):
        assert got["ok"] is False and got["code"] == step["code"], got
        assert got["path"] == step["path"] if step["path_exact"] else got["path"].startswith(step["path"]), got


def refused(model, step, results):
    jobs = Jobs()
    reply, _ = model.reply(step["study"], step["h_mm"], step.get("also_studies", ()), jobs=jobs)
    print(f"refused: {reply.get('code')} {json.dumps(reply.get('params'))}")
    assert reply.get("ok") is False and reply.get("code") == step["code"], reply
    got = reply.get("params") or {}
    want = copy.deepcopy(step["params"])
    for k, v in list(want.items()):
        if isinstance(v, str) and v.startswith("the case's material"):
            want[k] = model.material()["id"]
        elif isinstance(v, str) and v.startswith("the study's ID"):
            want[k] = STUDY
    for k, t in step.get("tol", {}).items():
        assert abs(got[k] - want.pop(k)) <= t, (k, got[k])
    for k, v in want.items():
        assert got.get(k) == v, (k, got.get(k), v)
    for k, v in step.get("params_above", {}).items():
        assert got[k] > v, (k, got[k], v)
    if "params_keys" in step:
        assert sorted(got) == sorted(step["params_keys"]), sorted(got)
    if step.get("expect_no_mesh"):
        assert not [c for c in jobs.claims if c.startswith("cad-mesh-")], jobs.claims
    if step.get("no_record"):
        assert "record" not in reply


STEPS = {"run": run_step, "converge_time": converge_time, "converge": converge, "converge_space": converge_space,
         "same_record": same_record, "same_temperatures": same_temperatures, "version_identity": version_identity,
         "read_refused": read_refused, "refused": refused}
MODEL_STEPS = {"assembly": "build_assembly", "start": "start"}


def run_case(cid):
    case = CASES[cid]
    model, results = Model(case), {}
    for step in case["steps"]:
        if step["op"] in EDITS:
            getattr(model, step["op"])(step)
        elif step["op"] in MODEL_STEPS:
            getattr(model, MODEL_STEPS[step["op"]])(step)
        else:
            STEPS[step["op"]](model, step, results)


def test_steps_have_handlers():
    """Without any implementation: every op and quantity of the corpus has its handler here, and every case's
    documents build (the edits applied, each run step's document written)."""
    import inspect
    source = inspect.getsource(check_item) + inspect.getsource(converge) + inspect.getsource(converge_time)
    for case in CORPUS["cases"]:
        model = Model(case)
        for step in case["steps"]:
            op = step["op"]
            assert op in EDITS or op in MODEL_STEPS or op in STEPS, (case["id"], op)
            if op in EDITS:
                getattr(model, op)(step)
            elif op in MODEL_STEPS:
                getattr(model, MODEL_STEPS[op])(step)
            elif "study" in step and op in ("run", "refused", "converge", "converge_space"):
                doc = model.document(step["study"], step.get("also_studies", ()))
                assert doc["version"] == 14 and doc["studies"][-1]["id"] == STUDY
            for it in step.get("expect", []) + step.get("each_level", []):
                assert f'"{it["quantity"]}"' in source, (case["id"], it["quantity"])
            for e in step.get("errors", []):
                assert f'"{e["error"]}"' in inspect.getsource(level_error), (case["id"], e["error"])


@pytest.mark.parametrize("cid", WIRED or [pytest.param(None, marks=pytest.mark.skip(reason="no case wired yet"))])
def test_case(native, cid):
    run_case(cid)
