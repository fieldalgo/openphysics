# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 6a corpus (cad_physics_cases.json): each wired case, one
``test_case[<ID>]``, run through Studio's study runs (simcase.studio.cad_study.run, contract version 10
sections 9 and 10) and judged against the corpus's closed forms (cad_physics_oracle.py), bounds and
independent reference (cad_physics_reference.py) only.

A case's document is its fixture upgraded to version 6 by Studio's reader of steady heat (cad_heat), then
given the version 10 keys the corpus's steps set: materials, bodies, interfaces, conditions and one study
per run. Quantities read the record: values (heat, electric, or both for joule), the field (the mesh,
boundary faces, temperature per saved time, potential) and the mesh's volumes.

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
import cad_physics_reference as R  # noqa: E402
from cad_physics_oracle import evaluate  # noqa: E402

CORPUS = json.loads((HERE / "cad_physics_cases.json").read_text(encoding="utf-8"))
S4 = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items() if c["status"] == "wired")
STUDY = "study99"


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
    """The case's version 10 document, built step by step."""

    def __init__(self, case):
        from simcase.studio import cad_heat
        doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(CORPUS["fixtures"][case["start"]]))
        assert refusal is None, refusal
        self.doc = dict(doc, version=10, materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
        self.rho_c = {}
        self.start = case["start"]

    def set_material(self, step):
        n = len(self.doc["materials"]) + 1
        mid = f"mat9{n}"
        props = {k: step[k] for k in ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity")
                 if k in step}
        self.doc["materials"].append(dict(id=mid, name=f"Material {n}", **props))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append(dict(body=step["body"], material=mid))
        if "density" in step:
            self.rho_c[step["body"]] = step["density"] * step["specific_heat"]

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

    def edit_feature(self, step):
        (command,) = [c for c in self.doc["commands"] if c["id"] == step["feature"]]
        command.update(step["set"])

    def condition_on(self, faces):
        (c,) = [c for c in self.doc["conditions"] if sorted(c["faces"]) == sorted(faces)]
        return c["id"]

    def run(self, study, h_mm, tol=None):
        from simcase.studio import cad_study
        doc = copy.deepcopy(self.doc)
        doc["studies"] = [dict(id=STUDY, name="Study", **copy.deepcopy(study))]
        reply = cad_study.run(doc, STUDY, h_mm, tol, jobs=Jobs())
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
        return Record(reply["record"], doc)


class Record:
    def __init__(self, record, doc):
        self.record, self.doc = record, doc
        f = record["field"]
        arr = lambda text, d: np.frombuffer(base64.b64decode(text), dtype=d)  # noqa: E731
        self.nodes = arr(f["nodes_m"], "<f8").reshape(-1, 3)
        self.tets = arr(f["tetrahedra"], "<u4").reshape(-1, 4)
        self.regions = arr(f["regions"], "<u4")
        self.names = f["region_names"]
        self.faces = {t: arr(v, "<u4").reshape(-1, 3) for t, v in f["boundary_faces"].items()}
        temps = f.get("temperature_k")
        if isinstance(temps, list):
            self.temperature = [arr(t, "<f8") for t in temps]
            self.saved = list(f["saved_s"])
        elif temps is not None:
            self.temperature, self.saved = [arr(temps, "<f8")], None
        self.potential = arr(f["potential_v"], "<f8") if "potential_v" in f else None
        kind = doc["studies"][0]["kind"]
        values = record["values"]
        self.heat = values["heat"] if kind == "joule" else (values if kind == "transient_heat" else None)
        self.electric = values["electric"] if kind == "joule" else (values if kind == "electric" else None)

    def at(self, time_s):
        if self.saved is None:
            return self.temperature[0]
        (k,) = [i for i, s in enumerate(self.saved) if abs(s - time_s) <= 1e-9 * max(1.0, time_s)]
        return self.temperature[k]

    def grid(self, time_s):
        times = self.heat["times_s"]
        (k,) = [i for i, s in enumerate(times) if abs(s - time_s) <= 1e-9 * max(1.0, time_s)]
        return k

    def face_nodes(self, faces):
        return np.unique(np.concatenate([self.faces[f].ravel() for f in faces]))

    def body_nodes(self, body):
        return np.unique(self.tets[self.regions == self.names.index(body)].ravel())

    def face_area_m2(self, faces):
        total = 0.0
        for f in faces:
            p = self.nodes[self.faces[f]]
            total += 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
        return total

    def volume_m3(self, body):
        return self.record["mesh"]["bodies"][body]["volume_mm3"] * 1e-9


# ---- quantities ------------------------------------------------------------------------------------

def body_of(model):
    (body,) = [b["body"] for b in model.doc["bodies"]][:1]
    return body


def measure(model, rec, it, study):
    """The run's value of a corpus quantity (an array for nodal ones)."""
    q = it["quantity"]
    body = it.get("body", body_of(model))
    if q == "temperature_k_on_faces":
        return rec.at(it["time_s"])[rec.face_nodes(it["faces"])]
    if q == "temperature_k_in_body":
        return rec.at(it["time_s"])[rec.body_nodes(body)]
    if q == "mean_temperature_k":
        k = rec.grid(it["time_s"])
        return rec.heat["bodies"][body]["stored_j"][k] / (model.rho_c[body] * rec.volume_m3(body))
    if q == "stored_j":
        stored = rec.heat["bodies"][body]["stored_j"][rec.grid(it["time_s"])]
        if not it.get("since_start"):
            return stored
        return stored - model.rho_c[body] * study["initial_kelvin"] * rec.volume_m3(body)
    if q == "conditions_a":
        return rec.electric["conditions"][model.condition_on(it["faces"])]["a"] * it.get("factor", 1)
    if q == "interfaces_a":
        (entry,) = rec.electric["interfaces"].values()
        return entry["a"]
    if q == "power_w":
        return rec.electric["power_w"]
    if q == "outward_w":
        return sum(rec.heat["outward_w"][f] for f in it["faces"])
    if q == "potential_v_on_contact":
        a, b = it["bodies"]  # a bonded contact is interior: its nodes are those both bodies' tetrahedra share
        shared = np.intersect1d(rec.body_nodes(a), rec.body_nodes(b))
        assert len(shared), (a, b)
        return rec.potential[shared]
    raise AssertionError(f"no measure for {q}")


def within(got, want, tol):
    got = np.atleast_1d(np.asarray(got, dtype=float))
    if "abs" in tol:
        return float(np.max(np.abs(got - want))), tol["abs"]
    err = float(np.max(np.abs(got - want)))
    return err, tol["rel"] * abs(want)


def check_item(model, rec, it, study, results):
    q = it["quantity"]
    if q == "relative_to":
        want = results[it["label"]][it["of"]] * it["factor"]
        got = results["_last"][it["of"]]
        print(f"{q} {it['of']}: {got:.6g} against {want:.6g}, relative {abs(got - want) / abs(want):.3e}")
        assert abs(got - want) <= it["tol"]["rel"] * abs(want), (q, got, want)
        return
    if q == "record_history":
        before = results[it["label"]]["_record"]
        print(f"{q}: {history(before.record['document'], rec.doc)}")
        assert history(before.record["document"], rec.doc) == it["value"], q
        return
    if q == "mesh_key_differs_from":
        print(f"{q}: {rec.record['mesh_key'] != results[it['label']]['_record'].record['mesh_key']}")
        assert rec.record["mesh_key"] != results[it["label"]]["_record"].record["mesh_key"], q
        return
    if q == "potential_nodal_max_error_v":
        x = rec.nodes[:, "xyz".index(it["axis"])]
        want = np.array([evaluate(it["profile"], {**it["params"], "x": xi}) for xi in x])
        on = np.isfinite(rec.potential)
        err = float(np.max(np.abs(rec.potential[on] - want[on])))
        print(f"{q}: error {err:.4e} bound {it['tol']['abs']:.4e}")
        assert err <= it["tol"]["abs"], (q, err)
        return
    got = measure(model, rec, it, study)
    if "against" in it:  # EJ4: the current of a uniform field through the mesh's own volume, sigma V V_h / L^2
        p = it["params"]
        want = p["sigma"] * p["V"] * rec.volume_m3(body_of(model)) / p["L"] ** 2
    else:
        want = it.get("value")
    tol = it["tol"]
    if "rel_formula" in tol:  # EJ4: stage 4's relative volume bound, 1e-6 + s A_curved / V of the CAD measures
        m = S4["measures"][model.start]
        curved = sum(ev(f["area_mm2"]) for f in m["faces"].values() if f["surface"] != "plane")
        tol = {"rel": 1e-6 + deviation(rec) * curved / ev(m["volume_mm3"])}
    if it.get("volume_and_area") == "mesh":  # the closed form with the mesh's own volume and convecting area
        p = dict(it["params"])
        conv = [f for c in model.doc["conditions"] if c["kind"] == "convection" for f in c["faces"]]
        p["V"], p["A"] = rec.volume_m3(body_of(model)), rec.face_area_m2(conv)
        want = evaluate(it["formula"], p)
        check_chord(model, rec, conv)
    err, bound = within(got, want, tol)
    print(f"{q} at {it.get('time_s', '')}: error {err:.4e} bound {bound:.4e}")
    assert err <= bound, (q, it.get("time_s"), err, bound)
    results["_last"][q] = float(np.mean(got))


def check_chord(model, rec, faces):
    """The mesh's volume and convecting area within the stage 4 chord bounds of the CAD values."""
    m = S4["measures"][model.start]
    s = deviation(rec)
    v_cad = ev(m["volume_mm3"])
    v_h = rec.volume_m3(body_of(model)) * 1e9
    v_bound = 1e-6 * v_cad + s * ev(m["chord_volume_per_sag_mm2"])
    print(f"mesh volume: error {abs(v_h - v_cad):.4e} bound {v_bound:.4e} mm3")
    assert abs(v_h - v_cad) <= 1e-6 * v_cad + s * ev(m["chord_volume_per_sag_mm2"]), (v_h, v_cad, s)
    a_cad = sum(ev(m["faces"][f]["area_mm2"]) for f in faces)
    factor = sum(ev(m["faces"][f]["chord_area_per_sag_mm"]) for f in faces)
    a_h = rec.face_area_m2(faces) * 1e6
    print(f"mesh area: error {abs(a_h - a_cad):.4e} bound {1e-6 * a_cad + s * factor:.4e} mm2")
    assert abs(a_h - a_cad) <= 1e-6 * a_cad + s * factor, (a_h, a_cad, s)


def ev(text):
    """A stage 4 measures expression ('100*pi', '250*pi') as a float."""
    return float(eval(text, {"__builtins__": {}}, {"pi": math.pi, "sqrt": math.sqrt}))


def deviation(rec):
    """s: the largest deviation_mm of the run's curved tags (the PLC the run's mesh was built from)."""
    from simcase.studio import cad_replay
    solid = cad_replay.replay(rec.doc, for_mesh=True, h_mm=rec.record["settings"]["h_mm"],
                              curve_tolerance_mm=rec.record["settings"].get("curve_tolerance_mm"))
    assert solid.get("ok"), solid
    return max((c["deviation_mm"] for c in solid["plc"]["curved"]), default=0.0)


def history(recorded, current):
    """Contract version 10 section 10: a record is history when its document, with what the study does not
    read removed (names, other studies), differs from the current one."""
    def strip(doc):
        d = copy.deepcopy(doc)
        d.pop("name", None)
        for m in d.get("materials", []):
            m.pop("name", None)
        for s in d.get("studies", []):
            s.pop("name", None)
        return d
    return strip(recorded) != strip(current)


def balance(rec, rel):
    """The stored heat's change equals the heat let in summed over the intervals (rel of the change)."""
    heat = rec.heat
    times = heat["times_s"]
    stored = np.array(sum(np.array(b["stored_j"]) for b in heat["bodies"].values()))
    gen = sum(b["generated_w"] for b in heat["bodies"].values())
    inflow = [gen - sum(v[k] for v in heat["outward_w"].values()) for k in range(len(times) - 1)]
    let_in = np.concatenate([[0.0], np.cumsum(np.diff(times) * np.array(inflow))])
    change = stored - stored[0]
    scale = max(np.max(np.abs(change)), 1e-30)
    print(f"balance: {np.max(np.abs(change - let_in)) / scale:.3e} of the stored change (bound {rel:.0e})")
    assert np.max(np.abs(change - let_in)) <= rel * scale, (np.max(np.abs(change - let_in)), scale)


def order(values):
    """log2(|u2 - u3| / |u3 - u4|) of the last three levels' successive differences."""
    a, b, c = values[-3:]
    return math.log2(abs(a - b) / abs(b - c))


# ---- steps ---------------------------------------------------------------------------------------

def level_studies(study):
    time = study["time"]
    levels = time["steps"] if isinstance(time["steps"], list) else [time["steps"]]
    every = time.get("save_every", 1)
    everies = every if isinstance(every, list) else [every] * len(levels)
    for n, e in zip(levels, everies):
        s = copy.deepcopy(study)
        s["time"] = dict(end_s=time["end_s"], steps=n, **({"save_every": e} if e != 1 else {}))
        yield s


def output_value(model, rec, it, study):
    got = measure(model, rec, it, study)
    return float(np.mean(got)), got


def converge_time(model, step, results):
    outs = {i: [] for i in range(len(step["outputs"]))}
    for study in level_studies(step["study"]):
        rec = model.run(study, step["h_mm"], step.get("curve_tolerance_mm"))
        balance(rec, step["balance"]["rel"])
        for i, it in enumerate(step["outputs"]):
            outs[i].append(output_value(model, rec, it, study))
    for i, it in enumerate(step["outputs"]):
        means = [m for m, _ in outs[i]]
        o = order(means)
        print(f"{it['quantity']} at {it['time_s']}: order {o:.3f} (min {step['order_min_finest_triple']}), finest "
              f"{means[-1]:.6f} against {it['value']:.6f}")
        assert o >= step["order_min_finest_triple"], (it["quantity"], it["time_s"], o)
        if "tol" in it:  # an output may check the order only (TH1b)
            err, bound = within(outs[i][-1][1], it["value"], it["tol"])
            print(f"   finest error {err:.4e} bound {bound:.4e}")
            assert err <= bound, (it["quantity"], it["time_s"], err, bound)


def converge_space(model, step, results):
    outs = {i: [] for i in range(len(step["outputs"]))}
    for h in step["h_mm"]:
        rec = model.run(step["study"], h, step.get("curve_tolerance_mm"))
        balance(rec, step["balance"]["rel"])
        for i, it in enumerate(step["outputs"]):
            outs[i].append(output_value(model, rec, it, step["study"]))
    for i, it in enumerate(step["outputs"]):
        means = [m for m, _ in outs[i]]
        o = math.log2(abs(means[0] - means[1]) / abs(means[1] - means[2]))
        err, bound = within(outs[i][-1][1], it["value"], it["tol"])
        print(f"{it['quantity']}: h order {o:.3f} (min {step['order_min_successive_h']}), finest error {err:.4e} "
              f"bound {bound:.4e}")
        assert o >= step["order_min_successive_h"], (it["quantity"], o)
        assert err <= bound, (it["quantity"], err, bound)


def single_run(model, step, results):
    rec = model.run(step["study"], step["h_mm"], step.get("curve_tolerance_mm"))
    if rec.heat is not None and "balance" in step and "time" in step["study"]:
        balance(rec, step["balance"]["rel"])
    results["_last"] = {}
    for it in step.get("outputs", []) + step.get("expect", []):
        check_item(model, rec, it, step["study"], results)
    if "label" in step:
        results[step["label"]] = dict(results["_last"], _record=rec)


def converge_joule(model, step, results):
    errors = {i: [] for i in range(len(step["errors"]))}
    for h in step["h_mm"]:
        rec = model.run(step["study"], h)
        results["_last"] = {}
        for it in step["each_level"]:
            check_item(model, rec, it, step["study"], results)
        for i, e in enumerate(step["errors"]):
            x = rec.nodes[:, "xyz".index(e["axis"])]
            want = np.array([evaluate(e["profile"], {**e["params"], "x": xi}) for xi in x])
            errors[i].append(float(np.max(np.abs(rec.temperature[0] - want))))
    for i, e in enumerate(step["errors"]):
        v = errors[i]
        o = math.log2(v[-2] / v[-1])
        print(f"{e['error']}: {v}, order {o:.3f}, finest max {e['finest_max']:.4e}")
        if e.get("decreasing"):
            assert all(a > b for a, b in zip(v, v[1:])), v
        assert o >= e["order_min_finest_pair"], (v, o)
        assert v[-1] <= e["finest_max"], (v[-1], e["finest_max"])


def same_mesh_reference(model, step, results):
    """IV1: each run solved again on the record's own mesh by the independent reference."""
    tol = step["tol"]
    for r in step["runs"]:  # each run with the model of the case it names (its materials and conditions)
        model = Model(CASES[r["as"]])
        for s in CASES[r["as"]]["steps"]:
            if s["op"] in ("set_material", "set_condition", "set_interface"):
                getattr(model, s["op"])(s)
        k = model.doc["materials"][0]["thermal_conductivity"]
        rho_c = model.rho_c[body_of(model)]
        sigma = model.doc["materials"][0].get("electrical_conductivity")
        study = r["study"]
        rec = model.run(study, r["h_mm"])
        nodes, tets = rec.nodes, rec.tets
        fixed_t, potentials = {}, {}
        for c in model.doc["conditions"]:
            ids = rec.face_nodes(c["faces"])
            if c["kind"] == "fixed_temperature" and study["kind"] != "electric":
                fixed_t.update({int(i): float(c["kelvin"]) for i in ids})
            if c["kind"] == "potential" and study["kind"] != "transient_heat":
                potentials.update({int(i): float(c["volts"]) for i in ids})
        source = None
        if potentials:
            phi, reaction, density, power = R.electric(nodes, tets, np.full(len(tets), sigma), potentials)
            print(f"IV1 {r['as']}: potential {np.max(np.abs(rec.potential - phi)):.3e} V")
            assert np.max(np.abs(rec.potential - phi)) <= tol["potential_abs_v"], "potential"
            for c in model.doc["conditions"]:
                if c["kind"] == "potential":
                    want = reaction[rec.face_nodes(c["faces"])].sum()
                    got = rec.electric["conditions"][c["id"]]["a"]
                    print(f"IV1 {r['as']}: current {abs(got - want) / max(abs(want), 1e-30):.3e} relative")
                    assert abs(got - want) <= tol["current_rel"] * max(abs(want), 1e-30), (c["id"], got, want)
            source = density
        if "time" in study:
            n, end = study["time"]["steps"], study["time"]["end_s"]
            temps, _, _ = R.transient(nodes, tets, k, rho_c, np.full(len(nodes), study["initial_kelvin"]), end / n, n,
                                      fixed=fixed_t, source=source)
            want = temps[-1]
            got = rec.at(end)
        else:
            want, _ = R.steady(nodes, tets, k, fixed_t, source=source)
            got = rec.temperature[0]
        initial = study.get("initial_kelvin", float(np.min(want)))
        span = max(float(np.max(np.abs(want - initial))), float(np.ptp(want)), 1e-30)
        err = float(np.max(np.abs(got - want)))
        print(f"IV1 {r['as']}: temperature {err:.3e} K of span {span:.3e}")
        assert err <= tol["temperature_rel_of_span"] * span, (r["as"], err, span)


RUNS = {"transient": single_run, "electric": single_run, "transient_joule": single_run, "converge_time": converge_time,
        "converge_space": converge_space, "converge_joule": converge_joule, "same_mesh_reference": same_mesh_reference}


def run_case(case_id):
    case = CASES[case_id]
    model = Model(case)
    results = {"_last": {}}
    for step in case["steps"]:
        op = step["op"]
        if op in ("set_material", "set_condition", "set_interface", "edit_feature"):
            getattr(model, op)(step)
        else:
            RUNS[op](model, step, results)


@pytest.mark.parametrize("case_id", WIRED or ["none"])
def test_case(native, case_id):
    if case_id == "none":
        pytest.skip("no stage 6a case is wired yet")
    assert CASES[case_id]["runner"] == f"pytest:tests/simcase/test_cad_physics_runner.py::test_case[{case_id}]"
    run_case(case_id)
