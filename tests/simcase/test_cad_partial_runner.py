# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 7d-2 corpus (cad_partial_cases.json): each case, one ``test_case[<ID>]``, run
through Studio's study runs with the reuse of contract stage 7d-2 (docs/packages/simcase/cad_stage7d2.md).

Every case follows the corpus's procedure: run the document, make the edit, run again with the kept entries,
then run the edited document again with ``"reuse": false`` (section 6), which reuses nothing. The reusing run's
record must equal that full recompute byte for byte apart from ``run`` and ``measured`` (section 4), and its
``measured.reuse`` must list exactly the stages the case names as reused and recomputed, with their reasons
(section 5). The closed-form cases (PX) also judge the record's values against the corpus's closed forms.
Times are printed as measured, never judged.

No case lists a geometry stage: geometry is replayed in every run of this stage, and ``keys.geometry`` is
absent (contract sections 3.1 and 5). Each stage's reason is the first that
applies in section 5's order, and a unit that no other unit reads is never kept (the coordinator's ruling of
2026-12-17), so every expected reason is a single one.

``test_case`` uses the guard of the other CAD runners: without OPENPHYSICS_CAD_WORKER (or the worker on PATH)
and the compiled mesher (the ``native`` fixture) it is skipped, and a skip is not a pass. The tests that need no
implementation (test_runners_cover_the_corpus, test_documents_are_version_15) run without them.

The implementation's Python names are used in one helper each: ``run`` (a study run, with ``reuse`` passed as
the keyword ``reuse``), ``sweep_job`` (the run route, ``"reuse"`` in the request), ``clear_kept`` (each case
starts from an empty store) and ``alter_kept`` (PR10), as track C named them.
"""
import copy
import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_partial_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PHYSICS = json.loads((HERE / "cad_physics_cases.json").read_text(encoding="utf-8"))
VERSION = 15
STUDY = "study999"
PLATE = "body3/extrude2/sketch1"
LEFT, RIGHT, START, END, TOP = (f"{PLATE}/side/left", f"{PLATE}/side/right", f"{PLATE}/start", f"{PLATE}/end",
                                f"{PLATE}/side/top")
REASONS = {"no_entry", "upstream", "check_failed", "not_kept", "disabled"}
STAGES = {"geometry", "mesh", "solve", "transfer", "factorization"}
# a factorization is never kept across runs (Q3); the contract's section 7 writes no_entry for PR3's
NO_FACTORIZATION = {"not_kept", "no_entry"}


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


# ---- the implementation's entry points, one helper each ------------------------------------------------------

def run(doc, h_mm, reuse=True):
    """Studio's study run of the document's last study (a steady heat run when it has none)."""
    from simcase.studio import cad_heat, cad_study
    kw = {} if reuse else {"reuse": False}
    t0 = time.perf_counter()
    if doc["studies"]:
        reply = cad_study.run(doc, doc["studies"][-1]["id"], h_mm, None, jobs=Jobs(), **kw)
    else:
        reply = cad_heat.run(doc, h_mm, jobs=Jobs(), **kw)
    print(f"run h {h_mm} reuse {reuse}: {time.perf_counter() - t0:.3f} s (measured, not judged)")
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return reply["record"]


def sweep_job(doc, h_mm, reuse=True):
    """A sweep through POST /api/model3d/cad/runs, polled to its end."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    c = TestClient(app)
    body = dict(doc=doc, h_mm=h_mm, study=doc["studies"][-1]["id"], **({} if reuse else {"reuse": False}))
    started = c.post("/api/model3d/cad/runs", json=body).json()
    assert started.get("ok"), started
    while True:
        view = c.get(f"/api/model3d/cad/runs/{started['run']}").json()
        if view.get("status") != "running":
            assert view.get("status") == "done", {k: view.get(k) for k in ("status", "code", "path", "params")}
            return view["record"]
        time.sleep(0.02)


def alter_kept(unit):
    """PR10: change the stored key of every kept entry of ``unit`` so that its check fails (section 6: its stored
    key differs from the key asked for). The server's store holds each entry with its unit as ``of``."""
    from simcase.studio import cad_reuse
    altered = 0
    for entry in cad_reuse.STORE.entries.values():
        if entry["of"] == unit:
            entry["key"] = "0" * 64
            altered += 1
    assert altered, f"no kept entry of {unit}"


def clear_kept():
    """Drop every kept entry and the mesh cache, so that each case starts from an empty store."""
    from simcase.studio import cad_reuse
    cad_reuse.clear()


# ---- documents -----------------------------------------------------------------------------------------------

def plate():
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(PHYSICS["fixtures"]["plate"]))
    assert refusal is None, refusal
    return {k: doc[k] for k in ("next_id", "workplanes", "commands")}


def part_document(material, conditions, studies=()):
    """A version 15 part document of the plate (body3, one material); conditions as (kind, faces, values)."""
    g = plate()
    return {"format": "openphysics-cad", "version": VERSION, "name": "Acceptance part", "unit": "mm",
            "next_id": g["next_id"], "files": [], "workplanes": g["workplanes"], "commands": g["commands"],
            "materials": [dict(id="mat91", name="Material mat91", **material)],
            "bodies": [{"body": "body3", "material": "mat91"}], "interfaces": [],
            "conditions": [dict(id=f"bc9{i + 1}", kind=kind, **values, faces=list(faces), unresolved=[])
                           for i, (kind, faces, values) in enumerate(conditions)],
            "studies": copy.deepcopy(list(studies))}


def assembly_document(parts, instances, materials, conditions, studies=()):
    """A version 15 assembly: ``parts`` {definition: plate}, ``instances`` [(id, part, translation)], every
    instance fixed, ``materials`` {definition: properties} on each definition's body."""
    g = plate()
    defs = [{"id": p, "name": p, "next_id": g["next_id"], "files": [], "workplanes": g["workplanes"],
             "commands": copy.deepcopy(g["commands"])} for p in parts]
    insts = [dict(id=i, part=p, **({"placement": {"translation": list(t)}} if any(t) else {}))
             for i, p, t in instances]
    return {"format": "openphysics-cad", "version": VERSION, "kind": "assembly", "name": "Acceptance assembly",
            "unit": "mm", "next_id": 1000, "parts": defs, "instances": insts,
            "constraints": [{"id": f"ac{k + 1}", "kind": "fixed", "instance": i} for k, (i, _, _) in
                            enumerate(instances)],
            "materials": [dict(id=f"mat{p}", name=f"Material {p}", **m) for p, m in materials.items()],
            "bodies": [{"body": f"{p}:body3", "material": f"mat{p}"} for p in materials],
            "interfaces": [],
            "conditions": [dict(id=f"bc{k + 1}", kind=kind, **values, faces=list(faces), unresolved=[])
                           for k, (kind, faces, values) in enumerate(conditions)],
            "studies": copy.deepcopy(list(studies))}


def command(doc, op, part=None):
    """A command of the plate (``sketch`` or ``extrude``), of a part definition in an assembly."""
    commands = doc["commands"] if part is None else next(p for p in doc["parts"] if p["id"] == part)["commands"]
    return next(c for c in commands if c["op"] == op)


def set_constraint(doc, part, cid, value):
    next(c for c in command(doc, "sketch", part)["constraints"] if c["id"] == cid)["value"] = value


def material(doc, mid):
    return next(m for m in doc["materials"] if m["id"] == mid)


def condition(doc, kind, faces):
    return next(c for c in doc["conditions"] if c["kind"] == kind and c["faces"] == list(faces))


def study(sid, kind, **keys):
    return {"id": sid, "name": sid, "kind": kind, **keys}


HEAT_MATERIAL = {"thermal_conductivity": 10.0, "density": 2000.0, "specific_heat": 500.0}
SOLID = dict(HEAT_MATERIAL, young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
TIME = {"end_s": 2.0, "steps": 10}


def pr1_document():
    """The plate's steady heat: side/left at 400 K, side/right at 300 K, k 10 W/(m K)."""
    return part_document(HEAT_MATERIAL, [("fixed_temperature", [LEFT], {"kelvin": 400.0}),
                                         ("fixed_temperature", [RIGHT], {"kelvin": 300.0})])


def pr2_document(structure_mesh=None, coupled=False):
    """A thermo_structural study over a transient heat study: the end (z = 5 mm) held at 400 K from 300 K, the
    plate fixed on side/left and pulled by 10 kN on side/right; the structure on its own mesh when
    ``structure_mesh`` is given (PR3), thermo-elastically coupled when ``coupled`` (PR8)."""
    heat = study("heat1", "transient_heat", initial_kelvin=300.0, time=dict(TIME))
    keys = {"reference_kelvin": 300.0, "heat": "heat1"}
    if structure_mesh:
        keys["mesh"] = {"h_mm": structure_mesh}
    if coupled:
        keys["coupling"] = {"thermoelastic": True}
    conditions = [("fixed_temperature", [END], {"kelvin": 400.0}), ("fixed", [LEFT], {}),
                  ("force", [RIGHT], {"fx": 1e4, "fy": 0.0, "fz": 0.0})]
    return part_document(SOLID, conditions, [heat, study(STUDY, "thermo_structural", **keys)])


def pr5_document():
    """Two instances of partdef1 and one of partdef2 stacked along z, bonded face to face; steady heat from
    inst1's start at 400 K to inst3's end at 300 K."""
    return assembly_document(["partdef1", "partdef2"],
                             [("inst1", "partdef1", (0, 0, 0)), ("inst2", "partdef1", (0, 0, 5)),
                              ("inst3", "partdef2", (0, 0, 10))],
                             {"partdef1": HEAT_MATERIAL, "partdef2": HEAT_MATERIAL},
                             [("fixed_temperature", [f"inst1:{START}"], {"kelvin": 400.0}),
                              ("fixed_temperature", [f"inst3:{END}"], {"kelvin": 300.0})])


def pr7_document():
    """One-way joule (no table of sigma): 0.1 V along the plate, both ends at 300 K, its top cooled at
    h 10 W/(m2 K) to 300 K."""
    conditions = [("potential", [LEFT], {"volts": 0.1}), ("potential", [RIGHT], {"volts": 0.0}),
                  ("fixed_temperature", [LEFT, RIGHT], {"kelvin": 300.0}),
                  ("convection", [TOP], {"coefficient": 10.0, "ambient_kelvin": 300.0})]
    return part_document(dict(HEAT_MATERIAL, electrical_conductivity=1e5), conditions, [study(STUDY, "joule")])


def series_document():
    """PX1, PX2, PX5: AS4's stack with two part definitions, partdef2's instance on partdef1's end."""
    s = CASES["PX1"]["setup"]["material"]
    return assembly_document(["partdef1", "partdef2"],
                             [("inst1", "partdef1", (0, 0, 0)), ("inst2", "partdef2", (0, 0, 5))],
                             {"partdef1": dict(HEAT_MATERIAL, **s["inst1"]),
                              "partdef2": dict(HEAT_MATERIAL, **s["inst2"])},
                             [("fixed_temperature", [f"inst1:{START}"], {"kelvin": 400.0}),
                              ("fixed_temperature", [f"inst2:{END}"], {"kelvin": 300.0})])


def parallel_document():
    """PX3, PX4: two plates 10 mm apart along y, 0.1 V along each."""
    m = dict(HEAT_MATERIAL, electrical_conductivity=1e5)
    conditions = [c for i in ("inst1", "inst2") for c in (("potential", [f"{i}:{LEFT}"], {"volts": 0.1}),
                                                          ("potential", [f"{i}:{RIGHT}"], {"volts": 0.0}))]
    return assembly_document(["partdef1", "partdef2"],
                             [("inst1", "partdef1", (0, 0, 0)), ("inst2", "partdef2", (0, 20, 0))],
                             {"partdef1": m, "partdef2": dict(m)}, conditions, [study(STUDY, "electric")])


def te1_document():
    """PX6: TE1, the plate heated to a uniform 400 K (side/top held, the rest insulated), EL1's symmetry planes,
    reference 300 K."""
    conditions = [("symmetry", [LEFT], {}), ("symmetry", [f"{PLATE}/side/bottom"], {}), ("symmetry", [START], {}),
                  ("fixed_temperature", [TOP], {"kelvin": 400.0})]
    return part_document(SOLID, conditions, [study(STUDY, "thermo_structural", reference_kelvin=300.0)])


# ---- the record and its reuse --------------------------------------------------------------------------------

def bare(record):
    """The record as compared (section 4): every key but run and measured, serialized in its own key order."""
    return json.dumps({k: v for k, v in record.items() if k not in ("run", "measured")})


def reuse_of(record):
    """``measured.reuse`` (or a sweep point's ``reuse``) checked against section 5's shape."""
    r = record["reuse"] if "reuse" in record else record["measured"]["reuse"]
    assert set(r) == {"keys", "reused", "recomputed"}, sorted(r)
    assert set(r["keys"]) == {"meshes", "units", "transfers"}, sorted(r["keys"])  # no geometry (section 3.1)
    for e in r["reused"]:
        assert set(e) == {"stage", "of", "key", "saved_s"} and e["stage"] in STAGES, e
        assert isinstance(e["of"], str), e
        assert e["stage"] != "factorization", e  # never kept across runs (Q3)
    for e in r["recomputed"]:
        assert set(e) == {"stage", "of", "reason"} and e["stage"] in STAGES and isinstance(e["of"], str), e
        assert e["reason"] in REASONS, e
    assert all(e["stage"] != "geometry" for e in r["reused"] + r["recomputed"]), r
    return r


def same_record(got, full):
    assert json.loads(bare(got)) == json.loads(bare(full))
    assert bare(got) == bare(full)


def judge(record, reused, recomputed, factorization=None):
    """``reused`` [(stage, of)] and ``recomputed`` {(stage, of): {reasons}} are the case's whole lists apart from
    factorizations. Those are judged only when ``factorization`` (the accepted reasons) is given: then every
    factorization entry is recomputed with one of them, and there is at least one."""
    r = reuse_of(record)

    def match(entries, want):
        got = {}
        for e in entries:
            if e["stage"] == "factorization":
                continue
            spec = (e["stage"], e["of"])
            assert spec in want and spec not in got, (e, sorted(want))
            got[spec] = e
        assert set(got) == set(want), (sorted(got), sorted(want))
        return got

    match(r["reused"], set(reused))
    for spec, e in match(r["recomputed"], set(recomputed)).items():
        assert e["reason"] in recomputed[spec], (e, recomputed[spec])
    facts = [e for e in r["recomputed"] if e["stage"] == "factorization"]
    if factorization is not None:
        assert facts and all(e["reason"] in factorization for e in facts), facts
    print(f"reused {[(e['stage'], e['of']) for e in r['reused']]}, "
          f"recomputed {[(e['stage'], e['of'], e['reason']) for e in r['recomputed']]}")
    return r


def edit_and_judge(doc, edit, h_mm, reused, recomputed, factorization=None):
    """The corpus's procedure: the run, the edit, the reusing run, the full recompute of the edited document."""
    before = run(doc, h_mm)
    edited = copy.deepcopy(doc)
    edit(edited)
    after = run(edited, h_mm)
    full = run(edited, h_mm, reuse=False)
    same_record(after, full)
    disabled(full)
    judge(after, reused, recomputed, factorization)
    return before, after


def disabled(record):
    """A ``"reuse": false`` run: nothing reused, every stage recomputed with reason disabled (section 6)."""
    r = reuse_of(record)
    assert r["reused"] == [] and r["recomputed"], r
    assert all(e["reason"] == "disabled" for e in r["recomputed"]), r["recomputed"]


def summary(record):
    from simcase.studio import cad_sweep
    return dict(cad_sweep.record_summary(record))


def on(doc, head, face):
    """The summary name of a condition's rate on ``face``: ``head/<the condition's ID>``, the condition being the
    potential for a current and the held temperature for a heat rate."""
    kind = {"conditions_a": "potential", "conditions_w": "fixed_temperature"}[head]
    (cid,) = [c["id"] for c in doc["conditions"] if face in c["faces"] and c["kind"] == kind]
    return f"{head}/{cid}"


def near(got, want, rel):
    err = abs(got - want)
    print(f"  {got!r} against {want!r}: {err:.3e}")
    assert err <= rel * abs(want), (got, want, rel)


# ---- the cases -----------------------------------------------------------------------------------------------

RUNNERS = {}


def case(cid, documents):
    def register(f):
        RUNNERS[cid] = f
        f.documents = documents
        return f
    return register


# section 5: ``of`` is always a string, a mesh's or a transfer's the decimal index in version 15's order
MESH, HEAT, STRUCTURE, ELECTRIC = ("mesh", "0"), ("solve", "heat"), ("solve", "structure"), ("solve", "electric")
NEW = {"no_entry"}


@case("PR1", lambda: [pr1_document()])
def pr1():
    edit_and_judge(pr1_document(), lambda d: material(d, "mat91").update(thermal_conductivity=20.0), 2,
                   [MESH], {HEAT: {"not_kept"}})


@case("PR2", lambda: [pr2_document()])
def pr2():
    edit_and_judge(pr2_document(), lambda d: condition(d, "force", [RIGHT]).update(fx=2e4), 2,
                   [MESH, HEAT], {STRUCTURE: {"not_kept"}}, NO_FACTORIZATION)


@case("PR3", lambda: [pr2_document(structure_mesh=3)])
def pr3():
    def support(d):
        condition(d, "fixed", [LEFT])["faces"] = [LEFT, f"{PLATE}/side/bottom"]
    edit_and_judge(pr2_document(structure_mesh=3), support, 2,
                   [("mesh", "0"), ("mesh", "1"), HEAT, ("transfer", "0")], {STRUCTURE: {"not_kept"}},
                   NO_FACTORIZATION)


@case("PR4", lambda: [pr2_document()])
def pr4():
    edit_and_judge(pr2_document(), lambda d: condition(d, "fixed_temperature", [END]).update(kelvin=450.0), 2,
                   [MESH], {HEAT: NEW, STRUCTURE: {"not_kept"}}, NO_FACTORIZATION)


@case("PR5", lambda: [pr5_document()])
def pr5():
    edit_and_judge(pr5_document(), lambda d: command(d, "extrude", "partdef2").update(depth=8), 2,
                   [], {MESH: NEW, HEAT: {"not_kept"}})


@case("PR6", lambda: [pr5_document()])
def pr6():
    def move(d):
        d["instances"][2]["placement"] = {"translation": [2, 0, 10]}
    edit_and_judge(pr5_document(), move, 2, [], {MESH: NEW, HEAT: {"not_kept"}})


@case("PR7", lambda: [pr7_document()])
def pr7():
    edit_and_judge(pr7_document(), lambda d: condition(d, "convection", [TOP]).update(coefficient=20.0), 2,
                   [MESH, ELECTRIC], {HEAT: {"not_kept"}})


@case("PR8", lambda: [pr2_document(coupled=True)])
def pr8():
    edit_and_judge(pr2_document(coupled=True), lambda d: material(d, "mat91").update(young_modulus=1e11), 2,
                   [MESH], {("solve", "coupled"): {"not_kept"}})


def pr9_document():
    doc = pr2_document()
    force = condition(doc, "force", [RIGHT])
    doc["studies"].append({"id": "study990", "name": "Sweep", "kind": "sweep", "study": STUDY,
                           "parameter": {"kind": "condition", "condition": force["id"], "key": "fx"},
                           "values": [force["fx"], 2e4, 3e4]})
    return doc


@case("PR9", lambda: [pr9_document()])
def pr9():
    """A sweep over the structural load: from the second point on, the upstream heat reused and the structure
    recomputed per point; the sweep's record equal to the one of a sweep with nothing reused."""
    doc = pr9_document()
    got = sweep_job(doc, 2)
    full = sweep_job(doc, 2, reuse=False)
    same_record(got, full)
    assert "reuse" not in got["measured"], "a sweep record has no reuse of its own (section 5)"
    points = got["measured"]["points"]
    assert len(points) == len(doc["studies"][-1]["values"])
    for point in full["measured"]["points"]:
        disabled(point)
    for k, point in enumerate(points):
        if k == 0:
            r = reuse_of(point)
            assert {"stage": "solve", "of": "structure", "reason": "not_kept"} in r["recomputed"], r
        else:
            judge(point, [MESH, HEAT], {STRUCTURE: {"not_kept"}}, NO_FACTORIZATION)


@case("PR10", lambda: [pr2_document()])
def pr10():
    doc = pr2_document()
    run(doc, 2)
    alter_kept("heat")
    got = run(doc, 2)
    full = run(doc, 2, reuse=False)
    same_record(got, full)
    judge(got, [MESH], {HEAT: {"check_failed"}, STRUCTURE: {"not_kept"}}, NO_FACTORIZATION)


@case("PR11", lambda: [pr1_document()])
def pr11():
    doc = pr1_document()
    for h_mm in (2, 3, 4, 5, 6):  # five distinct meshes past the four kept, h_mm 2 first (the case's title)
        run(doc, h_mm)
    got = run(doc, 2)
    same_record(got, run(doc, 2, reuse=False))
    judge(got, [], {MESH: NEW, HEAT: {"not_kept"}})


@case("PR12", lambda: [pr1_document()])
def pr12():
    doc = pr1_document()
    first = run(doc, 2)
    second = run(doc, 2, reuse=False)
    disabled(second)
    same_record(second, first)
    third = run(doc, 2)
    same_record(third, first)
    judge(third, [MESH], {HEAT: {"not_kept"}})


ALL_FACES = [START, END, f"{PLATE}/side/bottom", RIGHT, TOP, LEFT]


def pr13_document():
    """C3F's bar without the thermoelastic coupling: a joule study with a table of sigma, insulated, 0.02 V along
    it, 100 steps to 1000 s, read by a thermo_structural study (reference 300 K) fixed on every face."""
    s = CASES["PR13"]["setup"]
    joule = study("joule1", "joule", **copy.deepcopy(s["joule"]))
    thermo = study(STUDY, "thermo_structural", reference_kelvin=300.0, heat="joule1")
    conditions = [("potential", [LEFT], {"volts": 0.02}), ("potential", [RIGHT], {"volts": 0.0}),
                  ("fixed", ALL_FACES, {})]
    return part_document(copy.deepcopy(s["material"]), conditions, [joule, thermo])


def pr13_values(doc, record):
    e = CASES["PR13"]["expect"]
    want, tol = e["closed_form"], e["tol"]
    s = summary(record)
    for name in ("bodies/body3/minimum_k", "bodies/body3/maximum_k"):
        assert abs(s[name] - want["temperature_k"]) <= tol["temperature_k_abs"], (name, s[name])
    near(abs(s[on(doc, "conditions_a", LEFT)]), want["current_a"], tol["current_rel"])
    for name in ("bodies/body3/min_principal_pa", "bodies/body3/max_principal_pa"):
        near(s[name], want["principal_pa"], tol["principal_rel"])


@case("PR13", lambda: [pr13_document()])
def pr13():
    """The loop is kept as one unit because the structure reads it (the coordinator's ruling of 2026-12-17)."""
    def supports(d):
        d["conditions"] = [c for c in d["conditions"] if c["kind"] != "fixed"]
        d["conditions"] += [{"id": f"bc8{k}", "kind": "symmetry", "faces": [f], "unresolved": []}
                            for k, f in enumerate(ALL_FACES)]
    doc = pr13_document()
    edited = copy.deepcopy(doc)
    supports(edited)
    before, after = edit_and_judge(doc, supports, 2, [MESH, ("solve", "coupled")], {STRUCTURE: {"not_kept"}},
                                   NO_FACTORIZATION)
    pr13_values(doc, before)
    pr13_values(edited, after)


def series_values(doc, record, expect):
    s = summary(record)
    q = expect["Q_w"]
    near(s[on(doc, "conditions_w", f"inst1:{START}")], -q, 1e-9)
    near(s[on(doc, "conditions_w", f"inst2:{END}")], q, 1e-9)
    near(s["interfaces_w/~inst1:body3|inst2:body3"], q, 1e-9)
    near(s["bodies/inst1:body3/minimum_k"], expect["interface_k"], 1e-9)
    near(s["bodies/inst2:body3/maximum_k"], expect["interface_k"], 1e-9)
    assert abs(s["balance_w"]) <= 1e-9 * q, s["balance_w"]


@case("PX1", lambda: [series_document()])
def px1():
    e = CASES["PX1"]["expect"]
    before, after = edit_and_judge(series_document(), lambda d: command(d, "extrude", "partdef2").update(depth=8),
                                   2, [], {MESH: NEW, HEAT: {"not_kept"}})
    series_values(series_document(), before, e["before"])
    series_values(series_document(), after, e["after"])


@case("PX2", lambda: [series_document()])
def px2():
    _, after = edit_and_judge(series_document(),
                              lambda d: material(d, "matpartdef2").update(thermal_conductivity=20.0), 2,
                              [MESH], {HEAT: {"not_kept"}})
    series_values(series_document(), after, CASES["PX2"]["expect"]["after"])


def currents(doc, record, want):
    s = summary(record)
    for inst, amps in want.items():
        near(abs(s[on(doc, "conditions_a", f"{inst}:{LEFT}")]), amps, 1e-9)
        near(abs(s[on(doc, "conditions_a", f"{inst}:{RIGHT}")]), amps, 1e-9)


@case("PX3", lambda: [parallel_document()])
def px3():
    e = CASES["PX3"]["expect"]
    before, after = edit_and_judge(parallel_document(), lambda d: set_constraint(d, "partdef2", "height", 6), 2,
                                   [], {MESH: NEW, ELECTRIC: {"not_kept"}})
    currents(parallel_document(), before, e["before_a"])
    currents(parallel_document(), after, e["after_a"])


@case("PX4", lambda: [parallel_document()])
def px4():
    _, after = edit_and_judge(parallel_document(),
                              lambda d: material(d, "matpartdef2").update(electrical_conductivity=5e4), 2,
                              [MESH], {ELECTRIC: {"not_kept"}})
    currents(parallel_document(), after, CASES["PX4"]["expect"]["after_a"])


@case("PX5", lambda: [series_document()])
def px5():
    before, after = edit_and_judge(series_document(), lambda d: command(d, "extrude", "partdef2").update(depth=5),
                                   2, [MESH], {HEAT: {"not_kept"}})
    assert reuse_of(after)["keys"] == reuse_of(before)["keys"]
    same_record(after, before)


def face_mean_x_mm(record, face):
    """The area-weighted mean x displacement (mm) of a face of the study's own mesh."""
    from base64 import b64decode
    f = record["field"]
    nodes = np.frombuffer(b64decode(f["nodes_m"]), "<f8").reshape(-1, 3)
    raw = f["displacement_m"]
    u = np.frombuffer(b64decode(raw[-1] if isinstance(raw, list) else raw), "<f8").reshape(-1, 3)
    tris = np.frombuffer(b64decode(f["boundary_faces"][face]), "<u4").reshape(-1, 3).astype(np.int64)
    p = nodes[tris]
    a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return float((u[tris, 0].mean(axis=1) * a).sum() / a.sum() * 1e3)


@case("PX6", lambda: [te1_document()])
def px6():
    e = CASES["PX6"]["expect"]
    before, after = edit_and_judge(te1_document(), lambda d: material(d, "mat91").update(thermal_expansion=2.4e-5),
                                   2, [MESH, HEAT], {STRUCTURE: {"not_kept"}}, {"not_kept"})
    near(face_mean_x_mm(before, RIGHT), e["before"]["face_mean_x_mm_side_right"], 1e-9)
    near(face_mean_x_mm(after, RIGHT), e["after"]["face_mean_x_mm_side_right"], 1e-9)


# ---- without any implementation -----------------------------------------------------------------------------

def test_runners_cover_the_corpus():
    assert sorted(RUNNERS) == sorted(CASES), (sorted(RUNNERS), sorted(CASES))


def test_documents_are_version_15():
    for cid, f in RUNNERS.items():
        for doc in f.documents():
            assert doc["version"] == VERSION, cid
            ids = [c["id"] for c in doc["conditions"]]
            assert len(ids) == len(set(ids)), (cid, ids)


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case(native, cid):
    clear_kept()
    RUNNERS[cid]()
