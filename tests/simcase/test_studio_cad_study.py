# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Study runs of a CAD document (cad_document_v10.md sections 9 and 10, draft): transient heat, steady
electric conduction and Joule heating, through cad_study.run.

The models are the stage 6a acceptance fixtures (data/cad_physics_fixtures.json, a copy of track E's
registered fixtures: a 20 x 10 x 5 mm plate, a cylinder r 5 mm, 10 mm long, and two 20 x 10 x 5 mm
blocks stacked and bonded), made version 10 here by the upgrade of cad_heat and the new keys, since
Studio's version 10 reader is track A's. Closed forms on them: the plate's resistance L / (sigma A)
and Joule power V I, exact for P1 (a linear potential); an insulated plate under current warms at
q / (rho c) exactly under backward Euler; two blocks in series carry V / (L1/(sigma1 A) + L2/(sigma2 A)).
The heat ledger of a transient run closes interval by interval (stored heat change plus outward heat
equals generated heat).

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not
passed.
"""
import copy
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_heat, cad_replay, cad_study

FIXTURES = json.loads((Path(__file__).parent / "data" / "cad_physics_fixtures.json").read_text())
LEFT, RIGHT = "body3/extrude2/sketch1/side/left", "body3/extrude2/sketch1/side/right"
START = "body3/extrude2/sketch1/start"
SIGMA, V, L, A, RHO_C = 1e5, 0.1, 0.02, 5e-5, 1e6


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


def material(mid="mat90", **extra):
    out = dict(id=mid, name="Bar", thermal_conductivity=10.0, density=2000.0, specific_heat=500.0,
               electrical_conductivity=SIGMA)
    out.update(extra)
    return {k: v for k, v in out.items() if v is not None}


def document(fixture, conditions, study, materials=None, bodies=None, interfaces=()):
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES[fixture]))
    assert refusal is None, refusal
    doc = dict(doc, version=10, materials=materials or [material()],
               bodies=bodies or [dict(body="body3", material="mat90")], interfaces=list(interfaces),
               conditions=[dict(c, unresolved=[]) for c in conditions],
               studies=[dict(dict(id="study99", name="Study"), **study)])
    return doc


def run(doc, h=2.0):
    return cad_study.run(doc, "study99", h, None, jobs=Jobs())


POTENTIALS = [dict(id="bc91", kind="potential", volts=V, faces=[LEFT]),
              dict(id="bc92", kind="potential", volts=0.0, faces=[RIGHT])]


def test_the_plate_carries_sigma_a_v_over_l(native):
    reply = run(document("plate", POTENTIALS, dict(kind="electric")))
    assert reply["ok"], reply
    record = reply["record"]
    assert list(record) == ["result", "run", "document", "study", "settings", "mesh_key", "mesh", "versions", "values",
                            "maps", "field", "surface"]
    assert record["result"] == "cad-electric-v1" and record["study"] == "study99"
    assert record["versions"]["analysis_adapter"] == 1 and "galerkin" in record["versions"]
    values, current = record["values"], SIGMA * A * V / L
    assert values["conditions"]["bc91"] == dict(a=pytest.approx(current, rel=1e-9), v=V)
    assert values["conditions"]["bc92"]["a"] == pytest.approx(-current, rel=1e-9)
    assert values["outward_a"][LEFT] == pytest.approx(-current, rel=1e-9)
    assert abs(values["balance_a"]) <= 1e-9 * current
    assert values["power_w"] == pytest.approx(V * current, rel=1e-9)
    assert values["bodies"]["body3"]["joule_w"] == pytest.approx(V * current, rel=1e-9)
    assert values["bodies"]["body3"]["maximum_v"] == pytest.approx(V, abs=1e-12)
    assert record["field"]["conducting_regions"] == ["body3"] and "temperature_k" not in record["field"]


def test_steady_joule_heat_leaves_the_plate_as_it_is_made(native):
    fixed = [dict(id="bc94", kind="fixed_temperature", kelvin=300, faces=[LEFT, RIGHT])]
    reply = run(document("plate", POTENTIALS + fixed, dict(kind="joule")))
    assert reply["ok"], reply
    values = reply["record"]["values"]
    assert reply["record"]["result"] == "cad-joule-v1" and list(values) == ["electric", "heat"]
    power = values["electric"]["power_w"]
    assert values["heat"]["bodies"]["body3"]["generated_w"] == pytest.approx(power, rel=1e-9)
    assert abs(values["heat"]["balance_w"]) <= 1e-9 * power
    assert values["heat"]["conditions_w"]["bc94"] == pytest.approx(power, rel=1e-9)


def test_an_insulated_plate_under_current_warms_at_q_over_rho_c(native):
    study = dict(kind="joule", initial_kelvin=300, time=dict(end_s=4.0, steps=8, save_every=2))
    reply = run(document("plate", POTENTIALS, study))
    assert reply["ok"], reply
    record = reply["record"]
    heat, q = record["values"]["heat"], SIGMA * (V / L) ** 2
    times = np.array(heat["times_s"])
    assert np.allclose(times, np.linspace(0, 4, 9), rtol=0, atol=1e-15)
    assert np.allclose(heat["bodies"]["body3"]["maximum_k"], 300 + q * times / RHO_C, rtol=1e-9, atol=0)
    assert np.allclose(heat["bodies"]["body3"]["minimum_k"], 300 + q * times / RHO_C, rtol=1e-9, atol=0)
    assert record["field"]["saved_s"] == [0.0, 1.0, 2.0, 3.0, 4.0] and len(record["field"]["temperature_k"]) == 5
    assert len(record["surface"]["temperature"]) == 5
    assert max(map(abs, heat["balance_w"])) <= 1e-9 * q * A * L and heat["level_error_k"] <= 1e-6 * 304


def test_a_step_at_t0_and_the_ledger_of_a_transient_run(native):
    fixed = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
    study = dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=0.5, steps=10))
    reply = run(document("plate", fixed, study, materials=[material(electrical_conductivity=None)]), h=1.0)
    assert reply["ok"], reply
    heat = reply["record"]["values"]
    assert reply["record"]["result"] == "cad-transient-heat-v1"
    stored, dt = np.array(heat["bodies"]["body3"]["stored_j"]), 0.05
    inflow = -np.array(heat["conditions_w"]["bc95"])
    assert np.all(inflow > 0) and inflow[0] > inflow[-1]
    assert np.allclose(np.diff(stored) / dt, inflow, rtol=1e-9, atol=0)
    assert len(heat["outward_w"][START]) == 10 and len(heat["times_s"]) == 11


def test_two_bonded_blocks_in_series(native):
    top = "body7/extrude6/sketch5/end"
    mats = [material(), material("mat98", electrical_conductivity=SIGMA / 2)]
    doc = document("stacked_bond", [dict(id="bc91", kind="potential", volts=0.01, faces=[START]),
                                    dict(id="bc92", kind="potential", volts=0.0, faces=[top])],
                   dict(kind="electric"), materials=mats,
                   bodies=[dict(body="body3", material="mat90"), dict(body="body7", material="mat98")],
                   interfaces=[])
    reply = run(doc)
    assert reply["ok"], reply
    values = reply["record"]["values"]
    current = 0.01 / (0.005 / (SIGMA * 2e-4) + 0.005 / (SIGMA / 2 * 2e-4))
    assert values["conditions"]["bc91"]["a"] == pytest.approx(current, rel=1e-9)
    (tag, entry), = values["interfaces"].items()
    assert entry["state"] == "bonded" and entry["a"] == pytest.approx(current, rel=1e-9)


def test_an_insulating_body_takes_no_current_but_its_heat(native):
    top = "body7/extrude6/sketch5/end"
    mats = [material(), material("mat98", electrical_conductivity=None)]
    bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat98")]
    fixed = [dict(id="bc96", kind="fixed_temperature", kelvin=300, faces=[top])]
    reply = run(document("stacked_bond", POTENTIALS + fixed, dict(kind="joule"), materials=mats, bodies=bodies))
    assert reply["ok"], reply
    values = reply["record"]["values"]
    assert list(values["electric"]["bodies"]) == ["body3"] and values["electric"]["interfaces"] == {}
    power = values["electric"]["power_w"]
    assert values["heat"]["bodies"]["body7"]["generated_w"] == 0.0
    assert values["heat"]["conditions_w"]["bc96"] == pytest.approx(power, rel=1e-9)
    (entry,) = values["heat"]["interfaces"].values()
    assert entry["w"] == pytest.approx(power, rel=1e-9)


@pytest.mark.parametrize("change,code,params", [
    (lambda d: d.update(studies=[]), "CAD_ID_UNKNOWN", None),
    (lambda d: d["conditions"].append(dict(id="bc97", kind="potential", volts=1, faces=[LEFT], unresolved=[])),
     "CAD_CONDITION_OVERLAP", None),
    (lambda d: d["conditions"].append(dict(id="bc97", kind="potential", volts=1,
                                           faces=["body3/extrude2/sketch1/side/top"], unresolved=[])),
     "CAD_CONDITION_CONFLICT", None),
    (lambda d: d["materials"][0].pop("electrical_conductivity"), "CAD_ELECTRIC", {"reason": "no_conductor"}),
    (lambda d: d["conditions"].append(dict(id="bc97", kind="current", amperes=1,
                                           faces=["body3/extrude2/sketch1/end"], unresolved=[])), "CAD_SCHEMA", None),
])
def test_electric_refusals(native, change, code, params):
    doc = document("plate", copy.deepcopy(POTENTIALS), dict(kind="electric"))
    change(doc)
    reply = run(doc)
    assert reply.get("code") == code, reply
    if params:
        assert {k: reply["params"][k] for k in params} == params


def test_a_fixed_temperature_and_a_potential_may_share_a_face(native):
    fixed = [dict(id="bc94", kind="fixed_temperature", kelvin=300, faces=[LEFT, RIGHT])]
    reply = run(document("plate", POTENTIALS + fixed, dict(kind="joule")))
    assert reply["ok"], reply


def test_an_electric_group_without_a_potential_is_refused(native):
    top = "body7/extrude6/sketch5/end"
    mats = [material()]
    bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat90")]
    doc = document("stacked_bond", [dict(id="bc91", kind="potential", volts=0.01, faces=[START])], dict(kind="electric"),
                   materials=mats, bodies=bodies, interfaces=[dict(bodies=["body3", "body7"], state="separated")])
    reply = run(doc)
    assert reply.get("code") == "CAD_ELECTRIC" and reply["params"] == dict(reason="anchor", bodies=["body7"]), reply
    doc["conditions"].append(dict(id="bc92", kind="potential", volts=0.0, faces=[top], unresolved=[]))
    doc["materials"].append(material("mat98", electrical_conductivity=None))
    doc["bodies"][1]["material"] = "mat98"
    reply = run(doc)
    assert reply.get("code") == "CAD_ELECTRIC" and reply["params"] == dict(reason="insulator", face=top), reply


def test_transient_refusals_and_the_result_limit(native, monkeypatch):
    study = dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=1.0, steps=4))
    fixed = [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[START])]
    reply = run(document("plate", fixed, study, materials=[material(density=None)]))
    assert reply.get("code") == "CAD_MATERIAL_PROPERTY", reply
    assert reply["params"] == dict(body="body3", material="mat90", property="density")
    monkeypatch.setattr(cad_study, "RECORD_VALUES", 10)
    reply = run(document("plate", fixed, study))
    assert reply.get("code") == "CAD_RESULT_LIMIT" and reply["params"]["reason"] == "record", reply
    monkeypatch.setattr(cad_study, "SOLVE_VALUES", 10)
    reply = run(document("plate", fixed, study))
    assert reply["params"]["reason"] == "solve" and reply["params"]["limit"] == 10, reply


def test_the_worker_replays_the_geometry_of_a_version_10_document():
    doc = document("plate", POTENTIALS, dict(kind="electric"))
    seen = cad_study.for_worker(doc)
    if cad_replay.DOCUMENT_VERSION >= 10:
        assert seen is doc
    else:
        assert seen["version"] == 9 and "studies" not in seen and seen["conditions"] == []
        assert "electrical_conductivity" not in seen["materials"][0] and seen["commands"] == doc["commands"]
