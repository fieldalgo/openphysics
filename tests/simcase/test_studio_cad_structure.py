# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structural study runs of a CAD document (cad_document_v11.md sections 6, 9 and 10, draft) through
cad_study.run: static linear elasticity and the thermal strain of a heat solve.

The models are the stage 6a acceptance fixtures (data/cad_physics_fixtures.json): a 20 x 10 x 5 mm plate
(faces left x = 0, right x = 20, bottom y = 0, top y = 10, start z = 0, end z = 5 mm) and two such
blocks stacked. Closed forms exact for P1 tetrahedra, since the exact displacement is linear in each:
a bar held by axial supports (one component on each of three orthogonal faces) under an end force
stretches by F L / (E A) with sigma_xx = F / A; a pressure p compresses it by p L / E; heated uniformly
by dT from the reference it expands by alpha dT L without stress, and held at both ends it carries
sigma_xx = -E alpha dT. The work and the force balance of section 10 then hold to the solver's
rounding. The tests need the CAD worker (a worker that reads version 11) and the compiled
mesher; without them they are skipped, not passed.
"""
import base64
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import cad_worker


from simcase.studio import cad_heat, cad_study

FIXTURES = json.loads((Path(__file__).parent / "data" / "cad_physics_fixtures.json").read_text())
FACE = "body3/extrude2/sketch1/{}"
LEFT, RIGHT, BOTTOM, TOP = (FACE.format(f"side/{s}") for s in ("left", "right", "bottom", "top"))
START, END = FACE.format("start"), FACE.format("end")
UPPER_END = "body7/extrude6/sketch5/end"
E, NU, ALPHA, L, A = 70e9, 0.33, 2.3e-5, 0.02, 5e-5


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def material(mid="mat90", **extra):
    out = dict(id=mid, name="Aluminium", thermal_conductivity=167.0, density=2700.0, specific_heat=896.0,
               young_modulus=E, poisson_ratio=NU, thermal_expansion=ALPHA)
    out.update(extra)
    return {k: v for k, v in out.items() if v is not None}


def document(conditions, study, fixture="plate", materials=None, bodies=None, interfaces=(), studies=()):
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES[fixture]))
    assert refusal is None, refusal
    return dict(doc, version=11, materials=materials or [material()],
                bodies=bodies or [dict(body="body3", material="mat90")], interfaces=list(interfaces),
                conditions=[dict(c, unresolved=[]) for c in conditions],
                studies=[*studies, dict(dict(id="study99", name="Study"), **study)])


def run(doc, h=2.0):
    return cad_study.run(doc, "study99", h, None, jobs=Jobs())


def unpack(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


AXIAL = [dict(id="bc81", kind="displacement", dx=0, faces=[LEFT]),
         dict(id="bc82", kind="displacement", dy=0, faces=[BOTTOM]),
         dict(id="bc83", kind="displacement", dz=0, faces=[START])]


def test_a_bar_in_tension_stretches_by_f_l_over_e_a(native):
    force = 1000.0
    reply = run(document(AXIAL + [dict(id="bc84", kind="force", fx=force, fy=0, fz=0, faces=[RIGHT])],
                         dict(kind="structural")))
    assert reply["ok"], reply
    record = reply["record"]
    assert record["result"] == "cad-structural-v2" and record["versions"]["analysis_adapter"] == 2
    values = record["values"]
    assert list(values) == ["reactions_n", "loads_n", "force_balance_n", "overlaps", "bodies", "load_work_j",
                            "stress_work_j"]
    assert values["loads_n"]["bc84"] == pytest.approx([force, 0, 0], abs=1e-9 * force)
    assert values["reactions_n"]["bc81"] == pytest.approx([-force, 0, 0], abs=1e-9 * force)
    assert np.abs(values["reactions_n"]["bc82"]).max() <= 1e-9 * force
    assert np.abs(values["force_balance_n"]).max() <= 1e-9 * force
    stretch = force * L / (E * A)
    body = values["bodies"]["body3"]
    assert body["max_displacement_mm"] >= stretch * 1e3
    field = record["field"]
    nodes, u = unpack(field["nodes_m"], "<f8", 3), unpack(field["displacement_m"], "<f8", 3)
    right = np.isclose(nodes[:, 0], L)
    assert u[right, 0] == pytest.approx(stretch, rel=1e-9)
    stress = unpack(field["principal_stress_pa"], "<f8", 3)
    assert stress[:, 0] == pytest.approx(force / A, rel=1e-9)
    assert unpack(field["von_mises_pa"], "<f8") == pytest.approx(force / A, rel=1e-9)
    assert values["load_work_j"] == pytest.approx(force * stretch, rel=1e-9)
    assert values["stress_work_j"] == pytest.approx(values["load_work_j"], rel=1e-9)
    assert 2 * body["strain_energy_j"] == pytest.approx(values["stress_work_j"], rel=1e-12)
    surface = record["surface"]
    assert surface["von_mises_max"] == dict(value=pytest.approx(force / A, rel=1e-6), unit="Pa")
    assert len(unpack(surface["displacement"], "<f4")) == 3 * len(unpack(surface["von_mises"], "<f4"))


def test_symmetry_planes_and_a_pressure(native):
    pa = 2e6
    supports = [dict(id="bc85", kind="symmetry", faces=[LEFT, BOTTOM, START])]
    reply = run(document(supports + [dict(id="bc86", kind="pressure", pa=pa, faces=[RIGHT])], dict(kind="structural")))
    assert reply["ok"], reply
    field = reply["record"]["field"]
    nodes, u = unpack(field["nodes_m"], "<f8", 3), unpack(field["displacement_m"], "<f8", 3)
    assert u[np.isclose(nodes[:, 0], L), 0] == pytest.approx(-pa * L / E, rel=1e-9)
    values = reply["record"]["values"]
    assert values["loads_n"]["bc86"] == pytest.approx([-pa * A, 0, 0], abs=1e-9 * pa * A)
    assert values["reactions_n"]["bc85"] == pytest.approx([pa * A, 0, 0], abs=1e-9 * pa * A)


def heated(study, extra=()):
    fixed = dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[LEFT, RIGHT])
    return document([fixed, *extra], study)


def test_a_free_bar_heated_uniformly_expands_without_stress(native):
    reply = run(heated(dict(kind="thermo_structural", reference_kelvin=300), AXIAL))
    assert reply["ok"], reply
    record = reply["record"]
    assert list(record["values"]) == ["heat", "structure"]
    s = record["values"]["structure"]
    assert s["load_time_s"] is None and "strain_energy_j" not in s["bodies"]["body3"]
    field = record["field"]
    nodes, u = unpack(field["nodes_m"], "<f8", 3), unpack(field["displacement_m"], "<f8", 3)
    assert unpack(field["temperature_k"], "<f8") == pytest.approx(400, rel=1e-12)
    assert u[:, 0] == pytest.approx(ALPHA * 100 * nodes[:, 0], abs=1e-9 * ALPHA * 100 * L)
    assert np.abs(unpack(field["von_mises_pa"], "<f8")).max() <= 1e-6 * E * ALPHA * 100
    assert record["surface"]["temperature_min"] == dict(value=pytest.approx(400), unit="K")


def test_a_bar_held_at_both_ends_and_heated_carries_minus_e_alpha_dt(native):
    held = [dict(id="bc81", kind="displacement", dx=0, faces=[LEFT, RIGHT])] + AXIAL[1:]
    reply = run(heated(dict(kind="thermo_structural", reference_kelvin=300), held))
    assert reply["ok"], reply
    principal = unpack(reply["record"]["field"]["principal_stress_pa"], "<f8", 3)
    assert principal[:, 2] == pytest.approx(-E * ALPHA * 100, rel=1e-9)
    s = reply["record"]["values"]["structure"]
    assert s["reactions_n"]["bc81"][0] == pytest.approx(0, abs=1e-9 * E * ALPHA * 100 * A)
    assert s["stress_work_j"] == pytest.approx(s["load_work_j"], abs=1e-9 * E * (ALPHA * 100) ** 2 * A * L)


def test_a_named_transient_heat_study_loads_at_its_end_time(native):
    warm = dict(id="study98", name="Warm-up", kind="transient_heat", initial_kelvin=300,
                time=dict(end_s=2.0, steps=4, save_every=2))
    doc = heated(dict(kind="thermo_structural", reference_kelvin=300, heat="study98"), AXIAL)
    doc["studies"].insert(0, warm)
    reply = run(doc)
    assert reply["ok"], reply
    values = reply["record"]["values"]
    assert values["structure"]["load_time_s"] == 2.0 and len(values["heat"]["times_s"]) == 5


def test_a_separated_pair_moved_rigidly_is_corrected_to_the_rigid_motion(native):
    """body7, separated from body3, is pushed by its end face: the exact solution moves it rigidly by (0, 0, -push)
    and leaves body3 at rest, with no stress and no work. The first solution's rounding (stress about 1e-7 Pa) has
    no work scale to be measured against, so its work check fails; the run is then corrected once
    (cad_document_v16.md section 15.5), which gives that rigid motion, and passes. The answer itself is checked: every
    node of body7 moved by the prescribed motion and every node of body3 at rest within 1e-12 of the push, stress
    below 1e-6 Pa (the push's elastic scale E push / L is 2e7 Pa) and both works below 1e-15 J."""
    import base64
    bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat90")]
    push = 0.001                                                                  # mm, the document's unit
    conditions = [dict(id="bc87", kind="fixed", faces=[START]),
                  dict(id="bc88", kind="displacement", dx=0, dy=0, dz=-push, faces=[UPPER_END])]
    doc = document(conditions, dict(kind="structural"), fixture="stacked_bond", bodies=bodies,
                   interfaces=[dict(bodies=["body3", "body7"], state="separated")])
    reply = run(doc)
    assert reply["ok"], reply
    push_m = push / 1000.0
    record = reply["record"]
    field, values = record["field"], record["values"]
    unpack = lambda key, width: np.frombuffer(base64.b64decode(field[key]), "<f8").reshape(-1, width)
    u = unpack("displacement_m", 3)
    tets = np.frombuffer(base64.b64decode(field["tetrahedra"]), "<u4").reshape(-1, 4)
    regions = np.frombuffer(base64.b64decode(field["regions"]), "<u4") if isinstance(field["regions"], str) \
        else np.asarray(field["regions"])
    upper = np.unique(tets[regions == field["region_names"].index("body7")])
    lower = np.unique(tets[regions == field["region_names"].index("body3")])
    assert not np.intersect1d(upper, lower).size                                  # separated: no shared node
    assert np.abs(u[upper] - [0.0, 0.0, -push_m]).max() <= 1e-12 * push_m
    assert np.abs(u[lower]).max() <= 1e-12 * push_m
    assert np.abs(unpack("von_mises_pa", 1)).max() <= 1e-6
    assert abs(values["load_work_j"]) <= 1e-15 and abs(values["stress_work_j"]) <= 1e-15


def test_a_joule_heat_study_loads_the_structure_and_keeps_its_electric_part(native):
    sigma, volts = 1e5, 0.1
    joule = dict(id="study97", name="Busbar", kind="joule")
    conditions = [dict(id="bc91", kind="potential", volts=volts, faces=[LEFT]),
                  dict(id="bc92", kind="potential", volts=0.0, faces=[RIGHT]),
                  dict(id="bc70", kind="fixed_temperature", kelvin=300, faces=[LEFT, RIGHT])]
    doc = document([*conditions, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300, heat="study97"),
                   materials=[material(electrical_conductivity=sigma)], studies=[joule])
    reply = run(doc)
    assert reply["ok"], reply
    values = reply["record"]["values"]
    assert list(values) == ["electric", "heat", "structure"]
    assert values["electric"]["power_w"] == pytest.approx(sigma * A * volts ** 2 / L, rel=1e-9)
    assert values["heat"]["bodies"]["body3"]["generated_w"] == pytest.approx(values["electric"]["power_w"], rel=1e-9)
    assert values["structure"]["load_time_s"] is None and values["structure"]["thermal_work_j"] > 0


def test_two_separated_blocks_heated_overlap_by_their_free_expansion(native):
    upper = "body7/extrude6/sketch5/side/r-{}"
    bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat90")]
    conditions = [dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[LEFT, upper.format("left")]),
                  dict(id="bc85", kind="symmetry", faces=[LEFT, BOTTOM, START, upper.format("left"),
                                                          upper.format("bottom"), UPPER_END])]
    doc = document(conditions, dict(kind="thermo_structural", reference_kelvin=300), fixture="stacked_bond",
                   bodies=bodies, interfaces=[dict(bodies=["body3", "body7"], state="separated")])
    reply = run(doc)
    assert reply["ok"], reply
    s = reply["record"]["values"]["structure"]
    assert list(s)[3:6] == ["load_time_s", "thermal_force_n", "thermal_work_j"]
    (tag, entry), = s["overlaps"].items()
    # each 5 mm block expands by alpha dT 5 mm towards the other, without stress
    assert tag.startswith("~body3|body7") and entry["max_overlap_mm"] == pytest.approx(2 * ALPHA * 100 * 5, rel=1e-9)


@pytest.mark.parametrize("conditions,code,params", [
    ([], "CAD_STRUCTURE_ANCHOR", {"reason": "none", "bodies": ["body3"]}),
    ([dict(id="bc81", kind="displacement", dx=0.01, faces=[LEFT]), dict(id="bc82", kind="fixed", faces=[BOTTOM])],
     "CAD_CONDITION_CONFLICT", {"faces": [LEFT, BOTTOM]}),
])
def test_refusals_before_the_mesh(native, conditions, code, params):
    reply = run(document(conditions, dict(kind="structural")))
    assert reply["code"] == code and reply.get("params") == params, reply


def test_a_missing_elastic_property_is_refused(native):
    reply = run(document(AXIAL, dict(kind="structural"), materials=[material(poisson_ratio=None)]))
    assert reply["code"] == "CAD_MATERIAL_PROPERTY" and reply["params"]["property"] == "poisson_ratio", reply


def test_one_symmetry_plane_leaves_three_motions_free(native):
    reply = run(document([dict(id="bc85", kind="symmetry", faces=[START])], dict(kind="structural")))
    assert reply["code"] == "CAD_STRUCTURE_ANCHOR", reply
    params = reply["params"]
    assert params["reason"] == "rigid" and params["bodies"] == ["body3"]
    assert [(m["kind"], m["axis"]) for m in params["free"]] == [("translation", "x"), ("translation", "y"),
                                                                 ("rotation", "z")]


def test_a_curved_symmetry_face_is_refused(native):
    side = "body3/extrude2/sketch1/side/rim"
    doc = document([dict(id="bc85", kind="symmetry", faces=[side]), dict(id="bc86", kind="fixed",
                                                                         faces=[START])],
                   dict(kind="structural"), fixture="cylinder")
    reply = run(doc)
    assert reply["code"] == "CAD_CONDITION_SYMMETRY" and reply["params"] == {"face": side, "reason": "not_planar"}, reply


def test_the_steady_heat_route_reads_a_version_11_document(native):
    doc = heated(dict(kind="structural"), AXIAL)
    reply = cad_heat.run(doc, 2.0, jobs=Jobs())
    assert reply["ok"], reply
    assert reply["record"]["result"] == "cad-steady-heat-v4" and reply["record"]["document"] == doc


def test_a_thermo_structural_job_reports_its_heat_and_structure_phases(native):
    import time
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_mesh, model3d_api
    cad_mesh._cache.clear()
    model3d_api._cad_runs.clear()
    client = TestClient(app)
    warm = dict(id="study98", name="Warm-up", kind="transient_heat", initial_kelvin=300,
                time=dict(end_s=2.0, steps=40, save_every=20))
    doc = heated(dict(kind="thermo_structural", reference_kelvin=300, heat="study98"), AXIAL)
    doc["studies"].insert(0, warm)
    reply = client.post("/api/model3d/cad/runs", json={"doc": doc, "study": "study99", "h_mm": 1}).json()
    assert reply["ok"], reply
    seen, end = [], time.monotonic() + 300
    while time.monotonic() < end:
        state = client.get(f"/api/model3d/cad/runs/{reply['run']}").json()
        seen.append(state)
        if state["status"] != "running":
            break
        time.sleep(0.05)
    assert state["status"] == "done", state
    running = [s for s in seen if s["status"] == "running"]
    assert all(s["intervals"] == 40 and s["phase"] in ("mesh", "heat", "structure") for s in running)
    assert state["record"]["result"] == "cad-structural-v2"
    assert state["record"]["values"]["structure"]["load_time_s"] == 2.0
