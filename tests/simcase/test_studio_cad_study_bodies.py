# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 16 section 18, a study's bodies, on the server: a structural or heat-structure study that lists its bodies
solves the elastic part on those bodies alone (section 18.2: their own numbering, contacts with left-out bodies free,
a face that left-out bodies cover held or loaded through the worker's contact pairs; section 18.3: the whole
model's heat read at the listed nodes), with the refusals of section 18.4, the record and reuse key of section 18.5
and the estimate; coupled heat and structure on one mesh, where only the listed bodies take the thermoelastic term.
A kind whose listed solve is not built, and a study on several meshes, are refused with CAD_STUDY_BODIES
``not_built`` before meshing. A study without the key is checked as before. Needs the pinned CAD worker and the
compiled mesher; without them the tests are skipped, not passed.
"""
import pytest

import test_studio_cad_accepted_structure as T
from simcase.studio import cad_mesh, cad_study

native = T.native


def listed(kind, every=False):
    doc, h, body = T.straight(kind)
    names = [b["body"] for b in doc["bodies"]] if every else [body]
    return dict(doc, studies=[dict(s, bodies=names) for s in doc["studies"]]), h


@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
@pytest.mark.parametrize("every", [False, True])
def test_a_study_that_lists_its_bodies_is_checked_and_not_refused(native, kind, every):
    doc, h = listed(kind, every)
    rollers = [dict(r, id=f"r{i}") for i, r in enumerate(ROLLERS, start=1)]   # the part held on its own faces
    doc = dict(doc, conditions=[c for c in doc["conditions"] if c["kind"] != "fixed"] + rollers)
    assert "refusal" not in cad_study.check(doc, "study99", h)


def test_a_study_kind_whose_listed_solve_is_not_built_is_refused_before_meshing(native, monkeypatch):
    doc, h = listed("structural")
    monkeypatch.setattr(cad_study, "BODIES_BUILT", frozenset())
    monkeypatch.setattr(cad_mesh, "prepare", lambda *a, **k: pytest.fail("meshing was prepared"))
    refused = cad_study.check(doc, "study99", h)["refusal"]
    assert refused["code"] == "CAD_STUDY_BODIES" and refused["params"] == dict(reason="not_built", study="study99")
    assert "Remove the list to solve every body." in refused["refused"]


@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
def test_without_the_key_the_study_is_checked_as_before(native, kind):
    doc, h, _ = T.straight(kind)
    assert "refusal" not in cad_study.check(doc, "study99", h)


# ---- the elastic solve on the listed bodies (section 18.2 and 18.3) --------------------------------------------
# The bimetal fixture: body3 (the listed part) bonded on its end face to body7, which the study leaves out. The part
# stands on rollers (symmetry on three orthogonal faces), so a uniform stress or a free expansion is exact: a field
# linear in space, which elements of order 1 and 2 hold to rounding, at every node of the part.

import base64
import json
from pathlib import Path

import numpy as np

import test_studio_cad_order2_limits as O
from simcase.studio import cad_structure

PART = "body3/extrude2/sketch1/"
ROLLERS = [dict(id=f"bc{i}", kind="symmetry", faces=[PART + face], unresolved=[])
           for i, face in enumerate(("side/left", "side/bottom", "start"), start=1)]
E, NU, ALPHA = 2e11, 0.3, 1.2e-5


@pytest.fixture
def built(monkeypatch):
    monkeypatch.setattr(cad_study, "BODIES_BUILT", frozenset({"structural", "thermo_structural"}))


def _unpack(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def _points(field):
    """Every node of a record's field, with an order 2 record's edge nodes at their edges' middles (straight)."""
    nodes = _unpack(field["nodes_m"], "<f8").reshape(-1, 3)
    if "quadratic_edges" not in field:
        return nodes
    return np.vstack([nodes, nodes[_unpack(field["quadratic_edges"], "<u4").reshape(-1, 2)].mean(axis=1)])


def _affine(points, values):
    """The best affine map of ``values`` over ``points``: its coefficients and largest misfit over the largest value."""
    X = np.hstack([points, np.ones((len(points), 1))])
    coef, *_ = np.linalg.lstsq(X, values, rcond=None)
    return coef, float(np.abs(X @ coef - values).max() / np.abs(values).max())


def _run(doc):
    checked = cad_study.check(doc, "study99", 2.0, None)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, O.Jobs())
    return cad_structure.solve(meshed["volume"], meshed["inputs"], lambda *a: None)


def _part_study(order, kind="structural", **extra):
    """The study listing the part; `bodies` written last, after element_order and reference_kelvin (section 18.1)."""
    study = dict(id="study99", name="S", kind=kind, **extra)
    if order == 2:
        study["element_order"] = 2
    study["bodies"] = ["body3"]
    return study


@pytest.mark.parametrize("order", [1, 2])
def test_sb1_a_listed_bar_in_tension_beside_a_left_out_body_is_exact(native, built, order):
    doc = O.bimetal_cantilever(2.0, element_order=order)
    doc = dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"],
                                               unresolved=[])], studies=[_part_study(order)])
    out = _run(doc)
    field = out["field"]
    assert field["region_names"] == ["body3"] and list(out["values"]["bodies"]) == ["body3"]
    points = _points(field)
    u = _unpack(field["displacement_m"], "<f8").reshape(-1, 3)
    assert len(u) == len(points)
    coef, misfit = _affine(points, u)
    assert misfit <= 1e-12
    strains = np.diag(coef[:3])
    assert np.abs(strains - np.array([1.0, -NU, -NU]) * 1e7 / E).max() <= 1e-9 * 1e7 / E


def _air(doc):
    """body7 of air: a conductivity and no elastic value (section 18.4: an unlisted body needs none)."""
    air = dict(id="mat91", name="Air", thermal_conductivity=0.026, density=1.2, specific_heat=1005.0)
    return dict(doc, materials=doc["materials"] + [air],
                bodies=[dict(body="body3", material="mat90"), dict(body="body7", material="mat91")])


@pytest.mark.parametrize("order", [1, 2])
def test_sb3_a_listed_bar_heated_in_air_expands_freely_with_the_heat_of_the_whole_model(native, built, order):
    doc = _air(O.bimetal_cantilever(2.0, element_order=order))
    doc = dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="fixed_temperature", kelvin=350.0,
                                               faces=[PART + "side/right"], unresolved=[])],
               studies=[_part_study(order, "thermo_structural", reference_kelvin=300.0)])
    out = _run(doc)
    field = out["field"]
    points = _points(field)
    temperature = _unpack(field["temperature_k"], "<f8")
    assert len(temperature) == len(points) and np.abs(temperature - 350.0).max() <= 1e-9
    coef, misfit = _affine(points, _unpack(field["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    assert np.abs(np.diag(coef[:3]) - ALPHA * 50.0).max() <= 1e-9 * ALPHA * 50.0


@pytest.mark.parametrize("order", [1, 2])
def test_the_whole_models_temperature_is_read_at_the_listed_nodes_and_edge_nodes(native, built, order):
    """Both layers held at 300 K on the left and 400 K on the right, insulated elsewhere: the temperature is linear
    in x in each, whatever their conductivities, so the part's nodes (and edge nodes at order 2) read it exactly."""
    doc = _air(O.bimetal_cantilever(2.0, element_order=order))
    ends = dict(left=[PART + "side/left", "body7/extrude6/sketch5/side/r-left"],
                right=[PART + "side/right", "body7/extrude6/sketch5/side/r-right"])
    doc = dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="fixed_temperature", kelvin=300.0, faces=ends["left"],
                                               unresolved=[]),
                                          dict(id="bc5", kind="fixed_temperature", kelvin=400.0, faces=ends["right"],
                                               unresolved=[])],
               studies=[_part_study(order, "thermo_structural", reference_kelvin=300.0)])
    out = _run(doc)
    points = _points(out["field"])
    temperature = _unpack(out["field"]["temperature_k"], "<f8")
    coef, misfit = _affine(points, temperature[:, None])
    assert misfit <= 1e-12 and abs(coef[1, 0]) + abs(coef[2, 0]) <= 1e-9 * abs(coef[0, 0])


def test_a_listed_part_held_only_through_a_left_out_body_is_refused_before_meshing(native, built):
    doc = O.bimetal_cantilever(2.0, element_order=1)
    held = dict(id="bc1", kind="fixed", faces=["body7/extrude6/sketch5/side/r-left"], unresolved=[])
    doc = dict(doc, conditions=[held, dict(id="bc2", kind="force", fx=0, fy=0, fz=-100.0,
                                           faces=[PART + "side/right"], unresolved=[])], studies=[_part_study(1)])
    refused = cad_study.check(doc, "study99", 2.0, None)["refusal"]
    assert refused["code"] == "CAD_STRUCTURE_ANCHOR" and refused["params"] == dict(reason="none", bodies=["body3"])


def test_without_the_contact_pairs_a_condition_on_a_face_that_touches_a_left_out_body_is_refused(native, built,
                                                                                                 monkeypatch):
    monkeypatch.setattr(cad_structure, "CONTACT_PAIRS", False)
    doc = O.bimetal_cantilever(2.0, element_order=1)
    doc = dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="pressure", pa=1e6, faces=[PART + "end"],
                                               unresolved=[])], studies=[_part_study(1)])
    refused = cad_study.check(doc, "study99", 2.0, None)["refusal"]
    assert refused["code"] == "CAD_STUDY_BODIES"
    assert refused["params"] == dict(reason="not_built", study="study99", condition="bc4", face=PART + "end")


def test_the_listed_mesh_numbers_its_own_nodes_and_frees_its_contacts_with_left_out_bodies(native):
    doc = O.bimetal_cantilever(2.0, element_order=1)
    checked = cad_study.check(doc, "study99", 2.0, None)
    meshed = cad_study.mesh_run(checked, O.Jobs())
    whole = cad_study.Mesh(meshed["volume"], meshed["inputs"])
    part = whole.listed(["body3"])
    assert part.bodies == ["body3"] and set(np.unique(part.regions)) == {0}
    assert np.array_equal(part.nodes, whole.nodes[part.whole]) and np.array_equal(np.unique(part.cells),
                                                                                  np.arange(len(part.nodes)))
    assert np.array_equal(part.whole[part.cells], whole.cells[whole.regions == whole.bodies.index("body3")])
    assert part.contact_tags == set() and set(part.free) == {"~body3|body7@body3"}
    assert sorted(part.exposed) == sorted(t for t in whole.exposed if t.startswith("body3/"))
    both = whole.listed(["body7", "body3"])                 # the model's order; nothing left out: the whole mesh
    assert both.bodies == whole.bodies and len(both.nodes) == len(whole.nodes) and both.free == {}


# ---- the refusals and the conditions a study leaves out (section 18.4) -----------------------------------------

def test_a_condition_across_listed_and_left_out_bodies_is_refused_before_meshing(native, built, monkeypatch):
    doc = dict(O.bimetal_cantilever(2.0, element_order=1), studies=[_part_study(1)])   # bc1 holds both left faces
    monkeypatch.setattr(cad_mesh, "prepare", lambda *a, **k: pytest.fail("meshing was prepared"))
    refused = cad_study.check(doc, "study99", 2.0, None)["refusal"]
    assert refused["code"] == "CAD_STUDY_BODIES" and refused["params"] == dict(
        reason="condition", condition="bc1", face="body7/extrude6/sketch5/side/r-left", body="body7")


def test_a_heat_coupled_back_to_the_structure_is_checked_with_the_key(native, built):
    """Section 18.4 as this batch writes it: coupled thermo-elasticity on listed bodies is solved on one mesh (the
    term on the listed bodies only), so the key on a coupled study is checked, not refused."""
    doc = O.bimetal_cantilever(2.0, element_order=1)
    heat = dict(id="study98", name="Heat", kind="transient_heat", initial_kelvin=300.0,
                time=dict(end_s=1.0, steps=1, save_every=1))
    study = dict(id="study99", name="S", kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                 bodies=["body3"], coupling=dict(thermoelastic=True))
    checked = cad_study.check(dict(doc, conditions=ROLLERS, studies=[heat, study]), "study99", 2.0, None)
    assert "refusal" not in checked, checked


def test_a_condition_wholly_on_left_out_bodies_takes_no_part_and_is_listed(native, built):
    doc = O.bimetal_cantilever(2.0, element_order=1)
    load = [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"], unresolved=[])]
    elsewhere = [dict(id="bc5", kind="force", fx=0, fy=0, fz=-500.0, faces=["body7/extrude6/sketch5/side/r-right"],
                      unresolved=[]),
                 dict(id="bc6", kind="fixed", faces=["body7/extrude6/sketch5/side/r-left"], unresolved=[])]
    alone = dict(doc, conditions=ROLLERS + load, studies=[_part_study(1)])
    beside = dict(doc, conditions=ROLLERS + elsewhere[:1] + load + elsewhere[1:], studies=[_part_study(1)])
    checked = cad_study.check(beside, "study99", 2.0, None)
    assert checked["unused_conditions"] == ["bc5", "bc6"]
    assert "unused_conditions" not in cad_study.check(alone, "study99", 2.0, None)
    u = [_unpack(_run(d)["field"]["displacement_m"], "<f8") for d in (alone, beside)]
    assert u[0].tobytes() == u[1].tobytes()


def test_a_listed_body_needs_its_elastic_values_and_a_left_out_one_none(native, built):
    doc = _air(O.bimetal_cantilever(2.0, element_order=1))
    doc = dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"],
                                               unresolved=[])])
    assert "refusal" not in cad_study.check(dict(doc, studies=[_part_study(1)]), "study99", 2.0, None)
    swapped = dict(doc, bodies=[dict(body="body3", material="mat91"), dict(body="body7", material="mat90")])
    refused = cad_study.check(dict(swapped, studies=[_part_study(1)]), "study99", 2.0, None)["refusal"]
    assert refused["code"] == "CAD_MATERIAL_PROPERTY" and refused["params"] == dict(
        body="body3", material="mat91", property="young_modulus")


# ---- the record (section 18.5) ------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_the_record_holds_the_listed_bodies_and_says_what_was_solved_and_left_out(native, built, order):
    doc = O.bimetal_cantilever(2.0, element_order=order)
    load = [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"], unresolved=[])]
    other = [dict(id="bc5", kind="force", fx=0, fy=0, fz=-500.0, faces=["body7/extrude6/sketch5/side/r-right"],
                  unresolved=[])]
    record = cad_study.run(dict(doc, conditions=ROLLERS + other + load, studies=[_part_study(order)]), "study99", 2.0,
                           jobs=O.Jobs())["record"]
    keys = list(record["mesh"])
    assert keys[keys.index("tetrahedra") + 1] == "solved_tetrahedra"
    assert record["mesh"]["solved_tetrahedra"] == record["mesh"]["bodies"]["body3"]["tetrahedra"]
    assert record["mesh"]["tetrahedra"] == sum(b["tetrahedra"] for b in record["mesh"]["bodies"].values())
    assert list(record["values"])[-1] == "unused_conditions" and record["values"]["unused_conditions"] == ["bc5"]
    assert list(record["values"]["bodies"]) == ["body3"] and record["field"]["region_names"] == ["body3"]
    assert all(t.startswith(PART) for t in record["field"]["boundary_faces"])
    assert record["document"]["studies"][0]["bodies"] == ["body3"]
    plain = cad_study.run(dict(doc, conditions=ROLLERS + load, studies=[_part_study(order)]), "study99", 2.0,
                          jobs=O.Jobs())["record"]
    assert "unused_conditions" not in plain["values"] and "solved_tetrahedra" in plain["mesh"]
    whole = dict(_part_study(order))
    whole.pop("bodies")
    unlisted = cad_study.run(dict(doc, conditions=O.bimetal_cantilever(2.0)["conditions"], studies=[whole]),
                             "study99", 2.0, jobs=O.Jobs())["record"]
    assert "solved_tetrahedra" not in unlisted["mesh"] and "unused_conditions" not in unlisted["values"]


def test_the_job_route_writes_the_same_record(native, built):
    doc = O.bimetal_cantilever(2.0, element_order=1)
    load = [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"], unresolved=[])]
    other = [dict(id="bc5", kind="fixed", faces=["body7/extrude6/sketch5/side/r-left"], unresolved=[])]
    doc = dict(doc, conditions=ROLLERS + other + load, studies=[_part_study(1)])
    status = T.on_the_job_route(doc, 2.0)
    assert status["status"] == "done", status
    record = status["record"]
    assert record["mesh"]["solved_tetrahedra"] == record["mesh"]["bodies"]["body3"]["tetrahedra"]
    assert record["values"]["unused_conditions"] == ["bc5"] and record["field"]["region_names"] == ["body3"]


# ---- two parts, one study each; the reuse key (sections 18.1, 18.2 and 18.6 SB4, SB6) ------------------------------

OTHER = "body7/extrude6/sketch5/"


def _two_parts(order, bodies, kind="thermo_structural"):
    """Each layer on its own rollers with its own pull (SB6), the heat of the whole model fixed on both right faces."""
    doc = O.bimetal_cantilever(2.0, element_order=order)
    mine = ROLLERS + [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"], unresolved=[])]
    theirs = [dict(id=f"bc{i}", kind="symmetry", faces=[OTHER + face], unresolved=[])
              for i, face in enumerate(("side/r-left", "side/r-bottom", "end"), start=5)]
    theirs.append(dict(id="bc8", kind="pressure", pa=-2e7, faces=[OTHER + "side/r-right"], unresolved=[]))
    heat = [dict(id="bc9", kind="fixed_temperature", kelvin=350.0, faces=[PART + "side/right", OTHER + "side/r-right"],
                 unresolved=[])]
    study = dict(id="study99", name="S", kind=kind, **({"reference_kelvin": 300.0} if kind != "structural" else {}))
    if order == 2:
        study["element_order"] = 2
    if bodies is not None:
        study["bodies"] = bodies
    return dict(doc, conditions=mine + theirs + (heat if kind != "structural" else []), studies=[study])


def _meaning(record):
    import json
    return json.dumps({k: v for k, v in record.items() if k not in ("run", "measured")})


def _rec(doc, reuse=True):
    reply = cad_study.run(doc, "study99", 2.0, None, jobs=O.Jobs(), reuse=reuse)
    assert reply["ok"], reply
    return reply["record"]


def test_sb6_two_studies_each_list_their_part_and_share_the_mesh_and_the_heat(native, built):
    from simcase.studio import cad_reuse
    cad_reuse.STORE.clear()
    try:
        first = _rec(_two_parts(1, ["body3"]))
        second = _rec(_two_parts(1, ["body7"]))
        full = _rec(_two_parts(1, ["body7"]), reuse=False)
    finally:
        cad_reuse.STORE.clear()
    assert first["values"]["structure"]["unused_conditions"] == ["bc5", "bc6", "bc7", "bc8"]
    assert second["values"]["structure"]["unused_conditions"] == ["bc1", "bc2", "bc3", "bc4"]
    r = second["measured"]["reuse"]
    assert [e["stage"] for e in r["reused"]].count("mesh") == 1 and ("solve", "heat") in {(e["stage"], e["of"]) for e in r["reused"]}, r
    assert [(e["stage"], e["of"]) for e in r["recomputed"]] == [("solve", "structure")], r
    assert _meaning(second) == _meaning(full)
    for record, strain in ((first, 1e7 / E), (second, 2e7 / E)):           # each part pulled alone, exact
        u = _unpack(record["field"]["displacement_m"], "<f8").reshape(-1, 3)
        coef, misfit = _affine(_points(record["field"]), u)
        assert misfit <= 1e-12
        expansion = ALPHA * 50.0
        assert abs(np.diag(coef[:3])[0] - (strain + expansion)) <= 1e-9 * (strain + expansion)


def test_a_listed_study_whose_heat_has_a_mesh_of_its_own_is_refused_before_meshing(native, built, monkeypatch):
    """Section 18 on several meshes (version 15 section 8) is not built: the study's heat on a mesh of its own, with
    the key, is refused with not_built and the study, the words naming the meshes; without the key it is checked."""
    doc = _two_parts(1, ["body3"])
    doc = dict(doc, studies=[dict(doc["studies"][0], heat_mesh=dict(h_mm=1.0))])
    with monkeypatch.context() as m:
        m.setattr(cad_mesh, "prepare", lambda *a, **k: pytest.fail("meshing was prepared"))
        refused = cad_study.check(doc, "study99", 2.0, None)["refusal"]
    assert refused["code"] == "CAD_STUDY_BODIES" and refused["params"] == dict(reason="not_built", study="study99")
    assert "is meshed on several meshes" in refused["refused"]
    whole = dict(doc, studies=[{k: v for k, v in doc["studies"][0].items() if k != "bodies"}])
    assert "refusal" not in cad_study.check(whole, "study99", 2.0, None)


@pytest.mark.parametrize("order", [1, 2])
def test_sb4_a_list_of_every_body_gives_the_record_without_the_key(native, built, order):
    listed = _rec(_two_parts(order, ["body7", "body3"], kind="structural"), reuse=False)
    plain = _rec(_two_parts(order, None, kind="structural"), reuse=False)
    del listed["document"], plain["document"]
    assert _meaning(listed) == _meaning(plain)


# ---- the estimate (section 18.5), as on several meshes ---------------------------------------------------------

import math

from simcase.studio import cad_limits


def _air_part(order):
    """The listed part beside a layer of air (no elastic values), rollers and a pull on the part."""
    doc = _air(O.bimetal_cantilever(2.0, element_order=order))
    return dict(doc, conditions=ROLLERS + [dict(id="bc4", kind="pressure", pa=-1e7, faces=[PART + "side/right"],
                                                unresolved=[])])


def test_the_bodies_shares_add_up_to_the_estimate(native):
    checked = cad_study.check(O.bimetal_cantilever(2.0, element_order=1), "study99", 2.0, None)
    prepared = dict(checked["prepared"], doc=checked["model"])
    plc = cad_mesh._plc_of(prepared)
    sizes = cad_mesh.SizeField(prepared["doc"], plc, prepared["settings"]["h_mm"])
    shares = cad_mesh.body_shares(plc, sizes)
    assert set(shares) == {"body3", "body7"} and min(shares.values()) > 0
    assert abs(sum(shares.values()) - cad_mesh.estimate_tetrahedra(plc, sizes)) <= 1e-9 * sum(shares.values())


@pytest.mark.parametrize("order", [1, 2])
def test_the_estimate_counts_the_mesh_whole_and_the_elastic_solve_on_the_listed_share(native, built, order):
    doc = _air_part(order)
    listed = cad_study.estimate(dict(doc, studies=[_part_study(order)]), "study99", 2.0)
    checked = cad_study.check(dict(doc, studies=[_part_study(order)]), "study99", 2.0, None)
    prepared = dict(checked["prepared"], doc=checked["model"])
    whole, _ = cad_mesh.limits_before_meshing(prepared)
    share, _ = cad_mesh.listed_share(prepared, ["body3"])
    assert 0 < share < whole
    tetrahedra, nodes = cad_limits.before_meshing(whole)
    assert listed["ok"] and listed["tetrahedra"] == math.ceil(tetrahedra) and listed["nodes"] == math.ceil(nodes)
    keys = list(listed)
    assert keys[keys.index("tetrahedra") + 1] == "solved_tetrahedra"
    assert listed["solved_tetrahedra"] == math.ceil(cad_limits.before_meshing(share)[0]) < listed["tetrahedra"]
    plain = dict(_part_study(order))
    plain.pop("bodies")
    steel = dict(O.bimetal_cantilever(2.0, element_order=order), conditions=doc["conditions"])
    assert "solved_tetrahedra" not in cad_study.estimate(dict(steel, studies=[plain]), "study99", 2.0)
    kinds, steps = cad_study.solve_profile(checked)
    # section 21.2: a first-order structure's memory at 1.2 times the count, order 2's at the count's own factor
    held = (1.2 * share, 1.2 * cad_limits.NODES_PER_TETRAHEDRON * share) if order == 1 else cad_limits.before_meshing(share)
    assert listed["memory_mb"] == math.ceil(cad_limits.memory_mb(kinds, *held, steps))
    assert listed.get("memory_margin") == (1.2 if order == 1 else None) and listed["time_margin"] == 1.2
    if order == 2:
        assert listed["unknowns"] == math.ceil(cad_limits.unknowns_before_meshing(share))


@pytest.mark.parametrize("order, kind", [(1, "structural"), (1, "modes"), (2, "structural"), (2, "modes")])
def test_the_time_of_a_first_order_listed_study_has_the_meshing_of_the_bodies_left_out(native, order, kind):
    """Section 18.5: the part's own time, and at order 1 that of meshing the left-out bodies by their two terms. A list of
    every body leaves none out."""
    doc = _air_part(order)
    study = dict(id="study99", name="Structure", kind=kind, **(dict(count=6) if kind == "modes" else {}), element_order=order,
                 bodies=["body3"])
    doc = dict(doc, studies=[study], **(dict(version=17) if kind == "modes" else {}))
    out = cad_study.estimate(doc, "study99", 2.0)
    assert out["ok"], out
    checked = cad_study.check(doc, "study99", 2.0, None)
    prepared = dict(checked["prepared"], doc=checked["model"])
    whole, _ = cad_mesh.limits_before_meshing(prepared)
    share, volume = cad_mesh.listed_share(prepared, ["body3"])
    (solve,), _ = cad_study.solve_profile(checked)
    part = (cad_limits.modes_time_s(solve, share, volume) if kind == "modes"
            else cad_limits.expected_time_s([solve], share, once=True))
    left, left_volume = whole - share, cad_mesh.counted_volume(prepared) - volume
    assert 0 < left_volume < left
    meshing = 1.2 * (0.10 * left_volume + 0.46 * (left - left_volume)) / 1000.0 if order == 1 else 0.0
    assert out["time_s"] == math.ceil((part + meshing) * 10 - 1e-9) / 10, (out, part, meshing)
    assert cad_limits.left_out_mesh_s(["transient_heat", "structural"], left, left_volume) == 0.0
    assert cad_limits.left_out_mesh_s(["structural"], 0.0, 0.0) == 0.0


def _left_out_time(run):
    """The expected time of a run of cad_left_out_mesh_time.json, and without the meshing of the bodies left out."""
    kind = run["kind"]
    part = (cad_limits.modes_time_s(kind, run["listed"], run["listed_volume"]) if kind == "modes"
            else cad_limits.expected_time_s([kind], run["listed"], once=True))
    return part + cad_limits.left_out_mesh_s([kind], run["count"] - run["listed"], run["left_out_volume"]), part


def test_every_measured_first_order_study_in_air_took_less_than_its_time():
    data = json.loads((Path(__file__).parent / "data" / "cad_left_out_mesh_time.json").read_text(encoding="utf-8"))
    runs = [(r["model"], r["kind"], r["seconds"], *_left_out_time(r)) for r in data["runs"]]
    assert len(runs) == 13 and [r for r in runs if not r[2] < r[3] < 2 * r[2]] == []
    assert all(r[4] < r[2] for r in runs)                    # every one of them was foreseen short of its time
    assert sum(not r["fitted"] for r in data["runs"]) == 5


def test_the_meshing_of_the_bodies_left_out_brings_no_warning_of_the_time_limit():
    """At the most tetrahedra a mesh may have, whatever part is listed and however compact it is."""
    top = cad_mesh.element_limits(["structural"])[1]
    assert top == cad_mesh.element_limits(["modes"])[1] == 750_000
    most = max(_left_out_time(dict(kind=kind, count=top, listed=listed, listed_volume=v * listed, left_out_volume=0.0))[0]
               for kind in ("structural", "modes") for listed in range(1_000, top + 1, 1_000) for v in (0.0, 1.0))
    assert most < 520 < cad_study.TIME_LIMIT_S


def test_a_memory_limit_between_the_part_and_the_whole_refuses_only_the_unlisted_study(native, built, monkeypatch):
    """The air layer has no elastic values, so its unlisted twin is a two-steel bimetal of the same mesh. At h 1 mm the
    two estimates are 245.6 and 346.3 MB, so the limit between them, 295.9 MB, puts the watchdog at 281.1 MB, 95.9 MB above
    the listed run's peak (185.2 MB measured); at h 2 mm the limit was 171.2 MB and the margin 21.8 MB, which a CI runner
    whose process starts about 22 MB larger crossed."""
    h = 1.0
    doc = _air_part(1)
    steel = dict(O.bimetal_cantilever(2.0, element_order=1), conditions=doc["conditions"])
    checked = cad_study.check(dict(doc, studies=[_part_study(1)]), "study99", h, None)
    prepared = dict(checked["prepared"], doc=checked["model"])
    whole, _ = cad_mesh.limits_before_meshing(prepared)
    share, _ = cad_mesh.listed_share(prepared, ["body3"])
    part_mb, whole_mb = (cad_limits.expected_memory_mb(["structural"], *cad_limits.before_meshing(e), once=True) for e in (share, whole))
    assert part_mb < whole_mb
    # Nearer the whole than the part: a small solve is mostly the interpreter and its libraries, whose resident memory
    # differs by some MB from run to run. Halfway (171 MB, stopped above 162.4) a run of the part peaked at 162.8.
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: part_mb + 0.9 * (whole_mb - part_mb))
    plain = dict(_part_study(1))
    plain.pop("bodies")
    refused = cad_study.estimate(dict(steel, studies=[plain]), "study99", h)
    assert refused["code"] == "CAD_MESH_LIMIT" and refused["params"]["reason"] == "memory"
    assert cad_study.estimate(dict(doc, studies=[_part_study(1)]), "study99", h)["ok"]
    record = cad_study.run(dict(doc, studies=[_part_study(1)]), "study99", h, jobs=O.Jobs())
    assert record["ok"], record                           # and after meshing: the part's tetrahedra and nodes


# ---- a face a left-out body covers (section 18.2.1), with the worker's contact pairs ---------------------------------
# The replay asks the worker for --contact-pairs (cad_structure.CONTACT_PAIRS, on); the fixture names the switch.

@pytest.fixture
def pairs(monkeypatch):
    monkeypatch.setattr(cad_structure, "CONTACT_PAIRS", True)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("load", ["pressure", "force"])
def test_a_load_on_a_face_a_left_out_body_covers_acts_on_it(native, built, pairs, order, load):
    """Body3's end face lies wholly in its contact with body7, which the study leaves out: with the pairs it is exposed
    for the study, and a pressure (or the same total force) on it compresses the part on its rollers exactly."""
    p = 1e7
    area = 600e-6                                        # the end face, 600 mm², from the contact's area
    end = dict(id="bc4", kind="pressure", pa=p, faces=[PART + "end"], unresolved=[]) if load == "pressure" else \
        dict(id="bc4", kind="force", fx=0, fy=0, fz=-p * area, faces=[PART + "end"], unresolved=[])
    doc = dict(O.bimetal_cantilever(2.0, element_order=order), conditions=ROLLERS + [end], studies=[_part_study(order)])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    assert PART + "end" in record["field"]["boundary_faces"]
    coef, misfit = _affine(_points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    assert np.abs(np.diag(coef[:3]) - np.array([NU, NU, -1.0]) * p / E).max() <= 1e-9 * p / E


def test_the_pairs_stay_out_of_the_mesh_key_and_a_mesh_kept_without_them_is_made_again(native, built, pairs,
                                                                                    monkeypatch):
    from collections import OrderedDict
    from simcase.studio import cad_mesh as M
    monkeypatch.setattr(M, "_cache", OrderedDict())                # no mesh kept by an earlier test
    doc = dict(O.bimetal_cantilever(2.0, element_order=1), conditions=ROLLERS, studies=[_part_study(1)])
    plain, _ = M.prepare(doc, 2.0)
    paired, _ = M.prepare(doc, 2.0, contact_pairs=True)
    assert "facet_pairs" in paired["solid"]["plc"] and "facet_pairs" not in plain["solid"]["plc"]
    assert M.mesh_key(plain)[0] == M.mesh_key(paired)[0]
    first = M.mesh(plain, jobs=O.Jobs())
    assert "contact_pairs" not in first["volume_mesh"]
    second = M.mesh(paired, jobs=O.Jobs())
    assert not second["reused"] and "contact_pairs" in second["volume_mesh"]
    rows = M.unpack_mesh(second["volume_mesh"])["contact_pairs"]["~body3|body7"]
    assert len(rows) == len(M.unpack_mesh(second["volume_mesh"])["faces"]["~body3|body7"]) and set(rows.tolist()) == {0}
    assert M.mesh(paired, jobs=O.Jobs())["reused"] and M.mesh(plain, jobs=O.Jobs())["reused"]


# The 20 x 10 x 5 mm plate (body3) of the contact-face cases with a 5 mm cube (body6) on its top and a box of air
# (body51, margin 2 mm) around both. The study lists the plate alone. Its top face, 200 mm², lies in two contacts:
# 25 mm² under the cube and 175 mm² beside it in the air, both bodies left out; its other faces lie in the air.

def _plate_with_cube(air=True):
    import cad_enclosure_docs as D
    import test_cad_contact_faces as F
    from simcase.studio import cad_replay
    cube = [D.rect("s4", "wp10", 2, 2, 7, 7, "B"), D.ext("e5", "s4", "body6", "new", 5)]
    if air:
        return F.plate_with(cube, [D.wp(10, 5)])
    doc = D.doc([D.rect("s1", "XY", 0, 0, 20, 10, "A"), D.ext("e2", "s1", "body3", "new", 5), *cube], [D.wp(10, 5)])
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def _plate_on_rollers(order, load):
    import cad_enclosure_docs as D
    doc = _plate_with_cube()
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    air = dict(id="mat91", name="Air", thermal_conductivity=0.026, density=1.2, specific_heat=1005.0)
    plate = "body3/e2/s1/"
    p, area = 1e7, 200e-6
    top = dict(id="bc4", kind="pressure", pa=p, faces=[plate + "end"], unresolved=[]) if load == "pressure" else \
        dict(id="bc4", kind="force", fx=0, fy=0, fz=-p * area, faces=[plate + "end"], unresolved=[])
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[plate + face], unresolved=[])
               for i, face in enumerate(("side/Al3", "side/Al0", "start"), start=1)]
    return dict(doc, materials=[steel, air], conditions=rollers + [top],
                bodies=[dict(body="body3", material="mat90"), dict(body="body6", material="mat90"),
                        dict(body="body51", material="mat91")],
                studies=[_part_study(order)]), plate, p


def test_the_worker_pairs_the_top_of_the_plate_with_the_cube_and_the_air(native):
    """The real reply: the top face is in two pairs, 25 and 175 mm², and its facets carry the pair they lie in."""
    from simcase.studio import cad_replay
    doc, plate, _ = _plate_on_rollers(1, "pressure")
    reply = cad_replay.replay(doc, for_mesh=True, h_mm=2.0, contact_pairs=True)
    assert reply["ok"], reply
    contacts = {c["tag"]: c for c in reply["contacts"]}
    cube, air = contacts["~body3|body6"], contacts["~body3|body51"]
    top = cube["faces"].index([plate + "end", "body6/e5/s4/start"])
    assert cube["pair_areas_mm2"][top] == pytest.approx(25.0, rel=1e-12)
    in_air = [k for k, pair in enumerate(air["faces"]) if pair[0] == plate + "end"]
    assert [air["pair_areas_mm2"][k] for k in in_air] == [pytest.approx(175.0, rel=1e-12)]
    assert sum(air["pair_areas_mm2"]) == pytest.approx(air["area_mm2"], rel=1e-12)
    plc = reply["plc"]
    assert len(plc["facet_pairs"]) == len(plc["tags"])
    used = {(t, k) for t, k in zip(plc["tags"], plc["facet_pairs"]) if t.startswith("~body3|")}
    assert ("~body3|body6", top) in used and ("~body3|body51", in_air[0]) in used
    assert all(k is None for t, k in zip(plc["tags"], plc["facet_pairs"]) if not t.startswith("~"))


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("load", ["pressure", "force"])
def test_a_load_on_a_face_two_left_out_bodies_cover_in_part_acts_on_all_of_it(native, built, pairs, order, load):
    """A pressure on the plate's whole top (or the same total force, p x 200 mm²), half under the cube and half in
    the air, both left out: the plate on its rollers is compressed exactly, the top in the record's surface."""
    doc, plate, p = _plate_on_rollers(order, load)
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    assert plate + "end" in record["field"]["boundary_faces"]
    assert record["field"]["region_names"] == ["body3"]
    coef, misfit = _affine(_points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    assert np.abs(np.diag(coef[:3]) - np.array([NU, NU, -1.0]) * p / E).max() <= 1e-9 * p / E


@pytest.mark.parametrize("order", [1, 2])
def test_a_symmetry_face_a_left_out_body_covers_in_part_holds_on_all_of_it(native, built, pairs, order):
    """No air: the cube covers 25 of the plate's top 200 mm², the worker splitting the top at the cube's outline (the
    rest keeps the face's own name). A roller on the whole top, two on the sides and a pressure on the bottom: the
    plate is compressed exactly, so the roller holds the top's own facets and those under the cube on one plane."""
    doc = _plate_with_cube(air=False)
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    plate, p = "body3/e2/s1/", 1e7
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[plate + face], unresolved=[])
               for i, face in enumerate(("side/Al3", "side/Al0", "end"), start=1)]
    bottom = dict(id="bc4", kind="pressure", pa=p, faces=[plate + "start"], unresolved=[])
    doc = dict(doc, materials=[steel], conditions=rollers + [bottom],
               bodies=[dict(body="body3", material="mat90"), dict(body="body6", material="mat90")],
               studies=[_part_study(order)])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    field = record["record"]["field"]
    coef, misfit = _affine(_points(field), _unpack(field["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    assert np.abs(np.diag(coef[:3]) - np.array([NU, NU, -1.0]) * p / E).max() <= 1e-9 * p / E


@pytest.mark.parametrize("order", [1, 2])
def test_a_heat_structure_study_holds_a_face_a_left_out_body_covers_in_part(native, built, pairs, order):
    """The heat-structure kind on the plate and the left-out cube (no air): the bottom held at 350 K and pressed,
    the rest insulated, so the whole model's heat is 350 K; rollers on two sides and on the top, which the cube
    covers in part. The plate expands freely by alpha 50 K and is compressed by the pressure, exactly."""
    doc = _plate_with_cube(air=False)
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    plate, p = "body3/e2/s1/", 1e7
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[plate + face], unresolved=[])
               for i, face in enumerate(("side/Al3", "side/Al0", "end"), start=1)]
    bottom = [dict(id="bc4", kind="pressure", pa=p, faces=[plate + "start"], unresolved=[]),
              dict(id="bc5", kind="fixed_temperature", kelvin=350.0, faces=[plate + "start"], unresolved=[])]
    doc = dict(doc, materials=[steel], conditions=rollers + bottom,
               bodies=[dict(body="body3", material="mat90"), dict(body="body6", material="mat90")],
               studies=[_part_study(order, "thermo_structural", reference_kelvin=300.0)])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    field = record["record"]["field"]
    assert field["region_names"] == ["body3"]
    points = _points(field)
    assert np.abs(_unpack(field["temperature_k"], "<f8") - 350.0).max() <= 1e-9
    coef, misfit = _affine(points, _unpack(field["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    expected = ALPHA * 50.0 + np.array([NU, NU, -1.0]) * p / E
    assert np.abs(np.diag(coef[:3]) - expected).max() <= 1e-9 * np.abs(expected).max()


# Two stacked 20 x 10 x 5 mm steel blocks of the same footprint, bonded: body3 below on rollers, body6 on top with
# 350 K on its top face and every other face insulated, so the heat of the whole model is 350 K in both. The structure
# lists body3 only; a pressure of 10 MPa on body6's top takes no part. By hand: body3 expands freely, every strain
# alpha (350 - 300) = 6e-4, its top rises 5 mm x 6e-4 = 3 um and nothing is stressed; the whole model's run, where
# body6 pushes, takes p L / E = 0.25 um off that rise.

def _stacked(order, bodies):
    import cad_enclosure_docs as D
    from simcase.studio import cad_replay
    doc = D.doc([D.rect("s1", "XY", 0, 0, 20, 10, "A"), D.ext("e2", "s1", "body3", "new", 5),
                 D.rect("s4", "wp10", 0, 0, 20, 10, "B"), D.ext("e5", "s4", "body6", "new", 5)], [D.wp(10, 5)])
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    low, top = "body3/e2/s1/", "body6/e5/s4/"
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[low + face], unresolved=[])
               for i, face in enumerate(("side/Al3", "side/Al0", "start"), start=1)]
    weight = dict(id="bc4", kind="pressure", pa=1e7, faces=[top + "end"], unresolved=[])
    heat = dict(id="bc9", kind="fixed_temperature", kelvin=350.0, faces=[top + "end"], unresolved=[])
    study = dict(id="study99", name="S", kind="thermo_structural", reference_kelvin=300.0)
    if order == 2:
        study["element_order"] = 2
    if bodies is not None:
        study["bodies"] = bodies
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    return dict(upgraded["document"], materials=[steel], conditions=rollers + [weight, heat],
                bodies=[dict(body="body3", material=steel["id"]), dict(body="body6", material=steel["id"])],
                studies=[study])


STUDIO_READS = """
import {readFileSync} from 'node:fs';
const S = %s;
const R = await import(S + 'workspace-cad-heat-record.mjs'), W = await import(S + 'workspace-cad-structure-results.mjs');
const r = JSON.parse(readFileSync(%s, 'utf8'));
console.log(JSON.stringify({read: R.isCadStructuralRecord(r), text: W.studyBodiesResultText(r)}));
"""


def _studio_reads(record, tmp_path):
    import json
    import subprocess
    from pathlib import Path
    source = tmp_path / "record.json"
    source.write_text(json.dumps(record))
    static = Path(cad_study.__file__).parent / "static"
    try:
        done = subprocess.run(["node", "--input-type=module", "-e",
                               STUDIO_READS % (json.dumps(static.as_uri() + "/"), json.dumps(str(source)))],
                              capture_output=True, text=True, timeout=300)
    except FileNotFoundError:
        pytest.fail("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


@pytest.mark.parametrize("order", [1, 2])
def test_a_heated_block_under_a_left_out_block_expands_freely_and_studio_reads_the_record(native, order, tmp_path):
    record = cad_study.run(_stacked(order, ["body3"]), "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    values = record["values"]
    assert list(values) == ["heat", "structure"]
    assert list(values["structure"])[-1] == "unused_conditions" and values["structure"]["unused_conditions"] == ["bc4"]
    assert {b: (h["minimum_k"], h["maximum_k"]) for b, h in values["heat"]["bodies"].items()} == {
        "body3": (350.0, 350.0), "body6": (350.0, 350.0)}
    field = record["field"]
    u = _unpack(field["displacement_m"], "<f8").reshape(-1, 3)
    coef, misfit = _affine(_points(field), u)
    assert misfit <= 1e-12
    assert np.abs(coef[:3] - ALPHA * 50.0 * np.eye(3)).max() <= 1e-9 * ALPHA * 50.0
    assert u[:, 2].max() == pytest.approx(5e-3 * ALPHA * 50.0, rel=1e-9)
    assert values["structure"]["bodies"]["body3"]["max_von_mises_pa"] <= 1e-9 * E * ALPHA * 50.0
    assert [r["name"] for r in record["surface"]["regions"]] == ["body3"]
    studio = _studio_reads(record, tmp_path)
    assert studio["read"] is True
    assert studio["text"]["en"].endswith("Structural conditions on bodies it leaves out took no part: bc4.")
    if order == 1:
        whole = cad_study.run(_stacked(1, None), "study99", 2.0, jobs=O.Jobs())["record"]
        nodes = _unpack(whole["field"]["nodes_m"], "<f8").reshape(-1, 3)
        rise = _unpack(whole["field"]["displacement_m"], "<f8").reshape(-1, 3)[np.isclose(nodes[:, 2], 5e-3), 2]
        assert rise == pytest.approx(5e-3 * (ALPHA * 50.0 - 1e7 / E), rel=1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_the_upper_block_alone_on_the_face_the_lower_covers_is_compressed_and_its_surface_is_its_own(native, order,
                                                                                                     tmp_path):
    """The structure lists body6, the second body: rollers on two of its sides and on its bottom, which body3 (left
    out) covers wholly, and 10 MPa on its top. By hand it is compressed exactly (strains nu p / E, nu p / E, -p / E);
    the record's field and surface name body6 alone, and Studio reads the record."""
    doc = _stacked(order, ["body6"])
    top = "body6/e5/s4/"
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[top + face], unresolved=[])
               for i, face in enumerate(("side/Bl3", "side/Bl0", "start"), start=1)]
    weight = next(c for c in doc["conditions"] if c["id"] == "bc4")
    study = dict(doc["studies"][0], kind="structural")
    study.pop("reference_kelvin")
    doc = dict(doc, conditions=rollers + [weight], studies=[study])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    assert record["field"]["region_names"] == ["body6"]
    assert [r["name"] for r in record["surface"]["regions"]] == ["body6"]
    assert top + "start" in record["field"]["boundary_faces"]
    coef, misfit = _affine(_points(record["field"]), _unpack(record["field"]["displacement_m"], "<f8").reshape(-1, 3))
    assert misfit <= 1e-12
    assert np.abs(np.diag(coef[:3]) - np.array([NU, NU, -1.0]) * 1e7 / E).max() <= 1e-9 * 1e7 / E
    assert _studio_reads(record, tmp_path)["read"] is True


def test_a_face_covered_by_a_listed_body_and_a_left_out_one_carries_its_condition_on_the_left_out_part(native, built):
    """The plate (body3) and a block (body6) on half of its +x face, both listed, in a box of air left out: that face
    has no exposed part, and it is covered for the study only where body6 lies (section 18.2: every pair with a listed
    body). A pressure on it acts on the 25 mm² under the air alone, its resultant exactly p A along -x, and the run
    balances; before, the check refused it with CAD_CONDITION_INTERFACE."""
    import cad_enclosure_docs as D
    import test_cad_contact_faces as F
    doc = F.plate_with([D.rect("s4", "XY", 20, 0, 30, 5, "B"), D.ext("e5", "s4", "body6", "new", 5)])
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    air = dict(id="mat91", name="Air", thermal_conductivity=0.026, density=1.2, specific_heat=1005.0)
    plate, p = "body3/e2/s1/", 1e6
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[plate + face], unresolved=[])
               for i, face in enumerate(("side/Al3", "side/Al0", "start"), start=1)]
    side = dict(id="bc4", kind="pressure", pa=p, faces=[plate + "side/Al1"], unresolved=[])
    study = dict(id="study99", name="S", kind="structural", bodies=["body3", "body6"])
    doc = dict(doc, materials=[steel, air], conditions=rollers + [side], studies=[study],
               bodies=[dict(body="body3", material="mat90"), dict(body="body6", material="mat90"),
                       dict(body="body51", material="mat91")])
    checked = cad_study.check(doc, "study99", 2.0, None)
    assert "refusal" not in checked, checked["refusal"]
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    structure = record["record"]["values"]                        # a structural record: the structure's values
    assert structure["loads_n"]["bc4"] == pytest.approx([-p * 25e-6, 0.0, 0.0], abs=1e-9 * p * 25e-6)
    assert np.abs(structure["force_balance_n"]).max() <= 1e-9 * p * 25e-6


# ---- coupled heat and structure on the listed bodies (section 18.4) ------------------------------------------------
# One mesh: the heat on every body, the structure on the listed ones at the same nodes. With coupling.thermoelastic
# only the listed bodies' tetrahedra take the thermoelastic heat -T0 beta tr(eps)' and the capacity at constant strain
# rho c - 3 T0 alpha beta; a left-out body takes neither (rho c as given). Steel: beta = E alpha / (1 - 2 nu)
# = 6e6 Pa/K, 3 T0 alpha beta = 64,800 J/(m3 K) against rho c = 3,588,000.

RHO_C = 7800.0 * 460.0
BETA = E * ALPHA / (1.0 - 2.0 * NU)
STRAIN_CAPACITY = RHO_C - 3.0 * 300.0 * ALPHA * BETA


def _coupled_study(**extra):
    return dict(id="study99", name="S", kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                bodies=["body3"], coupling=dict(thermoelastic=True, tolerance_k=1e-10), **extra)


HEATED = dict(id="study98", name="Heat", kind="transient_heat", initial_kelvin=300.0,
              time=dict(end_s=4.0, steps=4, save_every=2))


def _heat_bodies(record):
    return record["values"]["heat"]["bodies"]


def test_a_free_listed_body_heated_with_a_left_out_one_rises_at_q_over_rho_c_without_stress(native, built):
    """The bimetal's two steel bars bonded, the listed one on rollers, both heated at q = rho c, insulated: in the
    listed bar free expansion gives the thermoelastic heat back to the capacity at constant strain, rho c dT/dt = q;
    the left-out bar takes rho c dT/dt = q by section 18.4. Both rise 1 K/s, exactly with backward Euler, and the
    listed bar expands freely without stress."""
    doc = O.bimetal_cantilever(2.0, element_order=1)
    doc = dict(doc, bodies=[dict(b, heat_source_density=RHO_C) for b in doc["bodies"]], conditions=ROLLERS,
               studies=[HEATED, _coupled_study()])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    heat = _heat_bodies(record)
    times = record["values"]["heat"]["times_s"]
    for b in ("body3", "body7"):
        assert np.abs(np.array(heat[b]["minimum_k"]) - (300.0 + np.array(times))).max() <= 1e-9
        assert np.abs(np.array(heat[b]["maximum_k"]) - (300.0 + np.array(times))).max() <= 1e-9
    volume = heat["body3"]["volume_mm3"] * 1e-9
    assert heat["body3"]["thermoelastic_w"] == pytest.approx([-3 * 300.0 * ALPHA * BETA * volume] * 4, rel=1e-9)
    assert not np.any(heat["body7"]["thermoelastic_w"])
    field = record["field"]
    points = _points(field)
    for i, t in enumerate(field["saved_s"]):
        assert np.abs(_unpack(field["temperature_k"][i], "<f8") - (300.0 + t)).max() <= 1e-9
        assert np.abs(_unpack(field["von_mises_pa"][i], "<f8")).max() <= 1e-12 * BETA * max(t, 1.0)
        coef, misfit = _affine(points, _unpack(field["displacement_m"][i], "<f8").reshape(-1, 3)) if t else (None, 0)
        if t:
            assert misfit <= 1e-12 and np.abs(np.diag(coef[:3]) - ALPHA * t).max() <= 1e-9 * ALPHA * t


def test_a_held_listed_body_takes_the_capacity_at_constant_strain_and_a_left_out_one_rho_c(native, built):
    """Two separate steel blocks heated at q = rho c, insulated; the listed one held on all six faces. Without strain
    the listed block takes no thermoelastic heat and rises at q / (rho c - 3 T0 alpha beta), the left-out one at
    q / rho c; the held block's stress is -beta (T - T0) in every direction."""
    import cad_enclosure_docs as D
    from simcase.studio import cad_replay
    doc = D.doc([D.rect("s1", "XY", 0, 0, 10, 10, "A"), D.ext("e2", "s1", "body3", "new", 10),
                 D.rect("s4", "XY", 20, 0, 30, 10, "B"), D.ext("e5", "s4", "body6", "new", 10)])
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    faces = ["body3/e2/s1/" + f for f in ("side/Al0", "side/Al1", "side/Al2", "side/Al3", "start", "end")]
    steel = dict(O.bimetal_cantilever(2.0)["materials"][0])
    doc = dict(upgraded["document"], materials=[steel],
               bodies=[dict(body=b, material="mat90", heat_source_density=RHO_C) for b in ("body3", "body6")],
               conditions=[dict(id="bc1", kind="fixed", faces=faces, unresolved=[])], studies=[HEATED, _coupled_study()])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    heat, times = _heat_bodies(record), np.array(record["values"]["heat"]["times_s"])
    held = 300.0 + times * RHO_C / STRAIN_CAPACITY
    for key in ("minimum_k", "maximum_k"):
        assert np.abs(np.array(heat["body3"][key]) - held).max() <= 1e-9
        assert np.abs(np.array(heat["body6"][key]) - (300.0 + times)).max() <= 1e-9
    body = record["values"]["structure"]["bodies"]["body3"]
    stress = -BETA * (held[-1] - 300.0)
    assert body["min_principal_pa"] == pytest.approx(stress, rel=1e-9)
    assert body["max_principal_pa"] == pytest.approx(stress, rel=1e-9)


def test_coupled_listed_bars_reach_the_steady_state_of_the_one_way_study(native, built):
    """The two bonded bars held at 350 K under the listed bar and 300 K over the left-out one, from 300 K: after
    100 s (about 14 times L^2 / kappa, backward Euler in 5 s steps) the coupled run is at its steady state, where the
    strain no longer changes and the thermoelastic heat vanishes: its temperature and displacement equal the one-way
    study's on the same mesh within 1e-9 (the temperature linear, 350 to 325 K across the listed bar)."""
    doc = O.bimetal_cantilever(2.0, element_order=1)
    ends = [dict(id="bc5", kind="fixed_temperature", kelvin=350.0, faces=[PART + "start"], unresolved=[]),
            dict(id="bc6", kind="fixed_temperature", kelvin=300.0, faces=["body7/extrude6/sketch5/end"],
                 unresolved=[])]
    doc = dict(doc, conditions=ROLLERS + ends)
    long = dict(HEATED, time=dict(end_s=100.0, steps=20, save_every=20))
    coupled_run = cad_study.run(dict(doc, studies=[long, _coupled_study()]), "study99", 2.0, jobs=O.Jobs())
    one_way = cad_study.run(dict(doc, studies=[dict(id="study99", name="S", kind="thermo_structural",
                                                    reference_kelvin=300.0, bodies=["body3"])]), "study99", 2.0,
                            jobs=O.Jobs())
    assert coupled_run["ok"] and one_way["ok"], (coupled_run, one_way)
    c, o = coupled_run["record"]["field"], one_way["record"]["field"]
    t_c, t_o = _unpack(c["temperature_k"][-1], "<f8"), _unpack(o["temperature_k"], "<f8")
    u_c, u_o = _unpack(c["displacement_m"][-1], "<f8"), _unpack(o["displacement_m"], "<f8")
    assert np.abs(t_c - t_o).max() <= 1e-9 and np.abs(u_c - u_o).max() <= 1e-9 * np.abs(u_o).max()
    _, misfit = _affine(_unpack(o["nodes_m"], "<f8").reshape(-1, 3), t_o[:, None])
    assert misfit <= 1e-12 and (t_o.min(), t_o.max()) == (pytest.approx(325.0, rel=1e-12), pytest.approx(350.0, rel=1e-12))

def test_a_coupled_joule_loop_feeds_the_listed_bodies_the_whole_models_temperature(native, built):
    """A steady Joule study with sigma a table under the heat-structure study: the loop (electric and heat, the whole
    model) does not read the structure, so listing the bodies leaves it as it is, bit for bit, and the listed bar
    reads its temperature at its own nodes."""
    sigma = {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}
    doc = O.bimetal_cantilever(2.0, element_order=1)
    steel = dict(doc["materials"][0], electrical_conductivity=sigma)
    left, right = [PART + "side/left", "body7/extrude6/sketch5/side/r-left"], \
        [PART + "side/right", "body7/extrude6/sketch5/side/r-right"]
    conditions = ROLLERS + [dict(id="bc91", kind="potential", volts=0.02, faces=left, unresolved=[]),
                            dict(id="bc92", kind="potential", volts=0.0, faces=right, unresolved=[]),
                            dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=left + right, unresolved=[])]
    joule = dict(id="study98", name="Joule", kind="joule", coupling=dict(tolerance_k=1e-9))
    study = dict(id="study99", name="S", kind="thermo_structural", reference_kelvin=300.0, heat="study98")
    runs = {}
    for listed in (False, True):
        s = dict(study, bodies=["body3"]) if listed else study
        record = cad_study.run(dict(doc, materials=[steel], conditions=conditions, studies=[joule, s]), "study99",
                               2.0, jobs=O.Jobs())      # the bars bonded: one group, held by body3's rollers
        assert record["ok"], record
        runs[listed] = record["record"]
    whole, part = runs[False], runs[True]
    assert part["values"]["coupling"] == whole["values"]["coupling"]
    assert part["values"]["heat"] == whole["values"]["heat"]
    nodes_whole = _unpack(whole["field"]["nodes_m"], "<f8").reshape(-1, 3)
    nodes_part = _unpack(part["field"]["nodes_m"], "<f8").reshape(-1, 3)
    index = {tuple(p): i for i, p in enumerate(nodes_whole)}
    t_whole = _unpack(whole["field"]["temperature_k"], "<f8")
    t_part = _unpack(part["field"]["temperature_k"], "<f8")
    assert len(t_part) == len(nodes_part) < len(nodes_whole)
    assert np.array_equal(t_part, t_whole[[index[tuple(p)] for p in nodes_part]])


def test_a_coupled_record_on_the_second_body_names_it_alone_and_studio_reads_it(native, built, tmp_path):
    """The stacked blocks, the coupled study listing body6 (the second body) on rollers of its own, body3's rollers
    left unused, both heated at q = rho c: the record's field and surface name body6 alone, the unused conditions
    are with the structure's values, Studio reads the record, and both blocks rise 1 K/s."""
    doc = _stacked(1, None)
    top = "body6/e5/s4/"
    rollers = [dict(id=f"bc{i}", kind="symmetry", faces=[top + face], unresolved=[])
               for i, face in enumerate(("side/Bl3", "side/Bl0", "start"), start=11)]
    unused = [c for c in doc["conditions"] if c["kind"] == "symmetry"]                   # body3's rollers
    doc = dict(doc, conditions=unused + rollers,
               bodies=[dict(b, heat_source_density=RHO_C) for b in doc["bodies"]],
               studies=[HEATED, dict(_coupled_study(), bodies=["body6"])])
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    values = record["values"]
    assert "unused_conditions" not in values and values["structure"]["unused_conditions"] == ["bc1", "bc2", "bc3"]
    assert record["field"]["region_names"] == ["body6"]
    assert [r["name"] for r in record["surface"]["regions"]] == ["body6"]
    assert 0 < record["mesh"]["solved_tetrahedra"] < record["mesh"]["tetrahedra"]
    times = np.array(values["heat"]["times_s"])
    for b in ("body3", "body6"):
        assert np.abs(np.array(values["heat"]["bodies"][b]["maximum_k"]) - (300.0 + times)).max() <= 1e-9
    assert _studio_reads(record, tmp_path)["read"] is True


def test_the_estimate_of_a_coupled_study_on_listed_bodies_repeats_its_solves(native, built):
    """As without the list, a coupled study's estimate gives the loop's iterations and repeats the solve terms; the
    structure's terms on the listed bodies' share, so it is not above the same study without the list, and above the
    study without the coupling."""
    doc = O.bimetal_cantilever(2.0, element_order=1)
    doc = dict(doc, bodies=[dict(b, heat_source_density=RHO_C) for b in doc["bodies"]], conditions=ROLLERS)
    listed = cad_study.estimate(dict(doc, studies=[HEATED, _coupled_study()]), "study99", 2.0)
    plain = cad_study.estimate(dict(doc, studies=[HEATED, {k: v for k, v in _coupled_study().items()
                                                           if k != "bodies"}]), "study99", 2.0)
    once = cad_study.estimate(dict(doc, studies=[HEATED, dict(_coupled_study(), coupling={})]), "study99", 2.0)
    assert listed["ok"] and plain["ok"] and once["ok"], (listed, plain, once)
    assert listed["coupling"]["iterations"] == plain["coupling"]["iterations"] > 1 and "coupling" not in once
    assert once["time_s"] < listed["time_s"] <= plain["time_s"]
    assert listed["coupling"]["time_worst_s"] <= plain["coupling"]["time_worst_s"]
    assert listed["solved_tetrahedra"] < listed["tetrahedra"] == plain["tetrahedra"]
    # section 21.2: the study solved once plus the loop's solves, the structure's at the listed bodies' own count
    steps, share = HEATED["time"]["steps"], 1.2 * listed["solved_tetrahedra"] / 1.86
    solves = listed["coupling"]["iterations"] * steps
    assert listed["time_s"] == pytest.approx(
        once["time_s"] + solves * (0.0009 * 1.2 * listed["counted"] + 0.0081 * share) / 1000.0, abs=0.21)
    assert listed["time_margin"] == plain["time_margin"] == once["time_margin"] == 1.2


def test_a_coupled_study_with_air_left_out_checks_the_capacity_on_the_listed_bodies_only(native, built):
    """The plate and the cube in a box of air, the coupled study listing the plate: the air has no thermal expansion
    or Young's modulus, and the capacity at constant strain is checked on the listed bodies alone (section 18.4), so
    the study runs; the plate on its rollers, all three bodies heated at their own rho c, rises with the air."""
    doc, plate, _ = _plate_on_rollers(1, "pressure")
    rollers = [c for c in doc["conditions"] if c["kind"] == "symmetry"]
    air = next(m for m in doc["materials"] if m["id"] == "mat91")
    sources = {"mat90": RHO_C, "mat91": air["density"] * air["specific_heat"]}
    doc = dict(doc, conditions=rollers,
               bodies=[dict(b, heat_source_density=sources[b["material"]]) for b in doc["bodies"]],
               studies=[HEATED, dict(_coupled_study(), bodies=["body3"])])
    checked = cad_study.check(doc, "study99", 2.0, None)
    assert "refusal" not in checked, checked
    record = cad_study.run(doc, "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    heat = record["record"]["values"]["heat"]
    times = np.array(heat["times_s"])
    for b in ("body3", "body6", "body51"):
        assert np.abs(np.array(heat["bodies"][b]["maximum_k"]) - (300.0 + times)).max() <= 1e-9


def test_thermoelasticity_with_a_coupled_joule_loop_on_listed_bodies_follows_the_implicit_rise(native, built,
                                                                                               tmp_path):
    """The three fields on listed bodies: the bimetal's bars, the listed one on rollers and free to expand, carry a
    current along x (0.1 V over L) with sigma a linear table a + b T, insulated, under a coupled thermo-elastic study
    over the transient Joule study. Every field is uniform: the listed bar's free expansion gives its thermoelastic
    heat back and the left-out bar takes rho c by rule, so both follow backward Euler's
    rho c (T_n - T_n-1) / dt = sigma(T_n) E^2, i.e. T_n = (rho c T_n-1 + dt a E^2) / (rho c - dt b E^2)."""
    sigma = {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}           # a = -2e5 S/m, b = 1000 S/(m K)
    doc = O.bimetal_cantilever(2.0, element_order=1)
    steel = dict(doc["materials"][0], electrical_conductivity=sigma)
    left, right = [PART + "side/left", "body7/extrude6/sketch5/side/r-left"], \
        [PART + "side/right", "body7/extrude6/sketch5/side/r-right"]
    volts = 0.1
    conditions = ROLLERS + [dict(id="bc91", kind="potential", volts=volts, faces=left, unresolved=[]),
                            dict(id="bc92", kind="potential", volts=0.0, faces=right, unresolved=[])]
    joule = dict(id="study98", name="Joule", kind="joule", initial_kelvin=300.0,
                 time=dict(end_s=4.0, steps=4, save_every=2))
    record = cad_study.run(dict(doc, materials=[steel], conditions=conditions, studies=[joule, _coupled_study()]),
                           "study99", 2.0, jobs=O.Jobs())
    assert record["ok"], record
    record = record["record"]
    field, values = record["field"], record["values"]
    length = float(np.ptp(_unpack(field["nodes_m"], "<f8").reshape(-1, 3)[:, 0]))
    e2, a, b = (volts / length) ** 2, -2e5, 1000.0
    exact = [300.0]
    for _ in range(4):
        exact.append((RHO_C * exact[-1] + 1.0 * a * e2) / (RHO_C - 1.0 * b * e2))
    for body in ("body3", "body7"):
        for key in ("minimum_k", "maximum_k"):
            assert np.abs(np.array(values["heat"]["bodies"][body][key]) - exact).max() <= 1e-9
    assert values["coupling"]["iterations"] == [values["coupling"]["iterations"][0]] * 4 > [1] * 4
    for i, t in enumerate(field["saved_s"]):
        rise = exact[int(round(t))] - 300.0
        assert np.abs(_unpack(field["von_mises_pa"][i], "<f8")).max() <= 1e-12 * BETA * max(rise, 1.0)
    assert record["field"]["region_names"] == ["body3"] and _studio_reads(record, tmp_path)["read"] is True
