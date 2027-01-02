# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The interface state ``contact`` in the readers and in the runs that do not solve it yet (cad_document_v17.md
section 11).

Each reader case of cad_v17_contact.json is read by the worker's ``--upgrade`` and by Studio's reader
(drivers/cad_document_driver.cjs): a valid one comes back as written from both, a refused one gives the fixture's code and
JSON pointer in both. A valid case is also replayed: the worker builds its solids from a second, typed reading of the
document, which ``--upgrade`` does not reach.

The runs (section 11.4): a heat run of the base with the pair in contact gives the record of the same document with the
pair bonded, a modes study the record of it separated, bit for bit apart from the embedded document, the run's identity
and its timings. A structural study solves the pair at either element order, a thermo_structural one is refused with
``contact_kind``, and one whose ``bodies`` leave a body of the pair out runs. The Python side reads no interface grammar: the worker validates. Editing is tested in
studio_cad_v17_contact.cjs.

The tests need the CAD worker and Node.js, and the runs the compiled mesher; without them they are skipped, not passed.
"""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker

import simcase
from simcase.studio import cad_heat, cad_replay, cad_study

HERE = Path(__file__).parent
CASES = json.loads((HERE / "cad_v17_contact.json").read_text(encoding="utf-8"))
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))
PAIR = ["body3", "body6"]
H_MM = 5.0


def document(interfaces, version=None, studies=()):
    """The fixture's base with these interfaces and studies, and its version where given."""
    doc = copy.deepcopy(CASES["base"])
    doc["interfaces"] = copy.deepcopy(interfaces)
    doc["studies"] = copy.deepcopy(list(studies))
    if version is not None:
        doc["version"] = version
    return doc


def ordered(value):
    """A JSON value with object keys kept in order, for a comparison that includes the key order."""
    if isinstance(value, dict):
        return [(k, ordered(v)) for k, v in value.items()]
    if isinstance(value, list):
        return [ordered(v) for v in value]
    return value


@pytest.fixture(scope="module")
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


@pytest.fixture(scope="module")
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def studio(doc):
    job = subprocess.run(["node", str(DRIVER), "read"], input=json.dumps(doc), capture_output=True, text=True,
                         timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def test_the_fixture_is_well_formed():
    assert isinstance(CASES["about"], str) and CASES["about"]
    assert CASES["base"]["version"] == cad_replay.DOCUMENT_VERSION == 17 and CASES["base"]["interfaces"] == []
    names = [c["name"] for c in CASES["reader"]]
    assert len(set(names)) == len(names)
    for case in CASES["reader"]:
        if case["expect"] is not None:
            assert list(case["expect"]) == ["code", "path"] and case["expect"]["code"] == "CAD_SCHEMA", case["name"]
    # the refusals of section 11.2: an unknown state, contact before version 17, a pair written twice
    assert any(c.get("version") == 16 and c["expect"] for c in CASES["reader"])
    assert {c["expect"]["path"] for c in CASES["reader"] if c["expect"]} == {"/interfaces/0/state", "/interfaces/1"}


@pytest.mark.parametrize("case", CASES["reader"], ids=lambda c: c["name"])
def test_the_worker_and_studio_read_the_case_alike(tools, case):
    doc = document(case["interfaces"], case.get("version"))
    worker, mine = cad_replay.upgrade(doc), studio(doc)
    if case["expect"] is None:
        assert worker["ok"], worker
        assert "error" not in mine, mine
        assert ordered(worker["document"]) == ordered(mine) == ordered(doc)
        return
    assert worker["ok"] is False and "error" in mine, (worker, mine)
    expect, error = case["expect"], mine["error"]
    assert (worker["code"], worker.get("path")) == (error["code"], error["path"]) == (expect["code"], expect["path"])
    assert worker.get("params") == error.get("params"), (worker, error)


@pytest.mark.parametrize("case", [c for c in CASES["reader"] if c["expect"] is None], ids=lambda c: c["name"])
def test_a_valid_case_is_replayed_as_without_its_interfaces(tools, case):
    """An interface state changes no shape: the reply has the bodies, with their faces, of the document without it."""
    doc = document(case["interfaces"])
    out, bare = cad_replay.replay(doc), cad_replay.replay(document([]))
    assert bare["ok"], bare
    assert out["ok"], out
    assert out["bodies"] == bare["bodies"]


def test_an_assembly_pair_in_contact_is_read_and_replayed(tools):
    """Instance-qualified bodies (version 13) take the state as a part's do."""
    doc = json.loads((HERE / "data" / "cad_assembly_pair.json").read_text(encoding="utf-8"))
    doc = cad_replay.upgrade(doc)["document"]
    bodies = [f"{i['id']}:body3" for i in doc["instances"][:2]]
    contact = dict(doc, interfaces=[{"bodies": bodies, "state": "contact"}])
    worker, mine = cad_replay.upgrade(contact), studio(contact)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(contact)
    out, bare = cad_replay.replay(contact), cad_replay.replay(dict(doc, interfaces=[]))
    assert out["ok"] and bare["ok"], (out, bare)
    assert out["bodies"] == bare["bodies"]


def test_the_mesh_state_of_a_pair_in_contact_follows_the_study():
    """Section 11.2: a pair in contact is bonded for the heat, electric and Joule runs and separated for the elastic
    solve; a separated pair is separated for both; a document without an entry is unchanged."""
    solid = {"contacts": [{"tag": "~body3|body6", "bodies": PAIR}]}
    contact, separated = document([{"bodies": PAIR, "state": "contact"}]), document([{"bodies": PAIR, "state": "separated"}])
    assert cad_heat.bonded_contacts(contact, solid) == ["~body3|body6"]
    assert cad_heat.bonded_contacts(contact, solid, contact_separated=True) == []
    assert cad_heat.bonded_contacts(separated, solid) == cad_heat.bonded_contacts(separated, solid, True) == []
    assert cad_heat.bonded_contacts(document([]), solid) == cad_heat.bonded_contacts(document([]), solid, True) == ["~body3|body6"]


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def comparable(record):
    """A record without what differs between two runs of one model by construction: the run's identity and timings,
    and the embedded document, which keeps the state the user set."""
    return {k: v for k, v in record.items() if k not in ("run", "measured", "document")}


def test_a_heat_run_solves_a_pair_in_contact_as_bonded(native, tools):
    contact = cad_heat.run(document([{"bodies": PAIR, "state": "contact"}]), H_MM, jobs=Jobs(), reuse=False)
    bonded = cad_heat.run(document([]), H_MM, jobs=Jobs(), reuse=False)
    assert contact.get("ok") and bonded.get("ok"), (contact, bonded)
    assert contact["record"]["document"]["interfaces"] == [{"bodies": PAIR, "state": "contact"}]
    assert comparable(contact["record"]) == comparable(bonded["record"])
    assert contact["record"]["values"]["interfaces"]["~body3|body6"]["state"] == "bonded"
    # Studio's reader of the record expects the pair in contact to be solved as bonded
    check = f"""import {{readFileSync}} from 'node:fs';
const R = await import({json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())});
const r = JSON.parse(readFileSync(0, 'utf8'));
console.log(JSON.stringify([R.isCadHeatRecord(r), R.isCadHeatRecord({{...r, values: {{...r.values,
  interfaces: {{'~body3|body6': {{...r.values.interfaces['~body3|body6'], state: 'separated', w: 0}}}}}}}})]));"""
    job = subprocess.run(["node", "--input-type=module", "-e", check], input=json.dumps(contact["record"]),
                         capture_output=True, text=True, timeout=120, env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    assert json.loads(job.stdout) == [True, False]


MODES = dict(id="study90", name="Frequencies", kind="modes", count=3)


def test_a_modes_study_solves_a_pair_in_contact_as_separated(native):
    runs = {state: cad_study.run(document([{"bodies": PAIR, "state": state}], studies=[MODES]), "study90", H_MM,
                                 jobs=Jobs(), reuse=False) for state in ("contact", "separated")}
    assert all(r.get("ok") for r in runs.values()), runs
    assert comparable(runs["contact"]["record"]) == comparable(runs["separated"]["record"])


STRUCTURAL = dict(id="study91", name="Stress", kind="structural")
THERMO = dict(id="study92", name="Heat and stress", kind="thermo_structural", reference_kelvin=300.0)
ORDER2 = dict(STRUCTURAL, element_order=2)


@pytest.mark.parametrize("study, reason, extra", [(THERMO, "contact_kind", {})], ids=["thermo_structural"])
def test_a_study_that_cannot_solve_a_pair_in_contact_is_refused_before_any_solve(native, study, reason, extra):
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[study])
    out = cad_study.check(doc, study["id"], H_MM)
    refusal = out.get("refusal", out)
    assert refusal.get("ok") is False and refusal["code"] == "CAD_STRUCTURE", out
    assert refusal["params"] == {"reason": reason, "pairs": ["~body3|body6"], **extra}


def test_a_study_that_leaves_a_body_of_the_pair_out_is_not_refused(native):
    study = dict(THERMO, bodies=["body3"])
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[study])
    out = cad_study.check(doc, study["id"], H_MM)
    assert "refusal" not in out, out


def test_a_structural_study_solves_a_pair_in_contact(native):
    """Section 11.8: the record's contact values in their places, the works equal, the forces balanced, the fields and
    the surface, and the summary's rows after the overlaps."""
    from simcase.studio import cad_sweep
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    record = out["record"]
    values = record["values"]
    keys = list(values)
    assert keys.index("contacts") == keys.index("overlaps") + 1 and values["overlaps"] == {}
    assert keys.index("contact_work_j") == keys.index("stress_work_j") + 1
    contact = values["contacts"]["~body3|body6"]
    assert list(contact) == ["slave", "force_n", "normal_force_n", "area_mm2", "paired_area_mm2", "max_pressure_pa",
                             "max_gap_mm", "max_overlap_mm", "pressing_vertices", "vertices", "iterations"]
    assert contact["slave"] == "body3" and contact["normal_force_n"] > 0 and contact["paired_area_mm2"] == pytest.approx(100.0)
    assert 0 < contact["area_mm2"] <= contact["paired_area_mm2"] and 0 < contact["pressing_vertices"] <= contact["vertices"]
    # 3 of the 13 slave vertices press: a patch fewer than 3 vertices across, by the rules of galerkin.contact3d
    assert (contact["pressing_vertices"], contact["vertices"]) == (3, 13) and keys[-1] == "warnings"
    assert [w["code"] for w in values["warnings"]] == ["W-CONTACT-COARSE"]
    assert "fewer than 3 slave nodes across" in values["warnings"][0]["message"]
    assert abs(values["contact_work_j"]) <= 1e-9 * values["stress_work_j"]
    assert values["load_work_j"] == pytest.approx(values["stress_work_j"], rel=1e-9)
    assert all(abs(x) <= 1e-9 * 100 for x in values["force_balance_n"])
    assert set(record["field"]["contacts"]["~body3|body6"]) == {"nodes", "pressure_pa", "gap_m"}
    assert record["surface"]["contact_pressure_max"] == {"value": contact["max_pressure_pa"], "unit": "Pa"}
    rows = [name for name, _ in cad_sweep.record_summary(record)] if hasattr(cad_sweep, "record_summary") else None
    if rows is not None:
        at = rows.index("contacts/~body3|body6/normal_force_n")
        assert rows[at:at + 4] == [f"contacts/~body3|body6/{k}" for k in ("normal_force_n", "area_mm2", "max_pressure_pa",
                                                                          "max_gap_mm")]
    assert cad_sweep.summary_unit("contacts/~body3|body6/area_mm2") == "mm\u00b2"
    assert cad_sweep.summary_unit("contacts/~body3|body6/normal_force_n") == "N"


def test_the_surface_shows_each_pairs_slave_face_with_its_pressure(native):
    """Section 11.8's ``surface.contact_faces``: per pair, the slave face's order-1 triangles on their own vertices
    placed as the surface's ``positions``, with each vertex's contact pressure (that of ``field.contacts``) and
    displacement."""
    import base64
    import numpy as np
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    record = out["record"]
    arr = lambda e, d: np.frombuffer(base64.b64decode(e), dtype=d)              # noqa: E731
    faces = record["surface"]["contact_faces"]
    assert list(faces) == ["~body3|body6"]
    face = faces["~body3|body6"]
    assert list(face) == ["positions", "indices", "pressure", "displacement"]
    positions = arr(face["positions"], "<f4").reshape(-1, 3) + np.asarray(record["surface"]["origin_m"])
    indices = arr(face["indices"], "<u4")
    pressure, displacement = arr(face["pressure"], "<f4"), arr(face["displacement"], "<f4").reshape(-1, 3)
    assert len(indices) % 3 == 0 and indices.max() == len(positions) - 1 and len(np.unique(indices)) == len(positions)
    assert len(pressure) == len(positions) == len(displacement)
    assert np.allclose(positions[:, 0], 0.010, atol=1e-9)                 # the plane x = 10 mm the two blocks share
    corners = positions[indices.reshape(-1, 3)]
    area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1).sum()
    assert area * 1e6 == pytest.approx(100.0, rel=1e-6)
    contact = record["field"]["contacts"]["~body3|body6"]
    nodes = arr(record["field"]["nodes_m"], "<f8").reshape(-1, 3)
    where = nodes[arr(contact["nodes"], "<u4")]
    nearest = np.linalg.norm(positions[:, None, :] - where[None], axis=2)
    assert nearest.min(axis=1).max() <= 1e-8                                  # every vertex is one the engine reported
    expected = arr(contact["pressure_pa"], "<f8")[nearest.argmin(axis=1)]
    assert np.allclose(pressure, expected, rtol=1e-6, atol=1e-6 * expected.max())
    assert float(pressure.max()) == pytest.approx(record["values"]["contacts"]["~body3|body6"]["max_pressure_pa"], rel=1e-6)


def test_a_body_left_free_by_its_supports_and_contacts_is_refused(native):
    """Section 11.6: body6 held by nothing but its contact with body3 along x is free to slide and turn."""
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    doc["conditions"] = [c for c in doc["conditions"] if c["id"] != "bc71"]
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok") is False and out["code"] == "CAD_STRUCTURE_ANCHOR", out
    params = out["params"]
    assert params["reason"] == "contact_free" and params["bodies"] == ["body6"]
    assert params["free"] and all(m["bodies"] == ["body6"] for f in params["free"] for m in f["moves"])
    assert {m["motion"]["kind"] for f in params["free"] for m in f["moves"]} <= {"translation", "rotation", "other"}
    assert all(("centroid_mm" in m["motion"]) == (m["motion"]["kind"] == "other") for f in params["free"] for m in f["moves"])


def test_a_document_without_a_pair_in_contact_keeps_its_structural_record(native):
    """Section 11.3: the separated pair's record has no contact key and its overlap, as before."""
    doc = document([{"bodies": PAIR, "state": "separated"}], studies=[STRUCTURAL])
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    values = out["record"]["values"]
    assert "contacts" not in values and "contact_work_j" not in values and "~body3|body6" in values["overlaps"]


def test_a_torus_contact_face_gets_the_normal_of_its_torus(native):
    """Section 11.5: a ring revolved about y holds a torus revolved in its groove (R 10 mm, r 3 mm). The worker gives
    the contact face's torus (protocol 12): its centre, axis and radii are the ring's, the face's contact vertices lie
    on it, and the normals in closed form are the exact torus's to rounding, pointing out of the slave body."""
    import numpy as np
    import cad_enclosure_docs as D
    from simcase.studio import cad_mesh, cad_structure
    commands = [D.rect("s1", "XY", 5, -5, 15, 5, "r"), D.rev("v2", "s1", "body3"), D.circle("s3", "XY", 10, 0, 3, "c"),
                D.rev("v4", "s3", "body3", "cut"), D.circle("s5", "XY", 10, 0, 3, "d"), D.rev("v6", "s5", "body7")]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(commands))
    assert refusal is None, refusal
    doc = dict(doc, version=17, interfaces=[{"bodies": ["body3", "body7"], "state": "contact"}])
    prepared, refusal = cad_mesh.prepare(doc, 2.0, None)
    assert refusal is None, refusal
    solid = prepared["solid"]
    (tag,) = [c["tag"] for c in solid["contacts"]]
    for slave, sign in (("body3", -1.0), ("body7", 1.0)):         # the groove's inside, the ring's outside
        (face,) = cad_structure.contact_surface(solid, tag, slave)["faces"]
        surface = face["exact"]
        assert face["surface"] == "torus" and surface["kind"] == "torus" and surface["outward"] == sign
        assert surface["major"] == pytest.approx(0.010, abs=1e-15) and surface["minor"] == pytest.approx(0.003, abs=1e-15)
        assert abs(abs(surface["axis"][1]) - 1.0) <= 1e-15
        normals, reason = cad_structure.face_normals(face)
        assert reason is None
        points = np.asarray(face["points_m"])
        radial = points - np.outer(points[:, 1], [0.0, 1.0, 0.0])
        centre = 0.010 * radial / np.linalg.norm(radial, axis=1, keepdims=True)
        exact = sign * (points - centre) / np.linalg.norm(points - centre, axis=1, keepdims=True)
        assert cad_structure._angle(normals(points, exact), exact).max() <= 1e-12


def test_a_core_in_a_tube_is_solved_with_the_cylinders_normal(native):
    """A quarter core in a quarter tube of one material, both held by symmetry, a pressure on the tube's outside: the
    contact face's normal is fitted to its cylinder, which the engine reports as a curved face at order 1
    (W-CONTACT-P1-CURVED, last in the values), and the pair carries the load across: a solid cylinder of the tube's
    material under an outside pressure q has the uniform in-plane stress -q, so the normal force is q times the contact
    face's area. The total force is what the engine's page says can be trusted at order 1; its vertex pressures can be
    a fifth off on this mesh."""
    import test_studio_cad_curved as C
    doc = C.quarter(core=True)
    find = C.faces(doc)
    q = 1e7
    conditions = C.symmetry(find) + C.symmetry(find, "body8") + [dict(kind="pressure", pa=q, faces=find("body3", "cylinder", radius=C.B))]
    doc = C.study(doc, conditions, "structural", shape=None, bodies=("body3", "body8"),
                  interfaces=[{"bodies": ["body8", "body3"], "state": "contact"}])
    doc["studies"][0].pop("element_order")
    out = cad_study.run(doc, "study99", 2.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    values = out["record"]["values"]
    assert list(values)[-1] == "warnings" and [w["code"] for w in values["warnings"]] == ["W-CONTACT-P1-CURVED"]
    contact = values["contacts"]["~body3|body8"]
    assert contact["slave"] == "body8"
    assert contact["normal_force_n"] == pytest.approx(q * contact["paired_area_mm2"] * 1e-6, rel=0.02)


def test_bodies_pulled_apart_pass_the_checks_and_part(native):
    """Case CT2's shape: no load, body6 moved 0.01 mm away by a displacement; the section 11.8 checks are judged against
    the stiffness's own size, so the run is not refused for rounding, and nothing presses."""
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    doc["conditions"] = [c for c in doc["conditions"] if c["kind"] not in ("fixed", "pressure") or c["id"] == "bc70"]
    doc["conditions"].append(dict(id="bc79", kind="displacement", dx=0.01, dy=0, dz=0,
                                  faces=["body6/extrude5/sketch4/side/sketch4-bc"], unresolved=[]))
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    contact = out["record"]["values"]["contacts"]["~body3|body6"]
    assert contact["normal_force_n"] == 0.0 and contact["pressing_vertices"] == 0
    assert contact["max_gap_mm"] == pytest.approx(0.01, rel=1e-9)


def _checked(work=1e-20, load_work=1e-4, imbalance=0.0, turn=0.0, gap=0.0, pressure=1.0):
    """Section 11.8's checks on one flat pair by hand: a slave triangle of 0.5 m² (body3, normal +z) pressed at
    ``pressure`` Pa against its coincident master (body6), each body balanced by its reaction or load, with the
    reviewer's kinds of wrong answer: a contact work, a body out of balance, a pair's force turned by ``turn`` rad from
    what its own pressures give (a wrong normal), a vertex gap below zero."""
    import types
    import numpy as np
    from simcase.studio import cad_structure
    x = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    nodes = np.vstack([x, x])
    mesh = types.SimpleNamespace(nodes=nodes, cells=np.zeros((0, 4), dtype=np.int64), bodies=["body3", "body6"],
                                 sides={"body3": {"~body3|body6": np.array([[0, 1, 2]])}}, contact_pairs={})
    s = {"bodies": {"body3": {"E": 2e11}, "body6": {"E": 2e11}}}
    f = 0.5 * pressure
    given = np.array([f * np.sin(turn), 0.0, -f * np.cos(turn)])
    contact = np.zeros((6, 3))
    contact[:3], contact[3:] = given / 3, -given / 3
    reaction, applied = np.zeros((6, 3)), np.zeros((6, 3))
    reaction[:3] = -given / 3
    applied[3:] = given / 3
    reaction[0, 2] += imbalance
    pair = dict(pressure=np.full(3, pressure), gap=np.array([0.0, 0.0, gap]), nodes=np.arange(3), force=given, parts=(0, 1),
                normal_force=f)
    solution = types.SimpleNamespace(pairs=[pair], parts=[np.arange(3), np.arange(3, 6)],
                                     displacement=np.full((6, 3), 1e-6), applied_force=applied, reaction_force=reaction,
                                     contact_force=contact)
    structure = {"stress_work_j": load_work, "load_work_j": load_work}
    return cad_structure.contact_checks(mesh, s, solution, work, structure, [dict(tag="~body3|body6", slave="body3")])


def test_the_checks_refuse_the_wrong_answers_a_review_gave():
    """Section 11.8: a consistent answer passes; the contact's work of 20,000 J against 1e-4 J of the load's, a body
    5,000 N out of balance, a pair's force 1 degree from what its own pressures give on a flat face, and a vertex gap of
    -1e-3 of the largest displacement are each refused (the last at 1e-6 m of 1e-6 m, far under rounding)."""
    ok, ratios = _checked()
    assert ok, ratios
    for wrong in (dict(work=2e4), dict(imbalance=5e3), dict(turn=0.0175), dict(gap=-1e-9)):
        ok, ratios = _checked(**wrong)
        assert not ok, (wrong, ratios)
    assert _checked(turn=0.0175)[1]["forces"] > 1 and _checked(work=2e4)[1]["work"] > 1


def test_another_faces_surface_values_are_caught_and_take_the_facets_normals(native):
    """Section 11.5 catches a wrong surface on a face, which the weighted gap cannot: a stepped pin (radii 5 and 8
    mm) in a counterbored hole, one pair over its two cylinders, each cylinder given the other's values (as the wall and floor sharing one cylinder did before the fix). Each face's contact vertices
    then lie off the surface it is given, so each takes its facets' normals (the pair marked for
    W-CONTACT-P1-CURVED); with its own values each takes its cylinder's normal."""
    import cad_enclosure_docs as D
    from simcase.studio import cad_mesh, cad_structure
    cmds = [D.rect("s1", "XY", -15, -15, 15, 15, "a"), D.ext("e2", "s1", "body3", "new", 20),
            D.circle("s3", "wp1", 0, 0, 5, "h"), D.ext("e4", "s3", "body3", "cut", 10),
            D.circle("s5", "wp2", 0, 0, 8, "k"), D.ext("e6", "s5", "body3", "cut", 5),
            D.circle("s7", "wp1", 0, 0, 5, "p"), D.ext("e8", "s7", "body8", "new", 10),
            D.circle("s9", "wp2", 0, 0, 8, "q"), D.ext("e10", "s9", "body8", "join", 5)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 5), D.wp(2, 15)]))
    assert refusal is None, refusal
    doc = dict(doc, version=17, interfaces=[{"bodies": ["body3", "body8"], "state": "contact"}])
    prepared, refusal = cad_mesh.prepare(doc, 2.0, None, contact_pairs=True)
    assert refusal is None, refusal
    solid = prepared["solid"]
    (tag,) = [c["tag"] for c in solid["contacts"] if c.get("surfaces")]
    faces = cad_structure.contact_surface(solid, tag, "body8")["faces"]
    walls = [f for f in faces if f["surface"] == "cylinder"]
    assert len(walls) == 2 and walls[0]["exact"]["radius"] != walls[1]["exact"]["radius"]
    for wall in walls:
        assert cad_structure.face_normals(wall)[1] is None
    for wall, other in ((walls[0], walls[1]), (walls[1], walls[0])):
        fn, reason = cad_structure.face_normals(dict(wall, exact=other["exact"]))
        assert fn is None and "off the worker's cylinder" in reason, reason


def test_a_structural_study_listing_both_bodies_solves_the_contact(native):
    both = cad_study.run(document([{"bodies": PAIR, "state": "contact"}], studies=[dict(STRUCTURAL, bodies=PAIR)]),
                         "study91", H_MM, jobs=Jobs(), reuse=False)
    assert both.get("ok"), both
    assert "~body3|body6" in both["record"]["values"]["contacts"]


@pytest.mark.parametrize("order", [1, 2])
def test_a_structural_study_leaving_a_body_of_the_pair_out_has_no_contact(native, order):
    """Section 11.8: a pair in contact with a body the study leaves out is neither solved nor named, in contacts or in
    overlaps (its other side is not in the mesh), so Studio's reader, which expects the live pairs only, reads it."""
    study = dict(STRUCTURAL, element_order=order, bodies=["body3"])
    one = cad_study.run(document([{"bodies": PAIR, "state": "contact"}], studies=[study]), "study91", H_MM, jobs=Jobs(),
                        reuse=False)
    assert one.get("ok"), one
    assert "contacts" not in one["record"]["values"] and one["record"]["values"]["overlaps"] == {}


def test_a_thermo_structural_study_leaving_a_body_out_passes_heat_through_the_pair(native):
    """Case CT9b's shape: the heat, solved on every body, passes through the pair in contact as through a bonded one
    (section 11.4), whatever the structure's bodies: the record is the bonded document's but for the embedded document."""
    study = dict(THERMO, bodies=["body3"])
    runs = {name: cad_study.run(document(entries, studies=[study]), "study92", H_MM, jobs=Jobs(), reuse=False)
            for name, entries in (("contact", [{"bodies": PAIR, "state": "contact"}]), ("bonded", []))}
    assert all(r.get("ok") for r in runs.values()), runs
    assert comparable(runs["contact"]["record"]) == comparable(runs["bonded"]["record"])


def test_a_free_form_contact_face_gets_the_curved_warning():
    """Section 11.5: a free-form slave face takes its facets' normals at order 1, which the engine cannot tell from a
    plane's, so the server gives its W-CONTACT-P1-CURVED, after the other warnings and in pair order; a plane gets
    none and an analytic face keeps the engine's."""
    from simcase.studio import cad_structure
    engine = [dict(code="W-CONTACT-P1-CURVED", message="contact pair 1 lies on a curved face ..."),
              dict(code="W-CONTACT-COARSE", message="contact pair 0 ...")]
    assert cad_structure.face_normals(dict(surface="other")) == (None, "free-form")
    assert cad_structure.face_normals(dict(surface="bspline")) == (None, "free-form")
    assert cad_structure.face_normals(dict(surface="plane")) == (None, None)
    got = cad_structure.curved_warnings([True, False, False, False], engine)
    assert [w["code"] for w in got] == ["W-CONTACT-COARSE", "W-CONTACT-P1-CURVED", "W-CONTACT-P1-CURVED"]
    assert got[1]["message"].startswith("contact pair 0 lies on a curved face") and got[2] == engine[0]
    assert cad_structure.curved_warnings([False, False], []) == []


def test_a_face_whose_surface_values_do_not_hold_its_vertices_takes_its_facets_normals():
    """Section 11.5: a curved face without the worker's surface values, or whose contact vertices lie off those
    values by more than ON_SURFACE of its size (another face's values: here a floor given the wall's cylinder), takes
    its facets' normals, and the pair is marked for W-CONTACT-P1-CURVED, rather than taking a wrong surface's normal;
    the wall's own values give each point the cylinder's normal."""
    import numpy as np
    from simcase.studio import cad_structure
    cylinder = dict(kind="cylinder", origin=[0.0, 0.0, 0.0], axis=[0.0, 0.0, 1.0], radius=0.01, outward=1)
    t = np.linspace(0, np.pi / 2, 9)
    wall = [[0.01 * np.cos(a), 0.01 * np.sin(a), z] for a in t for z in (0.01, 0.015, 0.02)]
    floor = [[r * np.cos(a), r * np.sin(a), 0.01] for a in t for r in (0.004, 0.008)]
    assert cad_structure.face_normals(dict(surface="cylinder", points_m=wall)) == (None, "no surface values")
    fn, reason = cad_structure.face_normals(dict(surface="cylinder", exact=cylinder, points_m=floor))
    assert fn is None and "off the worker's cylinder" in reason
    fn, reason = cad_structure.face_normals(dict(surface="cylinder", exact=cylinder, points_m=wall))
    assert reason is None
    radial = np.array(wall) * (1, 1, 0)
    radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    assert cad_structure._angle(fn(np.array(wall), radial), radial).max() <= 1e-15


def test_a_normal_of_the_wrong_sign_is_refused_on_a_pin_its_hole_and_their_fillets(native):
    """Section 11.5: a face's sign is checked once, by its facets' areas: a normal of the wrong sign (here the worker's
    `outward` turned) points into the body over the whole face and is refused (FaceSideError, the run's internal
    error), never turned; with the right sign every point takes the surface's normal. A quarter pin with a 0.2 mm
    fillet at its foot in its blind hole, from both sides: the pin's cylinder and fillet, the hole's cylinder and
    fillet."""
    import numpy as np
    import pytest
    import cad_contact_shapes as shapes
    from simcase.studio import cad_mesh, cad_structure
    doc, _ = shapes.pin(1, fillet=0.2)
    prepared, refusal = cad_mesh.prepare(doc, 2.0, None, contact_pairs=True)
    assert refusal is None, refusal
    solid = prepared["solid"]
    (c,) = [c for c in solid["contacts"] if c.get("surfaces")]
    plc = cad_mesh.Plc(solid)
    pairs = solid["plc"]["facet_pairs"]
    seen = []
    for side, body in enumerate(c["bodies"]):
        faces = cad_structure.contact_surface(solid, c["tag"], body)["faces"]
        for k, face in enumerate(faces):
            if face["surface"] == "plane":
                continue
            tri = np.concatenate([plc.triangles[i] for i in plc.tag_facets[c["tag"]] if pairs[i] == k]).reshape(-1, 3)
            corners = plc.points[tri] * 1e-3
            facet = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
            facet *= (1 if side == 0 else -1) / np.linalg.norm(facet, axis=1)[:, None]
            points = corners.mean(axis=1)
            right, reason = cad_structure.face_normals(face)
            assert reason is None, reason
            exact, _ = cad_structure.surface_normals(face["exact"], points)
            np.testing.assert_array_equal(right(points, facet), exact)               # no point falls back
            turned = dict(face, exact=dict(face["exact"], outward=-face["exact"]["outward"]))
            with pytest.raises(cad_structure.FaceSideError):
                cad_structure.face_normals(turned)
            seen.append((body, face["surface"]))
    assert sorted(seen) == sorted((b, s) for b in c["bodies"] for s in ("cylinder", "torus")), seen


def test_a_face_may_lie_off_the_workers_surface_by_its_allowance():
    """Section 11.5: a face's PLC points may lie off the worker's values by the curve tolerance in effect, its
    `allowance` (a loosely fitted torus's face lies on its spline): within it the face takes the worker's normals,
    beyond it (or without one, ON_SURFACE of its size) its facets'."""
    import numpy as np
    from simcase.studio import cad_structure
    cylinder = dict(kind="cylinder", origin=[0.0, 0.0, 0.0], axis=[0.0, 0.0, 1.0], radius=0.01, outward=1)
    t = np.linspace(0, np.pi / 2, 9)
    wall = [[0.01001 * np.cos(a), 0.01001 * np.sin(a), z] for a in t for z in (0.01, 0.015, 0.02)]   # 1e-5 m off
    entry = dict(surface="cylinder", exact=cylinder, points_m=wall)
    for allowance in (None, 5e-6):
        fn, reason = cad_structure.face_normals(dict(entry, allowance=allowance))
        assert fn is None and "off the worker's cylinder" in reason, reason
    fn, reason = cad_structure.face_normals(dict(entry, allowance=2e-5))
    assert reason is None
    radial = np.array(wall) * (1, 1, 0)
    radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    assert cad_structure._angle(fn(np.array(wall), radial), radial).max() <= 1e-15


def test_facet_warnings_name_each_pair_and_its_faces_in_pair_order():
    """Section 11.9: W-CONTACT-FACETS after the engine's warnings, one per pair whose curved faces took their
    triangles' normals, in pair order, with params {pair, faces}; none for a pair whose faces all had their own."""
    from simcase.studio import cad_structure
    engine = [dict(code="W-CONTACT-COARSE", message="contact pair 0 ...")]
    got = cad_structure.facet_warnings([(), ("b/f1", "b/f2"), ("c/f3",)], ["~a|b", "~b|c", "~c|d"], engine)
    assert [w["code"] for w in got] == ["W-CONTACT-COARSE", "W-CONTACT-FACETS", "W-CONTACT-FACETS"]
    assert got[0] == engine[0] and "params" not in got[0]
    assert [w["params"] for w in got[1:]] == [dict(pair="~b|c", faces=["b/f1", "b/f2"]), dict(pair="~c|d", faces=["c/f3"])]
    assert got[1]["message"].startswith("contact pair ~b|c: its curved faces b/f1, b/f2 are solved with their triangles'")
    assert "element_shape" in got[1]["message"]
    assert cad_structure.facet_warnings([(), ()], ["~a|b", "~b|c"], []) == []


@pytest.mark.parametrize("order", [1, 2, "curved"])
def test_a_free_form_contact_face_warns_of_its_triangles_at_order_2_on_straight_elements(native, order):
    """Section 11.9: a free-form contact face takes its triangles' normals; at order 2 on straight elements the record
    carries W-CONTACT-FACETS naming the pair and the face, at order 1 W-CONTACT-P1-CURVED instead, and on curved
    elements neither (the six-node faces follow the CAD face)."""
    import cad_contact_shapes as shapes
    doc, _ = shapes.free_form(order)
    out = cad_study.run(doc, shapes.STUDY, 3.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    warnings = out["record"]["values"].get("warnings", [])
    facets = [w for w in warnings if w["code"] == "W-CONTACT-FACETS"]
    codes = {w["code"] for w in warnings}
    if order == 2:
        (w,) = facets
        assert w["params"]["pair"] == "~body3|body8" and len(w["params"]["faces"]) == 1, w
        assert "W-CONTACT-P1-CURVED" not in codes
    else:
        assert not facets
        assert ("W-CONTACT-P1-CURVED" in codes) == (order == 1), warnings


def test_an_exact_curved_face_gives_no_facet_warning_at_order_2(native):
    """Section 11.9: a torus that takes the worker's normals gives no W-CONTACT-FACETS on straight second-order
    elements."""
    import cad_contact_shapes as shapes
    doc, _ = shapes.torus_in_groove(2)
    out = cad_study.run(doc, shapes.STUDY, 2.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    assert "W-CONTACT-FACETS" not in {w["code"] for w in out["record"]["values"].get("warnings", [])}


def test_angles_near_zero_are_measured_to_rounding():
    """Section 11.8 compares a plane's normals exactly: the angle between two unit vectors a rounding apart is of the
    order of the rounding (atan2 of the cross and dot products), where arccos of their dot product gives 2e-8 rad."""
    import numpy as np
    from simcase.studio import cad_structure
    rng = np.random.default_rng(3)
    a = rng.normal(size=(1000, 3))
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    b = a * (1 + 1e-16 * rng.normal(size=(1000, 1)))
    assert cad_structure._angle(a, b).max() < 1e-15
    assert np.arccos(np.clip(np.einsum("ij,ij->i", a, a / np.linalg.norm(a, axis=1, keepdims=True)), -1, 1)).max() \
        >= 0.0                                                          # the old measure, for the record
    turn = np.radians([1e-6, 30.0, 90.0, 179.0])
    c = np.column_stack([np.cos(turn), np.sin(turn), 0 * turn])
    np.testing.assert_allclose(cad_structure._angle(np.tile([1.0, 0, 0], (4, 1)), c), turn, rtol=1e-12)


def test_a_torus_through_two_lines_of_points_takes_its_own_normals():
    """Section 11.5, the review's case: a torus face whose contact vertices lie on two circles only (which a torus
    fitted to them could not fix: a one-parameter family of tori passes through two circles) takes the worker's torus
    in closed form, so its normals are the true torus's within 1e-9 rad everywhere on the face, whatever the turned
    and moved placement; a point on the axis takes its facet's normal."""
    import numpy as np
    from simcase.studio import cad_structure
    q, _ = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))
    centre, R, r = np.array([0.003, -0.012, 0.02]), 0.010, 0.003
    axis = q[:, 2]

    def on(theta, phi):
        e = np.cos(theta)[:, None] * q[:, 0] + np.sin(theta)[:, None] * q[:, 1]
        n = np.cos(phi)[:, None] * e + np.sin(phi)[:, None] * axis
        return centre + R * e + r * n, n
    theta = np.linspace(0, np.pi / 2, 9)
    lines = np.vstack([on(theta, np.full(9, phi))[0] for phi in (0.3, 0.6)])
    surface = dict(kind="torus", center=centre.tolist(), axis=axis.tolist(), major=R, minor=r, outward=1)
    fn, reason = cad_structure.face_normals(dict(surface="torus", exact=surface, points_m=lines.tolist()))
    assert reason is None
    rng = np.random.default_rng(4)
    points, exact = on(rng.uniform(0, np.pi / 2, 200), rng.uniform(-1.0, 1.5, 200))
    assert cad_structure._angle(fn(points, exact), exact).max() <= 1e-9
    facet = np.array([[0.0, 1.0, 0.0]])
    np.testing.assert_array_equal(fn(centre[None], facet), facet)


def test_each_point_takes_the_normal_of_the_face_the_engine_names():
    """Sections 11.5 and 11.8: a wall (a quarter cylinder, the worker's values) and a floor (a plane) in one pair; each
    point takes the normal of the CAD face of the triangle the engine names, whatever its coordinates; a wall given
    its surface with the wrong sign, which points into the body over its facets, is refused."""
    import types
    import numpy as np
    from simcase.studio import cad_structure
    t = np.linspace(0, np.pi / 2, 9)
    ring = [[np.cos(a), np.sin(a), z] for z in (1.0, 2.0) for a in t]
    centre = len(ring)
    nodes = np.array(ring + [[0.0, 0.0, 1.0]])
    wall = [[i, i + 1, i + 10] for i in range(8)] + [[i, i + 10, i + 9] for i in range(8)]
    floor = [[centre, i + 1, i] for i in range(8)]
    tri = np.array(wall + floor)
    rows = np.array([0] * len(wall) + [1] * len(floor))
    mesh = types.SimpleNamespace(nodes=nodes, sides={"body8": {"~body3|body8": tri}}, contact_pairs={"~body3|body8": rows})
    points = np.array(ring, dtype=float) * 0.01
    cylinder = dict(kind="cylinder", origin=[0.0, 0.0, 0.0], axis=[0.0, 0.0, 1.0], radius=0.01, outward=1)
    contact = dict(tag="~body3|body8", slave="body8",
                   faces=[dict(face="w", surface="cylinder", exact=cylinder, points_m=points.tolist()),
                          dict(face="f", surface="plane")])
    mesh.nodes = nodes * 0.01
    normals, rough_flag, seen = cad_structure.contact_normals(None, mesh, contact)
    assert normals.takes_faces and not rough_flag
    x = mesh.nodes[tri]
    facet = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    facet /= np.linalg.norm(facet, axis=1, keepdims=True)
    mid = x.mean(axis=1)
    got = normals(mid, facet, np.arange(len(tri)))
    radial = mid[:len(wall)] * [1, 1, 0]
    np.testing.assert_allclose(got[:len(wall)], radial / np.linalg.norm(radial, axis=1, keepdims=True), atol=1e-9)
    np.testing.assert_allclose(got[len(wall):], facet[len(wall):], atol=1e-15)
    assert seen["delta"] > 0 and seen["angles"][len(wall):].max() == 0.0
    # the wall given its cylinder with the wrong sign: weighed by its facets' areas it points into the body, and the
    # face is refused (the run's internal error), never turned to its triangles
    import pytest
    x_wall = x[:len(wall)]
    area = 0.5 * np.cross(x_wall[:, 1] - x_wall[:, 0], x_wall[:, 2] - x_wall[:, 0])
    facets = dict(centroids=x_wall.mean(axis=1).tolist(), areas=area.tolist())
    turned = dict(cylinder, outward=-1)
    wrong = dict(contact, faces=[dict(contact["faces"][0], exact=turned, facets_m=facets), contact["faces"][1]])
    with pytest.raises(cad_structure.FaceSideError):
        cad_structure.contact_normals(None, mesh, wrong)
    right = dict(contact, faces=[dict(contact["faces"][0], facets_m=facets), contact["faces"][1]])
    cad_structure.contact_normals(None, mesh, right)


def pin_in_hole(order, two=False):
    """A pin in a blind hole (r 10 mm, 10 mm deep) of a 20 mm block, a quarter by symmetry, the block's bottom fixed
    and 10 MPa on the pin's top: the pair touches a cylinder and a plane at once."""
    import cad_enclosure_docs as D
    from simcase.studio import cad_replay
    C = 60.0
    cmds = [D.rect("s1", "XY", 0, 0, 20, 20, "a"), D.ext("e2", "s1", "body3", "new", 20),
            D.circle("s3", "wp1", 0, 0, 10, "h"), D.ext("e4", "s3", "body3", "cut", 10),
            D.circle("s5", "wp1", 0, 0, 10, "p"), D.ext("e6", "s5", "body8", "new", 10)]
    for n, box in ((10, (-C, -C, C, 0)), (12, (-C, -C, 0, C))):
        cmds += [D.rect(f"s{n}", "XY", *box, f"q{n}"), D.ext(f"e{n + 1}", f"s{n}", "body8", "cut", 40)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 10)]))
    assert refusal is None, refusal
    doc = dict(doc, version=17)
    got = cad_replay.replay(doc)
    assert got["ok"], got
    table = {b["id"]: b["face_table"] for b in got["bodies"]}
    find = lambda body, axis, value: [f["reference"] for f in table[body] if f["surface"] == "plane"    # noqa: E731
                                      and abs(f["centroid_mm"][axis] - value) < 1e-6]
    mat = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
               young_modulus=2.0e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    conds = [dict(kind="displacement", dx=0, faces=find("body3", 0, 0.0) + find("body8", 0, 0.0)),
             dict(kind="displacement", dy=0, faces=find("body3", 1, 0.0) + find("body8", 1, 0.0)),
             dict(kind="fixed", faces=find("body3", 2, 0.0)), dict(kind="pressure", pa=1e7, faces=find("body8", 2, 20.0))]
    return dict(doc, next_id=200, materials=[mat], bodies=[dict(body="body3", material="mat90"), dict(body="body8", material="mat90")],
                interfaces=[{"bodies": ["body8", "body3"], "state": "contact"}],
                conditions=[dict(c, id=f"bc{80 + i}", unresolved=[]) for i, c in enumerate(conds)],
                studies=[dict(id="study99", name="S", kind="structural", element_order=order)])


@pytest.mark.parametrize("order, shape", [(1, None), (2, None), (2, "curved")])
def test_a_pin_touching_a_cylinder_and_a_plane_takes_each_faces_normal(native, order, shape):
    """Section 11.5: each CAD face of a pair gets its own normal, so a pin pressed into a blind hole carries the load on
    the hole's floor and presses its wall only as far as its Poisson expansion does. The axial force is the load on
    the pin's top (its meshed area), the wall's radial force on the quarter is under that of a rigid wall,
    nu / (1 - nu) p r h, the largest pressure is of the order of the load and the sides do not overlap (a fit of one
    surface to both faces gave 22 GPa and 0.028 mm at order 1)."""
    import math
    doc = pin_in_hole(order)
    if shape:
        doc["studies"][0]["element_shape"] = shape          # the six-node faces' rims curve off the corner triangles
    out = cad_study.run(doc, "study99", 2.5 if shape else 2.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    c = out["record"]["values"]["contacts"]["~body3|body8"]
    top = 1e7 * math.pi * 0.01 ** 2 / 4
    assert c["force_n"][2] == pytest.approx(top, rel=0.01)
    rigid = 0.3 / 0.7 * 1e7 * 0.01 * 0.01
    assert 0 < -c["force_n"][0] < rigid and 0 < -c["force_n"][1] < rigid
    assert c["max_pressure_pa"] < 5e7 and c["max_overlap_mm"] < 1e-3


def test_a_load_that_lifts_a_body_off_is_refused_with_the_motion_and_its_sense(native):
    """Section 11.9: body3, held only by two symmetry planes, is pulled away from body6 along -x; the refusal's
    motion is written as "other", which keeps its sense (translation and rotation name an axis without one)."""
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    f = lambda i, k, faces, **kw: dict(id=i, kind=k, **kw, faces=faces, unresolved=[])       # noqa: E731
    doc["conditions"] = [f("bc71", "fixed", ["body6/extrude5/sketch4/side/sketch4-bc"]),
                         f("bc80", "symmetry", ["body3/extrude2/sketch1/side/sketch1-ab"]),
                         f("bc81", "symmetry", ["body3/extrude2/sketch1/start"]),
                         f("bc82", "force", ["body3/extrude2/sketch1/side/sketch1-da"], fx=-100.0, fy=0, fz=0)]
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out["ok"] is False and out["code"] == "CAD_STRUCTURE" and out["params"]["reason"] == "contact_lifts"
    assert out["params"]["one_way"] is True and out["params"]["bodies"] == ["body3"]
    [entry] = out["params"]["free"]
    [move] = entry["moves"]
    assert move["bodies"] == ["body3"] and move["motion"]["kind"] == "other"
    assert move["motion"]["rotation"] == pytest.approx([0, 0, 0], abs=1e-9)
    assert move["motion"]["translation_mm"] == pytest.approx([-1, 0, 0], abs=1e-9)
    assert list(move["motion"]) == ["kind", "rotation", "translation_mm", "centroid_mm"]
    assert move["motion"]["centroid_mm"] == pytest.approx([5, 5, 5], abs=1e-6)         # body3's middle


def test_a_lifts_certificate_keeps_the_ratio_between_its_groups():
    """One factor for every group of the row: the largest rotation, else the largest translation in mm."""
    from simcase.structure3d import _sensed_motions
    row = [[0, 0, -2e-3, 0, 0, 0], [0, 0, 0, 0, 0, 0], [1e-3, 0, 0, 0, 0, 0]]
    a, b, c = _sensed_motions(row)
    assert a["translation_mm"] == pytest.approx([0, 0, -1]) and c["translation_mm"] == pytest.approx([0.5, 0, 0])
    assert b == dict(kind="other", rotation=[0.0] * 3, translation_mm=[0.0] * 3)
    turned = _sensed_motions([[1e-3, 0, 0, 0, 0, -0.5], [0, 0, 0, 0, 0, 0.25]])
    assert turned[0]["rotation"] == pytest.approx([0, 0, -1]) and turned[1]["rotation"] == pytest.approx([0, 0, 0.5])
    assert turned[0]["translation_mm"] == pytest.approx([2, 0, 0])


def uniaxial(interfaces, study, pa=1e6):
    """Case CT1's shape along x: body3's faces at x = 0, y = 0 and z = 0 and body6's at y = 0 and z = 0 held by
    symmetry, ``pa`` on body6's face at x = 20 mm, so that the two blocks carry a uniform sigma_xx = -pa."""
    doc = document(interfaces, studies=[study])
    f = lambda i, k, faces, **kw: dict(id=i, kind=k, **kw, faces=faces, unresolved=[])       # noqa: E731
    doc["conditions"] = [f("bc80", "symmetry", ["body3/extrude2/sketch1/side/sketch1-da"]),
                         f("bc81", "symmetry", ["body3/extrude2/sketch1/side/sketch1-ab", "body6/extrude5/sketch4/side/sketch4-ab"]),
                         f("bc82", "symmetry", ["body3/extrude2/sketch1/start", "body6/extrude5/sketch4/start"]),
                         f("bc83", "pressure", ["body6/extrude5/sketch4/side/sketch4-bc"], pa=pa)]
    return doc


def vertex_field(record, key):
    import base64
    import numpy as np
    nodes = np.frombuffer(base64.b64decode(record["field"]["nodes_m"]), dtype="<f8").reshape(-1, 3)
    value = np.frombuffer(base64.b64decode(record["field"][key]), dtype="<f8").reshape(-1, 3)
    return nodes, value[:len(nodes)]


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("slave", ["body3", "body6"])
def test_two_blocks_pressed_uniformly_carry_the_pressure_at_every_vertex(native, order, slave):
    """Case CT1 at both orders, either body the slave: every slave vertex presses at the applied pressure, the
    displacement is the uniaxial one, and the record is that of an order 2 structural study at order 2."""
    import base64
    import numpy as np
    pa, E, nu = 1e6, 2e11, 0.3
    pair = [slave] + [b for b in PAIR if b != slave]
    study = dict(STRUCTURAL, element_order=order) if order == 2 else STRUCTURAL
    out = cad_study.run(uniaxial([{"bodies": pair, "state": "contact"}], study, pa), "study91", H_MM, jobs=Jobs(),
                        reuse=False)
    assert out.get("ok"), out
    record = out["record"]
    contact = record["values"]["contacts"]["~body3|body6"]
    assert record["values"]["overlaps"] == {}                          # a pair in contact is never in overlaps
    assert contact["slave"] == slave and contact["pressing_vertices"] == contact["vertices"] > 0
    assert contact["max_pressure_pa"] == pytest.approx(pa, rel=1e-9)
    assert contact["normal_force_n"] == pytest.approx(pa * 1e-4, rel=1e-9)
    assert contact["area_mm2"] == pytest.approx(100.0, rel=1e-9) and contact["max_gap_mm"] <= 1e-9
    pressure = np.frombuffer(base64.b64decode(record["field"]["contacts"]["~body3|body6"]["pressure_pa"]), dtype="<f8")
    np.testing.assert_allclose(pressure, pa, rtol=1e-9)
    nodes, u = vertex_field(record, "displacement_m")
    exact = np.column_stack([-nodes[:, 0], nu * nodes[:, 1], nu * nodes[:, 2]]) * pa / E
    np.testing.assert_allclose(u, exact, atol=1e-9 * pa / E * 0.02)
    assert "warnings" not in record["values"]                        # the whole face presses
    if order == 2:
        assert record["mesh"]["element_order"] == 2 and record["mesh"]["quadratic_nodes"] > 0
        assert {"quadratic_edges", "nodal_stress"} <= set(record["field"])


@pytest.mark.parametrize("order", [1, 2])
def test_two_materials_in_series_approach_as_their_compliances_add(native, order):
    """Case CT3: body3 of 70 GPa and body6 of 200 GPa, nu = 0, as CT1: the loaded face moves p (H1/E1 + H2/E2)."""
    pa, e1, e2, h = 1e6, 7e10, 2e11, 0.01
    study = dict(STRUCTURAL, element_order=order) if order == 2 else STRUCTURAL
    doc = uniaxial([{"bodies": PAIR, "state": "contact"}], study, pa)
    for m, e in zip(doc["materials"], (e1, e2)):
        m.update(young_modulus=e, poisson_ratio=0.0)
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    nodes, u = vertex_field(out["record"], "displacement_m")
    loaded = abs(nodes[:, 0] - 2 * h) < 1e-12
    assert u[loaded, 0] == pytest.approx(-pa * (h / e1 + h / e2), rel=1e-9)
    assert out["record"]["values"]["contacts"]["~body3|body6"]["max_pressure_pa"] == pytest.approx(pa, rel=1e-9)


def test_a_core_in_a_tube_at_order_2_with_curved_elements_carries_the_pressure(native):
    """The quarter core in the quarter tube at order 2 with curved elements: the two sides' edge nodes lie on the
    one cylinder, the normal is the cylinder's, and no warning of rough pressures is given (order 2); the solid
    cylinder of one material under the outside pressure q carries q at every vertex of the contact face and
    q times its area in all."""
    import base64
    import numpy as np
    import test_studio_cad_curved as C
    doc = C.quarter(core=True)
    find = C.faces(doc)
    q = 1e7
    conditions = C.symmetry(find) + C.symmetry(find, "body8") + [dict(kind="pressure", pa=q, faces=find("body3", "cylinder", radius=C.B))]
    doc = C.study(doc, conditions, "structural", shape="curved", bodies=("body3", "body8"),
                  interfaces=[{"bodies": ["body8", "body3"], "state": "contact"}])
    assert doc["studies"][0]["element_order"] == 2
    out = cad_study.run(doc, "study99", 2.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    record = out["record"]
    assert "warnings" not in record["values"] and record["mesh"]["element_order"] == 2 and "moved" in record["mesh"]
    assert "edge_nodes_m" in record["field"]
    contact = record["values"]["contacts"]["~body3|body8"]
    assert contact["pressing_vertices"] == contact["vertices"]
    assert contact["normal_force_n"] == pytest.approx(q * contact["paired_area_mm2"] * 1e-6, rel=1e-4)
    pressure = np.frombuffer(base64.b64decode(record["field"]["contacts"]["~body3|body8"]["pressure_pa"]), dtype="<f8")
    np.testing.assert_allclose(pressure, q, rtol=1e-4)                  # 2e-5 measured


def test_a_block_beside_one_wall_is_unfixed_with_the_sense_it_can_go(native):
    """Section 11.6 and 11.9: body3, held only by two symmetry planes beside body6 (held), with no load: after the
    solve it touches without pressing and can move away from the wall along -x only; the refusal says so with
    one_way and the motion as "other" with its sense and centroid_mm."""
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[STRUCTURAL])
    f = lambda i, k, faces, **kw: dict(id=i, kind=k, **kw, faces=faces, unresolved=[])       # noqa: E731
    doc["conditions"] = [f("bc71", "fixed", ["body6/extrude5/sketch4/side/sketch4-bc"]),
                         f("bc80", "symmetry", ["body3/extrude2/sketch1/side/sketch1-ab"]),
                         f("bc81", "symmetry", ["body3/extrude2/sketch1/start"])]
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out["ok"] is False and out["code"] == "CAD_STRUCTURE" and out["params"]["reason"] == "contact_unfixed"
    assert out["params"]["one_way"] is True and out["params"]["bodies"] == ["body3"]
    [entry] = out["params"]["free"]
    [move] = entry["moves"]
    assert move["motion"]["kind"] == "other"
    assert move["motion"]["translation_mm"] == pytest.approx([-1, 0, 0], abs=1e-9)
    assert move["motion"]["rotation"] == pytest.approx([0, 0, 0], abs=1e-9)
    assert move["motion"]["centroid_mm"] == pytest.approx([5, 5, 5], abs=1e-6)


@pytest.fixture
def in_process_study(monkeypatch):
    """The study's solve child run in this process, so that a stand-in set here reaches the contact solve."""
    import types
    from simcase.studio import cad_memory, cad_structure_p2

    def popen(args, limit, **kw):
        def communicate(data, timeout=None):
            reply = cad_study._reply(*json.loads(data))
            return json.dumps(reply).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", popen)
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)    # the child's deadline ends with the test


def with_engine_options(monkeypatch, **forced):
    """simcase.solve_matched_contact3d with these keyword arguments forced (the hook's answer, the duration)."""
    import simcase
    real = simcase.solve_matched_contact3d

    def solve(*args, **kwargs):
        return real(*args, **{**kwargs, **forced})
    monkeypatch.setattr(simcase, "solve_matched_contact3d", solve)


def test_order_2_without_a_factor_gives_the_factors_contact_and_says_how(native, in_process_study, monkeypatch):
    """Section 11.10 at order 2: a run whose factor the memory count refuses is solved by the iteration (the engine's
    hook answered False); its contact is the factored run's within the iteration's tolerance, and its solver path says
    it was not factored and how many iterations it took."""
    pytest.importorskip("pyamg")
    import numpy as np
    doc = uniaxial([{"bodies": PAIR, "state": "contact"}], ORDER2)
    factored = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    with_engine_options(monkeypatch, before_factorization=lambda unknowns: False)
    iterated = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert factored.get("ok") and iterated.get("ok"), (factored, iterated)
    assert factored["record"]["solver"] == dict(preconditioner=None, iterations=0, factorized=True)
    path = iterated["record"]["solver"]
    assert path["preconditioner"] == "amg" and path["factorized"] is False and path["iterations"] > 0
    a, b = (r["record"]["values"]["contacts"]["~body3|body6"] for r in (factored, iterated))
    assert b["pressing_vertices"] == a["pressing_vertices"]
    assert b["normal_force_n"] == pytest.approx(a["normal_force_n"], rel=1e-8)
    assert b["max_pressure_pa"] == pytest.approx(a["max_pressure_pa"], rel=1e-8)
    _, ua = vertex_field(factored["record"], "displacement_m")
    _, ub = vertex_field(iterated["record"], "displacement_m")
    np.testing.assert_allclose(ub, ua, atol=1e-8 * np.abs(ua).max())


def test_a_contact_solve_out_of_time_is_refused_by_name(native, in_process_study, monkeypatch):
    """Section 11.9: the contact solve is given the run's time left; where it stops itself there, the run is refused
    with contact_time and the time taken, the active sets begun and the unknowns."""
    with_engine_options(monkeypatch, duration=0.0)
    doc = uniaxial([{"bodies": PAIR, "state": "contact"}], STRUCTURAL)
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok") is False and out["code"] == "CAD_STRUCTURE", out
    params = out["params"]
    assert list(params) == ["reason", "duration_s", "sets", "unknowns"] and params["reason"] == "contact_time"
    assert params["duration_s"] >= 0 and params["sets"] >= 0 and params["unknowns"] > 0


def test_a_contact_inside_one_bonded_group_is_refused_before_meshing(native):
    """Section 11.9: two blocks standing side by side on a plate, each bonded to it, and in contact with each other are
    one group of bonded bodies, which the engine solves as one body: refused before meshing with contact_same_group,
    naming the pair, its two bodies and the bonded pairs that join them. Setting one of those to separated solves it."""
    import cad_enclosure_docs as D
    cmds = [D.rect("s1", "XY", 0, 0, 20, 10, "a"), D.ext("e2", "s1", "body3", "new", 2),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body6", "new", 5),
            D.rect("s5", "wp1", 10, 0, 20, 10, "c"), D.ext("e6", "s5", "body9", "new", 5)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 2)]))
    assert refusal is None, refusal
    got = cad_replay.replay(dict(doc, version=17))
    assert got["ok"], got
    bottom = [f["reference"] for b in got["bodies"] if b["id"] == "body3" for f in b["face_table"]
              if f["surface"] == "plane" and abs(f["centroid_mm"][2]) < 1e-9]
    mat = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
               young_modulus=2.0e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    doc = dict(doc, version=17, next_id=200, materials=[mat],
               bodies=[dict(body=b, material="mat90") for b in ("body3", "body6", "body9")],
               interfaces=[{"bodies": ["body6", "body9"], "state": "contact"}],
               conditions=[dict(id="bc80", kind="fixed", faces=bottom, unresolved=[])],
               studies=[dict(id="study99", name="S", kind="structural")])
    checked = cad_study.check(doc, "study99", 5.0)
    refusal = checked.get("refusal")
    assert refusal and refusal["code"] == "CAD_STRUCTURE", checked
    params = refusal["params"]
    assert list(params) == ["reason", "pair", "bodies", "bonded"] and params["reason"] == "contact_same_group"
    assert params["pair"] == "~body6|body9" and params["bodies"] == ["body6", "body9"]
    assert sorted(params["bonded"]) == ["~body3|body6", "~body3|body9"]
    assert "alone parts them: ~body3|body6, ~body3|body9." in refusal["refused"]
    apart = dict(doc, interfaces=doc["interfaces"] + [{"bodies": ["body3", "body9"], "state": "separated"}])
    assert "refusal" not in cad_study.check(apart, "study99", 5.0)
    # a study that leaves the plate out does not count it, nor its bonded pairs: the two blocks are not one group there;
    # left without the plate's support, the two blocks in contact are refused with none before meshing (section 11.6),
    # as a separated layout is
    listed = dict(doc, studies=[dict(doc["studies"][0], bodies=["body6", "body9"])])
    other = cad_study.check(listed, "study99", 5.0).get("refusal")
    assert other["code"] == "CAD_STRUCTURE_ANCHOR" and other["params"] == {"reason": "none", "bodies": ["body6", "body9"]}


def test_the_second_solve_of_a_contact_run_does_not_factor(native, monkeypatch):
    """Section 11.10: the second solve of an order 2 contact run (its inputs marked by the memory stop) solves without
    a factor although the factor would fit, and gives the first solve's contact to the iteration's tolerance (without
    PyAMG there is no second solve: retry_after_memory_stop)."""
    import json
    import simcase
    from simcase.studio import cad_memory, cad_structure_p2
    original, seen = cad_memory.popen, []

    def popen(*args, **kwargs):
        process = original(*args, **kwargs)
        communicate = process.communicate

        def recorded(input=None, **named):
            seen.append(input)
            return communicate(input, **named)
        process.communicate = recorded
        return process
    monkeypatch.setattr(cad_memory, "popen", popen)
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[dict(STRUCTURAL, element_order=2)])
    first = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    monkeypatch.setattr(cad_memory, "popen", original)
    assert first.get("ok"), first
    assert first["record"]["solver"]["factorized"] is True
    (payload,) = [json.loads(p) for p in seen if p is not None]
    retry = dict(payload[1], **{cad_structure_p2.RETRY_KEY: True})
    if not simcase.amg_available():
        # without PyAMG there is no route without a factor: the memory stop stands, no second solve is asked for
        stop = dict(ok=False, code="CAD_RESULT_LIMIT", params=dict(reason="memory", limit=588, mechanism="rss_watchdog"))
        assert not cad_structure_p2.retry_after_memory_stop(stop, payload[1])
        return
    second = cad_study.solve(payload[0], retry)
    assert second["solver"]["factorized"] is False and second["solver"]["preconditioner"] == "amg"
    a = first["record"]["values"]["contacts"]["~body3|body6"]
    b = second["values"]["contacts"]["~body3|body6"]
    assert b["normal_force_n"] == pytest.approx(a["normal_force_n"], rel=1e-6)


def shallow_arc(R, W, order):
    """A block pressed on a shallow arc (radius R, width W, 10 mm deep, one material) by 1000 N on a tab over half its
    top, so that the pressure varies along the arc; the arc's block fixed at its base, the pressed block held along x
    and z at one side."""
    import cad_enclosure_docs as D
    from simcase.studio import cad_replay
    w, C, y0 = W / 2, 4 * R, R - W
    cmds = [D.circle("s1", "XY", 0, 0, R, "o"), D.ext("e2", "s1", "body3", "new", 10),
            D.rect("s3", "XY", -C, -C, -w, C, "a"), D.ext("e4", "s3", "body3", "cut", 10),
            D.rect("s5", "XY", w, -C, C, C, "b"), D.ext("e6", "s5", "body3", "cut", 10),
            D.rect("s7", "XY", -C, -C, C, y0, "c"), D.ext("e8", "s7", "body3", "cut", 10),
            D.rect("s9", "XY", -w, y0, w, R + W, "d"), D.ext("e10", "s9", "body8", "new", 10),
            D.circle("s11", "XY", 0, 0, R, "e"), D.ext("e12", "s11", "body8", "cut", 10),
            D.rect("s13", "XY", 0, R + W, w, R + W + 2, "f"), D.ext("e14", "s13", "body8", "join", 10)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds))
    assert refusal is None, refusal
    doc = dict(doc, version=17)
    got = cad_replay.replay(doc)
    assert got["ok"], got
    table = {b["id"]: b["face_table"] for b in got["bodies"]}
    find = lambda body, axis, value: [f["reference"] for f in table[body] if f["surface"] == "plane"    # noqa: E731
                                      and abs(f["centroid_mm"][axis] - value) < 1e-6]
    mat = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
               young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    conds = [dict(kind="fixed", faces=find("body3", 1, y0)), dict(kind="displacement", dx=0, dz=0, faces=find("body8", 0, -w)),
             dict(kind="pressure", pa=1000.0 / (w * 10 * 1e-6), faces=find("body8", 1, R + W + 2))]
    return dict(doc, next_id=200, materials=[mat], bodies=[dict(body="body3", material="mat90"), dict(body="body8", material="mat90")],
                interfaces=[{"bodies": ["body8", "body3"], "state": "contact"}],
                conditions=[dict(c, id=f"bc{80 + i}", unresolved=[]) for i, c in enumerate(conds)],
                studies=[dict(id="study99", name="S", kind="structural", element_order=order)])


@pytest.mark.parametrize("R, W, order", [(50, 10, 1), (200, 20, 2)])
def test_a_shallow_arc_pressed_off_its_middle_passes_the_checks(native, R, W, order):
    """Section 11.8: where the pressure varies along a curved face, the true normals' force and the triangles' differ
    to first order in the angle between them, so the force check allows 2 sin(delta / 2) of the normal force (delta
    the largest such angle), not the even pressure's 2 (1 - cos(theta / 2)), which refused this run. The vertical force
    is the load."""
    out = cad_study.run(shallow_arc(R, W, order), "study99", 2.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    c = out["record"]["values"]["contacts"]["~body3|body8"]
    assert c["force_n"][1] == pytest.approx(1000.0, rel=1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_a_separated_pair_with_a_body_left_out_is_not_in_overlaps(native, order):
    """Version 16 section 18.5: a study listing one body of a separated pair does not measure the pair's overlap (its
    other side is not in the mesh) and does not name it, so a reader that expects the live pairs only reads the
    record."""
    study = dict(STRUCTURAL, element_order=order, bodies=["body3"])
    one = cad_study.run(document([{"bodies": PAIR, "state": "separated"}], studies=[study]), "study91", H_MM,
                        jobs=Jobs(), reuse=False)
    assert one.get("ok"), one
    assert one["record"]["values"]["overlaps"] == {}


def test_a_refusal_in_a_study_listing_its_bodies_is_returned_as_it_is():
    """Version 16 section 18.5: what a listing study adds to its answer is added to a record only; a refusal of its
    contact solve passes unchanged rather than failing the worker."""
    import types
    from simcase.studio import cad_structure
    refused = dict(ok=False, code="CAD_STRUCTURE_ANCHOR", refused="x", params=dict(reason="contact_free"))
    mesh = types.SimpleNamespace(whole=[0, 1], cells=[[0, 1, 2, 3]])
    assert cad_structure.listed_record(dict(refused), mesh, dict(kind="structural", unused_conditions=["bc1"])) == refused


def test_the_same_group_advice_names_the_pairs_that_alone_part_the_two_bodies():
    """Section 11.9: on a chain, each bonded pair between the two bodies parts them alone and is named; on a ring
    (joined two ways) none does, and the advice asks for enough of them."""
    from simcase.studio import cad_structure
    t = lambda tag: dict(tag=tag, bodies=tag[1:].split("|"))                           # noqa: E731
    chain = [t("~a|c"), t("~b|c")]
    assert not cad_structure._joined_without(chain, "~a|c", "a", "b")
    ring = chain + [t("~a|d"), t("~b|d")]
    assert all(cad_structure._joined_without(ring, x["tag"], "a", "b") for x in ring)


@pytest.mark.parametrize("order", [1, 2])
def test_a_contact_between_bodies_joined_only_through_a_left_out_bar_is_solved(native, order):
    """Section 11.4 and version 16 section 18.2: blocks P and Q on a plate S, a bar E across both that the study
    leaves out; P-S in contact, Q-S bonded, P-Q separated. The whole model's node split keeps P and Q joined along the
    edge each shares with E, which made P and S one engine body; the listed mesh parts those nodes, so the pair in
    contact solves, and the contact carries part of the load."""
    import cad_enclosure_docs as D
    cmds = [D.rect("s1", "XY", 0, 0, 20, 10, "a"), D.ext("e2", "s1", "body3", "new", 2),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body6", "new", 5),
            D.rect("s5", "wp1", 10, 0, 20, 10, "c"), D.ext("e6", "s5", "body9", "new", 5),
            D.rect("s10", "wp2", 0, 0, 20, 10, "d"), D.ext("e11", "s10", "body12", "new", 2)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 2), D.wp(2, 7)]))
    assert refusal is None, refusal
    got = cad_replay.replay(dict(doc, version=17))
    assert got["ok"], got
    face = lambda body, axis, value: [f["reference"] for b in got["bodies"] if b["id"] == body              # noqa: E731
                                      for f in b["face_table"] if f["surface"] == "plane"
                                      and abs(f["centroid_mm"][axis] - value) < 1e-9]
    mat = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
               young_modulus=2.0e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    doc = dict(doc, version=17, next_id=200, materials=[mat],
               bodies=[dict(body=b, material="mat90") for b in ("body3", "body6", "body9", "body12")],
               interfaces=[{"bodies": ["body3", "body6"], "state": "contact"},
                           {"bodies": ["body6", "body9"], "state": "separated"}],
               conditions=[dict(id="bc80", kind="fixed", faces=face("body3", 2, 0.0), unresolved=[]),
                           dict(id="bc81", kind="fixed", faces=face("body6", 0, 0.0), unresolved=[]),
                           dict(id="bc82", kind="pressure", pa=1e6, faces=face("body9", 0, 20.0), unresolved=[])],
               studies=[dict(id="study99", name="S", kind="structural", element_order=order,
                             bodies=["body3", "body6", "body9"])])
    out = cad_study.run(doc, "study99", 2.5, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    contact = out["record"]["values"]["contacts"]["~body3|body6"]
    assert contact["normal_force_n"] > 0 and contact["pressing_vertices"] > 0


def test_a_contact_solve_and_its_record_share_one_rule_on_curved_elements():
    """Section 11.5: the record's stresses and works of a contact run on curved elements are integrated with the
    engine's rule (27 points, degree 5); other studies keep the curved elements' own eight points."""
    import numpy as np
    from galerkin.matched_contact3d import ContactCurvedBulk
    from simcase.studio import cad_structure_p2
    points, weights = cad_structure_p2.CONTACT_CURVED_RULE
    np.testing.assert_allclose(points, ContactCurvedBulk.bary, rtol=0, atol=1e-15)
    np.testing.assert_allclose(weights, ContactCurvedBulk.weights, rtol=0, atol=1e-15)
    assert len(cad_structure_p2._CURVED_WEIGHTS) == 8


def test_another_warning_in_the_contact_solve_comes_out_and_the_run_ends(native, monkeypatch):
    """A warning that is not one of the contact's three (here a RuntimeWarning from inside the engine, as numpy or
    scipy may give) is passed on once, outside the recording, and the run ends: passed on inside, it was recorded again
    and the loop over the recorded warnings never ended."""
    import json
    import types
    import warnings
    import galerkin.matched_contact3d as engine
    from simcase.studio import cad_memory, cad_structure_p2
    real = engine.solve_matched_contact_3d

    def noisy(*args, **kwargs):
        warnings.warn("an engine's own warning", RuntimeWarning)
        return real(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_matched_contact_3d", noisy)
    popen = cad_memory.popen

    def in_process(args, limit, **kw):
        if cad_study.__spec__.name not in args:
            return popen(args, limit, **kw)

        def communicate(data, timeout=None):
            return json.dumps(cad_study._reply(*json.loads(data))).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", in_process)
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)    # the child's deadline ends with the test
    doc = document([{"bodies": PAIR, "state": "contact"}], studies=[dict(STRUCTURAL, bodies=PAIR)])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    assert [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)].count("an engine's own warning") == 1


def test_a_face_whose_surface_values_have_no_outward_takes_its_triangles_normals():
    """Section 11.5: surface values without ``outward`` give the face its triangles' normals, with the reason (and so
    the warnings of sections 11.9 and 16's kind), where before the run stopped with a TypeError."""
    import numpy as np
    from simcase.studio import cad_structure
    cylinder = dict(kind="cylinder", origin=[0.0, 0.0, 0.0], axis=[0.0, 0.0, 1.0], radius=0.01, outward=None)
    t = np.linspace(0, np.pi / 2, 9)
    wall = [[0.01 * np.cos(a), 0.01 * np.sin(a), z] for a in t for z in (0.01, 0.02)]
    assert cad_structure.face_normals(dict(surface="cylinder", exact=cylinder, points_m=wall)) == (None, "no outward")


def test_a_worker_surface_pointing_into_its_body_is_refused_as_an_internal_error(native, monkeypatch):
    """Section 11.5: the sign of a face's normals is checked once, by its facets' areas, never turned: the pin's
    cylinder given with its ``outward`` turned points into the pin over the whole face, and the run is refused with
    CAD_STRUCTURE reason internal naming the pair, rather than solved along the wrong normals."""
    import json
    import types
    import cad_contact_shapes as shapes
    from simcase.studio import cad_memory, cad_structure, cad_structure_p2
    real = cad_structure.contact_surface

    def turned(*args, **kwargs):
        out = real(*args, **kwargs)
        for face in out.get("faces", []):
            if face.get("exact"):
                face["exact"] = dict(face["exact"], outward=-face["exact"]["outward"])
        return out
    monkeypatch.setattr(cad_structure, "contact_surface", turned)
    popen = cad_memory.popen

    def in_process(args, limit, **kw):
        if cad_study.__spec__.name not in args:
            return popen(args, limit, **kw)

        def communicate(data, timeout=None):
            return json.dumps(cad_study._reply(*json.loads(data))).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", in_process)
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)    # the child's deadline ends with the test
    doc, _ = shapes.pin(2)
    out = cad_study.run(doc, shapes.STUDY, 5.0, jobs=Jobs(), reuse=False)
    assert out.get("code") == "CAD_STRUCTURE", out
    assert out["params"] == dict(reason="internal", pair="~body3|body8"), out["params"]
    assert "points into its body" in out["refused"]


def test_a_wrong_surface_is_refused_naming_the_pair_it_is_in(native, monkeypatch):
    """Section 11.5: a pin (body8, radius 2 mm, 12 mm long) through two rings apart (body3 and body5), the pin the
    slave of both pairs, so its cylinder is one slave face in two contacts; with the worker's outward turned in the
    second pair only, the internal refusal names that pair, ~body5|body8, not the first that holds the same face."""
    import json
    import types
    import cad_enclosure_docs as D
    from simcase.studio import cad_memory, cad_structure, cad_structure_p2
    cmds = [D.circle("s1", "XY", 0, 0, 5, "a"), D.ext("e2", "s1", "body3", "new", 3),
            D.circle("s3", "XY", 0, 0, 2, "b"), D.ext("e4", "s3", "body3", "cut", 3),
            D.circle("s5", "wp1", 0, 0, 5, "c"), D.ext("e6", "s5", "body5", "new", 3),
            D.circle("s7", "wp1", 0, 0, 2, "d"), D.ext("e8", "s7", "body5", "cut", 3),
            D.circle("s9", "XY", 0, 0, 2, "p"), D.ext("e10", "s9", "body8", "new", 12)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 6)]))
    assert refusal is None, refusal
    got = cad_replay.replay(dict(doc, version=17))
    assert got["ok"], got
    face = lambda body, value: [f["reference"] for b in got["bodies"] if b["id"] == body      # noqa: E731
                                for f in b["face_table"] if f["surface"] == "plane"
                                and abs(f["centroid_mm"][2] - value) < 1e-9]
    mat = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
               young_modulus=2.0e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    doc = dict(doc, version=17, next_id=200, materials=[mat],
               bodies=[dict(body=b, material="mat90") for b in ("body3", "body5", "body8")],
               interfaces=[{"bodies": ["body8", "body3"], "state": "contact"},
                           {"bodies": ["body8", "body5"], "state": "contact"}],
               conditions=[dict(id="bc80", kind="fixed", faces=face("body3", 0.0) + face("body5", 6.0), unresolved=[]),
                           dict(id="bc81", kind="pressure", pa=1e6, faces=face("body8", 12.0), unresolved=[])],
               studies=[dict(id="study99", name="S", kind="structural")])
    real = cad_structure.contact_surface

    def turned(solid, tag, *args, **kwargs):
        out = real(solid, tag, *args, **kwargs)
        if tag == "~body5|body8":
            for f in out.get("faces", []):
                if f.get("exact"):
                    f["exact"] = dict(f["exact"], outward=-f["exact"]["outward"])
        return out
    monkeypatch.setattr(cad_structure, "contact_surface", turned)
    popen = cad_memory.popen

    def in_process(args, limit, **kw):
        if cad_study.__spec__.name not in args:
            return popen(args, limit, **kw)

        def communicate(data, timeout=None):
            return json.dumps(cad_study._reply(*json.loads(data))).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", in_process)
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)    # the child's deadline ends with the test
    out = cad_study.run(doc, "study99", 2.0, jobs=Jobs(), reuse=False)
    assert out.get("code") == "CAD_STRUCTURE", out
    assert out["params"] == dict(reason="internal", pair="~body5|body8"), out["params"]


def test_a_contact_held_into_itself_is_refused_with_the_sets_it_tried(native):
    """Sections 11.6 and 11.9: two blocks in contact, the lower held at its side x = 0 and its bottom, the upper's side
    x = 0 pushed 1 um down, so the vertices of the pair on that edge are held on both sides to displacements that push
    the two into each other; the contact cannot hold that, and the run is refused contact_settle with the number of
    active sets it tried, the pair and the overlap (section 11.6). The sets do not settle there; after the
    least-energy set the gap of each vertex whose own normal components are held on both sides is checked, and these
    overlap by the 1 um the supports give."""
    import cad_contact_shapes as shapes
    import cad_enclosure_docs as D
    cmds = [D.rect("s1", "XY", 0, 0, 10, 10, "a"), D.ext("e2", "s1", "body3", "new", 5),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body8", "new", 5)]
    doc, table = shapes._replayed(cmds, [D.wp(1, 5)])
    find = shapes._finder(table)
    conds = [dict(kind="fixed", faces=find("body3", axis=0, value=0.0) + find("body3", axis=2, value=0.0)),
             dict(kind="displacement", dx=0, dy=0, dz=-0.001, faces=find("body8", axis=0, value=0.0))]
    out = cad_study.run(shapes._with(doc, conds, 1), shapes.STUDY, 2.5, jobs=Jobs(), reuse=False)
    assert out.get("code") == "CAD_STRUCTURE", out
    assert out["params"]["reason"] == "contact_settle" and isinstance(out["params"]["iterations"], int), out["params"]
    assert out["params"]["iterations"] >= 1
    assert out["params"]["pair"] == "~body3|body8" and abs(out["params"]["overlap_mm"] - 1e-3) <= 1e-9, out["params"]


def test_a_contact_held_into_itself_along_its_normal_only_is_refused(native):
    """As the test above, but body8's side x = 0 held along z only (dz = -1 um), and its far side x = 10 held along x
    and y: the normal components of those vertices are held on both sides into each other, refused contact_settle
    with the pair and the overlap."""
    import cad_contact_shapes as shapes
    import cad_enclosure_docs as D
    cmds = [D.rect("s1", "XY", 0, 0, 10, 10, "a"), D.ext("e2", "s1", "body3", "new", 5),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body8", "new", 5)]
    doc, table = shapes._replayed(cmds, [D.wp(1, 5)])
    find = shapes._finder(table)
    conds = [dict(kind="fixed", faces=find("body3", axis=0, value=0.0) + find("body3", axis=2, value=0.0)),
             dict(kind="displacement", dz=-0.001, faces=find("body8", axis=0, value=0.0)),
             dict(kind="displacement", dx=0, dy=0, faces=find("body8", axis=0, value=10.0))]
    out = cad_study.run(shapes._with(doc, conds, 1), shapes.STUDY, 2.5, jobs=Jobs(), reuse=False)
    assert out.get("code") == "CAD_STRUCTURE", out
    assert out["params"]["reason"] == "contact_settle" and out["params"]["pair"] == "~body3|body8", out["params"]
    assert abs(out["params"]["overlap_mm"] - 1e-3) <= 1e-9, out["params"]


def _stacked(upper_x0):
    """Two 10 x 10 x 5 mm blocks, body8 on body3 in contact; body3 held at its side x = 0 and its bottom, body8's side
    x = 0 held with ``upper_x0`` and 1 MPa on its top."""
    import cad_contact_shapes as shapes
    import cad_enclosure_docs as D
    cmds = [D.rect("s1", "XY", 0, 0, 10, 10, "a"), D.ext("e2", "s1", "body3", "new", 5),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body8", "new", 5)]
    doc, table = shapes._replayed(cmds, [D.wp(1, 5)])
    find = shapes._finder(table)
    conds = [dict(kind="fixed", faces=find("body3", axis=0, value=0.0) + find("body3", axis=2, value=0.0)),
             dict(kind="displacement", **upper_x0, faces=find("body8", axis=0, value=0.0)),
             dict(kind="pressure", pa=1e6, faces=find("body8", axis=2, value=10.0))]
    return shapes._with(doc, conds, 1)


def test_a_contact_held_on_both_sides_without_a_gap_is_solved(native):
    """Section 11.6: as the test above, but body8's side x = 0 held where body3's is (dx = dy = dz = 0) and
    1 MPa on its top: the vertices of the pair on that edge are held on both sides with no gap between them, left out
    of the sets, and the run solves, the contact pressing."""
    import cad_contact_shapes as shapes
    out = cad_study.run(_stacked(dict(dx=0, dy=0, dz=0)), shapes.STUDY, 2.5, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    c = out["record"]["values"]["contacts"]["~body3|body8"]
    assert c["normal_force_n"] > 0 and c["pressing_vertices"] > 0, c
