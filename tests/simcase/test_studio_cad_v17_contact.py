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
and its timings. A structural study that solves the pair is refused until the contact solve is built
(``contact_not_built``), a thermo_structural one with ``contact_kind``, and one whose ``bodies`` leave a body of the
pair out runs. The Python side reads no interface grammar: the worker validates. Editing is tested in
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


@pytest.mark.parametrize("study, reason, extra", [(THERMO, "contact_kind", {}), (ORDER2, "contact_not_built", {"element_order": 2})],
                         ids=["thermo_structural", "structural at order 2"])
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


def test_a_document_without_a_pair_in_contact_keeps_its_structural_record(native):
    """Section 11.3: the separated pair's record has no contact key and its overlap, as before."""
    doc = document([{"bodies": PAIR, "state": "separated"}], studies=[STRUCTURAL])
    out = cad_study.run(doc, "study91", H_MM, jobs=Jobs(), reuse=False)
    assert out.get("ok"), out
    values = out["record"]["values"]
    assert "contacts" not in values and "contact_work_j" not in values and "~body3|body6" in values["overlaps"]
