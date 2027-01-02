# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assemblies run through the server (cad_document_v13.md sections 7, 9 and 10): the worker's protocol 9
reply, the effective body entries, bonded and separated contacts between instances, and the record's
instances. The fixture is the acceptance corpus's AS4: two 20 x 10 x 5 mm plates of one part definition, the second
moved by (0, 0, 5) mm, k 10 by the part's default and 40 by the second instance's own entry, 400 K under
the first and 300 K over the second. Needs the pinned CAD worker (protocol 9) and the compiled mesher."""
import copy
import json
import types
import numpy as np
from pathlib import Path

import pytest
import cad_worker


from simcase.studio import cad_heat, cad_sweep

PAIR = json.loads((Path(__file__).parent / "data" / "cad_assembly_pair.json").read_text())
TAG = "~inst1:body3|inst2:body3"


@pytest.fixture(autouse=True)
def native():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def run(doc, h=2):
    out = cad_heat.run(copy.deepcopy(doc), h, jobs=Jobs())
    assert out["ok"], out
    return out["record"]


def test_bonded_instances_conduct_in_series():
    """R = 5 / (10 x 200) + 5 / (40 x 200) = 3.125 K/W: 32 W, 320 K at the contact (E's AS4)."""
    record = run(PAIR)
    s = dict(cad_sweep.record_summary(record))
    assert s["conditions_w/bc12"] == pytest.approx(-32.0, rel=1e-9)
    assert s["conditions_w/bc13"] == pytest.approx(32.0, rel=1e-9)
    assert s[f"interfaces_w/{TAG}"] == pytest.approx(32.0, rel=1e-9)
    assert s["bodies/inst1:body3/minimum_k"] == pytest.approx(320.0, abs=3.2e-7)
    assert s["bodies/inst2:body3/maximum_k"] == pytest.approx(320.0, abs=3.2e-7)
    assert abs(s["balance_w"]) <= 3.2e-8
    contact = record["values"]["interfaces"][TAG]
    assert (contact["state"], contact["area_mm2"]) == ("bonded", pytest.approx(200.0, rel=1e-9))
    assert record["field"]["region_names"] == ["inst1:body3", "inst2:body3"]
    assert list(record)[:4] == ["result", "run", "document", "instances"]
    assert record["instances"] == [{"instance": "inst1", "part": "partdef1"},
                                   {"instance": "inst2", "part": "partdef1", "placement": {"translation": [0, 0, 5]}}]
    assert record["document"] == PAIR                                          # the document as written


def test_separated_instances_pass_no_heat():
    """The same pair listed as separated: nothing crosses, each plate takes its own fixed temperature (AS5)."""
    doc = copy.deepcopy(PAIR)
    doc["interfaces"] = [{"bodies": ["inst1:body3", "inst2:body3"], "state": "separated"}]
    record = run(doc)
    s = dict(cad_sweep.record_summary(record))
    assert s[f"interfaces_w/{TAG}"] == 0.0 and record["values"]["interfaces"][TAG]["state"] == "separated"
    assert s["bodies/inst1:body3/minimum_k"] == pytest.approx(400.0, abs=1e-9)
    assert s["bodies/inst2:body3/maximum_k"] == pytest.approx(300.0, abs=1e-9)


def test_an_assembly_is_not_exported_as_step():
    """Contract 737e58c0c: CAD_EXPORT at /kind with reason assembly, before any worker starts."""
    from simcase.studio import cad_replay
    out = cad_replay.step_export(copy.deepcopy(PAIR))
    assert out == {"ok": False, "code": "CAD_EXPORT", "refused": out["refused"], "path": "/kind",
                   "params": {"reason": "assembly"}}



def test_the_worker_refuses_an_assembly_step_export_as_the_server_does():
    """The worker's own --step-export, reached past the server's check: the same code, path and params, and no
    text, so a client that skips the server's check still gets no STEP file of an assembly."""
    from simcase.studio import cad_replay
    raw, too_large = cad_replay._encoded(copy.deepcopy(PAIR))
    assert not too_large
    worker = cad_replay._run_step("--step-export", raw, cad_replay.time_limit(PAIR))
    server = cad_replay.step_export(copy.deepcopy(PAIR))
    assert not worker["ok"] and "text" not in worker
    assert {k: worker.get(k) for k in ("code", "path", "params")} == {k: server[k] for k in ("code", "path", "params")}


def test_the_editing_replay_of_an_assembly_gives_its_display():
    """The editing replay (no --plc) of an assembly: protocol 9 accepted, sources checked per instance, the
    display's regions and faces named with their instances, as Studio shows them."""
    from simcase.studio import cad_replay
    out = cad_replay.replay(copy.deepcopy(PAIR))
    assert out["ok"] and out["protocol"] == 11 and out["kind"] == "assembly", out
    display = out["display"]
    assert [r["name"] for r in display["regions"]] == ["inst1:body3", "inst2:body3"]
    names = [n for f in display["faces"] for n in f["names"]]
    assert len(display["faces"]) == 12 and all(n.split(":", 1)[0] in ("inst1", "inst2") for n in names)
    assert "inst2:body3/extrude2/sketch1/end" in names


# ---- more acceptance corpus cases, built as documents -----------------------------------------------------------

PROPS = dict(thermal_conductivity=10.0, density=2000.0, specific_heat=500.0, electrical_conductivity=1e5,
             young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)


def assembly(instances, override, conditions, studies=()):
    """The AS fixtures' plate (part definition partdef1) in ``instances``; its body default of PROPS, inst2's
    own material PROPS with ``override``; ``conditions`` as (kind, faces, fields)."""
    doc = copy.deepcopy(PAIR)
    doc["instances"] = instances
    doc["constraints"] = [{"id": f"ac{30 + k}", "kind": "fixed", "instance": i["id"]} for k, i in enumerate(instances)]
    doc["materials"] = [dict(id="mat10", name="part", **PROPS), dict(id="mat11", name="inst2", **dict(PROPS, **override))]
    doc["conditions"] = [dict(id=f"bc{40 + k}", kind=kind, faces=faces, **fields, unresolved=[])
                         for k, (kind, faces, fields) in enumerate(conditions)]
    doc["studies"] = list(studies)
    return doc


def test_a_bonded_pair_turned_30_degrees_conducts_as_the_straight_one():
    """E's AS4R: both plates turned 30 degrees about x, inst2 at R (0, 0, 5): the same 32 W and 320 K."""
    turn = {"axis": [1, 0, 0], "angle": 30}
    doc = assembly([{"id": "inst1", "part": "partdef1", "placement": {"rotation": turn}},
                    {"id": "inst2", "part": "partdef1",
                     "placement": {"translation": [0, -2.4999999999999996, 4.330127018922194], "rotation": turn}}],
                   {"thermal_conductivity": 40.0},
                   [("fixed_temperature", ["inst1:body3/extrude2/sketch1/start"], {"kelvin": 400.0}),
                    ("fixed_temperature", ["inst2:body3/extrude2/sketch1/end"], {"kelvin": 300.0})])
    record = run(doc)
    s = dict(cad_sweep.record_summary(record))
    assert s["conditions_w/bc40"] == pytest.approx(-32.0, rel=1e-9) and s["conditions_w/bc41"] == pytest.approx(32.0, rel=1e-9)
    assert s[f"interfaces_w/{TAG}"] == pytest.approx(32.0, rel=1e-9)
    assert s["bodies/inst1:body3/minimum_k"] == pytest.approx(320.0, abs=3.2e-7)
    contact = record["values"]["interfaces"][TAG]
    assert (contact["state"], contact["area_mm2"]) == ("bonded", pytest.approx(200.0, rel=1e-9))


def test_a_structural_pair_of_equal_nu_over_e_is_in_uniform_tension():
    """E's AS7: two plates end to end along x, E 2e11 / nu 0.3 and E 1e11 / nu 0.15, 10 kN: extension 0.06 mm,
    load work 0.6 J, von Mises 200 MPa in both bodies."""
    from simcase.studio import cad_study
    side = "inst{}:body3/extrude2/sketch1/{}"
    doc = assembly([{"id": "inst1", "part": "partdef1"},
                    {"id": "inst2", "part": "partdef1", "placement": {"translation": [20, 0, 0]}}],
                   {"young_modulus": 1e11, "poisson_ratio": 0.15},
                   [("symmetry", [side.format(1, "side/left")], {}), ("symmetry", [side.format(1, "side/bottom")], {}),
                    ("symmetry", [side.format(1, "start")], {}), ("symmetry", [side.format(2, "side/bottom")], {}),
                    ("symmetry", [side.format(2, "start")], {}),
                    ("force", [side.format(2, "side/right")], {"fx": 1e4, "fy": 0.0, "fz": 0.0})],
                   [{"id": "study50", "name": "S", "kind": "structural"}])
    out = cad_study.run(doc, "study50", 2, jobs=Jobs())
    assert out["ok"], out
    s = dict(cad_sweep.record_summary(out["record"]))
    assert s["load_work_j"] == pytest.approx(0.6, rel=1e-9)
    assert s["max_displacement_mm"] == pytest.approx(0.06009367687203039, rel=1e-9)
    for body in ("inst1:body3", "inst2:body3"):
        assert s[f"bodies/{body}/max_von_mises_pa"] == pytest.approx(2e8, rel=1e-9)


def test_the_estimate_answers_the_grammar_before_the_limits_as_the_reader_does():
    """Contract a4242d34f: the reader's CAD_ASSEMBLY_LIMIT comes right after the grammar and the server passes it
    on; a document over the limit with a grammar error is CAD_SCHEMA. The reader's refusal equals the server's
    own count (cad_assembly.limit_refusal) apart from the message."""
    from simcase.studio import cad_assembly, cad_study
    many = copy.deepcopy(PAIR)
    many.update(instances=[{"id": f"inst{100 + k}", "part": "partdef1"} for k in range(65)], constraints=[],
                bodies=[PAIR["bodies"][0]], conditions=[])
    out = cad_study.estimate(copy.deepcopy(many), None, 2)
    ours = cad_assembly.limit_refusal(many)
    assert {k: out[k] for k in ("ok", "code", "path", "params")} == {k: ours[k] for k in ("ok", "code", "path", "params")}
    assert out["params"] == {"reason": "instances", "count": 65, "limit": 64}
    many["bogus"] = 1
    bad = cad_study.estimate(many, None, 2)
    assert (bad["code"], bad["path"]) == ("CAD_SCHEMA", "/bogus")


def test_an_assembly_records_exports_keep_the_qualified_names(tmp_path):
    """MSH and VTU of an assembly record (section 10): volume groups per instance body and face groups per
    qualified reference, as gmshio reads them back; a name over the MSH writer's 128 bytes is CAD_EXPORT name."""
    from gmshio import read_msh
    from simcase.studio import cad_export
    record = run(PAIR)
    name, _, data = cad_export.msh_of_record(record)
    assert name == "AS4-steady.msh"
    (tmp_path / "a.msh").write_bytes(data)
    mesh = read_msh(tmp_path / "a.msh")
    groups = set(mesh.physical_names.values())
    assert {"inst1:body3", "inst2:body3"} <= groups and "inst2:body3/extrude2/sketch1/end" in groups
    assert not any(g.startswith(("~", "?")) for g in groups)                 # contacts and internal tags are not groups
    long = copy.deepcopy(record)
    faces = long["field"]["boundary_faces"]
    tag = next(iter(faces))
    faces["inst1:" + "x" * 130] = faces.pop(tag)
    out = cad_export.msh_of_record(long)
    assert (out["code"], out["params"]["reason"]) == ("CAD_EXPORT", "name")
    import importlib.util
    out = cad_export.vtu(record)
    if importlib.util.find_spec("meshio"):                                    # simcase[export] installed
        assert out[0] == "AS4-steady.vtu"
    else:
        assert (out["code"], out["params"]["reason"]) == ("CAD_EXPORT", "meshio")


LEFT, RIGHT = "inst{}:body3/extrude2/sketch1/side/left", "inst{}:body3/extrude2/sketch1/side/right"


def _stacked(count, override, conditions, study, h=2):
    """``count`` plates of 20 x 10 x 5 mm stacked in z and bonded (inst2 with ``override``), with the
    ``conditions`` on every plate's left and right faces, run as ``study``: the record. Neighbours' left faces
    meet at an edge of their contact area, and so do their right faces."""
    from simcase.studio import cad_study
    left = [LEFT.format(i + 1) for i in range(count)]
    right = [RIGHT.format(i + 1) for i in range(count)]
    doc = assembly([dict(id=f"inst{i + 1}", part="partdef1", **({"placement": {"translation": [0, 0, 5 * i]}} if i else {}))
                    for i in range(count)], override,
                   [(kind, left if side == "left" else right, fields) for kind, side, fields in conditions],
                   [dict(id="study50", name="S", **study)])
    out = cad_study.run(doc, "study50", h, jobs=Jobs())
    assert out["ok"], out                     # before 5c525428c: CAD_ELECTRIC balance, two terminals that share nodes
    return out["record"]


ELECTRODES = [("potential", "left", {"volts": 1.0}), ("potential", "right", {"volts": 0.0})]


def test_faces_of_one_potential_condition_that_meet_are_one_electrode():
    """cad_document_v10.md section 6: faces of one condition may meet and form one electrode. Two bonded
    plates as one 20 x 10 x 10 mm block along x: R = 0.02 m / (1e5 S/m x 1e-4 m2) = 2 mOhm, 500 A, 500 W, exact
    for P1 in a linear field. Section 9 as amended in version 13: the electrodes' currents come from the
    residual assembled over both plates, so the contact, which carries nothing, gets none of the edge's
    (before, from each plate's own residual: 481.05 A and 3.95 % on R at h 2, 490.25 A at h 1)."""
    record = _stacked(2, {}, ELECTRODES, {"kind": "electric"})
    assert record["result"] == "cad-electric-v2"
    v, s = record["values"], dict(cad_sweep.record_summary(record))
    assert s["conditions_a/bc40"] == pytest.approx(500.0, rel=1e-9)
    assert s["conditions_a/bc41"] == pytest.approx(-500.0, rel=1e-9)
    assert s["resistance_ohm"] == pytest.approx(2e-3, rel=1e-9)
    assert abs(s[f"interfaces_a/{TAG}"]) <= 500.0 * 1e-10
    assert s["power_w"] == pytest.approx(500.0, rel=1e-9)
    assert s["power_w"] == pytest.approx(sum(b["joule_w"] for b in v["bodies"].values()), rel=1e-9)
    assert abs(v["balance_a"]) <= 500.0 * 1e-10
    for i in (1, 2):
        assert s[f"bodies/inst{i}:body3/minimum_v"] == pytest.approx(0.0, abs=1e-12)
        assert s[f"bodies/inst{i}:body3/maximum_v"] == pytest.approx(1.0, abs=1e-12)


def test_eight_bonded_instances_conduct_as_one_block():
    """Eight plates, 20 x 10 x 40 mm along x: R = 0.02 / (1e5 x 4e-4) = 0.5 mOhm, 2000 A, every contact 0."""
    record = _stacked(8, {}, ELECTRODES, {"kind": "electric"})
    v, s = record["values"], dict(cad_sweep.record_summary(record))
    assert s["conditions_a/bc40"] == pytest.approx(2000.0, rel=1e-9)
    assert s["conditions_a/bc41"] == pytest.approx(-2000.0, rel=1e-9)
    assert s["resistance_ohm"] == pytest.approx(5e-4, rel=1e-9)
    assert all(abs(e["a"]) <= 2000.0 * 1e-10 for e in v["interfaces"].values()) and len(v["interfaces"]) == 7
    assert abs(v["balance_a"]) <= 2000.0 * 1e-10


def test_the_mesh_of_an_assembly_is_judged_with_each_instance_its_own_conductivity():
    """cad_document_v17.md section 15: a current that enters the left end of the first plate and leaves the right end of the second,
    which conducts three times as well as the part says."""
    from simcase import unresolved_current
    from simcase.studio import cad_current, cad_study
    doc = assembly([dict(id="inst1", part="partdef1"), dict(id="inst2", part="partdef1", placement={"translation": [0, 0, 5]})],
                   {"electrical_conductivity": 3e5}, [("potential", [LEFT.format(1)], {"volts": 1.0}), ("potential", [RIGHT.format(2)], {"volts": 0.0})],
                   [dict(id="study50", name="S", kind="electric")])
    out = cad_study.run(doc, "study50", 4, jobs=Jobs())
    assert out["ok"], out
    note, field = out["current_mesh"], out["record"]["field"]
    nodes, cells, current = (cad_current._array(field[k], kind, n) for k, kind, n in (
        ("nodes_m", "<f8", 3), ("tetrahedra", "<u4", 4), ("current_density_a_m2", "<f8", 3)))
    sigma = np.array([1e5, 3e5])[cad_current._array(field["regions"], "<u4")]
    held = np.unique(np.concatenate([cad_current._array(field["boundary_faces"][face], "<u4") for face in (LEFT.format(1), RIGHT.format(2))]))
    mesh = types.SimpleNamespace(nodes=nodes, num_nodes=len(nodes), tets=cells.astype(int))
    error = unresolved_current(mesh, sigma, current, cad_current._array(field["potential_v"], "<f8"), held)[0]
    assert note["error"] == pytest.approx(error, rel=1e-9) and note["body"] in ("inst1:body3", "inst2:body3")
    assert cad_current.of_record(out["record"]) == note


HELD = [("fixed_temperature", "left", {"kelvin": 400.0}), ("fixed_temperature", "right", {"kelvin": 300.0})]


def _body_balance(record, w):
    """Each plate's outward rates plus its contact rates out of it, which section 9 makes exact."""
    v = record["values"]
    for i in (1, 2):
        faces = sum(x for f, x in v["outward_w"].items() if f.startswith(f"inst{i}:"))
        out = v["interfaces"][TAG]["w"] * (1 if i == 1 else -1)
        assert abs(faces + out - v["bodies"][f"inst{i}:body3"]["generated_w"]) <= w * 1e-10


def test_fixed_faces_that_meet_a_bonded_contact_give_it_none_of_their_heat():
    """Two bonded plates of k 10 and 40 W/(m K), 400 K on both left faces (one condition) and 300 K on both
    right faces: T is linear in x in both, nothing crosses the contact, Q = (10 + 40) x 5e-5 m2 x 100 K /
    0.02 m = 12.5 W (2.5 W and 10 W). Section 9 as amended in version 13: the conditions read the assembled
    residual, a node held by both plates gives each its own residual, the contact gets none of it and each
    plate balances exactly (before: -12.018 W and 11.991 W at h 2, -12.256 W and 12.251 W at h 1)."""
    record = _stacked(2, {"thermal_conductivity": 40.0}, HELD, {"kind": "transient_heat", "initial_kelvin": 300.0,
                                                                "time": {"end_s": 1e6, "steps": 1}})
    assert record["result"] == "cad-transient-heat-v2"
    s = dict(cad_sweep.record_summary(record))
    # one backward Euler step of 1e6 s, about 2.5e4 time constants: the storage term is parts per million
    assert s["conditions_w/bc40"] == pytest.approx(-12.5, rel=1e-4)
    assert s["conditions_w/bc41"] == pytest.approx(12.5, rel=1e-4)
    assert abs(s["balance_w"]) <= 12.5 * 1e-10
    steady = _steady_pair()
    assert steady["result"] == "cad-steady-heat-v4"
    s = dict(cad_sweep.record_summary(steady))
    assert s["conditions_w/bc40"] == pytest.approx(-12.5, rel=1e-9)
    assert s["conditions_w/bc41"] == pytest.approx(12.5, rel=1e-9)
    assert abs(s[f"interfaces_w/{TAG}"]) <= 12.5 * 1e-10
    assert abs(s["balance_w"]) <= 12.5 * 1e-10
    _body_balance(steady, 12.5)
    # a held node of both plates gives each its own residual, so every face carries its plate's heat
    faces = steady["values"]["outward_w"]
    for i, w in ((1, 2.5), (2, 10.0)):
        assert faces[LEFT.format(i)] == pytest.approx(-w, rel=1e-9)
        assert faces[RIGHT.format(i)] == pytest.approx(w, rel=1e-9)


def _steady_pair(h=2):
    doc = assembly([{"id": "inst1", "part": "partdef1"},
                    {"id": "inst2", "part": "partdef1", "placement": {"translation": [0, 0, 5]}}],
                   {"thermal_conductivity": 40.0},
                   [("fixed_temperature", [LEFT.format(1), LEFT.format(2)], {"kelvin": 400.0}),
                    ("fixed_temperature", [RIGHT.format(1), RIGHT.format(2)], {"kelvin": 300.0})])
    return run(doc, h)


def test_a_joule_pair_with_meeting_electrodes_balances():
    """The electric pair heated by its own current, the left faces 300 K: power_w equals the bodies' joule_w
    and the generated heat, the heat balances exactly, the contact carries no current."""
    record = _stacked(2, {}, ELECTRODES + [("fixed_temperature", "left", {"kelvin": 300.0})], {"kind": "joule"})
    assert record["result"] == "cad-joule-v2"
    e, heat = record["values"]["electric"], record["values"]["heat"]
    joule = sum(b["joule_w"] for b in e["bodies"].values())
    assert e["power_w"] == pytest.approx(500.0, rel=1e-9) and e["power_w"] == pytest.approx(joule, rel=1e-9)
    assert sum(b["generated_w"] for b in heat["bodies"].values()) == pytest.approx(joule, rel=1e-9)
    assert abs(heat["balance_w"]) <= 500.0 * 1e-10
    assert abs(e["interfaces"][TAG]["a"]) <= 500.0 * 1e-10


def _sides_one_face_at_a_time(mesh, split):
    """Each body's outward boundary triangles by tag as cad_mesh.split_nodes built them before it was
    vectorized: one tagged triangle and one of its tetrahedra at a time."""
    cells, regions, nodes, new_cells = mesh["tetrahedra"], mesh["regions"], mesh["nodes_m"], split["tetrahedra"]
    face_owner = {}
    for t, cell in enumerate(cells):
        for local in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]):
            face_owner.setdefault(tuple(sorted(cell[local].tolist())), []).append(t)
    sides = {}
    for tag, tri in mesh["faces"].items():
        for f in tri:
            for t in face_owner[tuple(sorted(f.tolist()))]:
                copy = new_cells[t][np.argmax(cells[t] == f[:, None], axis=1)]
                p = nodes[f]
                apex = nodes[cells[t][~np.isin(cells[t], f)][0]]
                if np.dot(np.cross(p[1] - p[0], p[2] - p[0]), apex - p[0]) > 0:
                    copy = copy[[0, 2, 1]]
                sides.setdefault(mesh["bodies"][regions[t]], {}).setdefault(tag, []).append(copy)
    return {b: {t: np.asarray(v, dtype=np.int64) for t, v in tags.items()} for b, tags in sides.items()}


@pytest.mark.parametrize("count, gap", [(2, 0.0), (8, 0.0), (4, 1.0)])
def test_the_node_split_gives_the_same_sides_as_one_face_at_a_time(count, gap):
    """split_nodes' sides, built for all tagged triangles at once, equal the one-at-a-time construction in
    order and value: bodies, their tags, every triangle's copies and winding, bonded and separated."""
    from simcase.studio import cad_mesh
    doc = assembly([dict(id=f"inst{i + 1}", part="partdef1", **({"placement": {"translation": [0, 0, (5 + gap) * i]}} if i else {}))
                    for i in range(count)], {}, [])
    prepared, refusal = cad_mesh.prepare(doc, 2, None)
    assert refusal is None, refusal
    out = cad_mesh.mesh(prepared, jobs=Jobs())
    assert out["ok"], out
    mesh = cad_mesh.unpack_mesh(out["volume_mesh"])
    contacts = {t for t in mesh["faces"] if t.startswith("~")}
    assert bool(contacts) == (gap == 0.0)
    for bonded in (contacts, set()):
        split = cad_mesh.split_nodes(mesh, bonded)
        expected = _sides_one_face_at_a_time(mesh, split)
        assert list(split["sides"]) == list(expected)
        for body, tags in expected.items():
            assert list(split["sides"][body]) == list(tags)
            for tag, tri in tags.items():
                got = split["sides"][body][tag]
                assert got.dtype == tri.dtype and np.array_equal(got, tri), (body, tag)


def test_the_plc_index_finds_the_same_triangles_as_reading_every_facet():
    """cad_mesh.Plc indexes its facets by tag and by body once. A body's and a tag's triangles, a body's tags,
    a body's inward surface and the lockedness of its tags (all that thin_wall_excess reads of the PLC) equal
    those found by reading every facet, in order and value."""
    from simcase.studio import cad_mesh
    turn = {"axis": [0, 0, 1], "angle": 90}
    doc = assembly([dict(id=f"inst{i + 1}", part="partdef1",
                         **({"placement": {"translation": [0, 0, 5 * i], **({"rotation": turn} if i % 2 else {})}} if i else {}))
                    for i in range(4)], {}, [])
    prepared, refusal = cad_mesh.prepare(doc, 2, None)
    assert refusal is None, refusal
    plc = cad_mesh.Plc(prepared["solid"])
    for tag in dict.fromkeys(plc.tags):
        rows = [plc.triangles[i] for i, t in enumerate(plc.tags) if t == tag]
        assert np.array_equal(plc.tag_triangles(tag), plc.points[np.concatenate(rows)])
        assert all(i in set(plc.locked) for i, t in enumerate(plc.tags) if t == tag) == \
            all(i in set(plc.locked) for i in plc.tag_facets[tag])
    for body in plc.bodies:
        rows = [plc.triangles[i] for i, t in enumerate(plc.tags) if body in cad_mesh.tag_bodies(t)]
        assert np.array_equal(plc.body_triangles(body), plc.points[np.concatenate(rows)])
        assert list(plc.body_tags[body]) == [t for t in dict.fromkeys(plc.tags) if body in cad_mesh.tag_bodies(t)]
        got, expected = cad_mesh._inward_surface(plc, body), _inward_surface_reading_every_facet(plc, body)
        assert got[2] == expected[2]
        for x, y in zip(got[:2] + got[3:], expected[:2] + expected[3:]):
            assert x.dtype == y.dtype and np.array_equal(x, y)


def _inward_surface_reading_every_facet(plc, body):
    """cad_mesh._inward_surface before the index: every tag of the PLC read, its triangles found by reading
    every facet."""
    from simcase.studio import cad_mesh
    tag_triangles = lambda tag: plc.points[np.concatenate([plc.triangles[i] for i, t in enumerate(plc.tags) if t == tag])]
    whole = plc.points[np.concatenate([plc.triangles[i] for i, t in enumerate(plc.tags) if body in cad_mesh.tag_bodies(t)])]
    scale = float(np.ptp(whole.reshape(-1, 3), axis=0).max())
    tris, inward, names, owner = [], [], [], []
    for tag in dict.fromkeys(plc.tags):
        if body not in cad_mesh.tag_bodies(tag):
            continue
        t3 = tag_triangles(tag)
        n = np.cross(t3[:, 1] - t3[:, 0], t3[:, 2] - t3[:, 0])
        norm = np.linalg.norm(n, axis=1)
        keep = norm > 0
        if not keep.any():
            continue
        t3, n, norm = t3[keep], n[keep] / norm[keep, None], norm[keep]
        k = int(np.argmax(norm))
        probe = t3[k].mean(axis=0) - 1e-6 * scale * n[k]
        sign = -1.0 if cad_mesh.winding_inside(probe[None], whole)[0] else 1.0
        tris.append(t3)
        inward.append(sign * n)
        owner.append(np.full(len(t3), len(names)))
        names.append(tag)
    return np.concatenate(tris), np.concatenate(inward), names, np.concatenate(owner)
