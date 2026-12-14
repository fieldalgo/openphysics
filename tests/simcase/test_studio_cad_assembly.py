# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assembly documents on the server (cad_document_v13.md sections 7, 9 and 10): the limits counted from the
document, the effective body entries of instance bodies, and the ``instances`` of a record."""
import copy

from simcase.studio import cad_assembly


def part(id, commands):
    return {"id": id, "name": id, "next_id": 9, "files": [], "workplanes": [], "commands": commands}


NEW = {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new", "depth": 4,
       "flip": False}


def assembly(instances, parts=None, bodies=()):
    return {"format": "openphysics-cad", "version": 13, "kind": "assembly", "name": "A", "unit": "mm",
            "next_id": 99, "parts": parts or [part("partdef1", [NEW])], "instances": instances, "constraints": [],
            "materials": [], "bodies": list(bodies), "interfaces": [], "conditions": [], "studies": []}


def inst(id, partdef="partdef1", placement=None):
    return {"id": id, "part": partdef, **({"placement": placement} if placement else {})}


def test_a_part_definition_counts_its_new_bodies_and_imports_less_what_booleans_consume():
    cmds = [NEW, dict(NEW, id="extrude4", body="body5"), dict(NEW, id="extrude6", body="body7", operation="join"),
            {"op": "import", "id": "import8", "file": "file1", "body": "body9", "item": 1, "occurrence": [0]},
            {"op": "boolean", "id": "boolean10", "body": "body3", "operation": "union", "tools": ["body5", "body9"]}]
    assert cad_assembly.part_bodies(part("p", cmds)) == 1           # 3 made (2 new, 1 import), 2 consumed


def test_the_limits_are_counted_in_order_instances_parts_bodies():
    assert cad_assembly.limit_refusal(assembly([inst("inst1")])) is None
    many = assembly([inst(f"inst{k}") for k in range(65)])
    assert cad_assembly.limit_refusal(many)["params"] == {"reason": "instances", "count": 65, "limit": 64}
    assert cad_assembly.limit_refusal(assembly([]))["params"] == {"reason": "instances", "count": 0, "limit": 64}
    parts = [part(f"partdef{k}", [NEW]) for k in range(33)]
    out = cad_assembly.limit_refusal(assembly([inst("inst1", "partdef0")], parts))
    assert (out["code"], out["path"], out["params"]) == \
        ("CAD_ASSEMBLY_LIMIT", "/parts", {"reason": "parts", "count": 33, "limit": 32})
    # 5 bodies in 52 instances give 260 (section 9's example)
    five = part("partdef1", [dict(NEW, id=f"extrude{k}", body=f"body{k}") for k in range(5)])
    out = cad_assembly.limit_refusal(assembly([inst(f"inst{k}") for k in range(52)], [five]))
    assert out["params"] == {"reason": "bodies", "count": 260, "limit": 256}
    assert cad_assembly.limit_refusal(assembly([inst(f"inst{k}") for k in range(51)], [five])) is None   # 255
    # instances are refused before part definitions, part definitions before bodies
    both = assembly([inst(f"inst{k}", "partdef0") for k in range(65)], parts)
    assert cad_assembly.limit_refusal(both)["params"]["reason"] == "instances"


def test_a_part_document_has_no_assembly_limits_and_no_instances():
    doc = {"format": "openphysics-cad", "version": 13, "bodies": [{"body": "body3", "material": "mat1"}]}
    assert cad_assembly.limit_refusal(doc) is None and cad_assembly.record_instances(doc) is None
    assert cad_assembly.effective_bodies(doc) == doc["bodies"]


def test_an_instance_body_takes_the_part_default_and_its_own_fields_one_by_one():
    doc = assembly([inst("inst3"), inst("inst4"), inst("inst5")],
                   bodies=[{"body": "partdef1:body3", "material": "mat1", "heat_source_density": 10},
                           {"body": "inst4:body3", "heat_source_density": 20},
                           {"body": "inst5:body3", "material": "mat2", "mesh_size": 1.5}])
    assert cad_assembly.effective_bodies(doc) == [
        {"body": "inst3:body3", "material": "mat1", "heat_source_density": 10},
        {"body": "inst4:body3", "material": "mat1", "heat_source_density": 20},
        {"body": "inst5:body3", "material": "mat2", "heat_source_density": 10, "mesh_size": 1.5}]


def test_an_override_without_a_part_default_stands_alone():
    doc = assembly([inst("inst3"), inst("inst4")], bodies=[{"body": "inst4:body3", "material": "mat2"}])
    assert cad_assembly.effective_bodies(doc) == [{"body": "inst4:body3", "material": "mat2"}]


def test_a_records_instances_keep_the_stored_placement_and_omit_the_identity():
    turn = {"translation": [5, 5, 10], "rotation": {"axis": [0, 0, 2], "angle": 90}}
    doc = assembly([inst("inst3"), inst("inst4", placement=copy.deepcopy(turn))])
    assert cad_assembly.record_instances(doc) == [{"instance": "inst3", "part": "partdef1"},
                                                  {"instance": "inst4", "part": "partdef1", "placement": turn}]


def test_qualified_names_split_at_the_first_colon():
    assert cad_assembly.qualify("inst4", "body3/extrude2/sketch1/end") == "inst4:body3/extrude2/sketch1/end"
    assert cad_assembly.split("inst4:body3/extrude2/sketch1/end") == ("inst4", "body3/extrude2/sketch1/end")
    assert cad_assembly.split("body3") == (None, "body3")


def test_a_sweep_point_changes_the_part_definition_it_names_and_the_body_entry_as_written():
    from simcase.studio import cad_sweep
    other = part("partdef2", [dict(NEW, depth=7)])
    doc = assembly([inst("inst3"), inst("inst4", "partdef2"), inst("inst5")], [part("partdef1", [NEW]), other],
                   bodies=[{"body": "partdef1:body3", "heat_source_density": 1},
                           {"body": "inst3:body3", "heat_source_density": 2}])
    sweep = {"id": "study9", "name": "S", "kind": "sweep",
             "parameter": {"kind": "feature", "part": "partdef2", "feature": "extrude2", "key": "depth"},
             "values": [5, 9]}
    point = cad_sweep.sweep_point(doc, sweep, 1)
    assert [p["commands"][0]["depth"] for p in point["parts"]] == [4, 9]      # partdef1 kept, partdef2 changed
    assert doc["parts"][1]["commands"][0]["depth"] == 7                        # the input is not changed
    sweep["parameter"] = {"kind": "body", "body": "partdef1:body3", "key": "heat_source_density"}
    point = cad_sweep.sweep_point(doc, sweep, 0)
    assert point["bodies"] == [{"body": "partdef1:body3", "heat_source_density": 5},
                               {"body": "inst3:body3", "heat_source_density": 2}]
    # the part default changes every instance without an override: inst5 takes 5, inst3 keeps its own 2
    assert [(e["body"], e["heat_source_density"]) for e in cad_assembly.effective_bodies(point)] == \
        [("inst3:body3", 2), ("inst5:body3", 5)]


def test_a_study_reads_the_effective_body_entries():
    from simcase.studio import cad_study
    doc = assembly([inst("inst3"), inst("inst4")],
                   bodies=[{"body": "partdef1:body3", "material": "mat1"}, {"body": "inst4:body3", "material": "mat2"}])
    model = cad_study.model_for(doc, {"kind": "electric"})
    assert model["bodies"] == [{"body": "inst3:body3", "material": "mat1"}, {"body": "inst4:body3", "material": "mat2"}]
    assert doc["bodies"][0]["body"] == "partdef1:body3"                        # the document is not changed
    part_doc = {"bodies": [{"body": "body3", "material": "mat1"}], "conditions": []}
    assert cad_study.model_for(part_doc, {"kind": "electric"})["bodies"] == part_doc["bodies"]


def test_a_records_instances_come_right_after_its_document_only_for_an_assembly():
    doc = assembly([inst("inst3"), inst("inst4", placement={"translation": [0, 0, 5]})])
    for keys in (["result", "run", "document", "settings", "mesh_key"],
                 ["result", "run", "document", "study", "settings", "versions", "values", "measured"]):
        record = {k: (doc if k == "document" else k) for k in keys}
        out = cad_assembly.with_instances(record)
        assert list(out) == keys[:3] + ["instances"] + keys[3:]
        assert out["instances"] == cad_assembly.record_instances(doc) and list(out)[-1] == keys[-1]
    part_record = {"result": "r", "run": "x", "document": {"version": 13}, "settings": {}}
    assert cad_assembly.with_instances(part_record) is part_record
