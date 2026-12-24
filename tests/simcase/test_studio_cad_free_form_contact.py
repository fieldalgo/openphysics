# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two bodies that touch on independent free-form faces (cad_document_v16.md section 6.3): meshed where the faces are the
same surface, refused by name where they are not.

The models are ours (cad_spline_contact.py): a hole cut by an import and a part that stands in it, imported on its own,
and two solids on one doubly curved patch. Their contact areas and volumes follow from the control points. The fields are
exact for linear elements: heat through one conductivity, and a bar in tension, both across the free-form contact. The
tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import base64
import copy

import numpy as np
import pytest
import cad_spline_contact as C
import cad_worker

from simcase.studio import cad_heat, cad_mesh, cad_study

WALL = C.AROUND * C.DEPTH
YOUNG, POISSON, FORCE = 7e10, 0.33, 1000.0


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture(autouse=True)
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def prepared(doc, h=2.0):
    ready, refused = cad_mesh.prepare(copy.deepcopy(doc), h, None)
    return (ready and ready["solid"]), refused


def touching_points(solid):
    plc = solid["plc"]
    used = {k for loops, tag in zip(plc["facets"], plc["tags"], strict=True) if tag.startswith("~") for loop in loops for k in loop}
    return np.array(plc["vertices_mm"])[sorted(used)]


def side(doc, axis, end):
    """The reference of the block's planar face at the low (end 0) or high (end -1) end of an axis."""
    solid, refused = prepared(doc, 4.0)
    assert refused is None, refused
    planes = [f for b in solid["bodies"] for f in b["face_table"] if f["surface"] == "plane"]
    return sorted(planes, key=lambda f: f["centroid_mm"][axis])[end]["reference"]


@pytest.mark.parametrize("part, hole", [("plain", "plain"), ("degree 4", "plain"), ("plain", "degree 4"), ("split", "plain"),
                                        ("plain", "split")])
def test_a_part_in_the_hole_of_its_own_shape_shares_its_wall(part, hole):
    solid, refused = prepared(C.standing(part, hole))
    assert refused is None, refused
    [contact] = solid["contacts"]
    assert contact["area_mm2"] == pytest.approx(C.FOOT + WALL, rel=1e-9)
    wall = [p[:2] for p in touching_points(solid) if p[2] > C.DEPTH + 1e-9]
    assert len(wall) >= 24
    for arcs in (C.outline(part), C.outline(hole)):
        assert max(C.off_outline(p, arcs) for p in wall) < 1e-12
    exposed = {b["id"]: sum(f.get("exposed_area_mm2", f["area_mm2"]) for f in b["face_table"]) for b in solid["bodies"]}
    assert exposed["body13"] == pytest.approx(C.FOOT + C.AROUND * 4.0, rel=1e-9)      # its top, and the 4 mm above the block
    assert exposed["body3"] == pytest.approx(2 * 400 + 4 * 80 - C.FOOT, rel=1e-9)     # the block's outside less the hole


def test_the_part_first_or_second_gives_the_same_contact():
    solid, refused = prepared(C.standing(part_first=True))
    assert refused is None, refused
    assert solid["contacts"][0]["area_mm2"] == pytest.approx(C.FOOT + WALL, rel=1e-9)
    assert max(C.off_outline(p[:2], C.outline()) for p in touching_points(solid) if p[2] > C.DEPTH + 1e-9) < 1e-12


def test_edges_off_both_faces_alike_do_not_part_them():
    """An imported file's edges can lie off their faces, here by up to 4e-5 mm, thousands of times the limit: the two walls
    are one surface all the same, and the contact is meshed."""
    solid, refused = prepared(C.standing(loose=5e-5))
    assert refused is None, refused
    assert solid["contacts"][0]["area_mm2"] == pytest.approx(C.FOOT + WALL, rel=1e-4)
    wall = [p[:2] for p in touching_points(solid) if p[2] > C.DEPTH - 1e-9]
    assert 1e-5 < max(C.off_outline(p, C.outline()) for p in wall) < 5e-5


def test_a_doubly_curved_contact_lies_on_its_patch():
    for h in (4.0, 2.0):
        solid, refused = prepared(C.domed(), h)
        assert refused is None, refused
        points = touching_points(solid)
        assert len(points) > 50
        assert max(abs(C.dome_height(x, y) - z) for x, y, z in points) < 1e-12


def test_faces_apart_are_meshed_right_or_refused_by_name():
    """The part larger (+) or smaller (-) than the hole by 1e-9 to 1e-5 mm: no difference gives a wrong mesh silently."""
    answers = {}
    for size in (1e-9, 3e-9, 1e-8, 2e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5):
        for larger in (size, -size):
            solid, refused = prepared(C.standing(larger=larger))
            if refused is None:
                assert solid["contacts"][0]["area_mm2"] == pytest.approx(C.FOOT + WALL, rel=1e-8), larger
                wall = [p[:2] for p in touching_points(solid) if p[2] > C.DEPTH + 1e-9]
                for arcs in (C.outline(), C.outline(larger=larger)):
                    assert max(C.off_outline(p, arcs) for p in wall) < 1.5e-8, larger
                answers[larger] = "meshed"
                continue
            assert refused["code"] == "CAD_MESH_UNSUPPORTED", refused
            answers[larger] = refused["params"].get("cause") or refused["params"]["reason"]
            if answers[larger] == "distance":
                p = refused["params"]
                assert (p["reason"], p["bodies"], len(p["faces"])) == ("contact", ["body3", "body13"], 2)
                assert p["limit_mm"] < p["distance_mm"] == pytest.approx(size, rel=0.2)
    # half the distance within which the PLC takes two points for one, 1e-9 of the block's 28.6 mm
    assert all((answer == "meshed") == (abs(d) <= 1e-8) for d, answer in answers.items()), answers
    assert [answers[d] for d in (2e-8, -2e-8, 3e-8, -3e-8)] == ["distance"] * 4
    assert set(answers.values()) <= {"meshed", "distance", "overlap", "surface", "gap"}, answers


def test_heat_through_the_contact_is_exact():
    for doc, axis, area, length in ((C.standing(tall=C.DEPTH), 0, 80e-6, 0.02), (C.standing("split", tall=C.DEPTH), 0, 80e-6, 0.02),
                                    (C.domed(), 2, 400e-6, 0.01)):
        cold, hot = side(doc, axis, 0), side(doc, axis, -1)
        doc = dict(doc, materials=[dict(id="mat51", name="A", thermal_conductivity=10.0)],
                   bodies=[dict(body=b, material="mat51") for b in ("body3", "body13")],
                   conditions=[dict(id="bc53", kind="fixed_temperature", kelvin=300, faces=[cold], unresolved=[]),
                               dict(id="bc54", kind="fixed_temperature", kelvin=310, faces=[hot], unresolved=[])])
        reply = cad_heat.run(doc, 2.0, jobs=Jobs())
        assert reply["ok"], reply
        values = reply["record"]["values"]
        flow = 10.0 * 10.0 * area / length
        assert values["outward_w"][hot] == pytest.approx(-flow, rel=1e-11)
        assert values["outward_w"][cold] == pytest.approx(flow, rel=1e-11)
        volume = sum(b["volume_mm3"] for b in values["bodies"].values())
        assert volume == pytest.approx(area * length * 1e9, rel=1e-12)      # no gap and no overlap between the two


def unpack(text, dtype, width):
    return np.frombuffer(base64.b64decode(text), dtype=dtype).reshape(-1, width)


@pytest.mark.parametrize("extra", [{}, {"element_order": 2}, {"element_order": 2, "element_shape": "curved"}],
                         ids=["order 1", "order 2", "order 2 curved"])
@pytest.mark.parametrize("model", ["hole", "dome"])
def test_a_bar_in_tension_across_the_contact_is_exact(model, extra):
    """Bonded bodies of one material pulled along x: the strain is uniform and the displacement linear."""
    doc, area, low = (C.standing(tall=C.DEPTH), 80e-6, [-0.01, -0.01, 0.0]) if model == "hole" else (C.domed(), None, [0.0] * 3)
    axis = 0 if model == "hole" else 2
    if area is None:
        area = 400e-6
    held = [side(doc, k, 0) for k in range(3)]
    if model == "dome":     # its sides are split between the two bodies: held at the foot, free to narrow about one corner
        solid, _ = prepared(doc, 4.0)
        planes = [f for b in solid["bodies"] for f in b["face_table"] if f["surface"] == "plane"]
        faces = [[f["reference"] for f in planes if abs(f["centroid_mm"][k]) < 1e-9] for k in range(3)]
    else:
        faces = [[f] for f in held]
    pulled = side(doc, axis, -1)
    pull = [0.0, 0.0, 0.0]
    pull[axis] = FORCE
    doc = dict(doc, materials=[dict(id="mat51", name="A", thermal_conductivity=10.0, young_modulus=YOUNG, poisson_ratio=POISSON)],
               bodies=[dict(body=b, material="mat51") for b in ("body3", "body13")],
               conditions=[dict({"id": f"bc{53 + k}", "kind": "displacement", "d" + "xyz"[k]: 0}, faces=faces[k], unresolved=[])
                           for k in range(3)]
               + [dict(id="bc56", kind="force", fx=pull[0], fy=pull[1], fz=pull[2], faces=[pulled], unresolved=[])],
               studies=[dict(id="study57", name="Pull", kind="structural", **extra)])
    reply = cad_study.run(doc, "study57", 2.0, None, jobs=Jobs())
    assert reply["ok"], reply
    field = reply["record"]["field"]
    nodes = unpack(field["nodes_m"], "<f8", 3)
    if "quadratic_edges" in field and len(unpack(field["displacement_m"], "<f8", 3)) != len(nodes):
        nodes = np.vstack([nodes, nodes[unpack(field["quadratic_edges"], "<u4", 2).astype(int)].mean(axis=1)])
    moved = unpack(field["displacement_m"], "<f8", 3)
    assert len(moved) == len(nodes)
    strain = FORCE / (YOUNG * area)
    each = np.full(3, -POISSON * strain)
    each[axis] = strain
    exact = (nodes - low) * each
    if "element_shape" in extra:    # the middle nodes lie on the faces, not at the edges' middles: the vertices here
        count = len(unpack(field["nodes_m"], "<f8", 3))
        assert np.abs(moved - exact)[:count].max() <= 1e-9 * np.abs(exact).max()
    else:
        assert np.abs(moved - exact).max() <= 1e-9 * np.abs(exact).max()
    assert unpack(field["von_mises_pa"], "<f8", 1) == pytest.approx(FORCE / area, rel=1e-8)


def test_the_parts_of_an_assembly_share_a_free_form_wall():
    whole = C.standing()
    alone = dict(whole, commands=whole["commands"][1:2])
    block = dict(whole, commands=[whole["commands"][0], whole["commands"][2], whole["commands"][3]])
    keys = ("files", "workplanes", "commands")
    parts = [{"id": f"partdef{k + 1}", "name": name, "next_id": 60, **{key: doc[key] for key in keys}}
             for k, (name, doc) in enumerate((("Block", block), ("Part", alone)))]
    for turn in (None, {"translation": [7, -3, 11], "rotation": {"axis": [1, 2, 3], "angle": 37}}):
        place = {"placement": turn} if turn else {}
        doc = {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "A", "unit": "mm", "next_id": 99, "parts": parts,
               "instances": [{"id": "inst71", "part": "partdef1", **place}, {"id": "inst72", "part": "partdef2", **place}],
               "constraints": [{"id": "ac73", "kind": "fixed", "instance": "inst71"}, {"id": "ac74", "kind": "fixed", "instance": "inst72"}],
               "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
        solid, refused = prepared(doc)
        assert refused is None, (turn, refused)
        assert solid["contacts"][0]["area_mm2"] == pytest.approx(C.FOOT + WALL, rel=1e-9)
