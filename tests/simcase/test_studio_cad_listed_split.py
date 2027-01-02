# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Listed bodies share a node only where listed tetrahedra join them (cad_document_v16.md section 18.2).

Two blocks (body6, body9) stand side by side on a plate (body3), each bonded to it, their shared side separated or in
contact. A study listing the two blocks leaves the plate out: the whole model's node split keeps the blocks joined
along the edge each shares with the plate, and the listed mesh parts those nodes. Each block then solves exactly as a
study listing that block alone, the independent reference here: same tetrahedra, same supports and loads, and nothing
between the two. The rule is checked by hand on small meshes too: a node joined only through a left-out tetrahedron is
parted, two bonded bodies meeting only at an edge keep their node, and a mesh without such a node is unchanged.

The runs need the CAD worker and the compiled mesher; without them they are skipped, not passed."""
import numpy as np
import pytest
import cad_worker

import cad_enclosure_docs as D
from simcase.studio import cad_heat, cad_replay, cad_study

MATERIAL = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
                young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture(scope="module")
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


# ---- the rule on small meshes ----------------------------------------------------------------------------------

def _tet(*corners):
    return list(corners)


def test_a_node_joined_only_through_a_left_out_tetrahedron_is_parted():
    """Three tetrahedra round the edge 0-1: body 0 (kept), body 2 (left out) between them, body 1 (kept); 0 and 1 share
    no face, each shares one with the left-out one. Nodes 0 and 1 are parted: body 1's tetrahedron takes copies
    numbered after the others; node 2 (body 0 and the left-out one only) and node 4 (body 1 alone) are not."""
    cells = np.array([_tet(0, 1, 2, 3), _tet(0, 1, 3, 4), _tet(0, 1, 4, 5)])
    regions = np.array([0, 2, 1])
    kept = np.array([True, False, True])
    used = np.unique(cells[kept])
    number = np.full(6, -1)
    number[used] = np.arange(len(used))
    got = cad_study.parted_nodes(cells, regions, kept, number)
    assert got is not None
    new, extra, of_body = got
    np.testing.assert_array_equal(new[0], number[[0, 1, 2, 3]])
    np.testing.assert_array_equal(extra, [0, 1])
    np.testing.assert_array_equal(new[1], [6, 7, number[4], number[5]])
    assert of_body == {1: {0: 6, 1: 7}}


def test_a_face_of_a_pair_not_bonded_joins_nothing_though_both_sides_share_its_nodes():
    """A ring of tetrahedra round the edge 0-1: body 0, the left-out body 2 (two tetrahedra), body 1, and back to body
    0 across the face 0-1-2, which both sides of a pair in contact or separated share whole (a mesh too coarse to part
    the pair there, every node held through the left-out body). Given the pair in ``apart``, that face joins nothing:
    bodies 0 and 1 meet at nodes 0 and 1 only through the left-out body and are parted; read as a face they share, the
    two would look joined and keep one node."""
    cells = np.array([_tet(0, 1, 2, 3), _tet(0, 1, 3, 4), _tet(0, 1, 4, 5), _tet(0, 1, 5, 2)])
    regions = np.array([0, 2, 2, 1])
    kept = np.array([True, False, False, True])
    used = np.unique(cells[kept])
    number = np.full(6, -1)
    number[used] = np.arange(len(used))
    bonded = {frozenset((0, 2)), frozenset((1, 2))}
    assert cad_study.parted_nodes(cells, regions, kept, number, bonded) is None
    new, extra, of_body = cad_study.parted_nodes(cells, regions, kept, number, bonded, {frozenset((0, 1))})
    np.testing.assert_array_equal(new[0], number[[0, 1, 2, 3]])
    np.testing.assert_array_equal(extra, [0, 1])
    np.testing.assert_array_equal(new[1], [5, 6, number[5], number[2]])
    assert of_body == {1: {0: 5, 1: 6}}


def test_bodies_meeting_only_at_an_edge_keep_their_node_and_a_plain_mesh_is_unchanged():
    """Two bonded bodies sharing only the edge 0-1 (no face round it joins them, in the whole model either) keep their
    nodes, whatever else is left out; so does a body whose tetrahedra meet through faces, and a mesh where nothing
    is left out: no parting (None)."""
    cells = np.array([_tet(0, 1, 2, 3), _tet(0, 1, 4, 5), _tet(6, 7, 8, 9)])
    regions = np.array([0, 1, 2])
    kept = np.array([True, True, False])
    number = np.full(10, -1)
    used = np.unique(cells[kept])
    number[used] = np.arange(len(used))
    assert cad_study.parted_nodes(cells, regions, kept, number) is None
    cells = np.array([_tet(0, 1, 2, 3), _tet(0, 1, 3, 4), _tet(0, 1, 4, 5)])
    regions = np.array([0, 0, 1])
    kept = np.array([True, True, True])
    number = np.arange(6)
    assert cad_study.parted_nodes(cells, regions, kept, number) is None


def _overlap(bonded):
    """Round the edge 0-1 body 0 and body 1 joined only through a left-out tetrahedron (body 2), and body 3, first in
    the mesh, touching them at node 0 alone; ``bonded`` the pairs of regions the document bonds."""
    cells = np.array([_tet(0, 6, 7, 8), _tet(0, 1, 2, 3), _tet(0, 1, 3, 4), _tet(0, 1, 4, 5)])
    regions = np.array([3, 0, 2, 1])
    kept = np.array([True, True, False, True])
    number = np.full(9, -1)
    used = np.unique(cells[kept])
    number[used] = np.arange(len(used))
    new, extra, of_body = cad_study.parted_nodes(cells, regions, kept, number,
                                                 {frozenset(p) for p in bonded})
    return new[:, 0], new[2, 1], number


@pytest.mark.parametrize("bonded, together", [
    ([(3, 0)], [{0, 1}, {2}]),          # bonded to body 0: it shares body 0's node, body 1 takes a copy
    ([(3, 1)], [{0, 2}, {1}]),          # bonded to body 1: with body 1
    ([], [{0}, {1}, {2}]),              # bonded to neither: alone, as are the two parted ones
    ([(3, 0), (3, 1)], [{0, 1, 2}])])   # bonded to both: the three stay joined (node 0 not parted)
def test_a_body_meeting_the_parted_ones_without_faces_goes_with_the_one_it_is_bonded_to(bonded, together):
    """Section 18.2's overlap: a listed body meeting parted groups at a node without faces shares the node of each
    group it is bonded to, and none where it is bonded to none; node 1, which it does not touch, is parted anyway.
    The tetrahedra are 0 (body 3), 1 (body 0) and 3 (body 1)."""
    at_zero, at_one, number = _overlap(bonded)
    tets = {0: at_zero[0], 1: at_zero[1], 2: at_zero[2]}
    groups = [{t for t in tets if tets[t] == n} for n in dict.fromkeys(tets.values())]
    assert sorted(map(sorted, groups)) == sorted(map(sorted, together))
    assert at_zero[0] == number[0]                                  # the lowest tetrahedron keeps the number
    assert at_one != number[1]                                      # body 1 parted from body 0 at node 1


def test_a_bodys_own_tetrahedra_stay_one_node():
    """Two tetrahedra of one kept body joined round the edge 0-1 only through a left-out one keep one node."""
    cells = np.array([_tet(0, 1, 2, 3), _tet(0, 1, 3, 4), _tet(0, 1, 4, 5)])
    regions = np.array([0, 2, 0])
    kept = np.array([True, False, True])
    number = np.full(6, -1)
    used = np.unique(cells[kept])
    number[used] = np.arange(len(used))
    assert cad_study.parted_nodes(cells, regions, kept, number) is None


# ---- the runs ------------------------------------------------------------------------------------------------

def blocks(state="separated"):
    """The plate body3 (20 x 10 x 2 mm) and the blocks body6 and body9 (10 x 10 x 5 mm each) on it, their shared side
    at x = 10 mm ``state``; each block fixed at its outer side, 1 MPa on both tops."""
    cmds = [D.rect("s1", "XY", 0, 0, 20, 10, "a"), D.ext("e2", "s1", "body3", "new", 2),
            D.rect("s3", "wp1", 0, 0, 10, 10, "b"), D.ext("e4", "s3", "body6", "new", 5),
            D.rect("s5", "wp1", 10, 0, 20, 10, "c"), D.ext("e6", "s5", "body9", "new", 5)]
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, [D.wp(1, 2)]))
    assert refusal is None, refusal
    got = cad_replay.replay(dict(doc, version=17))
    assert got["ok"], got
    face = lambda body, axis, value: [f["reference"] for b in got["bodies"] if b["id"] == body          # noqa: E731
                                      for f in b["face_table"] if f["surface"] == "plane"
                                      and abs(f["centroid_mm"][axis] - value) < 1e-9]
    conditions = [dict(id="bc80", kind="fixed", faces=face("body6", 0, 0.0), unresolved=[]),
                  dict(id="bc81", kind="fixed", faces=face("body9", 0, 20.0), unresolved=[]),
                  dict(id="bc82", kind="pressure", pa=1e6, faces=face("body6", 2, 7.0), unresolved=[]),
                  dict(id="bc83", kind="pressure", pa=1e6, faces=face("body9", 2, 7.0), unresolved=[])]
    return dict(doc, version=17, next_id=200, materials=[MATERIAL],
                bodies=[dict(body=b, material="mat90") for b in ("body3", "body6", "body9")],
                interfaces=[{"bodies": ["body6", "body9"], "state": state}], conditions=conditions)


def _run(doc, study):
    out = cad_study.run(dict(doc, studies=[study]), study["id"], 2.5, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    return out["record"]["values"]


def _study(kind, listed, order=1, **extra):
    study = dict(id="study99", name="S", kind=kind, **extra)
    if order != 1:
        study["element_order"] = 2
    if order == "curved":
        study["element_shape"] = "curved"
    study["bodies"] = list(listed)
    return study


@pytest.mark.parametrize("order", [1, 2, "curved"])
def test_two_separated_blocks_left_on_a_left_out_plate_each_solve_as_alone(native, order):
    """Section 18.2: with the plate left out, each block of a study listing both has the largest displacement and
    von Mises stress of a study listing it alone, within 1e-9 (before, the edge they share with the plate joined
    them: the displacement was 27 % lower at order 1)."""
    doc = blocks()
    both = _run(doc, _study("structural", ["body6", "body9"], order))["bodies"]
    for body in ("body6", "body9"):
        alone = _run(doc, _study("structural", [body], order))["bodies"][body]
        assert both[body]["max_displacement_mm"] == pytest.approx(alone["max_displacement_mm"], rel=1e-9)
        assert both[body]["max_von_mises_pa"] == pytest.approx(alone["max_von_mises_pa"], rel=1e-9)


def test_the_frequencies_of_two_parted_blocks_are_those_of_each_alone(native):
    """Section 18.2 in a modes study: the first four frequencies of the two blocks listed together are the four lowest
    of each block's own, within 1e-8."""
    doc = blocks()
    both = [m["frequency_hz"] for m in _run(doc, _study("modes", ["body6", "body9"], count=4))["modes"]]
    each = sorted(m["frequency_hz"] for body in ("body6", "body9")
                  for m in _run(doc, _study("modes", [body], count=4))["modes"])
    np.testing.assert_allclose(both, each[:4], rtol=1e-8)


def test_a_thermo_structural_study_parts_the_blocks_too(native):
    """Section 18.2 for the structure of a thermo_structural study (the heat stays the whole model's, section 18.3):
    each block's largest displacement is that of a study listing it alone, within 1e-9."""
    doc = blocks()
    doc["conditions"] = doc["conditions"] + [dict(id="bc84", kind="fixed_temperature", kelvin=350.0,
                                                  faces=["body3/e2/s1/start"], unresolved=[])]
    both = _run(doc, _study("thermo_structural", ["body6", "body9"], reference_kelvin=300.0))
    for body in ("body6", "body9"):
        alone = _run(doc, _study("thermo_structural", [body], reference_kelvin=300.0))
        key = "structure" if "structure" in both else None
        a = (both[key] if key else both)["bodies"][body]["max_displacement_mm"]
        b = (alone[key] if key else alone)["bodies"][body]["max_displacement_mm"]
        assert a == pytest.approx(b, rel=1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_two_blocks_in_contact_on_a_left_out_plate_are_solved(native, order):
    """Version 17 section 11.4: the blocks in contact across their shared side, body9 pushed 1 um towards body6 at its
    outer side, body6 fixed at its: the pair solves, pressing, and the normal force balances the push's reaction."""
    doc = blocks("contact")
    outer = doc["conditions"][1]["faces"]
    doc["conditions"] = [doc["conditions"][0], dict(id="bc81", kind="displacement", dx=-0.001, dy=0, dz=0, faces=outer,
                                                    unresolved=[])] + doc["conditions"][2:]
    values = _run(doc, _study("structural", ["body6", "body9"], order))
    contact = values["contacts"]["~body6|body9"]
    assert contact["normal_force_n"] > 0 and contact["pressing_vertices"] > 0
    assert contact["normal_force_n"] == pytest.approx(abs(values["reactions_n"]["bc81"][0]), rel=1e-6)
