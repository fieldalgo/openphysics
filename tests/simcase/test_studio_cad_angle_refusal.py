# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A cone or sphere face on its lattice with a triangle flatter than 15 degrees is refused
(cad_document_v9.md sections 6 and 7; spheres from stage 5d).

The worker writes each curved tag's smallest triangle angle (min_angle_deg), how it was sampled
(sampling: "lattice" or "projection") and its surface's kind (surface) in the PLC's curved list. The
part corpus's cone bounds assume no flatter triangle at a cone face's rims than inside it, so cad_mesh
refuses a cone face sampled on the lattice whose smallest angle is below 15 degrees, with
CAD_MESH_QUALITY {"reason": "angle", "face", "min_angle_deg"}, before meshing. A sphere's lattice
keeps its rows' phases by the same rule, and its faces are held to the same angle: the ball cup's
contact is at 24.8 to 25.9 degrees at every size and tolerance measured, the spherical shell's two
whole spheres (on the lattice from stage 5d2) at 22.1 to 25.9 at h 2, 1 and 0.5.

Other curved faces only record their angle. Across the corpus, faces sampled by projection (a fillet,
a torus groove, a helix) go down to 12.0 degrees and mesh (the shell's spheres, 9.9 degrees by
projection before stage 5d2, among them), so refusing them would refuse models that mesh today. Planes and cylinders on their lattices are at 20.6 degrees and above
across the corpus at h 2 and 1 (the tilted planes of a drafted box, 9.95 degrees at h 2 before stage
5d2 graded a line's samples beside a much shorter edge, are at 24.3 or more); they are not refused
either.

The first tests need no worker. The last needs OPENPHYSICS_CAD_WORKER; without it, it is skipped,
not passed.
"""
import copy
import os
import shutil

import pytest

from simcase.studio import cad_mesh


class Entries:
    def __init__(self, entries):
        self.curved_entries = entries


def entry(tag, angle, sampling="lattice", surface="cone"):
    return {"tag": tag, "triangles": 10, "deviation_mm": 0.01, "min_angle_deg": angle, "sampling": sampling,
            "surface": surface}


def test_a_flat_cone_lattice_face_is_found():
    plc = Entries([entry("A/revolve2/sketch1/side/l1", 20.0), entry("A/revolve2/sketch1/side/l2", 12.5)])
    assert cad_mesh._flat_lattice_angle(plc) == ("A/revolve2/sketch1/side/l2", 12.5)


def test_a_flat_sphere_lattice_face_is_found():
    plc = Entries([entry("A/x/cone", 20.0), entry("~A|B", 12.5, surface="sphere")])
    assert cad_mesh._flat_lattice_angle(plc) == ("~A|B", 12.5)


@pytest.mark.parametrize("sampling,surface", [("projection", "cone"), ("lattice", "plane"), ("lattice", "cylinder"),
                                              ("projection", "torus"), ("projection", "other"),
                                              ("projection", "sphere")])
def test_other_faces_only_record_their_angle(sampling, surface):
    assert cad_mesh._flat_lattice_angle(Entries([entry("A/x/y", 9.9, sampling, surface)])) is None


def test_fifteen_degrees_is_not_refused():
    assert cad_mesh._flat_lattice_angle(Entries([entry("A/x/y", cad_mesh.LATTICE_MIN_ANGLE_DEG)])) is None


def test_a_plc_without_the_new_keys_is_not_refused():
    """A version 2 PLC from an older worker has no sampling or surface keys."""
    assert cad_mesh._flat_lattice_angle(Entries([{"tag": "A/x/y", "triangles": 3, "deviation_mm": 0.01}])) is None


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def test_the_mesh_route_refuses_it_before_meshing(native):
    """A frustum's cone face, with its recorded smallest angle lowered to 10 degrees: refused with the
    face and its angle; with the angle as the worker gave it, the same PLC meshes."""
    from test_studio_cad_cone_lattice import OTHERS, revolved
    doc = revolved(OTHERS["frustum 5-0.5"])
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), 2.0, None)
    assert refusal is None, refusal
    cones = [c for c in prepared["solid"]["plc"]["curved"] if c["surface"] == "cone"]
    assert cones and all(c["sampling"] == "lattice" and c["min_angle_deg"] >= 15 for c in cones), cones
    flat = copy.deepcopy(prepared["solid"])
    tag = cones[0]["tag"]
    next(c for c in flat["plc"]["curved"] if c["tag"] == tag)["min_angle_deg"] = 10.0
    with pytest.raises(cad_mesh.Quality) as caught:
        cad_mesh.build(flat, doc, prepared["settings"])
    assert caught.value.params["reason"] == "angle"
    assert caught.value.params["face"] == tag and caught.value.params["min_angle_deg"] == 10.0


def test_the_ball_cup_contact_is_refused_with_a_flat_triangle(native):
    """The ball cup's spherical contact on its lattice, with its recorded smallest angle lowered to 10
    degrees: refused with the face and its angle; with the angle as the worker gave it, it is not."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).parent / "lib"))
    from cad_curved_models import ball_cup
    doc = ball_cup()
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), 2.0, 0.01)
    assert refusal is None, refusal
    spheres = [c for c in prepared["solid"]["plc"]["curved"] if c["surface"] == "sphere"]
    assert spheres and all(c["sampling"] == "lattice" and c["min_angle_deg"] >= 15 for c in spheres), spheres
    assert cad_mesh._flat_lattice_angle(cad_mesh.Plc(prepared["solid"])) is None
    flat = copy.deepcopy(prepared["solid"])
    tag = spheres[0]["tag"]
    next(c for c in flat["plc"]["curved"] if c["tag"] == tag)["min_angle_deg"] = 10.0
    with pytest.raises(cad_mesh.Quality) as caught:
        cad_mesh.build(flat, doc, prepared["settings"])
    assert caught.value.params["reason"] == "angle"
    assert caught.value.params["face"] == tag and caught.value.params["min_angle_deg"] == 10.0
