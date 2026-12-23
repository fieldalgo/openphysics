# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stage 8b: IGES files read through the pinned kernel's STEP translation (tools/studio_cad/iges.rs).

The files are written here card by card (cad_iges_cards.py), so each value has an independent
reference: a box's volume and area from its sides, an inch box from 25.4 mm, a translated box's
extent from the 124 transform, and each face of the imported solid from the plane of the 510 entry
it is named after. The refusals (Compressed ASCII, a model space scale other than 1) and the conic
arcs of form 0 are the worker's own checks before the kernel's translation.

The tests need the pinned CAD worker (OPENPHYSICS_CAD_WORKER); without it they are skipped.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from cad_iges_cards import MIRROR_FORMS, assembly, box, d_plate, half_cylinder, holed_plate, revolved_cone, revolved_cylinder, sewn_box, sewn_cylinder  # noqa: E402

from simcase.studio import cad_replay  # noqa: E402

# v16 section 4.6 (Q13): the sentence an IGES import refused for a part that does not close ends with
STEP_HINT = ("The IGES file is read at the resolution it states; the same part saved as a STEP file, which keeps "
             "its system's own tolerances, may read where this file does not.")


def worker_path():
    return os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")


@pytest.fixture
def worker():
    path = worker_path()
    if not path:
        pytest.skip("Pinned CAD worker required")
    return path


def iges_list(worker, text):
    raw = json.dumps(dict(protocol=8, text=text)).encode()
    done = subprocess.run([worker, "--iges-list"], input=raw, capture_output=True, timeout=600, check=True)
    return json.loads(done.stdout)


def document(text, item, occurrence, name="box.igs"):
    sha256, size = cad_replay.text_digest(text)
    return {"format": "openphysics-cad", "version": 7, "name": "IGES box", "unit": "mm", "next_id": 3,
            "files": [{"id": "file1", "name": name, "sha256": sha256, "bytes": size, "text": text}],
            "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2", "item": item,
                          "occurrence": occurrence}]}


def test_a_box_lists_as_one_solid_named_by_its_186(worker):
    text, made = box()
    reply = iges_list(worker, text)
    assert reply["ok"] and reply["format"] == "iges", reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["naming"], solid["faces"], solid["closed"]) == (made["solid"], "de", 6, True)
    # names keeps --step-list's meaning: the product names along the solid's path, as many as its occurrence
    assert isinstance(solid["names"], list) and all(isinstance(n, str) for n in solid["names"])
    assert len(solid["names"]) == len(solid["occurrence"])
    # outside every product of the file: the restatement's own root is not listed (version 7 section 4's shape)
    assert (solid["occurrence"], solid["names"]) == ([], [])
    assert solid["unit"] == "mm"
    assert solid["measure"]["volume"] == pytest.approx(20 * 10 * 5, rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(2 * (20 * 10 + 10 * 5 + 5 * 20), rel=1e-12)


def test_an_inch_box_is_read_in_millimetres(worker):
    """Listed in mm, its unit "in"; the kernel's line naming the unit ("IGES units: …") is not repeated as a
    warning, since the unit is the solid's own key (track D's Studio showed it as a reader warning)."""
    text, _ = box(size=(2.0, 1.0, 0.5), units="in")
    reply = iges_list(worker, text)
    [solid] = reply["solids"]
    assert solid["unit"] == "in"
    assert not any(w.startswith("IGES units") for w in reply["warnings"]), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(2.0 * 1.0 * 0.5 * 25.4 ** 3, rel=1e-12)


def test_a_transformed_box_is_placed_by_its_124(worker):
    text, _ = box(translate=(100.0, -20.0, 3.0))
    [solid] = iges_list(worker, text)["solids"]
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["bbox"]["min"] == pytest.approx([100.0, -20.0, 3.0], abs=1e-9)
    assert solid["measure"]["bbox"]["max"] == pytest.approx([120.0, -10.0, 8.0], abs=1e-9)


def test_a_model_space_scale_other_than_1_is_refused(worker):
    text, _ = box(scale=2.0)
    reply = iges_list(worker, text)
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_IMPORT", {"reason": "units", "scale": 2.0})


def test_a_compressed_ascii_file_is_refused(worker):
    text, _ = box(first_letter="C")
    reply = iges_list(worker, text)
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_IMPORT", {"reason": "format", "format": "iges", "form": "compressed"})


def test_a_mirroring_or_scaling_transform_is_refused(worker):
    """v16 section 4.6: placements are proper rigid motions; a 124 that mirrors (determinant -1) or scales is
    CAD_IMPORT placement, as section 4.2's."""
    for rotation, det, scale in [(((-1, 0, 0), (0, 1, 0), (0, 0, 1)), -1.0, [1.0, 1.0, 1.0]),
                                 (((2, 0, 0), (0, 1, 0), (0, 0, 1)), 2.0, [2.0, 1.0, 1.0])]:
        text, _ = box(rotation=rotation)
        reply = iges_list(worker, text)
        assert (reply["ok"], reply["code"]) == (False, "CAD_IMPORT"), reply
        assert reply["params"] == {"reason": "placement", "occurrence": None, "determinant": det, "scale": scale}


def test_a_rotated_box_keeps_its_measures(worker):
    """A quarter turn about z (a proper rigid motion) is read: the box's extent turns with it."""
    text, _ = box(rotation=((0, -1, 0), (1, 0, 0), (0, 0, 1)))
    [solid] = iges_list(worker, text)["solids"]
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["bbox"]["min"] == pytest.approx([-10.0, 0.0, 0.0], abs=1e-9)
    assert solid["measure"]["bbox"]["max"] == pytest.approx([0.0, 20.0, 5.0], abs=1e-9)


@pytest.mark.parametrize("units, name", [("mm", "mm"), ("in", "in"), ("m", "m")])
def test_each_solid_gives_the_unit_it_was_read_in(worker, units, name):
    text, _ = box(units=units)
    [solid] = iges_list(worker, text)["solids"]
    assert solid["unit"] == name


def test_conic_arcs_of_form_0_take_the_form_of_their_coefficients(worker):
    """B^2 - 4AC below, above and at 0: an ellipse (form 1), a hyperbola (2) and a parabola (3)."""
    text, made = box(conics=[(1.0, 0.0, 1.0), (1.0, 0.0, -1.0), (1.0, 2.0, 1.0)])
    reply = iges_list(worker, text)
    forms = [w for w in reply["warnings"] if "conic arc of form 0" in w]
    first = made["solid"] + 2
    assert forms == [f"IGES DE {first}: conic arc of form 0 read as form 1",
                     f"IGES DE {first + 2}: conic arc of form 0 read as form 2",
                     f"IGES DE {first + 4}: conic arc of form 0 read as form 3"]
    assert reply["solids"][0]["closed"]


@pytest.mark.parametrize("order", [None, (5, 3, 0, 4, 1, 2)], ids=["listed", "shuffled"])
def test_each_face_is_named_by_its_510(worker, order):
    """The shell's face list in another order: each face still carries the DE of the 510 it came from,
    told by its centroid lying on that face's plane (a coordinate of 0 or the side length)."""
    text, made = box(order=order)
    [solid] = iges_list(worker, text)["solids"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"]))
    assert result["ok"], result
    faces = cad_replay.faces_of(result)
    assert len(faces) == 6
    size = (20.0, 10.0, 5.0)
    named = {}
    for face in faces:
        de = int(face["reference"].rsplit("/", 1)[-1])
        normal = made["faces"][de]
        axis = max(range(3), key=lambda k: abs(normal[k]))
        at = size[axis] if normal[axis] > 0 else 0.0
        assert face["centroid_mm"][axis] == pytest.approx(at, abs=1e-9), (de, normal, face)
        named[de] = face
    assert sorted(named) == sorted(made["faces"])


def test_the_same_box_from_step_and_from_iges_has_the_same_measures(worker):
    """The box written as STEP by the worker's own export and read back, against the IGES box."""
    text, _ = box()
    [solid] = iges_list(worker, text)["solids"]
    doc = document(text, solid["item"], solid["occurrence"])
    from_iges = cad_replay.replay(copy.deepcopy(doc))
    assert from_iges["ok"], from_iges
    exported = cad_replay.step_export(doc)
    assert exported["ok"], exported
    [step] = cad_replay.step_list("box.step", exported["text"])["solids"]
    m = from_iges["bodies"][0]["measure"]
    assert step["measure"]["volume"] == pytest.approx(m["volume"], rel=1e-12) == pytest.approx(1000.0, rel=1e-12)
    assert step["measure"]["area"] == pytest.approx(m["area"], rel=1e-12) == pytest.approx(700.0, rel=1e-12)


def test_solids_of_one_file_imported_together_are_those_imported_alone(worker):
    """A replay translates the file once for all its imports: each body's entry, faces, measures and mesh, is the
    one a document of that import alone gives. The peg stands twice in the file."""
    text, _ = assembly()
    solids = iges_list(worker, text)["solids"]
    commands = [{"op": "import", "id": f"import{k}", "file": "file1", "body": f"body{k}", "item": s["item"],
                 "occurrence": s["occurrence"]} for k, s in enumerate(solids)]
    assert len(commands) == 4

    def bodies(chosen):
        doc = dict(document(text, None, None), commands=chosen)
        reply = json.loads(subprocess.run([worker], input=json.dumps(doc).encode(), capture_output=True, timeout=600,
                                          check=True).stdout)
        assert reply["ok"], reply
        return reply["bodies"]

    together = bodies(commands)
    for entry in together:                                        # what the bodies touching it leave of a face
        for face in entry["face_table"]:
            face.pop("exposed_area_mm2", None)
    for command, entry in zip(commands, together):
        [alone] = bodies([command])
        for face in alone["face_table"]:
            face.pop("exposed_area_mm2", None)
        assert entry == alone


def test_a_body_sewn_from_trimmed_surfaces_keeps_the_translation_s_numbers(worker):
    """Six trimmed planes (144) and no B-rep: the kernel sews them into a closed shell, a solid of the box's
    measures. Such a body has no directory entry of its own: it is listed with its translation's item and
    "naming": "translation" (coordinator's decision, 2026-12-22: DE names for 186 solids only in the first
    version), against the 186 box's "de"; "names" stays the product names, as for STEP."""
    text, surfaces = sewn_box()
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["naming"], solid["closed"], solid["faces"]) == ("translation", True, 6)
    assert isinstance(solid["names"], list) and len(solid["names"]) == len(solid["occurrence"])
    assert solid["item"] not in surfaces
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(700.0, rel=1e-12)
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"]))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)


def _box_of(measure):
    return tuple(measure["bbox"]["min"]), tuple(measure["bbox"]["max"])


def test_an_assembly_lists_each_solid_under_its_de_and_the_file_s_products(worker):
    """Two 186 boxes in subfigures (308) placed by instances (408) in a group (402 form 7, "Fixture"), the peg
    placed twice, and a third box in no group. Each solid is listed under its own 186 DE, with the product
    names and child positions of the file's own tree: the restatement's root product is left out, so the
    loose box has occurrence [] and names [] (coordinator's decision, 2026-12-22)."""
    text, made = assembly()
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    listed = {_box_of(s["measure"]): s for s in reply["solids"]}
    expected = {made["boxes"]["plate"]: (made["plate"], ["Fixture", "Plate"]),
                made["boxes"]["peg 1"]: (made["peg"], ["Fixture", "Peg"]),
                made["boxes"]["peg 2"]: (made["peg"], ["Fixture", "Peg"]),
                made["boxes"]["loose"]: (made["loose"], [])}
    want = {(tuple(map(float, lo)), tuple(map(float, hi))): v for (lo, hi), v in expected.items()}
    assert set(listed) == set(want), listed.keys()
    for where, (item, names) in want.items():
        s = listed[where]
        assert (s["item"], s["names"], s["naming"], s["closed"]) == (item, names, "de", True)
        assert len(s["occurrence"]) == len(names)
    # the plate and both pegs hang under the one fixture, at three different child positions
    fixed = [listed[w]["occurrence"] for w, (_, names) in want.items() if names]
    assert len({o[0] for o in fixed}) == 1 and len({tuple(o) for o in fixed}) == 3


def test_each_listed_occurrence_of_an_assembly_imports_that_solid(worker):
    """The round trip: a document importing a solid by the item and occurrence the listing gave replays that
    solid, where the listing placed it. The two placements of the one peg tell occurrences apart."""
    text, _ = assembly()
    for s in iges_list(worker, text)["solids"]:
        result = cad_replay.replay(document(text, s["item"], s["occurrence"], name="fixture.igs"))
        assert result["ok"], (s["item"], s["occurrence"], result)
        [body] = result["bodies"]
        for got, want in zip(_box_of(body["measure"]), _box_of(s["measure"])):
            assert got == pytest.approx(want, abs=1e-9)
        assert body["measure"]["volume"] == pytest.approx(s["measure"]["volume"], rel=1e-12)
        assert body["measure"]["faces"] == s["faces"] == 6


def test_an_occurrence_no_solid_has_is_refused_as_the_document_wrote_it(worker):
    """An import of the peg at a child position the fixture does not have is refused with the occurrence
    the document gave, not the restatement's path with its root."""
    text, made = assembly()
    result = cad_replay.replay(document(text, made["peg"], [0, 7], name="fixture.igs"))
    assert (result["ok"], result["code"]) == (False, "CAD_IMPORT"), result
    assert result["params"]["occurrence"] == [0, 7]


@pytest.mark.parametrize("zeros", [False, True], ids=["blank-padded", "zero-padded"])
def test_an_iges_file_is_told_by_its_first_sequence_number_padded_either_way(worker, zeros):
    """Columns 74 to 80 of the first line hold the sequence number 1, right-justified: many writers pad it with
    blanks (``S      1``), many with zeros (``S0000001``). Both are IGES, for the listing and for an import."""
    text, made = box(zeros=zeros)
    assert text.splitlines()[0][72:80] == ("S0000001" if zeros else "S      1")
    reply = iges_list(worker, text)
    assert reply["ok"] and reply["format"] == "iges", reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["naming"], solid["faces"]) == (made["solid"], "de", 6)
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"]))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)


@pytest.mark.parametrize("number", ["      2", "000000X", "  1    "])
def test_a_first_line_without_sequence_number_1_is_not_iges(worker, number):
    """Sequence number 2, a letter, or a 1 not in column 80: not IGES, refused with the first 80 characters."""
    text, _ = box()
    first, rest = text.split("\n", 1)
    first = first[:73] + number
    reply = iges_list(worker, first + "\n" + rest)
    assert (reply["ok"], reply["code"], reply["params"]["reason"], reply["params"]["format"]) == (
        False, "CAD_IMPORT", "format", None), reply
    assert reply["params"]["found"] == first[:80]


MIRROR_Y = ((1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0))


@pytest.mark.parametrize("mirror_form", MIRROR_FORMS)
def test_a_surface_framed_by_a_mirror_is_read(worker, mirror_form):
    """A 124 that frames a surface is geometry, not a placement (coordinator's decision, 2026-12-22, on the
    OCCT-written NIST CTC files, whose surfaces of revolution are framed by mirrors): a cylinder whose side
    is a 120 under a mirror in y lists closed, with the cylinder's volume and area, and replays, whichever way
    the file reads the mirror (cad_iges_cards.MIRROR_FORMS; the third-party files do not settle it)."""
    text, made = revolved_cylinder(frame=MIRROR_Y, mirror_form=mirror_form)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["closed"], solid["faces"]) == (made["solid"], True, 3)
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    plain = iges_list(worker, revolved_cylinder()[0])["solids"][0]["measure"]
    assert solid["measure"]["volume"] == pytest.approx(plain["volume"], rel=1e-14)
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="cylinder.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


def test_a_mirror_that_places_a_body_is_still_refused(worker):
    """The same mirror on the solid itself (186), or on a subfigure instance (408), places a body: refused
    with CAD_IMPORT placement, determinant -1."""
    for text in (revolved_cylinder(placement=MIRROR_Y)[0], assembly(instance_transform=MIRROR_Y)[0]):
        reply = iges_list(worker, text)
        assert (reply["ok"], reply["code"]) == (False, "CAD_IMPORT"), reply
        assert reply["params"] == {"reason": "placement", "occurrence": None, "determinant": -1.0,
                                   "scale": [1.0, 1.0, 1.0]}


@pytest.mark.parametrize("apex_first", [False, True], ids=["rim-to-apex", "apex-to-rim"])
@pytest.mark.parametrize("frame", [None, (MIRROR_Y, "kept")], ids=["plain", "mirror-frame"])
@pytest.mark.parametrize("zeros", [False, True], ids=["blank-padded", "zero-padded"])
def test_a_cone_whose_line_profile_ends_on_the_axis_reads_closed(worker, apex_first, frame, zeros):
    """A cone's side as a 120 of a line that ends on the axis, with one bound (the base circle): the kernel
    restates the line as an unbounded STEP line and the reader finds no pole at the apex, so the side was left
    out ("a face around an open surface of revolution with one bound"). The worker restates that line as the
    same segment written as a degree 1 B-spline (126) and says so; the cone reads closed with its volume and
    area, whichever way the profile runs, under a mirror frame too, and replays."""
    frame, mirror_form = frame or (None, "kept")
    text, made = revolved_cone(apex_first=apex_first, frame=frame, mirror_form=mirror_form, zeros=zeros)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["closed"], solid["faces"]) == (made["solid"], True, 2), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    assert f"IGES DE {made['line']}: the line profile of the surface of revolution DE {made['side']} read as a " \
           "B-spline of degree 1 (an end on the axis)" in reply["warnings"]
    assert not any("one bound" in w for w in reply["warnings"]), reply["warnings"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="cone.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


def test_a_line_profile_off_the_axis_is_left_as_a_line(worker):
    """A cylinder's side is a 120 of a line parallel to the axis, off it: no pole, nothing restated."""
    reply = iges_list(worker, revolved_cylinder()[0])
    assert reply["ok"], reply
    assert not any("line profile" in w for w in reply["warnings"]), reply["warnings"]


@pytest.mark.parametrize("form", [(False, "kept"), (True, "kept"), (True, "flipped")],
                         ids=["plain", "mirrored-kept", "mirrored-flipped"])
def test_a_half_cylinder_whose_side_is_framed_by_a_mirror_reads_closed(worker, form):
    """A half cylinder (its side a 120 turned from 0 to pi), and the same mirrored in y with the 120 under a
    mirror frame, written either way a file may read the mirror (cad_iges_cards.MIRROR_FORMS; which way OCCT
    means it the third-party files do not settle: restating the mirrored 120 about its reversed axis left
    their volumes unchanged and turned more faces over, so it was reverted). Each reads closed with the half
    cylinder's volume and area and replays; the reader may turn the side over to do so."""
    mirrored, mirror_form = form
    text, made = half_cylinder(mirrored=mirrored, mirror_form=mirror_form)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["closed"], solid["faces"]) == (made["solid"], True, 4), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="half.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


@pytest.mark.parametrize("apex_first", [False, True], ids=["rim-to-apex", "apex-to-rim"])
def test_a_one_bound_cone_written_with_the_flipped_mirror_form_reads_open(worker, apex_first):
    """A known limit, kept in view: a cone whose side is a 120 under a mirror frame, written as if the mirror
    also turned the surface's natural normal (MIRROR_FORMS "flipped"), reads open: the reader takes the pole
    at the profile's other end and leaves the side out ("a face around an open surface of revolution with one
    bound"). Restating such a 120 about its reversed axis closed it, but was reverted, since on the
    third-party CTC files it changed no volume and turned more faces over; no third-party file is known to
    use this form. If a reader change closes it, this test says so."""
    text, made = revolved_cone(apex_first=apex_first, frame=MIRROR_Y, mirror_form="flipped")
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["faces"]) == (False, 1), reply["warnings"]
    assert any("one bound" in w for w in reply["warnings"]), reply["warnings"]


def test_a_solid_the_kernel_s_check_fails_is_listed_with_its_measure_unreliable(worker):
    """A box whose last vertex lies 0.01 mm off the three lines that end there reads closed with the box's
    volume, but the kernel's check fails it ("needs repair before it can be modelled"). Its measures are not
    to be trusted (third-party IGES files read closed with their areas right and their volumes off, only in
    solids that need repair; coordinator's decision, 2026-12-22): the listing says "measure_reliable": false,
    from the import report's issue for that solid, not from the warning's text. A box that passes says true."""
    good = iges_list(worker, box()[0])["solids"][0]
    assert good["measure_reliable"] is True
    reply = iges_list(worker, box(vertex_shift=(7, (0.01, 0.0, 0.0)))[0])
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["measure_reliable"]) == (True, False), reply["warnings"]
    assert any("needs repair" in w for w in reply["warnings"]), reply["warnings"]


def test_the_unreliable_measure_is_marked_on_the_solid_that_needs_repair_only(worker):
    """In the fixture assembly, the plate with a vertex moved needs repair and is marked; the two placements
    of the peg (one solid) and the loose box, which pass the check, are not: the mark follows the kernel's
    issue for the solid's item."""
    text, made = assembly(plate_vertex_shift=(7, (0.01, 0.0, 0.0)))
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    marks = sorted((s["item"], s["measure_reliable"]) for s in reply["solids"])
    assert marks == sorted([(made["plate"], False), (made["peg"], True), (made["peg"], True), (made["loose"], True)])


@pytest.mark.parametrize("mirrored", [False, True], ids=["plain", "mirrored"])
def test_arcs_written_under_a_mirror_frame_join_their_faces_the_right_way_round(worker, mirrored):
    """The half cylinder's two half circles (100) written under a frame that mirrors in y, their own
    coordinates mirrored back, as OCCT writes arcs. The kernel restates such an arc as a circle that turns
    right-handed about the mapped axis, against the arc's own turn, so the faces met it the wrong way round:
    the reader turned three faces over and the shell outward (on NIST CTC-03 written by OCCT the same left a
    full circle wrong, SmBrep Test #98, the volume off). The worker hands the arcs over under a proper frame,
    the same points along the same turn, and says so: the solid reads closed with its volume and area, and
    nothing is turned over."""
    text, made = half_cylinder(mirrored=mirrored, arc_frame=True)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["closed"], solid["faces"], solid["measure_reliable"]) == (made["solid"], True, 4, True)
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    assert not any("turned over" in w or "turned outward" in w for w in reply["warnings"]), reply["warnings"]
    assert sum("a circular arc under a mirror frame read under a proper frame" in w for w in reply["warnings"]) == 2
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="half.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


def test_a_full_circle_written_against_its_loop_is_read_the_way_its_parameter_curve_runs(worker):
    """A cylinder of three trimmed surfaces whose side's model-space loop has its bottom full circle written
    counter-clockwise, against the loop, the loop's direction given by the parameter-space curve, as OCCT
    writes it. The kernel turns the pieces of a loop to run on by their ends, and a full circle, which has no
    ends to go by, kept its written direction: the side wound twice around its surface and was left out (on
    NIST CTC-03 a hole wall's full circle met its plate the wrong way round, SmBrep Test #98). The worker
    reads such a circle the way its parameter-space piece runs, and says so: the cylinder reads closed with
    its volume and area, and replays."""
    text, made = sewn_cylinder()
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["naming"], solid["closed"], solid["faces"], solid["measure_reliable"]) == ("translation", True, 3, True), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    note = f"IGES DE {made['cos']}: the full circle DE {made['bottom']} of its model-space curve runs against its parameter-space curve"
    assert sum(w.startswith(note) for w in reply["warnings"]) == 1, reply["warnings"]
    assert not any("one bound" in w or "winding" in w or "left out" in w for w in reply["warnings"]), reply["warnings"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="cylinder.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


def test_a_full_circle_written_with_its_loop_is_left_as_written(worker):
    """The same cylinder with its side's bottom circle written the way the loop runs: nothing to turn, no
    note, and it reads closed with the cylinder's volume."""
    text, made = sewn_cylinder(bottom_with_loop=True)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["faces"]) == (True, 3), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert not any("runs against its parameter-space curve" in w for w in reply["warnings"]), reply["warnings"]


def _pre_pass_issues(reply):
    return [i for i in reply["issues"] if i["code"] == "repaired" and i["message"].startswith("IGES DE ")]


@pytest.mark.parametrize("case", ["conic", "line_profile", "mirrored_arc", "full_circle", "two_arcs", "arc_and_line"])
def test_each_pre_pass_note_is_a_repaired_issue_naming_its_entity(worker, case):
    """cad_document_v16.md section 4.5: the worker's notes on what it rewrote before the kernel read the file
    are issues of code "repaired" whose item is the IGES DE the note names, each with its warning string
    beside it, in the same order; the translation's own warnings stay "file"."""
    if case == "conic":
        text, _ = box(conics=[(1.0, 0.0, 1.0)])
    elif case == "line_profile":
        text, made = revolved_cone()
    elif case == "mirrored_arc":
        text, _ = half_cylinder(arc_frame=True)
    elif case == "two_arcs":
        text, made = holed_plate(bottom_hole="arcs_noisy")
    elif case == "arc_and_line":
        text, made = d_plate("bottom")
    else:
        text, made = sewn_cylinder()
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    notes = _pre_pass_issues(reply)
    assert notes, reply["issues"]
    for i in notes:
        de = int(i["message"][len("IGES DE "):].split(":")[0])
        assert (i["item"], i["part"], i["paths"], i["values"]) == (de, None, [], {"times": 1})
    if case == "line_profile":
        assert [i["item"] for i in notes] == [made["line"]]
    if case == "full_circle":
        assert [i["item"] for i in notes] == [made["cos"]]
    if case == "two_arcs":
        assert [i["item"] for i in notes] == [made["hole"]]
    if case == "arc_and_line":
        assert sorted(i["item"] for i in notes if "an arc and a line" in i["message"]) == sorted(
            made[p]["outer"] for p in ("bottom", "top"))
    # the issues from the worker's and the translation's warnings come first, in the warnings' order
    head = reply["issues"][:len(notes)]
    assert [i["message"] for i in head] == reply["warnings"][:len(notes)]


def test_a_face_colour_names_its_face_by_its_510(worker):
    """A box whose top face's 510 carries colour number 2 (red): the listing's face_colors names that face
    by its 510 DE, as the solid's naming does (cad_document_v16.md section 4.5)."""
    text, made = box(face_colors={5: 2})
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    top = next(de for de, n in made["faces"].items() if n == (0.0, 0.0, 1.0))
    assert solid["naming"] == "de"
    assert solid["face_colors"] == [{"face": top, "color": [1.0, 0.0, 0.0], "opacity": 1.0}]


# The plate's two holes taken the same way relative to their outer loops (as the file writes them), the bottom
# hole two arcs: (top outer, top hole, bottom outer); see cad_iges_cards.holed_plate.
HOLES_ALIKE = [("ccw", "circle", "ccw"), ("ccw", "circle_cw", "cw"), ("cw", "circle", "cw"), ("cw", "circle_cw", "ccw")]


@pytest.mark.parametrize("bottom_hole", ["arcs", "arcs_noisy"])
@pytest.mark.parametrize("top_outer,top_hole,bottom_outer", HOLES_ALIKE)
def test_a_hole_of_two_arcs_is_read_the_way_the_file_writes_it(worker, top_outer, top_hole, bottom_outer, bottom_hole):
    """A plate with a round hole through it, as nine trimmed surfaces, the bottom plate's hole two arcs given in
    model space alone, written the way the top plate's hole is relative to its outer loop. The kernel turns a
    loop's pieces to run on by their ends; two arcs share both ends, and which of the first arc's ends it starts
    from came down to the two shared ends' rounding distances. With the second arc's start 1e-9 off (NIST
    CTC-02, 03 and 04 written by OCCT have such holes, at rounding distances), it ran the hole the other way: the
    plates' holes took opposite sides of their outer loops, and the kernel, which turns whole faces only, used
    an edge the same way from both its faces (SMLib's Test #98). The worker settles the hole as written and says
    so: the plate reads closed with its volume and area."""
    text, made = holed_plate(top_outer, top_hole, bottom_outer, bottom_hole)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["faces"], solid["measure_reliable"]) == (True, 7, True), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    note = f"IGES DE {made['hole']}: the loop of two arcs DE {made['arcs'][0]} and {made['arcs'][1]} read as written"
    assert sum(w.startswith(note) for w in reply["warnings"]) == 1, reply["warnings"]
    assert not any("SmBrep" in w for w in reply["warnings"]), reply["warnings"]


def test_a_plate_with_a_settled_hole_of_two_arcs_replays(worker):
    """The plate whose hole's arcs meet at rounding distances replays with its volume."""
    text, made = holed_plate(bottom_hole="arcs_noisy")
    reply = iges_list(worker, text)
    [solid] = reply["solids"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="plate.igs"))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)


@pytest.mark.parametrize("bottom_hole", ["arcs", "arcs_noisy"])
def test_plates_whose_holes_take_opposite_sides_of_their_outer_loops_need_repair(worker, bottom_hole):
    """A known limit, kept as it reads: the same plate written with its two holes on opposite sides of their outer
    loops (the top hole counter-clockwise with its outer loop, the bottom hole's arcs against its outer loop).
    The kernel turns whole faces only, so one of the plates' edges is used the same way from both its faces;
    the worker reads the loops as written and does not turn a hole to match the other face, and the plate is
    listed as needing repair, its volume not measured as reliable, and refused on import (`CAD_IMPORT` `invalid`)."""
    text, made = holed_plate("ccw", "circle", "cw", bottom_hole)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["measure_reliable"]) == (True, False), reply["warnings"]
    assert any("SmBrep::Test #98" in w for w in reply["warnings"]), reply["warnings"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="plate.igs"))
    assert (result["ok"], result["code"], result["params"]["reason"]) == (False, "CAD_IMPORT", "invalid"), result
    assert result["refused"].endswith(STEP_HINT), result["refused"]


@pytest.mark.parametrize("noisy", [None, "bottom", "top"])
@pytest.mark.parametrize("line_first", [False, True])
def test_a_loop_of_an_arc_and_its_chord_is_read_the_way_the_file_writes_it(worker, line_first, noisy):
    """A D-shaped plate with a round hole, as trimmed surfaces, each end plate bounded by its D (an arc and its
    chord, two pieces sharing both ends, in model space alone) and its hole. Like a hole of two arcs, a D's
    direction came down to rounding: with one plate's chord ending 1e-9 short of its arc (NIST CTC-02 written by
    OCCT has such D loops beside holes), that plate's D came out the other way from the other's, its hole on the
    other side of it, and SMLib's Test #98 failed. The worker settles each D as written and says so: the plate
    reads closed with its volume and area."""
    text, made = d_plate(noisy, line_first)
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["closed"], solid["faces"], solid["measure_reliable"]) == (True, 5, True), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    kinds = "a line and an arc" if line_first else "an arc and a line"
    for plate in ("bottom", "top"):
        a, b = made[plate]["pieces"]
        note = f"IGES DE {made[plate]['outer']}: the loop of {kinds} DE {a} and {b} read as written"
        assert sum(w.startswith(note) for w in reply["warnings"]) == 1, reply["warnings"]
    assert not any("SmBrep" in w for w in reply["warnings"]), reply["warnings"]


def test_an_extra_face_with_edges_of_its_own_is_listed_apart_from_the_solid(worker):
    """Some files carry a face that is no part of the solid (a fill or a construction face; NIST CTC-02, 04 and 05
    written by OCCT each have one, which their STEP files hold in an open shell of its own). As trimmed surfaces
    with no shell, IGES leaves it to the reader to sew: an extra ring on the holed plate's bottom plane whose
    edges are its own is listed as a surface model of its own, and the plate stays closed with its volume."""
    text, made = holed_plate(extra_ring="apart")
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    solid, extra = sorted(reply["solids"], key=lambda s: -s["faces"])
    assert (solid["closed"], solid["faces"], solid["measure_reliable"]) == (True, 7, True), reply["warnings"]
    assert solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert (extra["closed"], extra["faces"], extra["open_kind"]) == (False, 1, "surface_model")


def test_an_extra_face_sharing_the_solids_edges_is_refused_as_nonmanifold(worker):
    """The extra ring sharing the hole's two edges with the plate (each edge then used by three faces). The kernel
    sews every face into one shell that does not close and makes no solid; the listing is refused as
    nonmanifold (cad_document_v16.md section 4.4), with the two edges and the faces using them by their IGES
    numbers, increasing: the hole wall, the bottom plate and the ring. The worker does not guess which to leave
    out."""
    text, made = holed_plate(extra_ring="shared")
    reply = iges_list(worker, text)
    assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "nonmanifold"), reply
    assert reply["params"]["edges_over_two"] == 2
    assert reply["params"]["faces"] == sorted([made["wall"], made["bottom"], made["ring"]])


def test_a_step_face_set_sharing_edges_three_ways_is_refused_as_nonmanifold(worker):
    """The same holed plate with its extra ring sharing the hole's edges, as the kernel's STEP restatement of the
    file (data/cad_step/holed_plate_shared_ring.step: cad_iges_cards.holed_plate(extra_ring="shared") restated
    by the pinned kernel's IGES reader, a surface model of its eight faces). Read as STEP, the reader makes no
    solid and two edges are each used by three faces: refused as nonmanifold (cad_document_v16.md section 4.4),
    the faces named by their STEP face entity numbers, increasing."""
    text = (Path(__file__).parent / "data" / "cad_step" / "holed_plate_shared_ring.step").read_text(encoding="utf-8")
    done = subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                          capture_output=True, timeout=600, check=True)
    reply = json.loads(done.stdout)
    assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "nonmanifold"), reply
    assert reply["params"]["edges_over_two"] == 2
    assert reply["params"]["faces"] == [227, 294, 319]
    for face in reply["params"]["faces"]:
        assert f"#{face}=ADVANCED_FACE(" in text


def test_an_iges_part_that_does_not_close_is_refused_with_the_step_hint(worker):
    """v16 section 4.6 (Q13): the worker reads an IGES file at the resolution the file states and refuses a part
    that does not close there; the refusal says that the same part saved as STEP may read. The box of six
    trimmed planes with its top left out is listed as a surface model, and importing it is refused as open,
    the message ending with that sentence after the reader's own."""
    text, _ = sewn_box(leave_out=5)
    reply = iges_list(worker, text)
    [solid] = reply["solids"]
    assert (solid["closed"], solid["open_kind"]) == (False, "surface_model")
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"], name="box.igs"))
    assert (result["ok"], result["code"], result["params"]["reason"]) == (False, "CAD_IMPORT", "open"), result
    assert result["refused"] == "The solid read is not closed. " + STEP_HINT, result["refused"]


def _global(text, change):
    """``text`` with its Global section's data rewritten by ``change`` and cut into cards again."""
    lines = text.split("\n")
    data = change("".join(line[:72] for line in lines if line[72:73] == "G").rstrip())
    cards = [f"{data[i:i + 72]:<72}G{k + 1:>7}" for k, i in enumerate(range(0, len(data), 72))]
    first = next(k for k, line in enumerate(lines) if line[72:73] == "G")
    rest = [line for line in lines if line[72:73] != "G"]
    return "\n".join(rest[:first] + cards + rest[first:])


@pytest.mark.parametrize("length", [2**64 - 1, 2**64 - 14, 2**63, 10**30])
def test_a_string_of_any_declared_length_is_read_or_refused(worker, length):
    """A Global string whose declared length is near the largest integer stopped the worker (an overflow)."""
    text = _global(box()[0], lambda g: g.replace("11HOpenPhysics", f"{length}HOpenPhysics", 1))
    assert str(length) in text.replace("\n", "")
    reply = iges_list(worker, text)
    assert reply["ok"] is True, reply
    assert reply["solids"][0]["measure"]["volume"] == pytest.approx(1000, rel=1e-9)


@pytest.mark.parametrize("scale", ["1.X", "NAN", "INF"])
def test_a_model_space_scale_that_is_no_number_is_refused(worker, scale):
    reply = iges_list(worker, _global(box()[0], lambda g: g.replace("7Hbox.igs,1.0,", f"7Hbox.igs,{scale},", 1)))
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_IMPORT", {"reason": "units", "scale": None})


def _section(text, letter):
    lines = text.split("\n")
    return lines, [k for k, line in enumerate(lines) if line[72:73] == letter]


def _damage(text, letter, how, at):
    lines, cards = _section(text, letter)
    k = cards[at]
    if how == "missing":
        del lines[k]
    elif how == "doubled":
        lines.insert(k, lines[k])
    else:
        lines[k], lines[k + 1] = lines[k + 1], lines[k]
    return "\n".join(lines)


@pytest.mark.parametrize("how", ["missing", "doubled", "swapped"])
def test_a_damaged_global_section_is_refused_since_it_states_the_unit(worker, how):
    """With its cards swapped, this box was read in micro-inches: 1.6e-11 mm^3 for 1000."""
    reply = iges_list(worker, _damage(box()[0], "G", how, 0))
    assert (reply["ok"], reply["code"], reply["params"]["reason"], reply["params"]["section"]) == (
        False, "CAD_IMPORT", "read", "G"), reply


@pytest.mark.parametrize("how, at", [("missing", -1), ("missing", 0), ("doubled", -3), ("swapped", 4)])
def test_a_damaged_directory_section_is_refused_since_every_pointer_is_a_place_in_it(worker, how, at):
    """With the last solid's entry short of a card, that solid was left out of the listing without a word."""
    reply = iges_list(worker, _damage(assembly()[0], "D", how, at))
    assert (reply["ok"], reply["code"], reply["params"]["reason"], reply["params"]["section"]) == (
        False, "CAD_IMPORT", "read", "D"), reply


def test_blank_sequence_numbers_are_not_judged(worker):
    text = box()[0]
    for letter in "GD":
        lines, cards = _section(text, letter)
        for k in cards:
            lines[k] = lines[k][:73] + " " * 7
        text = "\n".join(lines)
    reply = iges_list(worker, text)
    assert reply["ok"] is True and reply["solids"][0]["measure"]["volume"] == pytest.approx(1000, rel=1e-9)
