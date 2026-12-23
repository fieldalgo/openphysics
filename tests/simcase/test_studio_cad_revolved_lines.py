# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Revolved lines read as the cylinders, cones and planes they are (tools/studio_cad/analytic.rs,
cad_document_v16.md section 4.1, ``"surfaces": "analytic"`` on an import).

The parts are written here (cad_revolved_lines.py for STEP, cad_iges_cards.py for IGES), so volumes and areas come
from their radii and heights, not from the kernel. Without the key a file is read as before.

The tests need the pinned CAD worker (OPENPHYSICS_CAD_WORKER); without it they are skipped.
"""
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from cad_iges_cards import MIRROR_FORMS, half_cylinder, revolved_cone, revolved_cylinder  # noqa: E402
from cad_revolved_lines import PROFILES, frustum  # noqa: E402

from simcase.studio import cad_replay  # noqa: E402

SHAPES = {"cylinder": dict(r1=5.0), "narrowing": {}, "widening": dict(r0=3.0, r1=5.0), "to its apex": dict(r1=0.0)}
MIRROR_Y = ((1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0))


@pytest.fixture
def worker():
    path = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not path:
        pytest.skip("Pinned CAD worker required")
    return path


def ask(worker, body, *options):
    return json.loads(subprocess.run([worker, *options], input=json.dumps(body).encode(), capture_output=True, timeout=600, check=True).stdout)


def listed(worker, text, kind="step"):
    reply = ask(worker, dict(protocol=8, text=text), f"--{kind}-list")
    assert reply["ok"], reply
    [solid] = reply["solids"]
    return reply, solid


def imported(worker, text, solid, version=16, **keys):
    sha256, size = cad_replay.text_digest(text)
    command = dict(op="import", id="import1", file="file1", body="body2", item=solid["item"], occurrence=solid["occurrence"], **keys)
    doc = dict(format="openphysics-cad", version=version, name="part", unit="mm", next_id=3,
               files=[dict(id="file1", name="part", sha256=sha256, bytes=size, text=text)], workplanes=[], materials=[],
               bodies=[], interfaces=[], conditions=[], commands=[command])
    if version >= 16:
        doc["studies"] = []
    return ask(worker, doc)


def reading(converted, kept=0):
    return dict(read="analytic", converted=converted, kept=kept)


def check(reply, made, kinds, surfaces):
    assert reply["ok"], reply
    [body] = reply["bodies"]
    assert body["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    assert sorted(f["surface"] for f in body["face_table"]) == sorted(kinds)
    assert body["import"].get("surfaces") == surfaces
    return body


@pytest.mark.parametrize("profile", PROFILES)
@pytest.mark.parametrize("shape", SHAPES)
def test_a_part_of_revolved_lines_is_read_as_what_it_is(worker, shape, profile):
    text, made = frustum(side=profile, ends=profile, **SHAPES[shape])
    kinds = [("cylinder" if shape == "cylinder" else "cone")] + ["plane"] * (len(made["faces"]) - 1)
    reply, solid = listed(worker, text)
    assert solid["closed"] and solid["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert solid["converted_faces"] == [dict(face=f, written="surface_of_revolution", read=k) for f, k in zip(made["faces"], kinds)]
    [note] = [i for i in reply["issues"] if i["code"] == "repaired"]
    assert (note["item"], note["values"]) == (made["solid"], {"converted": len(kinds)})
    body = check(imported(worker, text, solid, surfaces="analytic"), made, kinds, reading(len(kinds)))
    # the faces keep their names
    assert sorted(f["reference"] for f in body["face_table"]) == sorted(f"body2/import1/face/{f}" for f in made["faces"])


def test_solids_of_one_file_imported_together_are_those_imported_alone(worker):
    """A replay converts the file once for all its imports: each body's entry, with what was converted, is the one a
    document of that import alone gives. A cone, a cylinder, and a solid the file writes analytic already."""
    parts, last = [], 0
    for text, _ in (frustum(), frustum(r1=5.0, z0=20.0), frustum(z0=40.0, side="analytic", ends="analytic")):
        start = text.index("DATA;") + len("DATA;")
        end = text.index("ENDSEC;", start)
        parts.append(re.sub(r"#(\d+)", lambda m: f"#{int(m[1]) + last}", text[start:end]))
        last += max(int(n) for n in re.findall(r"#(\d+)", text[start:end]))
    text = text[:start] + "".join(parts) + text[end:]
    solids = ask(worker, dict(protocol=8, text=text), "--step-list")["solids"]
    commands = [dict(op="import", id=f"import{k}", file="file1", body=f"body{k}", item=s["item"], occurrence=s["occurrence"],
                     surfaces="analytic") for k, s in enumerate(solids)]
    sha256, size = cad_replay.text_digest(text)

    def bodies(chosen):
        doc = dict(format="openphysics-cad", version=16, name="part", unit="mm", next_id=3, workplanes=[], materials=[],
                   files=[dict(id="file1", name="part", sha256=sha256, bytes=size, text=text)], bodies=[], interfaces=[],
                   conditions=[], studies=[], commands=chosen)
        reply = ask(worker, doc)
        assert reply["ok"], reply
        return reply["bodies"]

    together = bodies(commands)
    assert [b["import"]["surfaces"] for b in together] == [reading(3), reading(3), reading(0)]
    for command, entry in zip(commands, together):
        assert bodies([command]) == [entry]


@pytest.mark.parametrize("profile", PROFILES)
def test_a_cone_bounded_by_its_base_alone(worker, profile):
    text, made = frustum(r1=0.0, side=profile, seam=False)
    _, solid = listed(worker, text)
    check(imported(worker, text, solid, surfaces="analytic"), made, ["cone", "plane"], reading(2))


@pytest.mark.parametrize("options", [dict(degrees=True), dict(spline_edges=True), dict(r1=5.0, spline_edges=True), dict(z0=-4.0),
                                     dict(r0=5e-3, r1=3e-3, height=1e-2), dict(r0=5e3, r1=3e3, height=1e4), dict(other_unit=True), dict(styled=True)],
                         ids=["angles in degrees", "cone with spline edges", "cylinder with spline edges", "off the axis's point", "small", "large", "degrees elsewhere in the file", "a colour on the side's surface"])
def test_units_edges_and_sizes(worker, options):
    text, made = frustum(**options)
    _, solid = listed(worker, text)
    side = "cylinder" if options.get("r1") == 5.0 else "cone"
    check(imported(worker, text, solid, surfaces="analytic"), made, [side, "plane", "plane"], reading(3))


@pytest.mark.parametrize("options,faces", [(dict(tilt=(0.0, 1.0, 0.0)), 3), (dict(shift=(0.0, 1.5e-7, 0.0)), 3), (dict(pcurve=True), 1)],
                         ids=["a skew line", "a line beside the axis", "a surface with a parameter curve"])
def test_what_is_not_exactly_a_cone_is_left_as_written(worker, options, faces):
    """The side is left, the flat ends are read as planes; where the solid is then refused, it is read as written."""
    text, made = frustum(**options)
    reply = ask(worker, dict(protocol=8, text=text), "--step-list")
    side = made["faces"][0]
    for solid in reply.get("solids", []):
        assert side not in [c["face"] for c in solid.get("converted_faces", [])]
    if faces == 1:
        check(imported(worker, text, reply["solids"][0], surfaces="analytic"), made, ["bspline", "plane", "plane"], reading(2, kept=1))


def test_without_the_key_the_file_is_read_as_written(worker):
    text, made = frustum(side="spline", ends="spline")
    _, solid = listed(worker, text)
    check(imported(worker, text, solid), made, ["bspline"] * 3, None)


def test_a_part_without_revolved_lines_says_so(worker):
    text, made = frustum(side="analytic", ends="analytic")
    reply, solid = listed(worker, text)
    assert "converted_faces" not in solid and not reply["issues"]
    kinds = ["cone", "plane", "plane"]
    with_key = check(imported(worker, text, solid, surfaces="analytic"), made, kinds, reading(0))
    without = check(imported(worker, text, solid), made, kinds, None)
    with_key["import"].pop("surfaces")
    assert with_key == without


@pytest.mark.parametrize("value", ["as_written", "", None, True, ["analytic"]])
def test_another_value_is_refused(worker, value):
    text, _ = frustum(side="analytic", ends="analytic")
    _, solid = listed(worker, text)
    reply = imported(worker, text, solid, surfaces=value)
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_SCHEMA", "/commands/0/surfaces"), reply


def test_an_older_document_does_not_know_the_key(worker):
    text, _ = frustum(side="analytic", ends="analytic")
    _, solid = listed(worker, text)
    reply = imported(worker, text, solid, version=7, surfaces="analytic")
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_SCHEMA", "/commands/0/surfaces"), reply


@pytest.mark.parametrize("apex_first", [False, True], ids=["rim-to-apex", "apex-to-rim"])
@pytest.mark.parametrize("form", [(None, "kept"), (MIRROR_Y, "kept")], ids=["plain", "mirror"])
def test_an_iges_cone_to_its_apex(worker, apex_first, form):
    text, made = revolved_cone(apex_first=apex_first, frame=form[0], mirror_form=form[1])
    reply, solid = listed(worker, text, "iges")
    assert solid["closed"], reply["warnings"]
    assert [c["read"] for c in solid["converted_faces"]] == ["cone"]
    body = check(imported(worker, text, solid, surfaces="analytic"), made, ["cone", "plane"], reading(1))
    # named by their IGES numbers, in the listing as in the model
    assert f"body2/import1/face/{solid['converted_faces'][0]['face']}" in [f["reference"] for f in body["face_table"] if f["surface"] == "cone"]


@pytest.mark.parametrize("apex_first", [False, True], ids=["rim-to-apex", "apex-to-rim"])
def test_a_cone_that_does_not_close_either_way_is_refused_as_written(worker, apex_first):
    """The flipped mirror form of a one-bound cone reads open, converted or not (test_studio_cad_iges.py): its listing
    and its refusal are those of the file as written."""
    text, _ = revolved_cone(apex_first=apex_first, frame=MIRROR_Y, mirror_form="flipped")
    _, solid = listed(worker, text, "iges")
    assert not solid["closed"] and "converted_faces" not in solid
    reply = imported(worker, text, solid, surfaces="analytic")
    assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "open")
    assert reply == imported(worker, text, solid)


@pytest.mark.parametrize("form", [None, *MIRROR_FORMS], ids=lambda f: f or "plain")
def test_an_iges_cylinder_whole_and_half(worker, form):
    for text, made in (revolved_cylinder(frame=form and MIRROR_Y, mirror_form=form or "kept"), half_cylinder(mirrored=bool(form), mirror_form=form or "kept")):
        _, solid = listed(worker, text, "iges")
        flat = ["plane"] * (solid["faces"] - 1)
        check(imported(worker, text, solid, surfaces="analytic"), made, ["cylinder", *flat], reading(1))


def test_one_solid_imported_both_ways_in_one_document(worker):
    """A document that imports a solid again takes the first result; one read the other way is another result."""
    text, made = frustum(side="spline", ends="spline")
    _, solid = listed(worker, text)
    sha256, size = cad_replay.text_digest(text)
    commands = [dict(op="import", id=f"import{k}", file="file1", body=f"body{k}", item=solid["item"], occurrence=solid["occurrence"],
                     **({"surfaces": "analytic"} if k % 2 else {})) for k in range(2, 6)]
    reply = ask(worker, dict(format="openphysics-cad", version=16, name="part", unit="mm", next_id=6,
                             files=[dict(id="file1", name="part", sha256=sha256, bytes=size, text=text)], workplanes=[], materials=[],
                             bodies=[], interfaces=[], conditions=[], studies=[], commands=commands))
    assert reply["ok"], reply
    for k, body in enumerate(reply["bodies"], 2):
        assert body["import"].get("surfaces") == (reading(3) if k % 2 else None)
        assert {f["surface"] for f in body["face_table"]} == ({"cone", "plane"} if k % 2 else {"bspline"})
        assert body["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
