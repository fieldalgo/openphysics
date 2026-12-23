# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The `repair` command of CAD document version 16 (cad_document_v16.md section 5.1) on imported bodies.

Hand-made files whose expected values are closed forms: ``box_mm.step`` (a 20 x 10 x 5 mm box, 1000 mm3,
700 mm2), ``box_missing_face.step`` (the same box without its top), the box with its top face shrunk within its
own plane so that its edges lie 0.05 mm inside the walls' (a gap the kernel sews), and the half cylinder of
cad_iges_cards (radius 5, height 10) as an IGES B-rep with its top or its curved side left out of the shell.

An import whose solid is not closed is kept for a `repair` of its body that follows (section 4.4), which then
answers for it. The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
import math
import re
import subprocess
from pathlib import Path

import pytest
import cad_worker
from cad_iges_cards import half_cylinder

from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def listed(worker, text, iges=False):
    raw = json.dumps({"protocol": 8, "text": text}).encode()
    done = subprocess.run([worker, "--iges-list" if iges else "--step-list"], input=raw, capture_output=True,
                          timeout=600, check=True)
    reply = json.loads(done.stdout)
    assert reply["ok"], reply
    return reply["solids"][0]


def replayed(worker, text, repair=None, iges=False):
    """A version 16 document importing the file's first solid as body3, then `repair` on it when given."""
    solid = listed(worker, text, iges)
    sha256, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 9, "name": "Repair", "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": "part.igs" if iges else "part.step", "sha256": sha256, "bytes": size,
                      "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                           "item": solid["item"], "occurrence": solid["occurrence"]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    if repair is not None:
        doc["commands"].append(dict({"op": "repair", "id": "repair4", "body": "body3"}, **repair))
        doc["next_id"] = max(doc["next_id"], 5)
    return cad_replay.replay(doc)


def inset_top(text, gap):
    """box_mm.step with its top face's boundary moved `gap` mm inward within its own plane, on vertices and lines
    of its own: eight free edges, each top edge `gap` from the wall's top edge beside it."""
    ents = {int(m.group(1)): m.group(2) for m in re.finditer(r"#(\d+)=(.*?);\s*$", text, re.M)}
    nxt = max(ents) + 1

    def new(body):
        nonlocal nxt
        ents[nxt] = body
        nxt += 1
        return nxt - 1

    def ref(s):
        return [int(x) for x in re.findall(r"#(\d+)", s)]

    top = next(i for i, b in ents.items() if b.startswith("ADVANCED_FACE('z1'"))
    loop = ref(ents[ref(ents[top])[0]])[0]
    moved_point, moved_vertex = {}, {}

    def move_point(p):
        if p not in moved_point:
            x, y, z = map(float, re.search(r"\(([^()]*)\)\)", ents[p]).group(1).split(","))
            x += gap if x < 10 else -gap
            y += gap if y < 5 else -gap
            moved_point[p] = new(f"CARTESIAN_POINT('',({x!r},{y!r},{z!r}))")
        return moved_point[p]

    def move_vertex(v):
        if v not in moved_vertex:
            moved_vertex[v] = new(f"VERTEX_POINT('',#{move_point(ref(ents[v])[0])})")
        return moved_vertex[v]

    for o in ref(ents[loop]):
        edge = ref(ents[o])[0]
        v1, v2, curve = ref(ents[edge])[:3]
        pt, vec = ref(ents[curve])[:2]
        line = new(f"LINE('',#{move_point(pt)},#{vec})")
        sense = ents[edge].rsplit(",", 1)[1]
        copy_ = new(f"EDGE_CURVE('',#{move_vertex(v1)},#{move_vertex(v2)},#{line},{sense}")
        ents[o] = re.sub(r"#\d+(,\.[TF]\.\))$", f"#{copy_}\\1", ents[o])
    head, _, rest = text.partition("DATA;")
    tail = rest[rest.index("ENDSEC;"):]
    return f"{head}DATA;\n" + "".join(f"#{i}={b};\n" for i, b in sorted(ents.items())) + tail


def inset_lifted_top(text, gap, lift):
    """inset_top's box with the top's own vertices, lines and plane also moved `lift` mm up: each top edge `gap` in
    from the wall's top edge and `lift` above it."""
    inset = inset_top(text, gap)
    base = max(int(m.group(1)) for m in re.finditer(r"#(\d+)=", text))
    ents = {int(m.group(1)): m.group(2) for m in re.finditer(r"#(\d+)=(.*?);\s*$", inset, re.M)}
    for i, b in list(ents.items()):
        if i > base and b.startswith("CARTESIAN_POINT"):
            x, y, z = map(float, re.search(r"\(([^()]*)\)\)", b).group(1).split(","))
            ents[i] = f"CARTESIAN_POINT('',({x!r},{y!r},{z + lift!r}))"
    top = next(i for i, b in ents.items() if b.startswith("ADVANCED_FACE('z1'"))
    plane = int(re.findall(r"#(\d+)", ents[top])[-1])
    frame = int(re.findall(r"#(\d+)", ents[plane])[0])
    point = int(re.findall(r"#(\d+)", ents[frame])[0])
    x, y, z = map(float, re.search(r"\(([^()]*)\)\)", ents[point]).group(1).split(","))
    n = max(ents) + 1
    ents[n] = f"CARTESIAN_POINT('',({x!r},{y!r},{z + lift!r}))"
    ents[frame] = ents[frame].replace(f"#{point}", f"#{n}", 1)
    head, _, rest = inset.partition("DATA;")
    return f"{head}DATA;\n" + "".join(f"#{i}={b};\n" for i, b in sorted(ents.items())) + rest[rest.index("ENDSEC;"):]


def entry(reply):
    assert reply["ok"], reply
    (body,) = reply["bodies"]
    return body


def test_a_missing_planar_face_is_patched_in_its_plane(worker):
    """The box without its top, repaired with patch_holes: the loop of four free edges lies in one plane, so its
    patch is that plane (the worker's patch, section 5.1), and the box is whole: 1000 mm3, 700 mm2. The patch is
    the new face <repair>/patch/0, the 20 x 10 top at z = 5."""
    body = entry(replayed(worker, (DATA / "box_missing_face.step").read_text(encoding="utf-8"),
                          {"gap_mm": 0.01, "patch_holes": True}))
    assert body["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(700.0, rel=1e-12)
    assert body["repairs"] == [{"id": "repair4", "nothing": False, "method": "worker", "tolerance_excused": False,
                                "largest_tolerance_mm": None, "repaired": {
        "rebuilt": 0, "refused": 0, "sewn": 0, "healed": False, "moved_vertices": 0, "grown_vertices": 0,
        "grown_edges": 0, "largest_gap_mm": None, "patched": 1, "planar_patches": 1, "collapsed_edges": 0,
        "removed_slivers": 0}}]
    patch = body["face_table"][-1]
    assert (patch["reference"], patch["sources"], patch["surface"]) == ("body3/repair4/patch/0", ["repair4/patch/0"], "plane")
    assert patch["area_mm2"] == pytest.approx(200.0, rel=1e-12)
    assert patch["centroid_mm"] == pytest.approx([10.0, 5.0, 5.0], abs=1e-9)
    assert [f["reference"] for f in body["face_table"][:-1]] == [
        f"body3/import2/face/{n}" for n in (66, 98, 120, 142, 154)]


def test_a_planar_hole_beside_a_curved_face_is_patched_flat(worker):
    """The half cylinder with its top left out (IGES, a 186 B-rep): the hole is a half circle and its diameter,
    in one plane though one neighbour is curved, so its patch is that plane and the half cylinder is whole:
    pi r^2 h / 2 and its area, the patch the half disc pi r^2 / 2."""
    text, made = half_cylinder(leave_out=("top",))
    body = entry(replayed(worker, text, {"gap_mm": 0.01, "patch_holes": True}, iges=True))
    assert body["measure"]["volume"] == pytest.approx(made["volume"], rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(made["area"], rel=1e-12)
    patch = body["face_table"][-1]
    assert (patch["reference"], patch["surface"]) == ("body3/repair4/patch/0", "plane")
    assert patch["area_mm2"] == pytest.approx(math.pi * 25 / 2, rel=1e-12)
    assert body["repairs"][0]["repaired"]["planar_patches"] == 1


def test_a_hole_the_kernel_cannot_meet_tangent_is_refused(worker):
    """The half cylinder with its curved side left out: the loop (two half circles, two lines) is not planar,
    and the kernel's patch meeting the neighbours tangent is refused (their planes meet the loop at right
    angles): CAD_REPAIR kernel, the kernel's reason in the message."""
    text, _ = half_cylinder(leave_out=("side",))
    reply = replayed(worker, text, {"gap_mm": 0.01, "patch_holes": True}, iges=True)
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "/commands/1", "kernel")
    assert reply["params"]["message"].startswith("A hole could not be patched: ")
    assert (reply["params"]["faces"], reply["params"]["edges"]) == ([], [])


def test_an_open_body_without_patches_is_still_open(worker):
    """The box without its top, repaired without patch_holes: nothing pairs within the gap, the body stays open
    and the repair is refused open with section 4.4's measures (one planar loop of four edges, 60 mm)."""
    reply = replayed(worker, (DATA / "box_missing_face.step").read_text(encoding="utf-8"), {"gap_mm": 0.01})
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "/commands/1", "open")
    assert reply["params"]["free_edges"] == 4
    assert reply["params"]["loops"] == [{"edges": 4, "length_mm": pytest.approx(60.0, abs=1e-9), "planar": True}]
    assert reply["params"]["largest_gap_mm"] == pytest.approx(10.0, abs=1e-9)
    assert reply["params"]["repairable_at_mm"] is None
    assert reply["params"]["measured_on"] == "result"


def test_an_unmeasurable_result_reports_the_imported_body(worker):
    """The box with its top inset 0.45 mm and lifted 0.3 mm, repaired at 1 mm: the lid and the walls both lie off
    each other's surfaces, so the exact path does not apply; the kernel's result is not sewn and its open edges
    cannot be counted, so the open refusal gives the imported body's measures and says so (`measured_on`
    `import`, section 5.1): eight free edges in two planar loops, the widest gap at the corners."""
    reply = replayed(worker, inset_lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.45, 0.3), {"gap_mm": 1.0})
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "/commands/1", "open")
    assert reply["params"]["measured_on"] == "import"
    assert reply["params"]["free_edges"] == 8
    assert reply["params"]["largest_gap_mm"] == pytest.approx(math.sqrt(2 * 0.45 ** 2 + 0.3 ** 2), rel=1e-9)
    assert sorted(loop["edges"] for loop in reply["params"]["loops"]) == [4, 4]


def test_an_open_import_without_a_repair_is_refused_as_before(worker):
    """Without a repair of its body after it, the import of the box without its top is refused open, as in
    version 15."""
    reply = replayed(worker, (DATA / "box_missing_face.step").read_text(encoding="utf-8"))
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "/commands/0", "open")


def test_an_open_import_is_handed_only_to_a_repair_that_comes_first(worker):
    """Section 4.4: the open import is deferred only when the first command after it that names its body is the
    repair; with another command between them (a defeature of the body), the import is refused open as before."""
    text = (DATA / "box_missing_face.step").read_text(encoding="utf-8")
    solid = listed(worker, text)
    sha256, size = cad_replay.text_digest(text)
    doc = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Repair", "unit": "mm", "next_id": 4,
                              "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
                              "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                              "item": solid["item"], "occurrence": solid["occurrence"]}],
                              "materials": [], "bodies": [], "interfaces": [], "conditions": []})["document"]
    doc["commands"] += [{"op": "defeature", "id": "defeature4", "body": "body3", "holes_mm": 1},
                        {"op": "repair", "id": "repair5", "body": "body3", "gap_mm": 0.01, "patch_holes": True}]
    doc["next_id"] = 6
    reply = cad_replay.replay(doc)
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "/commands/0", "open")


@pytest.mark.parametrize("shift", [0.0, 1e5])
def test_a_one_face_solid_is_not_patched_into_a_body_without_volume(worker, shift):
    """The box's bottom face alone, declared a closed solid (an open solid for section 4.4, so handed to the
    repair): the patch of its loop is its own plane, the face again. The result would enclose no volume; the
    repair is refused `invalid` with checks ["volume"] (section 5.1) before any sewing, here and 1e5 mm from
    the origin, where the vertices' rounding is far above the volume bound's absolute size."""
    text = (DATA / "box_mm.step").read_text(encoding="utf-8").replace(
        "#167=CLOSED_SHELL('',(#66,#98,#120,#142,#154,#166));", "#167=CLOSED_SHELL('',(#154));")
    if shift:
        text = re.sub(r"CARTESIAN_POINT\('([^']*)',\(([^,]+),([^,]+),([^)]+)\)\)",
                      lambda m: f"CARTESIAN_POINT('{m[1]}',({float(m[2]) + shift!r},{float(m[3]) + shift!r},"
                                f"{float(m[4]) + shift!r}))", text)
    assert listed(worker, text)["open_kind"] == "open_solid"
    reply = replayed(worker, text, {"gap_mm": 0.01, "patch_holes": True})
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "/commands/1", "invalid")
    assert reply["params"]["checks"] == ["volume"]
    assert reply["params"]["volume_mm3"] is None


def test_a_surface_model_is_not_handed_to_a_repair(worker):
    """Section 4.4: a surface model (the box's five faces as a SHELL_BASED_SURFACE_MODEL, no solid) stays refused
    open at its import, even with a repair after it."""
    text = (DATA / "box_missing_face.step").read_text(encoding="utf-8")
    text = text.replace("#155=CLOSED_SHELL(", "#155=OPEN_SHELL(").replace(
        "#156=MANIFOLD_SOLID_BREP('box',#155);", "#156=SHELL_BASED_SURFACE_MODEL('box',(#155));")
    assert "SHELL_BASED_SURFACE_MODEL" in text and "MANIFOLD_SOLID_BREP" not in text
    reply = replayed(worker, text, {"gap_mm": 0.01, "patch_holes": True})
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "/commands/0", "open")
    assert reply["params"]["open_kind"] == "surface_model"


def test_a_body_that_needs_nothing_is_kept(worker):
    """The closed box: the repair changes nothing and says so."""
    body = entry(replayed(worker, (DATA / "box_mm.step").read_text(encoding="utf-8"), {"gap_mm": 0.01}))
    assert body["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert body["repairs"] == [{"id": "repair4", "nothing": True, "method": "kernel", "repaired": None,
                                "tolerance_excused": False, "largest_tolerance_mm": None}]


@pytest.mark.parametrize("key", ["short_edge_mm", "sliver_mm"])
def test_a_size_above_the_body_tolerance_is_unsupported(worker, key):
    """The kernel heals short edges and slivers only at the body's own tolerance (Q3): 1 mm is refused
    unsupported, with the body's tolerance."""
    reply = replayed(worker, (DATA / "box_mm.step").read_text(encoding="utf-8"), {"gap_mm": 0.01, key: 1})
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_REPAIR", "/commands/1")
    params = reply["params"]
    assert (params["reason"], params["key"], params["value"]) == ("unsupported", key, 1.0)
    assert 0 < params["tolerance_mm"] < 1


def sewn_entry(reply):
    body = entry(reply)
    (rep,) = body["repairs"]
    return body, rep


def top_face(body, z):
    return next(f for f in body["face_table"] if abs(f["centroid_mm"][2] - z) < 1e-9)


def test_an_in_plane_gap_is_closed_exactly(worker):
    """The box whose top lies 0.05 mm inside the walls' edges, repaired at 0.11 mm: the exact path (section 5.1)
    extends the top on its own plane until it meets the walls, so the box is closed with its exact shape, 1000 mm3
    and 700 mm2, at the body's own tolerance, nothing excused (`method` `extend`). Each face keeps its source."""
    text = inset_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.05)
    body, rep = sewn_entry(replayed(worker, text, {"gap_mm": 0.11}))
    assert rep["method"] == "extend"
    assert body["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(700.0, rel=1e-12)
    assert rep["tolerance_excused"] is False
    # the exact path measures each free edge's gap at its middle, 0.05 here (the kernel's sewing, at a corner)
    assert rep["repaired"]["largest_gap_mm"] == pytest.approx(0.05, rel=1e-9)
    assert rep["largest_tolerance_mm"] < 1e-6
    assert top_face(body, 5.0)["reference"] == "body3/import2/face/166"
    assert top_face(body, 0.0)["reference"] == "body3/import2/face/154"


def test_a_gap_sewn_above_the_body_tolerance_is_excused_within_four_point_one_times(worker):
    """The box whose top lies 0.05 mm inside the walls' edges and 0.02 mm above them, repaired at 0.12 mm: lid and
    walls both lie off each other's surfaces, so the exact path does not apply and the kernel sews the four pairs,
    each sewn edge carrying twice its gap. The kernel's check fails only its tolerance tests #59 and #82 there,
    which section 5.1 excuses (Q14): kept, `method` `kernel`, the reply saying so. Its measures are those of a body
    closed within that tolerance: the volume of the lid at 5.02 mm, the area of walls 5 mm high."""
    text = inset_lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.05, 0.02)
    body, rep = sewn_entry(replayed(worker, text, {"gap_mm": 0.12}))
    assert rep["method"] == "kernel"
    assert rep["tolerance_excused"] is True
    assert rep["repaired"]["sewn"] == 4
    assert rep["repaired"]["largest_gap_mm"] == pytest.approx(math.sqrt(2 * 0.05 ** 2 + 0.02 ** 2), rel=1e-9)
    assert rep["largest_tolerance_mm"] == pytest.approx(2 * rep["repaired"]["largest_gap_mm"], rel=1e-6)
    assert body["measure"]["volume"] == pytest.approx(200 * 5.02, rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(700.0, rel=1e-12)
    assert top_face(body, 5.0)["reference"] == "body3/import2/face/166"


def inset_cylinder(worker, g, r=5.0, h=10.0):
    """A cylinder r x h exported by the worker as STEP, its top face bounded by its own circle of radius r - g in
    its own plane: one curved free edge on each side, g apart."""
    import cad_enclosure_docs as E
    doc = cad_replay.upgrade(E.doc([E.circle("s1", "XY", 0, 0, r, "A"), E.ext("e2", "s1", "body3", "new", h)]))["document"]
    text = cad_replay.step_export(doc)["text"]
    ents = {int(m.group(1)): m.group(2) for m in re.finditer(r"#(\d+)=(.*?);\s*$", text, re.M)}
    ref = lambda i: [int(x) for x in re.findall(r"#(\d+)", ents[i])]
    face = next(i for i, b in ents.items() if b.startswith("ADVANCED_FACE('body3/e2/s1/end'"))
    oriented = ref(ref(ref(face)[0])[0])[0]
    edge = ref(oriented)[0]
    curve = ref(edge)[2]
    circle = ref(curve)[0] if ents[curve].startswith("SURFACE_CURVE") else curve
    n = max(ents) + 1
    ents[n] = f"CIRCLE('',#{ref(circle)[0]},{r - g!r})"
    ents[n + 1] = f"CARTESIAN_POINT('',({r - g!r},0.0,{h!r}))"
    ents[n + 2] = f"VERTEX_POINT('',#{n + 1})"
    ents[n + 3] = f"EDGE_CURVE('',#{n + 2},#{n + 2},#{n},.T.)"
    ents[oriented] = re.sub(rf"#{edge}\b", f"#{n + 3}", ents[oriented])
    head, _, rest = text.partition("DATA;")
    return f"{head}DATA;\n" + "".join(f"#{i}={b};\n" for i, b in sorted(ents.items())) + rest[rest.index("ENDSEC;"):]


def test_a_curved_gap_is_closed_exactly(worker):
    """The cylinder r 5 with its top circle 0.05 mm short: the top is extended on its plane until it meets the
    cylinder, 250 pi mm3, the area of the whole cylinder, nothing excused (the curved edges the kernel sews carry
    4 times their gap; section 5.1's excuse of them is covered by the worker's unit tests)."""
    body, rep = sewn_entry(replayed(worker, inset_cylinder(worker, 0.05), {"gap_mm": 0.11}))
    assert rep["method"] == "extend"
    assert body["measure"]["volume"] == pytest.approx(250 * math.pi, rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(2 * math.pi * 5 * 10 + 2 * math.pi * 25, rel=1e-9)
    assert rep["tolerance_excused"] is False
    assert rep["largest_tolerance_mm"] < 1e-4
    assert top_face(body, 10.0)["area_mm2"] == pytest.approx(25 * math.pi, rel=1e-9)


def test_an_excused_body_takes_later_features_exactly(worker):
    """After the excused repair of the inset and lifted box, a 2 mm hole 5 mm deep cut by an extrusion and by a
    boolean removes 5 pi exactly, and the box exported as STEP reads back with the same volume."""
    import cad_enclosure_docs as E
    text = inset_lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.05, 0.02)
    solid = listed(worker, text)
    sha256, size = cad_replay.text_digest(text)
    base = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Repair", "unit": "mm", "next_id": 4,
                               "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
                               "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                               "item": solid["item"], "occurrence": solid["occurrence"]}],
                               "materials": [], "bodies": [], "interfaces": [], "conditions": []})["document"]
    base["commands"].append({"op": "repair", "id": "repair4", "body": "body3", "gap_mm": 0.12})
    base["next_id"] = 30
    repaired = entry(cad_replay.replay(base))
    assert repaired["repairs"][0]["tolerance_excused"] is True
    volume = repaired["measure"]["volume"]
    for extra in ([E.circle("sketch11", "XY", 5, 5, 1, "H"), E.ext("e12", "sketch11", "body3", "cut", 5)],
                  [E.circle("sketch11", "XY", 5, 5, 1, "H"), E.ext("e12", "sketch11", "body13", "new", 5),
                   {"op": "boolean", "id": "b14", "body": "body3", "operation": "cut", "tools": ["body13"]}]):
        doc = copy.deepcopy(base)
        doc["commands"] += extra
        body = next(b for b in cad_replay.replay(doc)["bodies"] if b["id"] == "body3")
        assert body["measure"]["volume"] == pytest.approx(volume - 5 * math.pi, rel=1e-12)
    exported = cad_replay.step_export(base)
    assert exported["ok"], exported
    assert entry(replayed(worker, exported["text"]))["measure"]["volume"] == pytest.approx(volume, rel=1e-12)


@pytest.mark.parametrize("lift", [0.01, 0.05, 0.1, 0.5, 1.0])
def test_a_lid_lifted_off_its_walls_is_closed_exactly(worker, lift):
    """The box with its top lifted `lift` mm off the walls' edges, repaired at the lift (at most 1 mm): the exact
    path extends the walls on their planes up to the lid, 20 x 10 x (5 + lift) to the bit, at the body's own
    tolerance, nothing excused. The lid keeps its source."""
    from test_studio_cad_open_shells import lifted_top
    text = lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), lift)
    body, rep = sewn_entry(replayed(worker, text, {"gap_mm": min(1.0, 1.5 * lift)}))
    assert rep["method"] == "extend"
    assert body["measure"]["volume"] == pytest.approx(200 * (5 + lift), rel=1e-12)
    assert body["measure"]["area"] == pytest.approx(400 + 60 * (5 + lift), rel=1e-12)
    assert rep["tolerance_excused"] is False
    assert rep["repaired"]["largest_gap_mm"] == pytest.approx(lift, rel=1e-9)
    assert rep["largest_tolerance_mm"] < 1e-4
    assert top_face(body, 5 + lift)["reference"] == "body3/import2/face/166"


def test_a_gap_wider_than_gap_mm_is_not_closed(worker):
    """gap_mm stays the user's bound on the exact path too: the lid lifted 0.5 mm, repaired at 0.4 mm, is not
    closed."""
    from test_studio_cad_open_shells import lifted_top
    text = lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.5)
    reply = replayed(worker, text, {"gap_mm": 0.4})
    assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "open")


def test_a_repaired_face_the_display_cannot_draw_is_refused(worker):
    """Section 5.1 `display`: a lid inset 0.05 mm and lifted 0.4 mm, repaired at 0.6 mm, takes the kernel's sewing
    (the exact path does not cover a gap off both sides), whose sewn edges carry about 0.8 mm; the reply's display
    mesh then leaves a face without a triangle, and the repair says so with the face and the widest tolerance."""
    reply = replayed(worker, inset_lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.05, 0.4), {"gap_mm": 0.6})
    assert (reply["ok"], reply["code"], reply["path"], reply["params"]["reason"]) == (False, "CAD_REPAIR", "/commands/1", "display")
    assert re.fullmatch(r"\?body3/\d+", reply["params"]["face"])
    assert reply["params"]["largest_tolerance_mm"] > 0.4


def lifted_plane(text, d):
    """box_mm.step with its top face's plane lifted by `d` mm along z, its edges and vertices kept: a closed
    solid whose edges and vertices lie `d` off that face, beyond the import's own repair of 0.001 mm."""
    top = re.search(r"#(\d+)=ADVANCED_FACE\('z1',\([^)]*\),#(\d+),", text)
    plane = re.search(rf"#{top.group(2)}=PLANE\('[^']*',#(\d+)\);", text).group(1)
    point = re.search(rf"#{plane}=AXIS2_PLACEMENT_3D\('[^']*',#(\d+),", text).group(1)
    m = re.search(rf"#{point}=CARTESIAN_POINT\('([^']*)',\(([^)]*)\)\);", text)
    x, y, z = map(float, m.group(2).split(","))
    return text.replace(m.group(0), f"#{point}=CARTESIAN_POINT('{m.group(1)}',({x!r},{y!r},{z + d!r}));")


def moved_vertex(text, d):
    """box_mm.step with one vertex moved by (d, d, d) mm off its edges' lines."""
    first = re.findall(r"VERTEX_POINT\('[^']*',#(\d+)\)", text)[0]
    m = re.search(rf"#{first}=CARTESIAN_POINT\('([^']*)',\(([^)]*)\)\);", text)
    x, y, z = map(float, m.group(2).split(","))
    return text.replace(m.group(0), f"#{first}=CARTESIAN_POINT('{m.group(1)}',({x + d!r},{y + d!r},{z + d!r}));")


TOLERANCE_CHECKS = ["SmBrep::Test #59 Tolerance: Edge tolerance relative to brep tolerance",
                    "SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance"]


def test_a_closed_solid_whose_gap_the_kernel_does_not_certify_is_not_listed_for_a_hand_over(worker):
    """Section 4.4 with the coordinator's decision of 2026-12-23: a closed solid is handed over when it fails
    only SmBrep's gap tests (#0 to #3) and tolerance tests (#5, #6, #59, #82) and the kernel's gap repair
    certifies its largest gap. The top plane lifted 0.003 mm fails only #59 and #82, but the kernel's repair,
    asked up to 1 mm, finds nothing it fixes there (no Bad Gap test fails): no gap, so it is not handed over,
    and the listing has none of the keys. Nor have a vertex moved 0.003 mm (also SmBrep's test 61, an
    edge's geometry) and the closed box itself."""
    box = (DATA / "box_mm.step").read_text(encoding="utf-8")
    for text in (lifted_plane(box, 0.003), moved_vertex(box, 0.003), box):
        solid = listed(worker, text)
        assert solid["closed"] is True
        assert not {"hand_over", "checks", "hand_over_gap_mm"} & set(solid)


def test_a_closed_solid_failing_tolerance_tests_with_a_repair_after_it_is_refused_as_its_import(worker):
    """Section 4.4: without a repair the lifted box's import is refused `invalid`, as before, and with a repair
    at 0.01 mm after it the reply is the same, byte for byte: the import's own `invalid`. No test is
    relaxed."""
    text = lifted_plane((DATA / "box_mm.step").read_text(encoding="utf-8"), 0.003)
    alone = replayed(worker, text)
    assert (alone["ok"], alone["code"], alone["path"], alone["params"]["reason"], alone["params"]["checks"]) == (
        False, "CAD_IMPORT", "/commands/0", "invalid", ["smlib"])
    assert all(name in alone["params"]["message"] for name in TOLERANCE_CHECKS)
    assert replayed(worker, text, {"gap_mm": 0.01}) == alone


@pytest.mark.parametrize("x", ["20.0009", "20.001", "20.00105", "20.0011", "20.0013", "20.0015", "20.002"])
def test_the_listing_hands_over_a_closed_solid_exactly_where_its_replay_does(worker, x):
    """Section 4.4: the listing's `hand_over` is the import's own decision. box_vertex_off.step with its moved
    vertex at x = `x` mm: where the import alone is refused, the listing gives `hand_over` exactly when a
    `repair` at 0.01 mm after the import is not refused at the import, and the listing's `checks` are then
    the failing tests the import's refusal names. The listing judges the solid before it measures it:
    measuring a body changes the form the kernel holds it in, and judged after, these solids were listed
    otherwise than their replays went."""
    text = (DATA / "box_vertex_off.step").read_text(encoding="utf-8").replace("(20.0005,10.0,5.0)", f"({x},10.0,5.0)")
    solid = listed(worker, text)
    alone = replayed(worker, text)
    repaired = replayed(worker, text, {"gap_mm": 0.01})
    if alone["ok"]:
        assert "hand_over" not in solid
        return
    assert (alone["code"], alone["path"]) == ("CAD_IMPORT", "/commands/0")
    handed = not (repaired.get("ok") is False and repaired.get("path") == "/commands/0")
    assert ("hand_over" in solid) == handed
    if handed:
        assert all(name in alone["params"]["message"] for name in solid["checks"])


#: The keys of a repair entry's `repaired` for every method but `apex` (section 5.1): the apex keys are written in an
#: `apex` entry only, so that every repair accepted before keeps its reply and record bytes.
REPAIRED_KEYS = ["rebuilt", "refused", "sewn", "healed", "moved_vertices", "grown_vertices", "grown_edges",
                 "largest_gap_mm", "patched", "planar_patches", "collapsed_edges", "removed_slivers"]


@pytest.mark.parametrize("make, gap, method", [
    (lambda box: inset_top(box, 0.05), 0.11, "extend"),
    (lambda box: inset_lifted_top(box, 0.05, 0.02), 0.12, "kernel"),
], ids=["extend", "kernel"])
def test_a_repair_of_another_method_keeps_its_entry_keys(worker, make, gap, method):
    """Section 5.1, method `apex` (a cone's apex rows set to its apex): `apex_rows` and `largest_apex_move_mm` appear in
    an `apex` entry only. A gap closed exactly (`extend`) and one the kernel sews (`kernel`) keep the twelve keys of
    `repaired` as before (the worker writes object keys sorted)."""
    box = (DATA / "box_mm.step").read_text(encoding="utf-8")
    _, rep = sewn_entry(replayed(worker, make(box), {"gap_mm": gap}))
    assert rep["method"] == method
    assert list(rep["repaired"]) == sorted(REPAIRED_KEYS)
    assert list(rep) == sorted(["id", "nothing", "method", "tolerance_excused", "largest_tolerance_mm", "repaired"])
